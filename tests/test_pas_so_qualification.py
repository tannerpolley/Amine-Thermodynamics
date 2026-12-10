from importlib import import_module
from itertools import product
import json
import shutil

import pytest

from analyses.amines import fit

q = import_module("analyses.paper2.mea-salting-out-slopes.qualify")
handoff = import_module("analyses.paper2.mea-salting-out-slopes.handoff")


@pytest.fixture
def bundle(tmp_path):
    folder = tmp_path / "bundle"
    folder.mkdir()
    for name in handoff.PAYLOADS:
        shutil.copyfile(handoff.CONTRACT / name, folder / name)
    reaction = q.read(folder / handoff.PAYLOADS[1])
    provenance = dict(
        arm=reaction["provenance"]["label"], endpoint_fingerprint=reaction["provenance"]["endpoint_fingerprint"],
        reactive_inputs_sha256=handoff.payload_hashes(folder))
    return folder, provenance


@pytest.mark.parametrize("name", handoff.PAYLOADS)
def test_changed_payload_is_refused_before_parse(bundle, name):
    folder, provenance = bundle
    handoff.verified_payloads(folder, provenance)
    (folder / name).write_text("changed payload")
    with pytest.raises(ValueError, match=f"SHA-256 mismatch for {name}"):
        handoff.verified_payloads(folder, provenance)


def test_mixed_arm_with_recomputed_provenance_still_fails_reaction_binding(bundle):
    folder, provenance = bundle
    path = folder / handoff.PAYLOADS[0]
    wrong_arm = q.read(q.BASELINE_POINT)["parameters"]
    path.write_text(json.dumps(wrong_arm))
    provenance["reactive_inputs_sha256"] = handoff.payload_hashes(folder)
    with pytest.raises(ValueError, match="Reaction record is bound to a different parameter file"):
        handoff.verified_payloads(folder, provenance)


def test_process_pairs_require_adjacent_passes_and_increasing_enthalpy():
    rows = [dict(unloaded_MEA_mass_fraction=w, T_K=t, alpha=a, residual=5e-13, pCO2_Pa=t*a,
                 system_enthalpy_J_per_mol_MEA=10*t+a, status="passed" if t <= q.R2_LIMIT else "expected R2 refusal")
            for w, t, a in product(q.STOCKS, q.TEMPERATURES, q.LOADINGS)]
    assert q.process_summary(rows)["passed"]
    failed = next(r for r in rows if r["unloaded_MEA_mass_fraction"] == .30 and r["T_K"] == 373.15 and r["alpha"] == .25)
    failed["system_enthalpy_J_per_mol_MEA"] = -1.
    report = q.process_summary(rows)
    assert report["enthalpy_reversals"] == [[(.30, 363.15, .25, 3631.75), (.30, 373.15, .25, -1.)]]
    assert not report["passed"]
    failed["status"] = "unavailable"
    report = q.process_summary(rows)
    assert (report["adjacent_loading_pairs"], report["adjacent_temperature_pairs"]) == (328, 322)
    assert not report["passed"]


def test_tpd_dedup_and_completion_descent_accounting(monkeypatch, tmp_path):
    protocols = {"grid": 2, "measured": 2, "census": 1, "extension": 2, "measured-completion": 2}
    monkeypatch.setattr(q, "PROTOCOLS", protocols)
    monkeypatch.setattr(q, "engine", lambda: "wheel")
    point = {"point": "endpoint"}
    a = dict(T=353.15, P_Pa=123., feed_mol=[.25, 1, 7, 0, 0, 0, 0, 0, 0])
    same_feed = dict(T_K=353.15, P_Pa=123., feed_mol={q.study.WATER: 7, q.study.CO2: .25, q.study.MEA: 1})
    b = dict(a, P_Pa=124.)
    def row(key, condition, classification="no descent"):
        return dict(condition, key=key, classification=classification)

    record = dict(engine="wheel", endpoint_fingerprint=fit.fingerprint(point), seconds=0.5)
    datasets = {"grid": [row("g1", a), row("g2", b)],
                "measured": [dict(row("m1", same_feed), identity="m1"), dict(row("m2", same_feed), identity="m2")],
                "census": [row("c1", dict(a, P_Pa=125.))],
                "extension": [row("e1", a), row("e2", {}, "expected R2 refusal")],
                "measured-completion": [row("m1", same_feed, "descent"), row("m2", same_feed, "unavailable")]}
    for stage, rows in datasets.items():
        counts = dict(q.Counter(r["classification"] for r in rows))
        fit.save(tmp_path / f"phase-example-{stage}.json.gz", dict(record, counts=counts, rows=rows))
    summary = q.stability_summary("example", point, tmp_path)
    assert summary["protocol_requests"] == 6
    assert summary["unique_physical_conditions"] == 3
    assert summary["resolved_descents"] == 1
    assert summary["undecided"] == 1
    assert summary["expected_R2_refusals"] == 1
    assert not summary["passed"]


def test_jou_historical_cases_bind_csv_detail_and_continuation_history():
    rows, sources = q.retained_jou()
    assert tuple((r["temperature_K"], r["alpha"]) for r in rows) == q.JOU_CASES
    assert len(sources) == 4
    assert {r["outcome"]["classification"] for r in rows} == {"LoadingFold", "VaporKindRefused"}


def test_r2_domain_refusal_accepts_engine_and_column_messages():
    assert q.r2_refusal(403.15, "reference_unavailable: reaction R2 temperature outside reaction correlation; "
                              "T=403.150000 K; interval=[293.150000,393.150000] K")
    assert q.r2_refusal(393.150001, "R2 temperature 393.150001 K is outside [293.15, 393.15] K")
    assert not q.r2_refusal(403.15, "R4 temperature 403.15 K is outside [293.15, 393.15] K")

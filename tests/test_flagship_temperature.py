"""Result-level safeguards for the #485 temperature-law comparison."""

import csv
from copy import deepcopy
from math import fsum, isfinite

import pytest

from analyses.amines import amp, fit, flagship_temperature as study, mdea, phase, salt
from analyses.amines.records import read


def test_cascade_replays_same_rows_with_inactive_carbonate_held(tmp_path, monkeypatch):
    reference = read(study.OUT / "salts.json.gz")
    monkeypatch.setattr(study, "OUT", tmp_path)
    study.salts()
    actual = read(tmp_path / "salts.json.gz")
    assert actual["composition_hash"] == reference["composition_hash"]
    assert actual["row_hash"] == reference["row_hash"]
    assert actual["stages"]["NaHCO3"]["stage_laws"][salt.CO3]["a"] == -0.25
    assert actual["stages"]["Na2CO3"]["stage_laws"][salt.HCO3] == actual["laws"]["reciprocal"][salt.HCO3]
    for mode, expected in (("linear", (0.163, 5.111, 2.561)), ("reciprocal", (0.167, 5.085, 2.569))):
        for group, value in zip(("NaHCO3", "Na2CO3", "mixed"), expected, strict=True):
            rows = actual["rows"][group]
            errors = [abs(r[mode]["phi"] / r["observed"] - 1) for r in rows if mode in r]
            assert len(errors) == (39 if group == "mixed" else 45)
            assert 100 * fsum(errors) / len(errors) == pytest.approx(value, abs=0.0005)


@pytest.mark.parametrize("name", study.NAMES)
def test_amp_rebase_is_local_to_two_nodes(name):
    original, _ = fit.retained_endpoint(amp.FIT_SETS[name])
    point = study.amp_point(name, "reciprocal")
    exported = study.laws_of(point)
    for ion in study.IONS:
        law = read(study.OUT / "salts.json.gz")["laws"]["reciprocal"][ion]
        assert exported[ion]["reference_K"] == 313.15
        for t in (298.15, 313.15, 393.2):
            k, d1, d2 = study.evaluate(exported[ion], t)
            assert k == pytest.approx(law["a"] + law["slope"] * (298.15 - t) / (t * 298.15), abs=1e-15, rel=0)
            assert d1 == -law["slope"] / t**2
            assert d2 == 2 * law["slope"] / t**3
        study.water_pair(point, ion)["coefficients"] = study.water_pair(original, ion)["coefficients"]
    assert point == original


def test_calorics_close_with_reference_cancellation_and_cross_terms():
    data = read(study.OUT / "calorics.json.gz")
    assert len(data["water_laws"]) == 11
    assert set(data["models"]) == {"mea", "mea-SO", "dea", "amp", "mdea"}
    for label, model in data["models"].items():
        assert len(model["rows"]) == (4 if label == "mea-SO" else 5)
        for row in model["rows"]:
            assert set(row["toggles"]) == set(model["water_laws"]) | {"all"}
            for toggle in row["toggles"].values():
                for variant in ("tangent", "frozen"):
                    check = toggle[variant]["checks"]
                    assert abs(check["pressure_difference_Pa"]) < row["P_Pa"] * 1e-11
                    assert check["max_ln_phi_difference"] < 1e-11
                    assert abs(check["FD"][-1]["h_error_J_mol"]) < 1e-7 * abs(toggle[variant]["values"]["h_R"])
                    assert abs(check["FD"][-1]["cp_error_J_mol_K"]) < 1e-6
                    assert abs(check["cp_eq_FD_error"]) < 1e-6 * toggle[variant]["values"]["cp_eq"]
    hot = data["models"]["amp"]["rows"][-1]["toggles"]["all"]["total"]
    assert hot["absorption_liquid_residual"] == pytest.approx(-13777.58, abs=0.01)
    assert hot["absorption"] == pytest.approx(-413.99, abs=0.01)
    assert data["models"]["mdea"]["rows"][-1]["toggles"]["all"]["total"]["cp_eq"] == pytest.approx(
        18.526, abs=0.001
    )


def test_mdea_objective_and_conditional_solution():
    d = mdea.FIT_SETS["reported"]
    point, _ = fit.retained_endpoint(d)
    record = read(study.OUT / "mdea.json.gz")
    manifest = read(d["retained"] / "manifest.json.gz")
    study.replace_law(point, mdea.MDEA, record["results"]["refit"]["law"])
    spec = fit.bind_fit(d, point)
    study.verify_objective(spec, manifest)
    for index in (0, 66, 134, 276):
        predicted = spec.prediction(spec.inputs["observations"]["fitted"][index])
        assert predicted["value"] == pytest.approx(record["results"]["refit"]["rows"][index]["value"], rel=1e-8)
    spec.inputs["observations"]["fitted"][66]["weight"] *= 2
    with pytest.raises(AssertionError):
        study.verify_objective(spec, manifest)


def test_gap_and_cross_input_hashes():
    retained = mdea.FIT_SETS["reported"]["retained"]
    selected = read(retained / "selection.json")["selected"]
    gap = read(study.OUT / "mdea-gap.json.gz")
    assert gap["inputs"] == study.hashes(
        study.OUT / "mdea.json.gz",
        retained / "selection.json",
        retained / f"{selected}.json.gz",
        study.RESULTS / "mdea/water-binary/properties/bounded-binary-411/critical-k.json",
        study.RESULTS / "shared/comparisons/properties/display-replays/mdea-binary-onset.json.gz",
    )
    cells = [study.OUT / f"amp-{mode}-{name}.json.gz" for name in study.NAMES for mode in ("linear", "reciprocal")]
    assert read(study.OUT / "cross.json.gz")["inputs"] == study.hashes(*cells)


@pytest.mark.parametrize("name", study.NAMES)
@pytest.mark.parametrize("mode", ["linear", "reciprocal"])
def test_failed_phase_attempts_retain_residuals(name, mode):
    data = read(study.OUT / f"amp-{mode}-{name}.json.gz")
    records = [*data["native_confirmations"], *data["supplied_confirmations"], *data["cross_seeded"].values()]
    for row in data["measured"].values():
        records.append(row["result"])
        if "competition" in row:
            records.append(row["competition"])
    for record in records:
        for attempt in record.get("attempts", []):
            if attempt["confirmed"] or any(s in attempt["message"] for s in ("coalesced", "vanished")):
                continue
            diagnostics = attempt.get("replay") or attempt.get("diagnostics")
            assert diagnostics and diagnostics["residuals"], attempt
            assert all(map(isfinite, diagnostics["residuals"]))


def test_phase_cross_reconciles_each_unique_key_and_rejects_coalescence():
    summary = read(study.OUT / "cross.json.gz")
    for name, expected in zip(study.NAMES, (106, 0), strict=True):
        splits = {}
        for mode in ("linear", "reciprocal"):
            d = read(study.OUT / f"amp-{mode}-{name}.json.gz")
            rows = d["requests"]
            keys = rows.keys() - d["aliases"].keys()
            assert len(rows) == 666 and len(keys) == 630
            assert all(rows[k]["outcome"] in (phase.FINITE_NEGATIVE, "two liquids") for k in keys)
            splits[mode] = {k for k in keys if rows[k]["outcome"] == "two liquids"}
            assert all(rows[k]["Gibbs_decrease_RT"] > rows[k]["numerical_error_RT"] for k in splits[mode])
            assert len(d["measured"]) == 16
            controls = [r for r in d["measured"].values() if "competition" in r]
            assert len(controls) == ((16 if mode == "linear" else 2) if expected else 0)
            for row in controls:
                competition = row["competition"]
                assert competition["lowest_found"]["support"] == "L1+L2"
                (vapor,) = [c for c in competition["candidates"] if c["support"] == "L1+L2+incipient V"]
                assert vapor["qualified"] and vapor["pressure_Pa"] < row["pressure_Pa"]
            third = [r["third_liquid"] for r in d["measured"].values() if "third_liquid" in r]
            assert len(third) == (0 if expected else (5 if mode == "linear" else 8))
            assert all(r["outcome"] == "No resolved additional liquid descent in the finite search" for r in third)
            if mode == "linear" and expected:
                entry = next(r for r in d["supplied_confirmations"] if study.phase_pairs.confirmed(r))
                pair = deepcopy(study.phase_pairs.confirmed(entry))
                args = entry["temperature_K"], entry["pressure_Pa"]
                assert study.pair_check(pair, *args)
                pair["phases"][1] = pair["phases"][0]
                pair["densities_mol_m3"][1] = pair["densities_mol_m3"][0]
                assert not study.pair_check(pair, *args)
        assert len(splits["linear"]) == expected
        assert splits["linear"] - splits["reciprocal"] == set(summary["switches"][name]["lost"])
        assert splits["reciprocal"] - splits["linear"] == set(summary["switches"][name]["gained"])


def test_mechanism_scores_against_individual_physical_observations():
    data = read(study.OUT / "mechanism.json.gz")
    assert study.hashes(*(study.ROOT / p for p in data["inputs"])) == data["inputs"]
    for label in ("P0", "S2"):
        path = study.PROTOTYPE / "epcsaft-salting-out-co2-ion" / f"{label}-physical.csv"
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
        for dataset, value, score in (
            ("Wong", "Hc", "Wong_Hc"),
            ("Wong", "c", "Wong_molecular_CO2"),
            ("N2O", "Hc", "N2O_Hc"),
        ):
            errors = [
                abs(float(r[f"predicted_{value}"]) / float(r[f"observed_{value}"]) - 1)
                for r in rows
                if r["dataset"] == dataset
            ]
            expected = data["evidence"][label][score]
            assert len(errors) == expected["n"]
            assert 100 * fsum(errors) / len(errors) == pytest.approx(expected["aard_pct"])

"""Regression tests against the #463 endpoint, #459, and the #484 design probe."""

from collections import Counter

import numpy as np
import pytest

from analyses.amines import flagship_evidence as fe

pytestmark = pytest.mark.filterwarnings("ignore::epcsaft.DomainWarning")


def result(stem):
    return fe.fit.read(fe.OUT / (stem + ".json"))


def test_anchor_native_replay():
    gate = fe.anchor()
    assert gate["cost"] == pytest.approx(201.03429882769836, rel=1e-10)
    assert (gate["native"], gate["Wong"], gate["N2O"]) == (417, 29, 23)
    assert gate["passed"]


def test_propagated_scales():
    rows, errors = fe.pressure_scales()
    assert len(errors) == 157 and max(errors.values()) < 1e-8
    assert Counter(fe.stock({"MEA_mass_fraction": r["wt"]}) for r in rows) == {
        0.15: 33,
        0.45: 37,
        0.175: 12,
        0.4: 12,
    }
    frozen = fe.read(fe.OUT / "offstock-pressure-scales.csv")
    assert [r["identity"] for r in rows] == [r["identity"] for r in frozen]
    np.testing.assert_allclose(
        [r["weight"] for r in rows], [float(r["weight"]) for r in frozen], rtol=1e-8
    )


def test_campaign_disjointness_scales_and_weights():
    plans = fe.validate_plan()["folds"]
    assert set(plans["A"]["test_ids"]).isdisjoint(plans["B"]["test_ids"])
    for fold, blocked, n, m in (
        ("A", {"Aronu2011", "Arcis2011"}, 402, 519),
        ("B", {"Hilliard2008", "Kim2007", "Kim2014"}, 383, 467),
    ):
        plan = plans[fold]
        first, second = plan["restricted"], plan["expanded"]
        assert (len(first), len(second)) == (n, m)
        for arm in (first, second):
            assert not blocked.intersection(r["source"] for r in arm)
            assert set(plan["test_ids"]).isdisjoint(r["identity"] for r in arm)
            assert sum(r["group"] == "Cp" for r in arm) == (4 if fold == "A" else 0)
            assert not any(
                "table5" in r["identity"] and "vinjarapu" in r["identity"] for r in arm
            )
        assert fe.totals(first) == pytest.approx(fe.totals(second), rel=1e-13)
        heat = [r["interval"] for r in second if "interval" in r]
        assert not any(r["flags"] for r in heat)
        assert Counter(r["source"] for r in heat) == (
            {"Kim2007": 69, "Kim2014": 24} if fold == "A" else {"Arcis2011": 14}
        )
        for name, block in fe.strata(second).items():
            if name.endswith("/heat"):
                shares = [
                    sum(r["weight"] for r in block if r["series"] == s)
                    for s in {r["series"] for r in block}
                ]
                assert max(shares) == pytest.approx(min(shares))


def test_carson_replay(tmp_path, monkeypatch):
    monkeypatch.setattr(fe, "OUT", tmp_path)
    fe.carson()
    summary = result("dea-carson-summary")
    assert round(summary["aggregate"]["aard"], 2) == 1.29
    assert [r["n"] for r in summary["stocks"]] == [10, 20, 20]
    curves = fe.read(tmp_path / "dea-carson-curves.csv")
    for w in ("0.1", "0.2", "0.3"):
        grid = [float(r["loading"]) for r in curves if r["weight_fraction"] == w]
        assert grid == sorted(set(grid)) and min(grid) > 0 and len(grid) >= 101
    for r in fe.read(tmp_path / "dea-carson-observations.csv"):
        assert any(
            all(r[k] == p[k] for k in ("loading", "weight_fraction", "predicted"))
            for p in curves
        )
    extension = result("dea-459-summary")
    for key, n, aard in (
        ("arcis_322", 139, 26.2),
        ("arcis_373", 126, 53.2),
        ("arcis_373_high", 105, 62.7),
        ("KM_all", 156, 124.2),
        ("Lawson_394", 7, 8.74),
    ):
        assert extension[key]["n"] == n and extension[key]["aard"] == pytest.approx(
            aard, abs=0.05
        )
    assert {k: v["n"] for k, v in extension["KM"].items()} == dict(
        admitted=52, subtraction_flag=19, cool_dilute=28, screened_hot=60
    )


def test_caloric_basis_and_qualification():
    rows = fe.read(fe.OUT / "mea-caloric-ledger.csv")
    assert len({r["identity"] for r in rows}) == len(rows) == 148
    assert sum(r["fitted"] == "True" for r in rows) == 8
    assert sum(bool(r["flags"]) for r in rows) == 4
    assert sum(r["P0_status"] == "above_ceiling" for r in rows) == 16
    common = [r for r in rows if all(r[a] for a in fe.ARMS)]
    assert len(common) == 128
    for source, mean in (
        ("Kim2007", -16.31),
        ("Kim2014", -7.64),
        ("Vinjarapu2024", -3.65),
    ):
        block = [
            r for r in common if r["source"] == source and float(r["T_K"]) == 393.15
        ]
        assert round(fe.metrics(block, "PAS-prime-SO")["signed_mean"], 2) == mean
    check = result("vinjarapu-ultra-rich-diagnosis")
    assert check["branch_end"]["boundary"]["condition"] == "VaporKindRefused"
    assert check["branch_end"]["below_boundary"]["tolerance_met"]
    assert len(check["rows"]) == 4
    assert check["rows"][0]["bubble_Pa"] == pytest.approx(2.839e6, abs=500)
    for r in check["rows"]:
        assert r["minimum_TPD_RT"] < 0 and r["split_residual"] < 1e-10
        split = r["split"]
        assert (
            split["qualified"]
            and split["vapor_connected"]
            and min(split["amounts_mol"]) > 0
        )
        assert (
            split["Gibbs_decrease_over_RT_mol"] > split["numerical_error_over_RT_mol"]
        )


def test_census_and_raw_directional_reconciliation(tmp_path, monkeypatch):
    for filename in ("mea-caloric-ledger.csv", "dea-459-summary.json"):
        (tmp_path / filename).write_bytes((fe.OUT / filename).read_bytes())
    monkeypatch.setattr(fe, "OUT", tmp_path)
    fe.census()
    census = result("t2-exclusion-census")
    assert Counter(r["classification"] for r in census["jou"].values()) == {
        "VaporKindRefused": 3,
        "LoadingFold": 3,
    }
    rows = census["rows"]
    assert sorted(
        r["n"]
        for r in rows
        if r["basis"] == "canonical partial pressure"
        and r["disposition"] == "Available"
    ) == [363, 369, 369]
    assert sorted(r["n"] for r in rows if r["basis"] == "Kim 2014 pressure") == [10, 17]
    assert (
        sum(r["n"] for r in rows if r["disposition"] == "excluded from fit below 50 Pa")
        == 16
    )
    assert (
        sum(
            r["n"]
            for r in rows
            if r["system"] == "MDEA" and r["disposition"].startswith("unavailable")
        )
        == 12
    )
    assert sum(r["n"] for r in rows if r["disposition"] == "excluded precipitate") == 1
    t3 = result("t3-interlab-reconciliation")
    assert Counter(r["region"] for r in t3["pairs"] if r["matched"]) == dict(
        absorber=10, rich=9, stripper=11
    )
    assert round(t3["Jou_604_Pa"]["alpha_gc"], 2) == 0.63


def test_runner_selects_replayed_minimum_and_compares_only_pairs(tmp_path, monkeypatch):
    monkeypatch.setattr(fe, "SCRATCH", tmp_path)
    calls = []

    def start(terms, label, folder):
        calls.append((folder.parent.parent.name, folder.parent.name, label))
        fe.fit.save(folder / "point.json.gz", {"start": label})
        return dict(label=label, passed=True, replay_cost=1 if label == "P0" else 2)

    def evaluate(endpoint, fold, terms):
        assert endpoint["start"] == "P0"
        expanded = len(terms) > 402
        row = dict(
            group="Cp/Hilliard",
            identity="cp1",
            observed=10,
            predicted=9 if expanded else 13,
            status="Available",
        )
        return [
            row,
            dict(
                row, identity="cp2", status="Unavailable" if expanded else "Available"
            ),
        ]

    monkeypatch.setattr(fe, "run_start", start)
    monkeypatch.setattr(fe, "assessment", evaluate)
    monkeypatch.setattr(fe, "tpd", lambda p: [])
    monkeypatch.setattr(fe, "save", lambda name, r: fe.fit.save(tmp_path / name, r))
    original_save = fe.fit.save

    def local_save(path, r):
        original_save(tmp_path / path.name if path.parent == fe.OUT else path, r)

    monkeypatch.setattr(fe.fit, "save", local_save)
    fe.folds()
    assert len(set(calls)) == len(calls) == 8
    for fold in "AB":
        report = fe.fit.read(tmp_path / f"fold-{fold}-matched.json")["Cp/Hilliard"]
        assert (report["matched"], report["requested"]) == (1, 2)
        assert report["restricted"]["mae"] == 3 and report["expanded"]["mae"] == 1


def test_optimizer_checkpoint_and_independent_heat_replay(tmp_path, monkeypatch):
    """Probe the two extra heat constructors without taking an optimizer step."""
    import scipy.optimize
    from types import SimpleNamespace

    plans = result("two-fold-manifests")["folds"]
    terms = [
        next(r for r in plans[fold]["expanded"] if "interval" in r) for fold in "AB"
    ]

    def probe(evaluate, u, *, jac, bounds, **kwargs):
        assert len(u) == 14 and not np.any(u)
        r = evaluate(u)
        assert r.shape == (54,) and np.isfinite(r).all()
        for term, z in zip(terms, r[:2], strict=True):
            source = term["interval"]
            row = next(
                x
                for x in fe.read(fe.OUT / "mea-caloric-ledger.csv")
                if x["identity"] == term["identity"]
            )
            expected = (
                (source["observed"] - float(row["PAS-prime-SO"]))
                * 1000
                / source["scale_J_mol"]
            )
            assert z == pytest.approx(expected * np.sqrt(term["weight"]), abs=1e-7)
        return SimpleNamespace(
            x=u,
            success=True,
            status=1,
            message="fixed-point test",
            cost=r @ r / 2,
            optimality=0.0,
            active_mask=np.zeros(14),
            nfev=1,
        )

    monkeypatch.setattr(scipy.optimize, "least_squares", probe)
    fe.optimize(terms, "S2-B", tmp_path)
    receipt = fe.fit.read(tmp_path / "result.json")
    assert receipt["passed"]
    assert receipt["replay_cost"] == pytest.approx(
        fe.fit.read(tmp_path / "trials.json")[0]["cost"], rel=1e-8
    )

"""Result-level checks for #486, independent of pilot scratch."""

from contextlib import ExitStack
from copy import deepcopy

import numpy as np
import pytest

from analyses.amines import flagship_uq as uq
from analyses.amines.model import parameter_values, target_identity


# Number of independent axes, native data terms and archived objective.
ARCHIVE = {
    "mea": (11, 307, 152.932402),
    "dea": (6, 108, 2.608123),
    "mdea": (8, 277, 17.465058),
    "amp": (9, 214, 74.928158),
    "PAS": (11, 417, 237.689770),
    "SO": (14, 469, 201.034299),
    "pz": (11, 294, 20173.064369),
    "PZ·6H2O": (2, 24, 0.651655),
    "PZ·½H2O": (2, 7, 0.008999),
    "PZ": (2, 5, 0.009436),
    "C4-heat": (5, 147, 0.072316024),
    "MEA+MDEA": (3, 16, 0.615311),
    "1a-sodium": (1, 10, 110.797080),
    "1b-bicarbonate": (2, 45, 0.606704),
    "1c-carbonate": (2, 45, 411.791823),
}


@pytest.fixture(scope="module")
def owners():
    with ExitStack() as stack:
        yield {k: uq.chart(k, stack) for k in ARCHIVE}


def test_census(owners):
    assert set(owners) == set(uq.OWNERS)
    assert sum(len(owners[k].coords) for k in uq.SINGLES) == 34
    assert sum(len(v.coords) for v in owners.values()) == 89
    for name, obj in owners.items():
        n, m, cost = ARCHIVE[name]
        assert len(set(obj.ids)) == len(obj.coords) == n
        assert len(obj.rows) == m
        assert obj.expected == pytest.approx(cost, abs=5e-7)
        assert all(q["unit"] for q in obj.census()["coordinates"])
        assert (obj.x >= obj.lo).all() and (obj.x <= obj.hi).all()
    assert len(owners["pz"].cuts) == 36
    assert owners["C4-heat"].extra["retained_residual_cost"] == pytest.approx(0.07231602355782815, abs=1e-10)
    (wide,) = (r for r in uq.table(uq.PROTO / "mea-wide-bounds/starts.csv") if r["selected"] == "True")
    assert wide["arm"] == "PAS-prime-wide" and float(wide["replay_objective"]) == pytest.approx(
        216.921275, abs=5e-7
    )
    assert owners["PAS"].active(owners["PAS"].x) == {owners["PAS"].ids[j]: "lower" for j in (1, 2, 10)}


def test_replay_and_unit_fit(owners):
    obj = owners["dea"]
    assert (
        obj.census()["row_weight_hash"] == "3c5341293ebf20b9dcf70d11c422b08f23842b48559e7c9865ac95b028ede539"
    )
    archive = obj.replay()
    assert archive["cost"] == pytest.approx(2.608122944262659, abs=1e-9)
    assert not archive["stationary"]
    center = obj.solve(obj.x, obj.ones)
    unit = obj.solve(np.array(center["x"]), np.ones(108))
    assert unit["usable"] and abs(unit["cost"] - center["cost"]) / max(1, abs(center["cost"])) <= 1e-6
    assert unit["solver_cost"] == pytest.approx(np.dot(unit["residuals"], unit["residuals"]) / 2, abs=1e-12)


def test_stratum_mass_and_seed(owners):
    for name, obj in owners.items():
        if name in uq.SALTS + uq.SOLIDS:
            continue
        w, ledger = uq.draws(obj.rows, 32)
        assert np.any(w != 1)
        expected = np.random.Generator(np.random.PCG64(484)).exponential(size=(32, len(ledger["blocks"])))
        np.testing.assert_array_equal(ledger["exponential"], expected)
        for s in ledger["strata"]:
            idx = [j for j, r in enumerate(obj.rows) if (r["group"], r["kind"]) == (s["group"], s["kind"])]
            v = np.array([obj.rows[j]["weight"] for j in idx])
            np.testing.assert_allclose(w[:, idx] @ v, v.sum(), rtol=1e-12, atol=0)
            if len({obj.rows[j]["block"] for j in idx}) == 1:
                assert s["conditional"] and np.all(w[:, idx] == 1)
    mea = owners["mea"]
    _, ledger = uq.draws(mea.rows, 1)
    assert {"Kiepe", "Cp", "common149"} <= {s["group"] for s in ledger["strata"] if s["conditional"]}


@pytest.mark.parametrize("name,group", [("mea", "common149"), ("dea", "Carson"), ("pz", "NMR-mono")])
def test_cannot_split_linked_rows(owners, name, group):
    rows = deepcopy(owners[name].rows)
    r = next(
        v
        for v in rows
        if v["group"] == group
        and v["links"]
        and any(v["links"][0] in other["links"] for other in rows if v is not other)
    )
    r["block"] += "/leak"
    with pytest.raises(ValueError, match="split covariance"):
        uq.draws(rows, 1)
    rows = deepcopy(owners[name].rows)
    with pytest.raises(ValueError, match="split covariance"):
        uq.blocks(rows + [dict(rows[0], block="duplicate")])


def test_native_completion(owners):
    mea = owners["mea"]
    j = 4
    x = mea.x.copy()
    x[j] += 0.03
    endpoint = mea.complete(x)
    values = parameter_values(endpoint["parameters"])
    assert len(mea.coords[j]["targets"]) == 4
    for family, target, factor in mea.coords[j]["targets"]:
        key = target_identity(endpoint["parameters"], family, target)
        assert values[key] == pytest.approx(factor * x[j], abs=1e-12)
    dea = owners["dea"]
    x = dea.x.copy()
    x[3] += 1000

    def law(point):
        return next(
            r["correlation"] for r in point["reactions"]["aqueous"] if r["name"] == "carbamate-hydrolysis"
        )

    before, after = law(dea.point), law(dea.complete(x))
    assert before["b"] != after["b"]
    pivot = dea.coords[3]["pivot_temperature"]
    assert after["a"] - before["a"] + (after["b"] - before["b"]) / pivot == pytest.approx(0, abs=1e-12)


def test_inward_profile_and_conditional_series(owners):
    salt = owners["1c-carbonate"]
    center = salt.solve(salt.x, salt.ones)
    assert center["active"] == {salt.ids[0]: "lower"}
    (grid,) = uq.profile_grid(salt, center, 0, None)
    np.testing.assert_allclose(grid, [-0.98, -0.9, -0.6, 0])
    r = uq.profile_step(salt, center, 0, grid[0])
    assert r["x"][0] == grid[0] and r["x"][1] != center["x"][1]
    assert r["twice_delta"] >= -1e-8 and r["usable"]
    assert np.all(salt.lo <= r["x"]) and np.all(r["x"] <= salt.hi)
    assert list(uq.leave_series_out(owners["1a-sodium"]))[0][1]["status"] == "insufficient remaining series"


def test_interior_spread_and_digit_gate(owners):
    mea = owners["mea"]
    sample = np.tile(mea.x, (16, 1))
    sample[0, 0] += 0.05
    left, right = uq.profile_grid(mea, {"x": mea.x}, 0, sample)
    assert left[0] < mea.x[0] < right[0] and right[-1] >= sample[:, 0].max()
    a = dict(x=mea.x.tolist(), metrics={"p": 1.234567})
    d = dict(
        owner="mea",
        census=mea.census(),
        archive=a,
        center=dict(a, metrics={"p": 1.234577}),
    )
    assert uq.compare(d)["rows"][-1]["changed"] == ["6"]


def test_common_campaign_draw_and_fixed_reaction_origin(owners):
    paired = uq.paired_draws([owners[k] for k in ("mea", "PAS", "SO")], 3)
    assert paired["mea"][1]["exponential"] == paired["SO"][1]["exponential"]
    for name in ("mea", "PAS", "SO", "pz", "amp"):
        obj = owners[name]
        assert len(obj.alt) == len(obj.x)
        assert np.all(obj.lo <= obj.alt) and np.all(obj.alt <= obj.hi)
    amp = owners["amp"].census()
    q = next(v for v in amp["coordinates"] if v.get("kind") == "reaction_enthalpy_shift")
    assert q["archived_increment_J_mol"] == pytest.approx(-5000.0)
    np.testing.assert_allclose(q["increment_bounds_J_mol"], [-5000.0, 5000.0])


def test_pz_weight_applies_after_whitening(owners):
    pz = owners["pz"]
    w = uq.draws(pz.rows, 1)[0][0]
    c = np.asarray(pz.cov)
    i, j = np.nonzero(np.triu(c, 1))
    assert np.any(w[i] != w[j])
    # The normalized mono and dicarbamate strata have different base masses.
    # A raw covariance rescaling incorrectly mixes their two multipliers.
    delta = np.sin(np.arange(len(w))) * np.sqrt(np.diag(c))
    expected = np.sqrt(w) * pz.spec.whiten(delta)
    effective = uq.reweighted_covariance(c, w)
    actual = np.linalg.solve(np.linalg.cholesky(effective), delta)
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-12)


def test_extension_four_cuts_and_replay(owners):
    obj = owners["pz"]
    assert (
        obj.census()["row_weight_hash"] == "c7ec70f931363539eda3e45e386d112b7f36ad831bf9a9a0ec115d2bc5871bd9"
    )
    assert obj.extra["cut_hash"] == "d59238cda4afaa5642328fa55365b3d208477691a1ccd724c4ff2a524de27fcf"
    assert obj.extra["cut_scale"] == 0.001
    r = obj.replay()
    assert r["data_cost"] == pytest.approx(20167.603200293917, abs=1e-8)
    assert r["stability_cost"] == pytest.approx(5.46116857148639, abs=1e-8)
    assert r["cost"] == pytest.approx(obj.expected, abs=1e-8)


def test_cesar_native_replay(owners):
    obj = owners["C4-heat"]
    assert (
        obj.census()["row_weight_hash"] == "78e46735ca7ce79ac6d15dd13ffef44248aa8eada861eb38e48ab6e11aeb90dd"
    )
    assert uq.engine()["version"] == "0.2.2"
    r = obj.replay()
    assert r["cost"] == pytest.approx(0.07231602355782815, abs=1e-10)
    assert r["max_replay_error"] < 1e-8


def test_one_sided_sodium_monotone(owners):
    obj = owners["1a-sodium"]
    c = obj.solve(obj.x, obj.ones)
    points = list(uq.profile(obj, c, 0, None))
    np.testing.assert_allclose([p["pinned"] for p in points], [-1, -0.98, -0.9, -0.6, 0])
    assert np.all(np.diff([p["twice_delta"] for p in points]) > 0)


def test_cesar_packet_precision(owners):
    obj = owners["C4-heat"]
    a = dict(x=obj.x, printed_metrics={"Bruder_CO2/AARD_pct": 36.864923, "383.15/Q_total_GJ_t": 2.750237})
    c = dict(x=[*obj.x[:-1], 168.407119],
             printed_metrics={"Bruder_CO2/AARD_pct": 36.865222, "383.15/Q_total_GJ_t": 2.750236})
    assert uq.printed_changes(dict(owner=obj.name, census=obj.census(), archive=a, center=c)) == {
        "Bruder_CO2/AARD_pct": ["36.86", "36.87"]
    }


def test_solid_hash_tracks_tabulated_inputs_across_lnq_roundoff(owners, monkeypatch):
    obj = owners["PZ·6H2O"]
    row = obj.rows[0]
    original = obj.row_weight_hash()
    monkeypatch.setitem(row, "observed", np.nextafter(row["observed"], np.inf))
    assert obj.row_weight_hash() == original
    monkeypatch.setitem(row, "T_K", row["T_K"] + 1)
    assert obj.row_weight_hash() != original


def test_retained_wave2_coverage_and_profile_replay(owners):
    def read(k):
        return uq.fit.read(uq.RETAIN / f"{k}.json")

    census, centers, coords = map(read, ("census", "center_comparison", "coordinate_summary"))
    profiles = read("profiles")
    deletion = read("leave_series_out")
    stages = uq.fit.read(uq.SALT["retained"] / "summary.json.gz")["stages"]
    assert set(census) == set(coords) == set(centers) == set(owners)
    assert set(deletion) == {"pz", *uq.SALTS, *uq.SOLIDS}
    assert set(centers["C4-heat"]["printed_changes"]) == {
        "Hartono_CESAR_P/bias_pct", "Bruder_CO2/AARD_pct"
    }
    for name, obj in owners.items():
        assert census[name]["row_weight_hash"] == obj.row_weight_hash()
        if name in uq.SOLIDS:
            np.testing.assert_allclose(
                [r["observed"] for r in census[name]["rows"]],
                [r["observed"] for r in obj.rows],
                rtol=1e-12,
                atol=1e-12,
            )
        center = centers[name]["continued"]
        assert abs(center["cost"] - centers[name]["unit"]["cost"]) <= 1e-6 * max(1, center["cost"])
        assert [r["identity"] for r in coords[name]] == obj.ids
        if name in deletion:
            assert [r["omitted"] for r in deletion[name]] == sorted({r["block"] for r in obj.rows})
        mandatory = set(obj.ids) if name in (*deletion, "mea", "C4-heat", "MEA+MDEA") else set()
        assert mandatory | set(census[name]["active"]) <= profiles[name].keys()
        for key, curve in profiles[name].items():
            j = obj.ids.index(key)
            assert curve["points"][0]["twice_delta"] == 0
            for side in curve["grid"]:
                assert set(side) <= {r["pinned"] for r in curve["points"]}
            if name in ("1b-bicarbonate", "1c-carbonate"):
                assert obj.alt == [stages[name]["start"][k] for k in obj.ids]
                assert [r["pinned"] for r in curve["points"] if r.get("alternate") and r["ok"]] == [
                    side[-1] for side in curve["grid"]
                ]
            for r in curve["points"]:
                if r["status"] == "unavailable":
                    assert not r["ok"] and "residual" in r["diagnosis"]
                    assert "cost" not in r
                    continue
                assert r["x"][j] == pytest.approx(r["pinned"], abs=1e-12)
                assert r["twice_delta"] == pytest.approx(2 * (r["cost"] - center["cost"]), abs=1e-10)
                if r["twice_delta"] < -2e-6 * max(1, center["cost"]):
                    check = r["cut_check"]
                    assert not r["ok"] and r["twice_delta"] + 2 * check["penalty_difference"] > 0
                    assert check["pinned"]["supplied"] < check["pinned"]["native"]
                if not r["ok"]:
                    assert r["diagnosis"] and r["projected_gradient_inf"] > 0
                assert len(r["projected_gradient"]) == len(obj.ids) - int(r["distance"] != 0)
                if name == "pz":
                    assert r["cost"] == pytest.approx(r["data_cost"] + r["stability_cost"], abs=1e-8)


def test_retained_weighted_refits_and_empirical_ranges(owners):
    def read(k):
        return uq.fit.read(uq.RETAIN / f"{k}.json")

    draws, attempts, coords, prop = map(
        read, ("draws", "attempt_ledger", "coordinate_summary", "correlations_and_propagation")
    )
    assert set(draws["strata"]) == set(prop) == set(ARCHIVE) - {"pz", *uq.SALTS, *uq.SOLIDS}
    assert "bootstrap" not in attempts["pz"]
    assert attempts["pz"]["bootstrap_skip"]["wave1_seconds"] == 1315.5
    assert prop["mea"]["correlations"][2]["pearson"] is None
    assert prop["mea"]["correlations"][0]["pearson"] == pytest.approx(-0.9481, abs=0.0001)
    expected = uq.paired_draws([owners[k] for k in draws["strata"]], 32)
    for name, (_, ledger) in expected.items():
        assert ledger["exponential"] == draws["exponential"] and ledger["blocks"] == draws["blocks"]
        assert len(ledger["strata"]) == len(draws["strata"][name])
        for got_s, exp_s in zip(ledger["strata"], draws["strata"][name], strict=True):
            assert set(got_s) == set(exp_s)
            for k, v in got_s.items():
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    assert v == pytest.approx(exp_s[k], rel=1e-12, abs=1e-14)
                elif isinstance(v, list) and v and isinstance(v[0], (int, float, list)):
                    np.testing.assert_allclose(v, exp_s[k], rtol=1e-12, atol=1e-14)
                else:
                    assert v == exp_s[k]
        rr = attempts[name]["bootstrap"]
        assert [r["draw"] for r in rr] == list(range(32))
        ok = [r for r in rr if r["ok"]]
        assert len(ok) == 32
        for r in ok:
            assert r["reconstructed_cost"] == pytest.approx(r["cost"], rel=1e-8, abs=1e-10)
            assert set(r["propagation"]) == set(prop[name]["ranges"])
        for j, row in enumerate(coords[name]):
            b = row["bootstrap"]
            assert (b["ok"], b["attempted"]) == (len(ok), 32)
            values = np.array([r["x"][j] for r in ok]) + row["estimate"] - owners[name].x[j]
            np.testing.assert_allclose(np.quantile(values, [0.16, 0.84]), b["central68"], atol=1e-12)
            assert b["first16"]["median"] == pytest.approx(np.median(values[: b["first16"]["n"]]))
            for side, bound in zip(("lower", "upper"), row["bounds"], strict=True):
                hits = np.mean(abs(values - bound) <= 1e-6 * owners[name].scale[j])
                assert row["bound_fraction"][side] == hits

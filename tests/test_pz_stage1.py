from collections import Counter
import math

import pytest

from analyses.amines.model import parameter_values, target_identity
from analyses.pz import phase_pz
from analyses.pz.pz import (
    ARMS,
    DONOR,
    HPZCOO,
    PZ,
    RESULTS,
    SHARED,
    VAPOR,
    calibration_replay,
    load,
    route_context,
    target_rows,
)


@pytest.fixture(scope="module")
def route():
    with route_context() as bound:
        yield bound


def test_frozen_shared_base_and_diameter_ties(route):
    common = load(DONOR)["endpoint"]
    for arm in ARMS:
        point = route.start(arm)
        params = point["parameters"]
        source = common["parameters"]
        for key in ("model_families", "model_coefficients"):
            assert params[key] == source[key]
        for key in ("components", "pairs"):

            def shared(mapping):
                return [
                    e
                    for e in mapping[key]
                    if {v for k, v in e.items() if k.startswith("component_id")}
                    <= SHARED
                ]

            assert sorted(shared(params), key=str) == sorted(shared(source), key=str)
        assert point["reactions"]["aqueous"][:3] == common["reactions"]["aqueous"][:3]
        assert len(point["coordinates"]) == (12 if arm == "a12-control-12" else 11)
        values = parameter_values(params)
        for family in ("dielectric_volume", "dielectric_temperature"):
            assert (
                values[target_identity(params, family, PZ)]
                == values[target_identity(params, family, HPZCOO)]
            )
        if arm != "a12-control-12":
            for cation in ("piperazinium", "piperazinediium"):
                assert (
                    values[
                        target_identity(params, "k_ij", [cation, "bicarbonate-anion"])
                    ]
                    == 0
                )
        assert all(
            c in source["correlations"]
            for c in params["correlations"]
            if c["component_id"] in SHARED
        )
        for edge in params["topology"]["edges"]:
            if all(
                edge[k]["component_id"] in SHARED for k in ("endpoint_a", "endpoint_b")
            ):
                assert edge in source["topology"]["edges"]
        for q in point["coordinates"]:
            if q["name"] not in ("piperazinium/sigma", "carbamate/sigma"):
                continue
            assert Counter(f for f, _, _ in q["targets"]) == dict(
                segment_diameter=2,
                born_diameter=2,
                packing_diameter=2,
                debye_huckel_diameter=2,
            )
            for family, species, factor in q["targets"]:
                assert values[
                    target_identity(params, family, species)
                ] == pytest.approx(q["origin"] * factor)


def test_vapor_support_for_bubbles_and_both_search_tiers(route):
    spec = route.bind(route.start("reported"))
    assert all(
        list(p.phases[1].support) == VAPOR
        for p in spec.problems.values()
        if len(p.phases) == 2
    )
    state = dict(key="test", T=333.15, a=0.5, c=1.05, stock=route.config["stocks"][0])
    item, _ = phase_pz.stability_item(route, spec, state, 1)
    ids = spec.parameters.component_ids
    assert [
        ids[i]
        for p in item.stability_options.trials
        if p.kind.name == "Vapor"
        for i in p.support
    ] == [i for i in ids if i in VAPOR]
    for bank in phase_pz.banks(route):
        for w in bank:
            if w["kind"] == "Vapor":
                assert (
                    ids.index(HPZCOO) not in w["support"]
                    and w["composition"][ids.index(HPZCOO)] == 0
                )
                assert math.isclose(sum(w["composition"]), 1)
    assert route.config["vapor_species"] == VAPOR


def test_predeclared_pressure_campaign_sizes():
    counts = Counter((r["campaign"], r["quantity"]) for r in target_rows())
    assert counts["Hartono 2021", "P_CO2"] == 28
    assert counts["Hartono 2021", "P_tot"] == 14
    assert counts["Xu 2011", "P_CO2"] == counts["Xu 2011", "P_tot"] == 159
    assert counts["Derks 2005", "P_CO2"] == 58
    assert counts["Kamps 2003", "P_tot"] == 94
    assert counts["Hilliard D.2", "P_PZ"] == 46


def test_retained_optimized_and_supplied_minima(route):
    receipt = load(RESULTS / "reported/audit.json.gz")
    assert len(receipt["rows"]) == 32
    for r in receipt["rows"]:
        assert r["descent_parity"] and r["minimum_parity"]
        assert r["minimum"] == pytest.approx(r["unpruned_minimum"], abs=1e-10, rel=0)
    point = load(RESULTS / "reported/unpenalized.json.gz")["endpoint"]
    phase_pz.init_worker(route, point, phase_pz.banks(route))
    state = next(
        r["state"] for r in receipt["rows"] if r["state"].get("stock", {}).get(PZ)
    )
    probe = phase_pz.evaluate((state, True))
    kept = next(r for r in receipt["rows"] if r["key"] == state["key"])
    assert probe["classification"] == kept["classification"]
    assert probe["minimum"] == pytest.approx(kept["minimum"], abs=1e-10, rel=0)


@pytest.mark.parametrize("arm", ARMS)
def test_data_cost_and_individual_predictions_replay(route, arm):
    receipt = load(RESULTS / arm / "unpenalized.json.gz")
    assert (
        receipt["endpoint"]["reactions"]["aqueous"][:3]
        == load(DONOR)["endpoint"]["reactions"]["aqueous"][:3]
    )
    replay = calibration_replay(route.bind(receipt["endpoint"]))
    assert len(replay["rows"]) == 294
    assert replay["cost"] == pytest.approx(receipt["report"]["data_cost"], rel=1e-8)
    values = [r["value"] for r in replay["rows"]]
    assert values == pytest.approx(receipt["report"]["predictions"], rel=1e-8, abs=1e-8)


def test_final_reported_calibration_and_deepest_grid_state_replay(route):
    folder = RESULTS / "reported"
    final = load(folder / "final.json.gz")
    validation = load(folder / "validation-final.json.gz")
    assert validation["endpoint_fingerprint"] == final["search_endpoint"]
    replay = calibration_replay(route.bind(final["endpoint"]))
    assert replay["cost"] == pytest.approx(final["report"]["data_cost"], rel=1e-8)
    assert [row["value"] for row in replay["rows"]] == pytest.approx(
        [row["value"] for row in validation["replay"]["rows"]], rel=1e-8, abs=1e-8
    )
    for path in list(folder.glob("search*.json.gz")) + list(
        folder.glob("anchor*.json.gz")
    ):
        screen = load(path)
        if screen["endpoint_fingerprint"] == final["search_endpoint"]:
            break
    else:
        pytest.fail("The reported final endpoint has no matching full-grid search")
    assert len(screen["rows"]) == screen["expected"] == 3893
    kept = min(
        screen["rows"],
        key=lambda row: (
            row["liquid_descent"] if row.get("liquid_descent") is not None else 0.0
        ),
    )
    phase_pz.init_worker(route, final["endpoint"], phase_pz.banks(route))
    actual = phase_pz.evaluate((kept["state"], False))
    assert actual["classification"] == kept["classification"]
    assert actual["optimized"]["raw_minimum"] == pytest.approx(
        kept["optimized"]["raw_minimum"], abs=1e-10, rel=0
    )

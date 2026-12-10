"""Check the Stage 1 PZ vapor declaration and cutting-plane parent identity."""

from collections import Counter

from epcsaft import regression as reg

from analyses.pz.phase_pz import banks, enumerate_states, stability_item
from analyses.pz.pz import ARMS, DONOR, HPZCOO, SHARED, VAPOR, load, route_context
from analyses.pz.pz import RESULTS
from analyses.pz.run import TRACE_TPD_MATCH, refresh_admissions, witness_cut


def test_liquid_only_zwitterion_and_paper1_shared_parameters():
    frozen = load(DONOR)["endpoint"]
    components = [
        c for c in frozen["parameters"]["components"] if c["component_id"] in SHARED
    ]
    with route_context(retained_evaluation=True) as route:
        for arm, dimension in zip(ARMS, (11, 12, 11), strict=True):
            point = route.start(arm)
            assert len(point["coordinates"]) == dimension
            assert [
                c
                for c in point["parameters"]["components"]
                if c["component_id"] in SHARED
            ] == components, arm
        point = route.start("reported")
        spec = route.bind(point)
        rows = spec.inputs["observations"]["fitted"]
        assert Counter(r["group"] for r in rows) == {
            "Hilliard": 62,
            "NMR-mono": 121,
            "NMR-di": 111,
        }
        states, _ = enumerate_states(route, point, spec)
        assert len(states) == 3893
        grid = next(s for s in states if "stock" in s)
        item, _ = stability_item(route, spec, grid, 1.0)
        vapor_indices = {spec.parameters.component_ids.index(k) for k in VAPOR}
        assert set(item.pressure_reference.phases[1].support) == vapor_indices
        assert (
            spec.parameters.component_ids.index(HPZCOO)
            in item.problem.phases[0].support
        )
        for tier in banks(route):
            assert all(
                set(w["support"]) == vapor_indices for w in tier if w["kind"] == "Vapor"
            )


def test_refresh_admissions_preserves_exact_measured_parent_and_replaces_grid_cut():
    feed = [1.6, 10.9, 0.0, 0.0, 0.0, 0.0, 1.0]
    base = {"key": "grid:retained", "stock": {"piperazine": 1.0}, "c": 3.0}
    key = f"313.15:{tuple(feed)}:3.0"
    grid = dict(
        T_K=313.15,
        feed=feed,
        state=base,
        liquid_descent=-0.02,
        deepest_liquid_witness={"packing": 0.47},
    )
    measured = dict(
        T_K=333.15,
        feed=feed,
        liquid_descent=-0.01,
        state={"key": "nmr", "problem": "nmr"},
        deepest_liquid_witness={"packing": 0.44},
    )
    active = [dict(base, key=key, admitted_witness={"packing": 0.42})]
    held = dict(measured, state={"key": "held", "problem": "held"})
    updated = refresh_admissions({"rows": [grid, measured, held]}, active, {"nmr"})
    assert [s["key"] for s in updated] == [key, "nmr"]
    assert [s["admitted_witness"]["packing"] for s in updated] == [0.47, 0.44]
    assert "compressed" not in updated[1]


def test_trace_face_matches_signed_tpd_of_the_actual_cut():
    job = load(RESULTS / "reported/grid-only-1/job.json.gz")
    state = next(
        s
        for s in job["active"]
        if s["T"] == 323.15
        and s["a"] == 1.4
        and s["c"] == 1.05
        and s["stock"]["water"] == 10.94839712783691
    )
    with route_context(retained_evaluation=True) as route:
        spec = route.bind(job["point"])
        omit = spec.parameters.component_ids.index("hydroxide-anion")
        original, face = [
            reg.predict(
                spec.model, witness_cut(route, spec, state, job["scale"], i)
            ).stability
            for i in (None, omit)
        ]
        assert original.available and face.available
        assert original.raw_minimum < -0.05
        assert abs(original.raw_minimum - face.raw_minimum) <= TRACE_TPD_MATCH

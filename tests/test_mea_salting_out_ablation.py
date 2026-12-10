"""Regression checks for the #482 coordinate and promotion contracts."""

from copy import deepcopy
from importlib import import_module

import numpy as np

ablation = import_module("analyses.paper2.mea-salting-out-slopes.ablation")


def test_slope_mapping_appends_to_the_frozen_chart():
    study = ablation.study
    base = ablation.fit.read(study.HERE / "S2-B-point.json.gz")
    base_values = study.parameter_values(base["parameters"])
    assert ablation.fit.fingerprint(base) == ablation.BASE_FINGERPRINT
    for arm, indices in ablation.ARMS.items():
        candidate = ablation.arm_point(base, arm)
        assert candidate["coordinates"][:14] == base["coordinates"]
        values = [q["origin"] for q in candidate["coordinates"]]
        values[14:] = [-112.5 if i == 0 else 112.5 for i in indices]
        mapping = study.apply_coordinates(candidate, np.array(values))
        updated = study.parameter_values(mapping)
        assert {k: updated[k] for k in base_values} == base_values
        for i, coordinate in zip(indices, candidate["coordinates"][14:], strict=True):
            pair = ablation.PAIRS[i]
            identity = ablation.slope_id(pair)
            assert coordinate["identity"] == identity
            assert coordinate["bounds"] == [-225., 225.]
            assert coordinate["scale"] == 10.
            node, = [c for block in mapping["pairs"] for c in block["coefficients"]
                     if c["identity"] == identity]
            assert node["value"] == {"magnitude": -112.5 if i == 0 else 112.5, "unit": "kelvin"}
            assert node["reference_temperature"] == {"magnitude": 313.15, "unit": "kelvin"}
    assert ablation.fit.fingerprint(base) == ablation.BASE_FINGERPRINT


def test_a_bound_pin_can_come_from_mask_or_printed_parameter():
    coordinates = [
        dict(identity="pair/x/y/k_ij", bounds=[0., 1.], origin=.0000049),
        dict(identity=ablation.slope_id(ablation.PAIRS[0]), bounds=[-225., 225.], origin=224.996),
        dict(identity="component/x/segment_diameter", bounds=[1., 7.], origin=1.001),
        dict(identity="pair/a/b/k_ij", bounds=[0., 1.], origin=.000051),
    ]
    rows = ablation.bound_rows(dict(coordinates=coordinates), [0, 0, -1, 0])
    assert [r["pin"] for r in rows] == [-1, 1, -1, 0]
    assert rows[0]["lower_distance"] == .0000049
    assert rows[2]["active_mask"] == -1


def test_choose_start_limits_ties_to_replay_eligible_points():
    def receipt(i, cost, status, evaluations, passed=True):
        return dict(start=i, replay={"cost": cost}, status=status, evaluations=evaluations, replay_passed=passed)

    runs = [receipt(0, 100., 0, 4), receipt(1, 100.0000005, 2, 18),
            receipt(2, 99., 2, 15, False), receipt(3, 100.000002, 2, 5)]
    chosen, tied = ablation.choose_start(runs)
    assert chosen["start"] == 1
    assert [r["start"] for r in tied] == [0, 1]


def test_dominance_uses_rounded_metrics_and_per_cohort_coverage():
    names = (*ablation.PRESSURE_GATES, *ablation.RICH_DUGAS, "historical common", "canonical matched",
             "Jou canonical", "Aronu", "Wong Hc", "N2O Hc", "MEAHCl")
    reference = dict(cohorts={n: dict(n=1, requested=1, aard_display=5., bias_display=-1.) for n in names},
                     canonical_loss=[], measured_wong_secants={"303.15": 1., "313.15": 1., "323.15": 1.},
                     pure_water_salt_control={"n": 5})
    bounds = [dict(identity=ablation.study.pair_id(pair), value=.2, pin=0) for pair in ablation.PAIRS]
    first, second = sorted(ablation.OLD_PINS)
    bounds.extend([dict(identity=first, value=.1, pin=0), dict(identity=second, value=0., pin=-1)])
    receipt = dict(bounds=bounds, replay_passed=True, replay={"cost": 199.})
    improvement = deepcopy(reference)
    improvement["cohorts"]["stripper"]["aard_display"] = 4.9
    result = ablation.dominance(receipt, improvement, reference, 200.)
    assert all(result["criteria"].values())
    assert result["released"] == [first]
    assert result["improved_named_vle"] == ["stripper"]

    worse = deepcopy(improvement)
    worse["cohorts"]["Wong Hc"]["bias_display"] = 1.1
    worse["cohorts"]["Dugas 60 C"]["aard_display"] = 5.1
    worse["cohorts"]["Jou canonical"]["n"] = 0
    worse["canonical_loss"] = ["jou-row"]
    result = ablation.dominance(receipt, worse, reference, 200.)
    assert not result["cohort_gates"]["Wong Hc"]["abs_bias"]
    assert not result["cohort_gates"]["Dugas 60 C"]["aard"]
    assert not result["cohort_gates"]["Jou canonical"]["complete"]
    assert not result["criteria"]["all_cohorts_match_or_improve"]
    assert not result["criteria"]["baseline_canonical_coverage"]

    tied = ablation.dominance(receipt, reference, reference, 200.)
    assert not tied["criteria"]["at_least_one_named_vle_improvement"]


def test_effective_kij_checks_both_ends_of_temperature_domain():
    carb, ion = ablation.PAIRS
    bounds = [dict(identity=ablation.study.pair_id(carb), value=-.4),
              dict(identity=ablation.study.pair_id(ion), value=.97),
              dict(identity=ablation.slope_id(carb), value=225.),
              dict(identity=ablation.slope_id(ion), value=225.)]
    carb_range, ion_range = ablation.effective_values(bounds)
    assert carb_range["kij"][0] > -.4 > carb_range["kij"][1]
    assert not carb_range["passed"]
    assert ion_range["kij"][0] > 1. > ion_range["kij"][1]
    assert not ion_range["passed"]


def test_fit_receipt_serializes_numpy_replay_comparison(tmp_path, monkeypatch):
    def replay(point, objective):
        return dict(cost=np.float64(1.), native_cost=1., physical_cost=0.,
                    native=[{"weighted_residual": 1.}], physical=[{
                        "status": "Available", "predicted_Hc": 2., "observed_Hc": 2.,
                    }])

    monkeypatch.setattr(ablation, "replay", replay)
    ablation.persist_fit(tmp_path, {}, None, {"cost": np.float64(1.)}, np.array([1., 0.]))
    receipt = ablation.fit.read(tmp_path / "fit.json")
    assert receipt["replay_passed"] is True
    assert receipt["replay_max_abs_weighted_residual_delta"] == 0.


def test_jou_instability_requires_a_closed_connected_bubble_and_resolved_descent():
    trial = dict(descent=False, tpd_rt=-1e-14, phase="Liquid")
    candidate = dict(accepted=False, closure=True, pressure_pa=6.5e6, residual=2e-13,
                     vapor_connection=dict(connected=True, minimum_dP_drho=246.),
                     tpd=dict(completed=True, trials=[trial]))
    assert ablation.rejected_bubble([candidate]) is None
    trial.update(descent=True, tpd_rt=-.021)
    assert ablation.rejected_bubble([candidate])["tpd_rt"] == -.021
    candidate["vapor_connection"]["connected"] = False
    assert ablation.rejected_bubble([candidate]) is None


def test_new_canonical_pressures_need_physical_admission():
    rows = [dict(identity=key, status="Available", predicted=1.)
            for key in ("baseline", "vapor", "unstable", "unprobed")]
    checks = [dict(identity="vapor", classification="resolved_vapor_bubble", resolved=True),
              dict(identity="unstable", classification="unstable_vapor_bubble", resolved=True)]
    ledger, coverage = ablation.admit_new_canonical_rows(rows, {"baseline"}, checks)
    assert [r["status"] for r in ledger] == [
        "Available", "Available", "PhaseDiagnosisRefused", "PendingPhaseDiagnosis",
    ]
    assert all(r["status"] == "Available" for r in rows)
    assert coverage == dict(canonical_new=["vapor"], canonical_new_rejected=["unstable"],
                            canonical_new_pending=["unprobed"])

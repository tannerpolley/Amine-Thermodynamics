"""Deterministically replay fit endpoints and the reported observables."""

import math
import sys
import warnings
from unittest.mock import patch

import numpy as np
from epcsaft import DomainWarning

import assessment as a
import calibration as cal
import report
import solids
import uncertainty


def numeric_delta(actual, retained, atol):
    if actual is None or retained in ("", None):
        assert actual is None and retained in ("", None), (actual, retained)
        return 0.0
    expected = float(retained)
    assert math.isclose(actual, expected, rel_tol=1e-10, abs_tol=atol), (
        actual,
        expected,
    )
    return abs(actual - expected)


def replay(arm):
    result = cal.pz.load(cal.HERE / f"{arm}.json")
    x, keys = np.array(result["x"]), result["keys"]
    r, jac = uncertainty.exact_jacobian(keys, x)
    retained = report.table(arm, "jacobian")
    jac_delta = np.max(
        abs(jac - np.array([[float(row[k]) for k in keys] for row in retained]))
    )
    assert jac_delta < 1e-10, jac_delta
    r_reference = np.array([float(row["residual"]) for row in retained])
    endpoint_delta = float(max(abs(r_reference - r)))
    assert endpoint_delta < 1e-10
    source = report.table(arm, f"start{result['start_index']}_replay")
    residual_delta = float(
        max(abs(r - [float(row["weighted_residual"]) for row in source]))
    )
    assert residual_delta < 1e-8
    native_se = uncertainty.covariance(result, r, jac)["conditional_se"]
    old = cal.pz.load(cal.HERE / f"{arm}_uncertainty.json")["conditional_se"]
    se_delta = max(
        numeric_delta(value, old[k], 1e-10) for k, value in native_se.items()
    )

    # An interior scaled direction exercises exact chain rules through
    # the two fixed-pressure heat states and the free bubble pressure.
    unit = np.array([100.0 if k.endswith(":s") else 1.0 for k in keys])
    step = np.where(np.asarray(result["active"]) == 0, unit, 0.0) * 1e-5
    legacy_direction = (
        cal.residual(keys, x + step) - cal.residual(keys, x - step)
    ) / 2e-5
    derivative_delta = float(max(abs(legacy_direction - jac @ (step / 1e-5))))
    assert derivative_delta < 5e-5, derivative_delta

    m = cal.mixture(cal.coefficients(arm))
    model = a.precursor_model(m)
    observed, _ = a.properties(model, m, tpd_enabled=False)
    reference = report.table(arm, "properties")
    assert len(reference) == len(observed)
    property_delta = 0.0
    for left, right in zip(observed, reference, strict=True):
        assert left["observation"] == int(right["observation"])
        assert left["metric"] == right["metric"] and left["status"] == right["status"]
        property_delta = max(
            property_delta,
            numeric_delta(left.get("predicted"), right["predicted"], 1e-10),
        )

    with patch.dict(a.HOT.SUITE, stability=lambda *args, **kwargs: None):
        water = {
            float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
            for r in cal.read(a.HOT.HERE / "water_closure.csv")
        }
        duties, _, _ = a.HOT.screen(model, cal.STOCK, arm, water)
    reference = report.table(arm, "duty")
    duty_delta = 0.0
    for left, right in zip(duties, reference, strict=True):
        assert left["stripper_status"] == right["stripper_status"]
        for key in (*report.DUTY_TERMS, "alpha_rich", "alpha_lean"):
            duty_delta = max(
                duty_delta, numeric_delta(left.get(key), right.get(key), 1e-10)
            )
        if left["stripper_status"] == "available":
            assert abs(left["absorber_target_error_Pa"]) < 0.01
            assert abs(left["lean_target_error_Pa"]) < 0.01

    retained_onsets = report.table(arm, "onsets")
    sle_delta = 0.0
    checked = 0
    for row in retained_onsets:
        loaded = row["cohort"] == "loaded"
        if int(row["observation"]) not in ((1, 9, 14, 17) if loaded else (1, 11, 24)):
            continue
        temps = (
            list(range(263, 334, 5)) if loaded else np.linspace(232, 395, 18).tolist()
        )
        new, _, _ = solids.branches(
            m, float(row["w_AMP"]), float(row["w_PZ"]), float(row["alpha"]), temps
        )
        assert (
            new["status"] == row["status"]
            and new.get("first_solid", "") == row["first_solid"]
        )
        sle_delta = max(
            sle_delta, numeric_delta(new.get("T_first_K"), row["T_first_K"], 1e-7)
        )
        checked += 1
    return dict(
        arm=arm,
        exact_conditional_SE_max_abs_delta=se_delta,
        residual_max_abs_delta=endpoint_delta,
        residual_delta_vs_fit_stencil=residual_delta,
        jacobian_max_abs_delta=float(jac_delta),
        jacobian_directional_max_abs_delta=derivative_delta,
        duty_and_loading_max_abs_delta=duty_delta,
        duty_cases=len(duties),
        property_max_abs_delta=property_delta,
        property_rows=len(observed),
        SLE_onset_max_abs_delta_K=sle_delta,
        SLE_cases=checked,
    )


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=DomainWarning)
    arm = sys.argv[1]
    result = replay(arm)
    cal.dump(f"{arm}_verification.json", result)
    print(result, flush=True)

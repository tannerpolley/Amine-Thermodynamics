"""Exact endpoint Jacobian of the #465 residual, with native solved-state actions."""

import math
import sys
from unittest.mock import patch

import numpy as np

import calibration as cal
from epcsaft import Mixture, equilibrium as eq, regression as reg

KINDS = eq.SolvedStateObservableKind


def native_actions(model, problem, result, obs, pressure):
    count = len(pressure)
    dirs = [
        eq.SolvedStateActionDirection(0, p, [0.0] * len(model.component_ids), direction)
        for p, direction in zip(pressure, np.eye(count), strict=True)
    ]
    compiled = eq.compile_problem(model, problem)
    batches = eq.solved_state_first_actions(compiled, result, obs, dirs)
    values = [v.value for v in batches[0].results]
    for batch in batches:
        for entry in batch.results:
            if entry.status.name != "Available":
                raise ValueError(
                    f"{entry.observable.kind.name}: {entry.status.name}: {entry.diagnostic_message}"
                )
    return np.asarray(values), np.array(
        [[e.action for e in b.results] for b in batches]
    ).T


def bubble_actions(m, model, t, a, n, xamp=None, xpz=None):
    index = m.ids.index(cal.CO2)
    _, problem, result = m.bubble(t, a, xamp, xpz)
    obs = [eq.SolvedStateObservable(KINDS.Pressure)]
    if a:
        obs.append(eq.SolvedStateObservable(KINDS.PhaseMoleFraction, 1, index))
    v, j = native_actions(model, problem, result, obs, [0] * n)
    return problem, result, v, j


def heat_actions(m, model, t, a, n):
    bubble, result, v, j = bubble_actions(m, model, t, a, n)
    pressure = v[0]
    co2 = cal.CO2
    obs = [eq.SolvedStateObservable(KINDS.PhaseLogActivity, 0, m.ids.index(co2))]
    values, gradients = [], []
    dt = 0.1  # Inherited #465 stencil used for the heat itself.
    for temp in (t - dt, t + dt):
        liquid = cal.SLE.blending.make_liquid_problem(bubble, pressure, result)
        liquid.T = temp
        liq = cal.SLE.blending.solve_with_fallback(model, liquid)
        gas = eq.Problem(
            T=temp,
            P=pressure,
            feed=eq.Amounts({co2: 1.0}),
            phases=[eq.Phase("V", kind="vapor", support=[co2])],
        )
        vap = eq.solve_equilibrium(model, gas)
        if not liq.requested_tolerance_met or not vap.requested_tolerance_met:
            raise ValueError(f"Heat stencil equilibrium: {liq.message}; {vap.message}")
        xl, dl = native_actions(model, liquid, liq, obs, j[0])
        xg, dg = native_actions(model, gas, vap, obs, j[0])
        values.append(xl[0] - xg[0])
        gradients.append(dl[0] - dg[0])
    factor = 8.314462618 / 1000 / (1 / (t - dt) - 1 / (t + dt))
    return factor * (values[1] - values[0]), factor * (gradients[1] - gradients[0])


def solid_actions(m, model, row, n):
    t = float(row["T_K"])
    w, wa = float(row["w_PZ"]), float(row["w_AMP"])
    eq_solve = eq.solve_equilibrium
    declarations = []

    def capture(eos, problem, **kwargs):
        declarations.append(problem)
        return eq_solve(eos, problem, **kwargs)

    with patch.object(eq, "solve_equilibrium", capture):
        result, _ = m.liquid.solve(t, w, wa)
    (problem,) = declarations
    i = next(i for i, s in enumerate(problem.solids) if s.name == row["solid"])
    obs = [eq.SolvedStateObservable(KINDS.SolidSaturationIndex, i)]
    value, jac = native_actions(model, problem, result, obs, [0] * n)
    return (
        value[0] * math.log(10) - cal.SLE.log_k(m.liquid.laws[row["solid"]], t),
        jac[0] * math.log(10),
    )


def activated(keys, x):
    m = cal.mixture(dict(zip(keys, x, strict=True)))
    par = m.b["params"]
    active = [
        reg.active_parameter(
            par,
            "k_ij_reciprocal_temperature_slope" if key.endswith(":s") else "k_ij",
            tuple(cal.study.IDS[s] for s in key.removesuffix(":s").split("-")),
        )
        for key in keys
    ]
    m.b["model"] = m.liquid.model = Mixture(par, active_parameters=active)
    return m, m.b["model"]


def exact_jacobian(keys, x):
    m, model = activated(keys, x)
    bound, n = cal.study.prior, len(keys)
    rows = []
    for row in cal.study.PRESS:
        args = float(row["T_K"]), float(row["alpha"])
        _, _, v, j = bubble_actions(m, model, *args, n)
        p, y = v
        rows.append(
            (math.log(p * y / (1000 * float(row["value"]))), j[0] / p + j[1] / y)
        )
    for row in bound.vle:
        t = float(row["T_C"]) + 273.15
        _, _, v, j = bubble_actions(
            m, model, t, 0, n, float(row["x_AMP"]), float(row["x_PZ"])
        )
        rows.append((math.log(v[0] / (1000 * float(row["P_kPa"]))), j[0] / v[0]))
    rows.extend(solid_actions(m, model, r, n) for r in bound.solid)
    for row in cal.joint.heat_rows:
        h, jac = heat_actions(m, model, float(row["T_K"]), float(row["alpha"]), n)
        h_ref = float(row["value"])
        rows.append((h / h_ref - 1, jac / h_ref))
    weight = np.repeat(1 / np.sqrt([43, 36, 24, 44]), [43, 36, 24, 44])
    values, jacobian = zip(*rows, strict=True)
    return weight * np.array(values), weight[:, None] * np.array(jacobian)


def covariance(result, residual, jacobian):
    free = np.flatnonzero(np.asarray(result["active"]) == 0)
    j = jacobian[:, free]
    u, singular, vt = np.linalg.svd(j, full_matrices=False)
    del u
    assert singular[-1] > np.finfo(float).eps * singular[0] * max(j.shape)
    dof = len(residual) - len(free)
    variance = float(residual @ residual / dof)
    cov = (vt.T / singular**2) @ vt * variance
    se = np.sqrt(np.diag(cov))
    return dict(
        method="native implicit solved-state actions; derivative of the existing 0.1 K heat stencil",
        free_keys=[result["keys"][i] for i in free],
        degrees_of_freedom=dof,
        covariance=cov.tolist(),
        correlation=(cov / np.outer(se, se)).tolist(),
        singular_values=singular.tolist(),
        conditional_se=dict(
            zip((result["keys"][i] for i in free), se.tolist(), strict=True)
        ),
        max_abs_gradient=float(max(abs(jacobian.T @ residual))),
    )


def calculate(arm):
    result = cal.pz.load(cal.HERE / f"{arm}.json")
    residual, jacobian = exact_jacobian(result["keys"], result["x"])
    reference = cal.residual(result["keys"], result["x"])
    delta = float(max(abs(residual - reference)))
    assert delta < 1e-8, delta
    readback = covariance(result, residual, jacobian)
    readback["max_weighted_residual_delta"] = delta
    readback["sse"] = float(residual @ residual)
    cal.dump(f"{arm}_uncertainty.json", readback)
    cal.write(
        f"{arm}_jacobian.csv",
        [
            dict(row=i, residual=value, **dict(zip(result["keys"], row, strict=True)))
            for i, (value, row) in enumerate(zip(residual, jacobian, strict=True), 1)
        ],
    )


if __name__ == "__main__":
    calculate(sys.argv[1])

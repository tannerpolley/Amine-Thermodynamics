"""Evaluate one arm with finite fluid searches and competing solid affinities."""

import copy
import csv
import json
import math
import sys
import numpy as np
from model import HERE, Model, sle, eq, CO2, W, PZ, AMP, amp_temperature_status
from fit_blend import loaded, solid, vle


def save(name, rows):
    keys = dict.fromkeys(k for row in rows for k in row)
    with (HERE / name).open("w") as f:
        w = csv.DictWriter(f, keys, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def stability(m, prob, res):
    parent = sle.blending.make_liquid_problem(prob, max(1e5, 1.05 * res.pressure), res)
    liquid_result = sle.blending.solve_with_fallback(m.b["model"], parent)
    if not liquid_result.requested_tolerance_met:
        raise ValueError(str(liquid_result.residuals))
    trials = copy.copy(parent)
    trials.phases = [
        eq.Phase("L", kind="liquid", support=m.ids),
        eq.Phase("V", kind="vapor", support=[W, CO2, AMP, PZ]),
    ]
    opt = eq.StabilityOptions()
    opt.trials = trials._native(m.b["model"]).phases
    report = eq.stability_test(
        eq.compile_problem(m.b["model"], parent), liquid_result, opt
    )
    rows = [
        dict(
            evidence=t.evidence,
            descent=t.resolved_descent,
            tpd=t.quantities.get("tpd_over_rt"),
            quantities=dict(t.quantities),
            packing=(
                math.exp(t.split_coordinates[-1]) if t.split_coordinates else None
            ),
            composition=dict(zip(m.ids, t.composition)),
        )
        for t in report.trials
    ]
    return dict(
        completed=report.completed,
        pressure_Pa=parent.P,
        trial_count=len(rows),
        descents=sum(t["descent"] for t in rows),
        trials=json.dumps(rows),
    )


def heat(m, T, a):
    """Isobaric differential heat from equilibrium CO2 chemical potential."""
    _, bubble, result = m.bubble(T, a)
    pressure = result.pressure
    idx = m.ids.index(CO2)

    def log_fugacity_ratio(temp):
        parent = sle.blending.make_liquid_problem(bubble, pressure, result)
        parent.T = temp
        liquid = sle.blending.solve_with_fallback(m.b["model"], parent)
        if not liquid.requested_tolerance_met:
            raise ValueError(str(liquid.residuals))
        x = liquid.phase_mole_fractions(0)
        solution = m.b["model"].state(temp, P=pressure, x=x, phase="liquid")
        gas = m.b["model"].state(temp, P=pressure, x={CO2: 1.0}, phase="vapor")
        return (
            math.log(x[idx])
            + solution.log_fugacity_coefficient[idx]
            - gas.log_fugacity_coefficient[idx]
        )

    dt = 0.1
    return (
        8.314462618
        / 1000
        * (log_fugacity_ratio(T + dt) - log_fugacity_ratio(T - dt))
        / (1 / (T - dt) - 1 / (T + dt))
    )


def evaluate(arm):
    x = (
        []
        if arm == "C0"
        else json.loads((HERE / "fits.json").read_text())[
            {"C1": "C1", "C2": "C2a"}[arm]
        ]["x"]
    )
    m = Model(*x)
    observations = []
    for row in loaded:
        T, a = float(row["T_K"]), float(row["alpha"])
        prop = row["property"]
        rec = dict(row)
        try:
            value = (
                heat(m, T, a) if prop.startswith("minus") else m.bubble(T, a)[0][prop]
            )
            rec.update(predicted=value, status="solved")
        except Exception as e:
            rec.update(status=str(e))
        observations.append(rec)
    save(f"{arm}_loaded.csv", observations)
    rows = []
    for row in vle:
        r = dict(row)
        try:
            v = m.bubble(
                float(r["T_C"]) + 273.15, 0, float(r["x_AMP"]), float(r["x_PZ"])
            )[0]
            r.update(
                {f"pred_{k}": v[k] for k in ("P_kPa", "y_AMP", "y_PZ")}, status="solved"
            )
        except Exception as e:
            r.update(status=str(e))
        rows.append(r)
    save(f"{arm}_unloaded.csv", rows)
    grid = []
    spots = []
    for tc in (40, 60, 80, 100, 120, 130, 140, 150):
        for a in np.round(np.arange(0.05, 0.651, 0.05), 2):
            rec = dict(T_C=tc, alpha=a)
            try:
                v, prob, res = m.bubble(tc + 273.15, a)
                rec.update(
                    v, status="solved", **dict(zip(m.ids, res.phase_mole_fractions(0)))
                )
                if tc in (40, 80, 120, 130) and a in (0.05, 0.35, 0.65):
                    s = dict(T_C=tc, alpha=a)
                    try:
                        s.update(stability(m, prob, res))
                    except Exception as e:
                        s["error"] = str(e)
                    spots.append(s)
            except Exception as e:
                rec.update(status=str(e))
            rec["amp_temperature_status"] = amp_temperature_status(tc + 273.15)
            grid.append(rec)
    save(f"{arm}_grid.csv", grid)
    save(f"{arm}_stability.csv", spots)
    rows = []
    for row in solid + [
        dict(w_PZ=0.129, w_AMP=0.267, alpha=float(a)) for a in np.arange(0, 0.651, 0.05)
    ]:
        r = dict(row)
        w = float(r["w_PZ"])
        wa = float(r["w_AMP"])
        # Legacy liquid.feed uses mol CO2/(2 mol PZ); convert total-amine loading.
        alpha = (
            float(r.get("alpha", 0))
            * (w / m.b["masses"][PZ] + wa / m.b["masses"][AMP])
            / (2 * w / m.b["masses"][PZ])
        )
        try:
            t = sle.temperature(m.liquid, w, wa, alpha)
            affinity = m.liquid.affinity(t, w, wa, alpha)
            r.update(
                T_first_K=t,
                first_solid=max(affinity, key=affinity.get),
                affinity_lnQ_minus_lnK=json.dumps(affinity),
                status="solved",
            )
        except Exception as e:
            r.update(status=str(e))
        rows.append(r)
    save(f"{arm}_sle.csv", rows)


if __name__ == "__main__":
    evaluate(sys.argv[1])

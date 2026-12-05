"""Austgen blend and high-temperature DEA transfer checks."""

import argparse
from collections import Counter
from copy import copy, deepcopy
import math

import numpy as np
from scipy.optimize import least_squares

from study import (
    CARB, CO2, HERE, MEA, MEAH, PAIRS, PROTOTYPES, WATER, eq, epcsaft, fit, low,
    model, pair_id, parameter_values, point_for, read_csv, set_kij, sibling, verify, write_csv,
)

MDEA = "methyldiethanolamine"
MDEAH = "protonated-methyldiethanolamine"
BLEND_PAIRS = [("mea-carbamate-anion", MDEAH), ("bicarbonate-anion", MDEAH), (MEA, MDEA)]


def bubble_row(mdl, pb, row):
    try:
        sol = low.solve_with_fallback(mdl, pb)
        i = list(mdl.component_ids).index(CO2)
        row.update(status="Available" if sol.requested_tolerance_met else "ToleranceMiss",
                   residual=sol.convergence.residual, message=sol.message, bubble_P_Pa=sol.pressure)
        if sol.molar_densities and len(sol.molar_densities) > 1 and sol.molar_densities[1] > 0:
            row["predicted"] = float(sol.phase_mole_fractions(1)[i]*sol.pressure)
        return row, sol
    except (RuntimeError, ValueError) as error:
        return dict(row, status=type(error).__name__, message=str(error)), None


def finite_screen(mdl, params, bubble, sol, ratio):
    if sol is None or not sol.requested_tolerance_met:
        return dict(status="BubbleUnavailable", completed=False)
    pressure = ratio*sol.pressure
    pl = low.make_liquid_problem(bubble, pressure, sol)
    parent = low.solve_with_fallback(mdl, pl)
    data = dict(parent_P_Pa=pressure, parent_residual=parent.convergence.residual)
    if not parent.requested_tolerance_met:
        return dict(data, status="ParentToleranceMiss", completed=False, message=parent.message)
    neutral = bubble.phases[1].support
    trials = copy(pl)
    trials.phases = [eq.Phase("liquid", kind="liquid", support=list(params.component_ids)),
                     eq.Phase("vapor", kind="vapor", support=neutral)]
    opts = eq.StabilityOptions()
    opts.trials = trials._native(mdl).phases
    search = eq.stability_test(eq.compile_problem(mdl, pl), parent, opts)
    trial_rows = [dict(kind=t.phase.kind.name, resolved_descent=t.resolved_descent, evidence=t.evidence,
                       quantities=dict(t.quantities), x=list(t.composition),
                       packing=math.exp(t.split_coordinates[-1]) if t.split_coordinates else None)
                  for t in search.trials]
    return dict(data, status="Completed" if search.completed else "Incomplete",
                completed=search.completed, message=search.message, trials=trial_rows)


def blend_study():
    models = low.load_reported_models()
    source_rows = read_csv(PROTOTYPES / "low-hanging-checks/blend_austgen_check.csv")
    s1 = fit.read(HERE / "S1-fit.json")["best"]["k"]
    s2_point = point_for("S2")
    s2 = [parameter_values(s2_point["parameters"])[pair_id(pair)] for pair in PAIRS]

    def bind(base, cross, physical):
        m = deepcopy(base["mapping"])
        for pair, k in zip(BLEND_PAIRS, cross):
            set_kij(m, pair, k)
        for species, k in zip((MEA, MEAH, "mea-carbamate-anion"), physical):
            set_kij(m, (CO2, species), k)
        p = epcsaft.Parameters.from_mapping(m)
        return dict(base, model=epcsaft.Mixture(p), params=p, mapping=m)

    def measurements(blend, source, arm):
        # Reproduce 2 M + 2 M unloaded stock at 298.15 K on each EOS.
        water, w1, w2, _ = low.solve_water_moles_for_molarity(blend, 2., 2.)
        for row in source:
            t = float(row["T_K"])
            a = (float(row["alpha_sample1"])+float(row["alpha_sample2"]))/2
            p = 1000*float(row["p_CO2_obs_kPa"])
            pb = low.make_blend_bubble(blend, t, {blend["a1"]: 2., blend["a2"]: 2.,
                                       WATER: water, CO2: 4*a}, max(5000., p+1e4))
            yield pb, dict(arm=arm, identity=row["row_index"], T_K=t, alpha=a, wt1=w1, wt2=w2,
                           observed=p, table=row["table"])

    base = low.assemble_blend(models, "mea", "mdea")
    other = low.assemble_blend(models, "dea", "mdea")
    mea_rows = [r for r in source_rows if r["table"] == "Table_III_MEA_MDEA"]
    dea_rows = [r for r in source_rows if r["table"] == "Table_IV_DEA_MDEA"]
    assert len(mea_rows) == len(dea_rows) == 16
    high_T = max(float(r["T_K"]) for r in mea_rows)
    fitting = []

    def calibrate(name, physical, initial, leave_hot=False):
        trials = []

        def objective(u):
            blend = bind(base, u, physical)
            rows = [bubble_row(blend["model"], p, r)[0]
                    for p, r in measurements(blend, mea_rows, name) if not leave_hot or r["T_K"] < high_T]
            if failed := [r for r in rows if r["status"] != "Available"]:
                raise RuntimeError(failed)
            residual = np.log([r["predicted"]/r["observed"] for r in rows])
            trials.append(dict(k=u.tolist(), cost=float(residual@residual/2)))
            return residual

        res = least_squares(objective, initial, bounds=(-1., 1.), max_nfev=80, diff_step=1e-4)
        fitting.append(dict(arm=name, cross=res.x.tolist(), physical=list(physical), status=int(res.status),
                            optimality=res.optimality, msg=res.message, cost=res.cost, trials=trials,
                            highest_T_held_out=high_T if leave_hot else None))
        return bind(base, res.x, physical)

    one = calibrate("one pair", (), [-.5])
    inherited = bind(base, [-1.], ())
    cross = calibrate("three pairs", (), [-.5, .05, .05])
    combined_s1 = calibrate("three pairs + S1", s1, [-.5, .05, .05])
    combined = calibrate("three pairs + S2", s2, [-.5, .05, .05])
    split = calibrate("three pairs + S2 hot holdout", s2, [-.5, .05, .05], leave_hot=True)
    rows, stability = [], []
    arms = [("zero pairs", base), ("transferred one pair", inherited), ("one pair", one), ("three pairs", cross),
            ("three pairs + S1", combined_s1), ("three pairs + S2", combined),
            ("three pairs + S2 hot holdout", split), ("DEA+MDEA", other)]
    for name, blend in arms:
        for pb, md in measurements(blend, dea_rows if name == "DEA+MDEA" else mea_rows, name):
            row, sol = bubble_row(blend["model"], pb, md)
            rows.append(dict(row, role="held out" if "holdout" in name and md["T_K"] == high_T
                             else "calibration" if name.startswith(("one", "three")) else "comparison"))
            try:
                stability.append(dict(row, location="Austgen",
                                      screen=finite_screen(blend["model"], blend["params"], pb, sol, 1.05)))
            except (RuntimeError, ValueError) as error:
                stability.append(dict(row, location="Austgen",
                                      screen=dict(status=type(error).__name__, completed=False, message=str(error))))
        if name == "DEA+MDEA":
            continue
        for w2, alpha in ((.15, .10), (.15, .30), (.15, .50), (.15, .60),
                          (.35, .5275745371689103)):
            a1, a2 = blend["a1"], blend["a2"]
            # Match the retained 15+15 wt% blend smoke-test stock.
            n1, n2, nw = [.15/blend["masses"][a1], w2/blend["masses"][a2],
                          (.85-w2)/blend["masses"][WATER]]
            pb = low.make_blend_bubble(blend, 383.15, {a1: n1, a2: n2,
                                       WATER: nw, CO2: alpha*(n1+n2)}, 3e5)
            row, sol = bubble_row(blend["model"], pb, dict(arm=name, T_K=383.15, alpha=alpha,
                                                           wt1=.15, wt2=w2))
            ratios = [1.05]
            if sol is not None and sol.requested_tolerance_met and sol.pressure < 1e5:
                ratios.append(1e5/sol.pressure)
            for ratio in ratios:
                try:
                    screen = finite_screen(blend["model"], blend["params"], pb, sol, ratio)
                except (RuntimeError, ValueError) as error:
                    screen = dict(status=type(error).__name__, completed=False, message=str(error))
                stability.append(dict(row, location="110 °C #461 rich top" if w2 == .35
                                      else "110 °C process", ratio=ratio, screen=screen))
    write_csv("blend.csv", rows)
    fit.save(HERE / "blend-tpd.json.gz", dict(wheel=verify(), rows=stability))
    fit.save(HERE / "blend-fit.json.gz", dict(wheel=verify(), fits=fitting))
    print("Blends", Counter((r["arm"], r["status"]) for r in rows), flush=True)


def dea_study():
    existing = sibling("dea-stripper-extension", "study.py")
    route = existing.StudyRoute(existing.FIT["declaration"],
                                reference_pressure_pa=existing.FIT["reference_pressure_pa"])
    spec = route.bind(existing.BASE)
    pairs = [(CO2, species) for species in (existing.CAT, existing.CARB)]
    points = [r for r in spec.inputs["observations"]["comparisons"]
              if r["group"] in ("KM", "Lawson-394K")]
    assert Counter(r["group"] for r in points) == {"KM": 156, "Lawson-394K": 7}

    def evaluate(k, selected, arm):
        mapping = deepcopy(existing.BASE["parameters"])
        for pair, value in zip(pairs, k, strict=True):
            set_kij(mapping, pair, value)
        mdl = model(mapping, spec.thermal)
        rows = []
        for r in selected:
            pb = spec.problems[r["problem"]]
            km = r["group"] == "KM"
            qualified = km and not r["data_flag"]
            hot = qualified and pb.T >= 423.15
            row = dict(arm=arm, identity=r["identity"], source=r["group"], T_K=pb.T,
                       observed=r["arguments"]["observed"], data_flag=r.get("data_flag", ""),
                       table=r["row"].get("table", ""), DEA_wt_pct=r["row"].get("DEA_wt_percent", ""),
                       alpha=pb.feed.values[CO2]/pb.feed.values[existing.DEA],
                       cohort="Lawson holdout" if not km else "flagged" if not qualified
                       else "cool comparison" if not hot else "hot holdout" if pb.T >= 453.15
                       else "hot calibration")
            rows.append(bubble_row(mdl, pb, row)[0])
        return rows

    base_values = parameter_values(existing.BASE["parameters"])
    baseline_k = [base_values[pair_id(pair)] for pair in pairs]
    baseline = evaluate(baseline_k, points, "Fit A")
    hot_points = [r for r, row in zip(points, baseline, strict=True)
                  if row["cohort"] == "hot calibration"]
    trials = []

    def objective(k):
        rows = evaluate(k, hot_points, "hot fit")
        if failed := [r for r in rows if r["status"] != "Available"]:
            raise RuntimeError(failed)
        z = np.log([r["predicted"]/r["observed"] for r in rows])
        trials.append(dict(k=k.tolist(), cost=float(z@z/2)))
        return z

    # Fit A already includes a positive CO₂–DEAH⁺ pair. Distinguish releasing
    # it within the nonnegative box from adding further unlike repulsion.
    opt = least_squares(objective, [.05, .05], bounds=(0., 1.), max_nfev=65, diff_step=1e-4)
    nonnegative_trials = trials.copy()
    trials.clear()
    increment = least_squares(objective, np.asarray(baseline_k)+.05,
                              bounds=(baseline_k, [1., 1.]), max_nfev=65, diff_step=1e-4)
    s1 = fit.read(HERE / "S1-fit.json")["best"]["k"][1:]
    rows = (baseline + evaluate(s1, points, "direct S1 ion transfer")
            + evaluate(opt.x, points, "nonnegative hot fit")
            + evaluate(increment.x, points, "additional repulsion hot fit"))
    write_csv("dea.csv", rows)
    fit.save(HERE / "dea-fit.json", dict(
        wheel=verify(), pairs=pairs, Fit_A=baseline_k, transfer=s1,
        nonnegative_fit=dict(k=opt.x.tolist(), cost=opt.cost, status=int(opt.status),
                             optimality=opt.optimality, trials=nonnegative_trials),
        additional_repulsion_fit=dict(k=increment.x.tolist(), cost=increment.cost,
                                      status=int(increment.status), optimality=increment.optimality,
                                      trials=trials),
    ))
    print("DEA", Counter((r["arm"], r["cohort"], r["status"]) for r in rows), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("amine", choices=("blend", "DEA"))
    args = cli.parse_args()
    {"blend": blend_study, "DEA": dea_study}[args.amine]()

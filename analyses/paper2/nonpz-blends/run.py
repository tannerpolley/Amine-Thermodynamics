"""Replay the Paper 2 non-PZ blend pressure, stability, and duty screens."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
from importlib import import_module
import io
from itertools import product
import json
import math
from multiprocessing import get_context
import os
from pathlib import Path
import runpy
import sys
import warnings

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROTOTYPES = ROOT / "analyses/amines/results/prototype"
CALORIC = PROTOTYPES / "epcsaft-high-t-caloric-reaction-unlock"
SUITE_PATH = PROTOTYPES / "amine-suite-stripper-blends"
TRANSFER = PROTOTYPES / "epcsaft-salting-out-co2-ion"
BASE_COMMIT = "61665134b63d91a741555f2f0dbcb10729aa9484"
TEMPERATURES = tuple(np.linspace(313.15, 403.15, 8).tolist())
LOADINGS = tuple(i / 100 for i in range(5, 81, 5))
FACTORS = 1.05, 3.0
DUTY_TERMS = ("Q_des_GJ_t", "Q_sens_GJ_t", "Q_vap_GJ_t", "Q_total_GJ_t")
UNRESOLVED = {"unresolved", "indeterminate", "negative_plane_without_positive_donor"}

sys.path.insert(0, str(ROOT))
HOT = import_module("analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.study")
SUITE = HOT.SUITE
BASE = SUITE["BASE"]
sys.path.insert(0, str(TRANSFER))
CROSS = runpy.run_path(str(TRANSFER / "transfer.py"))
sys.path.pop(0)

CO2 = SUITE["CO2"]
ABS, STRIP = SUITE["ABS"], SUITE["STRIP"]
read_csv, write_csv = HOT.read_csv, HOT.write_csv
solve, feed_wt, observations = (SUITE[name] for name in ("solve", "feed_wt", "observations"))
ARMS = {}
STOCKS = {}


def load():
    donors = BASE["load_reported_models"]()
    with gzip.open(TRANSFER / "blend-fit.json.gz", "rt") as stream:
        parent_fit = json.load(stream)
    assert parent_fit["wheel"] == SUITE["verify"]()
    (fit_463,) = (fit for fit in parent_fit["fits"] if fit["arm"] == "three pairs")
    fit_461 = json.loads((SUITE_PATH / "blend_parameters.json").read_text())
    windows = json.loads((CALORIC / "reaction_windows.json").read_text())

    for names in (("mea", "mdea"), ("dea", "mdea"), ("mea", "amp")):
        blend = "+".join(names).upper()
        base, pair, transfer = SUITE["prepared_blend"](donors, names)
        HOT.widen_model(base)
        if blend in windows:
            assert json.loads(json.dumps(base["domains"])) == windows[blend]["prototype_K"]
        if blend == "MEA+MDEA":
            assert not fit_463["physical"] and transfer == fit_461[blend]["transferred_k"]
            arms = [
                ("three_pair_fit", CROSS["BLEND_PAIRS"], fit_463["cross"], True),
                ("transfer", [pair], [transfer], False),
            ]
        elif blend == "MEA+AMP":
            assert list(pair) == fit_461[blend]["pair"]
            arms = [("zero_fit", [], [], True), ("fit_15_15", [pair], [fit_461[blend]["best_k"]], True)]
        else:
            assert SUITE["k_value"](base["mapping"], pair) == transfer == 0
            arms = [("zero_fit", [], [], True)]
        for name, pairs, values, on_grid in arms:
            key = blend, name
            ARMS[key] = dict(base=base, names=names, pairs=pairs, values=values, grid=on_grid,
                             model=bind(base, pairs, values))
            STOCKS[key] = ((15, 15), (9, 21), (21, 9)) if blend == "MEA+AMP" else ((15, 35),)
    water = HOT.water_check(HOT.widen_model(SUITE["single"](donors["mea"])))
    return {row["T_K"]: row for row in water}


def bind(base, pairs, values):
    model = base
    for pair, value in zip(pairs, values, strict=True):
        model = SUITE["set_cross"](model, pair, float(value))
        assert SUITE["k_value"](model["mapping"], pair) == value
    return model


def identity(key, w1, w2):
    return dict(blend=key[0], arm=key[1], wt1_pct=w1, wt2_pct=w2)


def fractions(model, w1, w2):
    return {model["a1"]: w1 / 100, model["a2"]: w2 / 100}


def finite(value):
    if isinstance(value, dict):
        return {key: finite(entry) for key, entry in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite(entry) for entry in value]
    return None if isinstance(value, float) and not math.isfinite(value) else value


def study_screen(model, solved, factor, **coordinates):
    row, problem, solution = solved
    if row["status"] != "available":
        result = dict(status="BubbleUnavailable", message=row["message"], completed=False)
    else:
        with warnings.catch_warnings(record=True) as caught:
            try:
                result = CROSS["finite_screen"](model["model"], model["params"], problem, solution, factor)
            except (RuntimeError, ValueError) as exc:
                result = dict(status=type(exc).__name__, message=str(exc), completed=False)
        result["warnings"] = SUITE["warning_text"](caught)
        for trial in result.get("trials", []):
            ids = list(model["params"].component_ids)
            trial["x"] = dict(zip(ids, trial["x"], strict=True))
    return dict(coordinates, T_K=row["T_K"], pressure_factor=factor, bubble_P_kPa=row.get("P_total_kPa"),
                bubble_p_CO2_kPa=row.get("p_CO2_kPa"), bubble_status=row["status"],
                bubble_residual=row.get("max_row_residual"), bubble_message=row["message"],
                bubble_warnings=row["warnings"], outside_prior_reactions=prior_extrapolation(model, row["T_K"]),
                **finite(result))


def prior_extrapolation(model, temp):
    return "|".join(name for name, (lo, hi) in model["original_domains"].items() if not lo <= temp <= hi)


def grid_slice(task):
    key, (w1, w2), temp, alphas = task
    model = ARMS[key]["model"]
    feed, n = feed_wt(model, fractions(model, w1, w2))
    rows, start = [], None
    for alpha in alphas:
        solved = solve(model, temp, dict(feed, **{CO2: alpha * n}), 1e4 if temp < 360 else 2e5, start)
        if solved[0]["status"] == "available":
            start = solved[2]
        for factor in FACTORS:
            rows.append(study_screen(model, solved, factor, **identity(key, w1, w2), alpha=alpha,
                                     cohort="grid", state=f"grid/{temp:.12g}/{alpha:.2f}/{factor}"))
    return rows


def source_solves(model, names, subset=None):
    # #463 recomputes the Austgen unloaded 2 M + 2 M stock on each EOS.
    for row in observations(model, names):
        if subset is not None and not subset(row):
            continue
        solved = solve(model, row["T_K"], row["feed"], max(5000., 1000 * row["observed_kPa"] + 1e4))
        yield row, solved


def vle(key, arm, tpd):
    model = arm["model"]
    rows, screens = [], []
    for row, solved in source_solves(model, arm["names"]):
        feed = row["feed"]
        mass = {cid: n * model["masses"][cid] for cid, n in feed.items() if cid != CO2}
        w1, w2 = (100 * mass[model[name]] / sum(mass.values()) for name in ("a1", "a2"))
        blend_id = identity(key, w1, w2)
        composition = row.get("composition", "2 M + 2 M")
        role = ("correlation" if arm["grid"] and arm["values"] and row["eligible_for_fit"] else "prediction")
        source_id = f'{row["source"]}/{row["table"]}/{row["T_K"]}/{row["source_row"]}'
        rows.append(dict(blend_id, source=row["source"], table=row["table"], source_row=row["source_row"],
                         composition=composition, T_K=row["T_K"], alpha=row["alpha"], feed_mol=feed,
                         observed_kPa=row["observed_kPa"], predicted_kPa=solved[0].get("p_CO2_kPa"),
                         role=role, status=solved[0]["status"], message=solved[0]["message"],
                         residual=solved[0].get("max_row_residual")))
        if tpd:
            screens.extend(study_screen(model, solved, f, **blend_id, cohort="experiment",
                                        alpha=row["alpha"], source=row["source"], table=row["table"],
                                        source_row=row["source_row"], state=f"experiment/{source_id}/{f}")
                           for f in FACTORS)
    return rows, screens


def metrics(rows):
    scores = []
    for blend, arm, composition in dict.fromkeys((r["blend"], r["arm"], r["composition"]) for r in rows):
        group = [r for r in rows if (r["blend"], r["arm"], r["composition"]) == (blend, arm, composition)]
        sensitivity = [r for r in group if composition == "21/9 wt%" and r["observed_kPa"] == .025]
        if composition == "21/9 wt%":
            assert len(sensitivity) == 1 and sensitivity[0]["T_K"] == 373.15
        groups = [("all rows", group)]
        if sensitivity:
            groups.append(("omit 0.025 kPa", [r for r in group if r is not sensitivity[0]]))
        for subset, selected in groups:
            available = [r for r in selected if r["status"] == "available" and (r["predicted_kPa"] or 0) > 0]
            pred, obs = (np.asarray([r[f"{name}_kPa"] for r in available]) for name in ("predicted", "observed"))
            score = dict(blend=blend, arm=arm, composition=composition,
                         source=group[0]["source"], table=group[0]["table"], role=group[0]["role"],
                         subset=subset, available=len(available), total=len(selected),
                         excluded_source_row=sensitivity[0]["source_row"] if subset != "all rows" else None,
                         excluded_T_K=sensitivity[0]["T_K"] if subset != "all rows" else None,
                         excluded_alpha=sensitivity[0]["alpha"] if subset != "all rows" else None)
            if available:
                relative = pred / obs - 1
                score.update(aard_pct=float(np.mean(abs(relative)) * 100),
                             bias_pct=float(np.mean(relative) * 100),
                             rmse_log10_P=float(np.sqrt(np.mean(np.log10(pred / obs) ** 2))),
                             rmse_kPa=float(np.sqrt(np.mean((pred - obs) ** 2))))
            scores.append(score)
    return scores


def conditional_se(arm):
    base, names, pairs, values = (arm[name] for name in ("base", "names", "pairs", "values"))

    def observed(row):
        return row["eligible_for_fit"]

    def residual(k):
        rows = list(source_solves(bind(base, pairs, k), names, observed))
        if failed := [row for row, (out, _, _) in rows if out["status"] != "available"]:
            raise RuntimeError(f"Conditional Jacobian pressure evaluation unavailable: {failed}")
        return np.log([out["p_CO2_kPa"] / row["observed_kPa"] for row, (out, _, _) in rows])

    point = np.array(values)
    z = residual(point)
    dof = len(z) - len(values)
    s2 = float(z @ z / dof)

    def covariance(step):
        j = np.column_stack([(residual(point + delta) - residual(point - delta)) / (2 * step)
                             for delta in step * np.eye(len(values))])
        _, s, vt = np.linalg.svd(j, full_matrices=False)
        rank = int(np.linalg.matrix_rank(j))
        assert rank == len(values), (s, rank)
        return (vt.T * (s2 / s**2)) @ vt, s, rank

    cov, singular, rank = covariance(1e-4)
    finer, _, _ = covariance(5e-5)
    se = np.sqrt(np.diag(cov))
    return dict(pairs=[list(pair) for pair in pairs], k=values, standard_errors=se.tolist(), residual_variance_log_P=s2,
                calibration_rows=len(z), residual_dof=dof, fd_step=1e-4, jacobian_rank=rank,
                jacobian_singular_values=singular.tolist(), jacobian_condition=float(singular[0] / singular[-1]),
                covariance=cov.tolist(), correlation=(cov / np.outer(se, se)).tolist(),
                max_relative_se_change_at_half_step=float(max(abs(np.sqrt(np.diag(finer)) / se - 1))))


def duty_scan(key, model, weights, water):
    w1, w2 = weights
    label = f"{key[0]} {key[1]} {w1}/{w2} wt%"
    blend_id = identity(key, w1, w2)
    composition = fractions(model, w1, w2)
    # Reuse the #464 duty loop and the TPD screens it performs at its endpoints.
    SUITE["TPD"].clear()
    cases, bubble_rows, caloric_rows = HOT.screen(model, composition, label, water)
    screen_rows = []
    feed, n = feed_wt(model, composition)
    ids = list(model["params"].component_ids)
    by_state = {(row["T_K"], row["alpha"]): row for row in bubble_rows}
    for row in SUITE["TPD"]:
        source = by_state.get((row["T_K"], row.get("alpha")), {})
        endpoint = row["endpoint"]
        trials = [dict(kind=t["kind"], evidence=t["evidence"], resolved_descent=t["descent"],
                       x=dict(zip(ids, t["composition"], strict=True)), quantities=t["quantities"],
                       packing=t["trial_packing"]) for t in row.get("trials", [])]
        p_bubble = source.get("P_total_kPa")
        pressure = row.get("P_kPa")
        screen_rows.append(dict(blend_id, cohort="duty", endpoint=endpoint, T_K=row["T_K"],
                                state=f'duty/{endpoint}/{row["T_K"]}', alpha=row.get("alpha"),
                                bubble_P_kPa=p_bubble, bubble_status=source.get("status"),
                                bubble_p_CO2_kPa=source.get("p_CO2_kPa"),
                                bubble_residual=source.get("max_row_residual"),
                                bubble_message=source.get("message"), parent_P_Pa=None if pressure is None else pressure * 1000,
                                parent_residual=row.get("parent_residual"), warnings=row.get("warnings"),
                                outside_prior_reactions=source.get("original_reaction_extrapolation"),
                                pressure_factor=pressure / p_bubble if p_bubble and pressure else None,
                                completed=row["completed"], status=row["status"], trials=trials))
    # The lean caloric state is at the common reboiler pressure, distinct
    # from the lean-exit bubble-based pressure checked by #464. The rich
    # caloric liquid already shares the rich-top/steam flash TPD check.
    caloric_index = {(row["T_strip_K"], row["endpoint"]): row for row in caloric_rows}
    for case in cases:
        temp = case["T_strip_K"]
        for endpoint, usage in (("lean", "reboiler lean liquid"), ("midpoint", "exchanger midpoint")):
            cell = caloric_index.get((temp, endpoint))
            if cell is None:
                screen_rows.append(dict(blend_id, cohort="duty", endpoint=usage, T_K=temp,
                                        state=f"duty/{usage}/{temp}", completed=False, status=case["stripper_status"]))
                continue
            t, alpha = cell["T_K"], cell["alpha"]
            solved = solve(model, t, dict(feed, **{CO2: alpha*n}), 1e4 if t < 360 else 2e5)
            factor = cell["P_kPa"] / solved[0]["P_total_kPa"] if solved[0]["status"] == "available" else None
            screen_rows.append(study_screen(model, solved, factor, **blend_id, cohort="duty",
                                            endpoint=usage, alpha=alpha, state=f"duty/{usage}/{temp}"))
    for case in cases:
        case.update(blend_id, T_strip_C=round(case["T_strip_K"] - 273.15))
    mark_duty_phase(cases, screen_rows)
    return cases, bubble_rows, caloric_rows, screen_rows


def disposition(row):
    descents = [trial for trial in row.get("trials", []) if trial["resolved_descent"]]
    unresolved = sum(trial["evidence"] in UNRESOLVED for trial in row.get("trials", []))
    return descents, unresolved


def mark_duty_phase(cases, screens):
    for case in cases:
        temperature = case["T_strip_K"]
        endpoints = [row for row in screens
                     if row["endpoint"] == "absorber" or row["state"].endswith(f"/{temperature}")]
        assert len(endpoints) == 5
        descent_states, unresolved_states = [], []
        for row in endpoints:
            descents, unresolved = disposition(row)
            if descents:
                descent_states.append(row["state"])
            if not row["completed"] or unresolved:
                unresolved_states.append(row["state"])
        if descent_states:
            phase_status = "resolved_descent"
        elif unresolved_states:
            phase_status = "inconclusive"
        else:
            phase_status = "no_descent_in_trial_set"
        case.update(duty_phase_status=phase_status, duty_descent_states=descent_states,
                    duty_unresolved_states=unresolved_states)


def tpd_tables(rows):
    parents, descents = [], []
    for row in rows:
        trials = row.get("trials", [])
        witnesses, unresolved = disposition(row)
        depths = [t["quantities"]["tpd_over_rt"] for t in witnesses]
        assert all(depth is not None and depth < 0 for depth in depths)
        finite_tpd = [t["quantities"]["tpd_over_rt"] for t in trials
                      if t["quantities"].get("tpd_over_rt") is not None]
        parent = {k: v for k, v in row.items() if k != "trials"}
        parent.update(n_trials=len(trials), n_descents=len(witnesses), n_unresolved=unresolved,
                      min_tpd_over_RT=min(finite_tpd, default=None), min_descent_over_RT=min(depths, default=None),
                      available=row["completed"] and not unresolved)
        parents.append(parent)
        for j, trial in enumerate(trials, 1):
            if trial["resolved_descent"]:
                descents.append(dict(parent, trial_index=j, kind=trial["kind"],
                                     tpd_over_RT=trial["quantities"]["tpd_over_rt"],
                                     trial_packing=trial["packing"], mole_fractions=trial["x"]))
    return parents, descents


def tally(parents):
    counts = []
    for field_names in (("blend", "arm"), ("blend", "arm", "cohort")):
        for key in dict.fromkeys(tuple(row[k] for k in field_names) for row in parents):
            matching = [r for r in parents if tuple(r[k] for k in field_names) == key]
            descents = [r for r in matching if r["n_descents"]]
            counts.append(dict(zip(field_names, key, strict=True), total=len(matching),
                               available=sum(row["available"] for row in matching),
                               completed=sum(row["completed"] for row in matching),
                               descent_states=len(descents), descent_trials=sum(r["n_descents"] for r in matching),
                               unresolved_trials=sum(r["n_unresolved"] for r in matching),
                               min_descent_over_RT=min((r["min_descent_over_RT"] for r in descents), default=None)))
    return counts


def write_table(path, rows):
    write_csv(path, [{k: json.dumps(v, allow_nan=False) if isinstance(v, (dict, list)) else v
                      for k, v in row.items()} for row in rows])


def dump_gzip(path, value):
    path.write_bytes(gzip.compress(json.dumps(value, allow_nan=False, separators=(",", ":")).encode(), mtime=0))


def write_gzip_table(path, rows):
    raw = io.StringIO()
    rendered = [{k: json.dumps(v, allow_nan=False) if isinstance(v, (dict, list)) else v
                 for k, v in row.items()} for row in rows]
    fieldnames = list(dict.fromkeys(k for row in rendered for k in row))
    writer = csv.DictWriter(raw, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rendered)
    path.write_bytes(gzip.compress(raw.getvalue().encode(), mtime=0))


def output_path(name):
    return HERE / name


def check_predecessors(duties, vle_rows):
    expected_duty = read_csv(CALORIC / "stripper_duty.csv")
    expected_vle = read_csv(TRANSFER / "blend.csv")
    expected_choi = read_csv(SUITE_PATH / "blend_predictions.csv")
    delta = Counter()
    for row in duties:
        if row["blend"] == "DEA+MDEA" or row["arm"] == "transfer":
            (prior,) = (r for r in expected_duty if r["case"] == row["blend"] and float(r["T_strip_K"]) == row["T_strip_K"])
            for term in (*DUTY_TERMS, "alpha_rich", "alpha_lean"):
                difference = abs(row[term] - float(prior[term]))
                assert difference == 0, (row["case"], row["T_strip_K"], term, difference)
                delta["duty"] = max(delta["duty"], difference)
    labels = {"three_pair_fit": "three pairs", "transfer": "transferred one pair", "zero_fit": "DEA+MDEA"}
    for row in vle_rows:
        if row["blend"] == "MEA+AMP":
            arm = "zero" if row["arm"] == "zero_fit" else "fit"
            (prior,) = (r for r in expected_choi if r["blend"] == "MEA+AMP" and r["arm"] == arm
                        and r["composition"] == row["composition"] and float(r["T_K"]) == row["T_K"]
                        and int(r["source_row"]) == row["source_row"])
            prediction = float(prior["predicted_kPa"])
        else:
            (prior,) = (r for r in expected_vle if r["arm"] == labels[row["arm"]]
                        and int(r["identity"]) == row["source_row"])
            prediction = float(prior["predicted"]) / 1000
        difference = abs(row["predicted_kPa"] - prediction)
        # #463 converts Pa to kPa after multiplying by the vapor mole fraction.
        assert difference <= 2 * math.ulp(prediction), (row, prediction, difference)
        delta["vle_kPa"] = max(delta["vle_kPa"], difference)
    return dict(delta)


def calibrations():
    records = []
    for key, arm in ARMS.items():
        if arm["values"] and arm["grid"]:
            records.append(dict(blend=key[0], arm=key[1], **conditional_se(arm)))
    return records


def run_grid(tasks, workers):
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork")) as pool:
        rows = [row for batch in pool.map(grid_slice, tasks) for row in batch]
    print(f"{len(rows)} grid parents screened", flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--probe", action="store_true", help="Time three representative full-loading grid slices.")
    modes.add_argument("--replay", action="store_true", help="Recompute and verify all retained duty and pressure metrics.")
    mode = parser.parse_args()
    water = load()
    workers = min(3, int(os.environ.get("AGENT_HEAVY_CORES", 3)))
    grid_tasks = [(key, stock, temp, LOADINGS)
                  for key, arm in ARMS.items() if arm["grid"]
                  for stock, temp in product(STOCKS[key], TEMPERATURES)]
    if mode.probe:
        examples = [grid_tasks[0], grid_tasks[15], grid_tasks[-1]]
        print(tally(tpd_tables(run_grid(examples, workers))[0]))
        return
    screens = []
    duties, bubble, caloric, points = [], [], [], []
    for key, arm in ARMS.items():
        vle_rows, source_tpd = vle(key, arm, not mode.replay)
        points.extend(vle_rows)
        screens.extend(source_tpd)
        for stock in STOCKS[key]:
            cases, bubble_rows, caloric_rows, endpoint_tpd = duty_scan(key, arm["model"], stock, water)
            duties.extend(cases)
            bubble.extend(bubble_rows)
            caloric.extend(caloric_rows)
            screens.extend(endpoint_tpd)
            print(key, stock, [case.get("Q_total_GJ_t") for case in cases], flush=True)
    assert len(duties) == 27 and len(points) == 184
    table = metrics(points)
    prior_delta = check_predecessors(duties, points)
    params = calibrations()
    if mode.replay:
        retained = json.loads(output_path("packet_nonpz_blends.json").read_text())
        assert duties == retained["stripper_duties"], "Duty replay differs from retained rows"
        assert table == retained["vle_metrics"], "VLE replay differs from retained metrics"
        assert params == retained["conditional_standard_errors"], "Conditional covariance replay differs"
        print("All duties, VLE metrics, and conditional covariance entries equal the retained packet.", prior_delta)
        return

    print(f"Retained-predecessor replay deltas: {prior_delta}", flush=True)
    screens = run_grid(grid_tasks, workers) + screens
    parents, descents = tpd_tables(screens)
    assert len({(r["blend"], r["arm"], r["wt1_pct"], r["wt2_pct"], r["state"]) for r in parents}) == len(parents)
    assert Counter(r["cohort"] for r in parents) == dict(grid=len(grid_tasks)*len(LOADINGS)*len(FACTORS),
                                                          experiment=len(points)*len(FACTORS), duty=9*13)
    assert len(descents) == sum(r["n_descents"] for r in parents)
    grid_path = output_path("tpd_grid.csv.gz")
    descents_path = output_path("tpd_descents.csv")
    write_gzip_table(grid_path, parents)
    write_table(descents_path, descents)
    write_table(output_path("stripper_duties.csv"), duties)
    write_table(output_path("vle_metrics.csv"), table)
    dump_gzip(output_path("calculation_ledger.json.gz"),
              dict(bubble=bubble, calorics=caloric, water=list(water.values()), vle_points=points))
    tpd_ledgers = []
    for blend_name, slug in (("MEA+MDEA", "mea_mdea"), ("DEA+MDEA", "dea_mdea"), ("MEA+AMP", "mea_amp")):
        name = f"tpd_ledger_{slug}.json.gz"
        dump_gzip(output_path(name), dict(tpd=[row for row in screens if row["blend"] == blend_name]))
        tpd_ledgers.append(name)
    models = [dict(blend=key[0], arm=key[1], pairs=arm["pairs"], k=arm["values"], envelope=arm["grid"],
                   stocks_wt_pct=STOCKS[key], prior_reactions_K=arm["model"]["original_domains"],
                   prototype_reactions_K=arm["model"]["domains"]) for key, arm in ARMS.items()]
    inputs = [ROOT / "uv.lock", CALORIC / "study.py", CALORIC / "reaction_windows.json", CALORIC / "ideal-gas-cp.json",
              CALORIC / "stripper_duty.csv", SUITE_PATH / "run.py", SUITE_PATH / "choi_table3.csv",
              SUITE_PATH / "blend_parameters.json", SUITE_PATH / "blend_predictions.csv", TRANSFER / "transfer.py",
              TRANSFER / "blend-fit.json.gz", TRANSFER / "blend.csv", PROTOTYPES / "low-hanging-checks/run.py",
              PROTOTYPES / "amp-stripper-extension/ideal-gas-cp.json"]
    output_names = ("stripper_duties.csv", "tpd_grid.csv.gz", "tpd_descents.csv", "vle_metrics.csv",
                    "calculation_ledger.json.gz", *tpd_ledgers)
    summary = dict(base_commit=BASE_COMMIT, engine_commit=SUITE["engine_commit"](), wheel_sha256=SUITE["verify"](),
                   grid=dict(T_K=TEMPERATURES, loadings=LOADINGS, pressure_factors=FACTORS),
                   tpd_census=tally(parents), max_predecessor_replay_delta=prior_delta,
                   unavailable_tpd=[{k: v for k, v in row.items() if k != "bubble_warnings"}
                                    for row in parents if not row["available"]],
                   input_sha256={str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest() for path in inputs},
                   outputs={name: sha256(output_path(name).read_bytes()).hexdigest() for name in output_names})
    SUITE["dump"](output_path("summary.json"), summary)
    output_path("packet_nonpz_blends.json").write_text(
        json.dumps(dict(summary, schema_version=1, models=models, stripper_duties=duties,
                        vle_metrics=table, conditional_standard_errors=params),
                   allow_nan=False, separators=(",", ":")) + "\n"
    )


if __name__ == "__main__":
    main()

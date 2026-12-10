"""Fit and screen the three #482 reciprocal-temperature interaction arms."""

import argparse
from collections import Counter, defaultdict
from copy import deepcopy
import csv
from functools import cache
from hashlib import sha256
from importlib import import_module
from itertools import product
import math
from pathlib import Path
import sys
from time import monotonic
from unittest.mock import patch

import numpy as np
from scipy.optimize import least_squares
from scipy.optimize._numdiff import approx_derivative

from analyses.amines import phase, wheel

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = HERE / "results/ablation"
SCRATCH = ROOT / ".pse-runs/mea-salting-out-slopes/ablation"
STUDY = "analyses.amines.results.prototype.epcsaft-salting-out-co2-ion"
study = import_module(f"{STUDY}.study")
slopes = import_module("analyses.paper2.mea-salting-out-slopes.verify_slopes")
fit = study.fit
PAIRS = slopes.TARGETS
BASE = "PAS-prime-SO"
ARMS = {"S2-T-carb": (0,), "S2-T-co2ion": (1,), "S2-T-both": (0, 1)}
FIT_SHA = "e95533cbea6d4ceb0417cbe27b90e7346b53bacbeda4941841e6f67773485565"
BASE_FINGERPRINT = "7337316e789ca3d5ba1c7fdbdaceda0bf5eb2e952f399afc1feb0f3727cd1bd0"
ENGINE_COMMIT = "a8a8c44fad7e0aa2cd385244a88186dd06c194d1"
FAMILY = "k_ij_reciprocal_temperature_slope"
REPLAY_TOL = 1e-10
TIE_TOL = 1e-8
OLD_PINS = {study.pair_id((study.CARB, study.MEAH)), study.pair_id((study.CO2, study.CARB))}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


@cache
def engine():
    actual = wheel.verify()
    commit = wheel.engine_commit()
    if (actual, commit) != (slopes.WHEEL, ENGINE_COMMIT):
        raise ValueError("Track 2 requires the approved a8a8c44f Engine")
    return dict(version="0.2.2", commit=commit, wheel_sha256=actual)


def baseline():
    engine()
    path = study.HERE / "S2-B-fit.json"
    point = slopes.verified_point()
    if digest(path) != FIT_SHA or fit.fingerprint(point) != BASE_FINGERPRINT:
        raise ValueError("Unexpected frozen S2-B fit or endpoint")
    historical = fit.read(path)
    if study.selected_start() != "B" or len(point["coordinates"]) != 14:
        raise ValueError("Unexpected #463 baseline selection")
    if {q["identity"]: q["origin"] for q in point["coordinates"]} != historical["coordinates"]:
        raise ValueError("S2-B coordinate declarations differ from the fit receipt")
    return point, historical


def slope_id(pair):
    return study.pair_id(pair) + "/reciprocal_temperature_slope"


def arm_point(base, arm):
    point = deepcopy(base)
    for i in ARMS.get(arm, ()):
        pair = PAIRS[i]
        point, _ = slopes.slope_point(point, pair, 0.)
        point["coordinates"].append(dict(identity=slope_id(pair), origin=0., scale=10.,
                                         bounds=[-225., 225.],
                                         targets=[[FAMILY, list(pair), 1.]]))
    return point


def costs(residual):
    native, physical = residual[:417], residual[417:]
    return dict(cost=float(residual @ residual / 2), native_cost=float(native @ native / 2),
                physical_cost=float(physical @ physical / 2))


def physical_residuals(rows):
    invalid = [r for r in rows if r["status"] != "Available"
               or not math.isfinite(r.get("predicted_Hc", math.nan)) or r["predicted_Hc"] <= 0]
    if invalid:
        raise ValueError(f"Unavailable physical Hc rows: {invalid}")
    return study.residuals(rows, ("Hc",))


class Objective:
    def __init__(self, point):
        self.point = point
        self.spec = study.ROUTE.bind(point)
        self.physical = study.Physical(self.spec, point)
        self.ledger, self.observations, self.weights = study.fit_rows(self.spec)
        self.native_chart = self.spec.coordinates()
        self.observed = np.array([float(r["observed"]) for r in self.ledger])
        self.log = np.array([r["residual_form"] == "log_ratio" for r in self.ledger])
        self.scales = np.array([o.scale for o in self.observations])
        self.origin, self.scale, lo, hi = np.array([
            [q["origin"], q["scale"], *q["bounds"]] for q in point["coordinates"]
        ]).T
        self.bounds = ((lo - self.origin) / self.scale, (hi - self.origin) / self.scale)
        if (int(self.log.sum()), len(self.log)) != (196, 417):
            raise ValueError("Unexpected #463 native residual inventory")
        self.last = None

    def physical_rows(self, u):
        mapping = study.apply_coordinates(self.point, self.origin + self.scale * u)
        return list(self.physical.rows(study.model(mapping, self.spec.thermal)))

    def physical_r(self, u):
        return physical_residuals(self.physical_rows(u))

    def weighted_native(self, predictions):
        if not np.all(np.isfinite(predictions)) or np.any(predictions[self.log] <= 0):
            raise ValueError("Unavailable native prediction or nonpositive log-ratio input")
        residual = (predictions - self.observed) / self.scales
        residual[self.log] = np.log(predictions[self.log] / self.observed[self.log])
        return residual * self.weights

    def evaluate(self, u):
        if self.last is None or not np.array_equal(u, self.last[0]):
            native = study.reg.differentiate(self.spec.parameters, self.native_chart, self.observations,
                                             optimizer=u, thermochemistry=self.spec.thermal)
            unavailable = [(row["identity"], status.name)
                           for row, status in zip(self.ledger, native.statuses, strict=True)
                           if status.name != "Available"]
            if unavailable:
                raise ValueError(f"Unavailable native rows: {unavailable}; {native.first_numerical_failure}")
            rr = self.weighted_native(np.asarray(native.predictions))
            jac = np.asarray(native.residual_optimizer_gradient).reshape(len(rr), len(u))
            self.last = (u.copy(), np.r_[rr, self.physical_r(u)], jac * self.weights[:, None])
        return self.last[1]

    def jac(self, u):
        residual = self.evaluate(u)
        physical = approx_derivative(self.physical_r, u, method="2-point", abs_step=2e-4,
                                     bounds=self.bounds, f0=residual[len(self.ledger):])
        return np.vstack((self.last[2], physical))

    def endpoint(self, u):
        point = deepcopy(self.point)
        values = self.origin + self.scale * u
        point["parameters"] = study.apply_coordinates(self.point, values)
        for coordinate, value in zip(point["coordinates"], values, strict=True):
            coordinate["origin"] = float(value)
        return point


def replay(point, objective):
    spec = study.ROUTE.bind(point)
    ledger, observations, weights = study.fit_rows(spec)
    native = []
    for row, obs, weight in zip(ledger, observations, weights, strict=True):
        result = study.reg.predict(spec.model, obs)
        native.append(dict(identity=row["identity"], kind=row["kind"], group=row["group"],
                           unit=row["unit"], observed=float(row["observed"]), weight=float(row["weight"]),
                           prediction=result.value, status=result.status.name,
                           tolerance_met=result.requested_tolerance_met, message=result.message,
                           equilibrium_residual=result.convergence.residual if result.convergence else None,
                           weighted_residual=result.residual * weight if result.residual is not None else None))
    physical = list(objective.physical.rows(spec.model))
    record = dict(engine=engine(), endpoint_fingerprint=fit.fingerprint(point),
                  native=native, physical=physical, objective_rows=dict(native=len(native), physical=len(physical)))
    if not all(r["status"] == "Available" and r["tolerance_met"]
               and r["weighted_residual"] is not None and math.isfinite(r["weighted_residual"])
               for r in native):
        return record
    try:
        residual = np.r_[[r["weighted_residual"] for r in native], physical_residuals(physical)]
    except ValueError:
        return record
    record.update(costs(residual))
    return record


def bound_rows(point, mask):
    rows = []
    for q, active in zip(point["coordinates"], mask, strict=True):
        lo, hi = q["bounds"]
        v = q["origin"]
        decimals = 2 if "slope" in q["identity"] or "energy_over_k" in q["identity"] else 4
        pin = int(active) or (-1 if round(v, decimals) == round(lo, decimals)
                              else 1 if round(v, decimals) == round(hi, decimals) else 0)
        rows.append(dict(identity=q["identity"], value=v, lower=lo, upper=hi,
                         lower_distance=v-lo, upper_distance=hi-v, active_mask=int(active), pin=pin))
    return rows


def gradients(jac, residual, mask, u, bounds):
    gradient = jac.T @ residual
    mask = np.asarray(mask)
    projected = np.where(((mask < 0) & (gradient > 0)) | ((mask > 0) & (gradient < 0)), 0., gradient)
    lo, hi = bounds
    distance = np.where(gradient < 0, hi-u, np.where(gradient > 0, u-lo, 1.))
    return dict(gradient=gradient.tolist(), projected_gradient=projected.tolist(),
                reflective_gradient_inf=float(np.linalg.norm(gradient*distance, ord=np.inf)),
                projected_gradient_inf=float(np.linalg.norm(projected, ord=np.inf)),
                optimizer_jacobian_singular_values=np.linalg.svd(jac, compute_uv=False).tolist())


def start_values(point, arm, index):
    values = {q["identity"]: q["origin"] for q in point["coordinates"]}
    if arm == BASE:
        return np.array(list(values.values()))
    if arm != "S2-T-both":
        values[slope_id(PAIRS[ARMS[arm][0]])] = (0., -112.5, 112.5)[index]
    elif index:
        source = RESULTS / tuple(ARMS)[index - 1] / "point.json.gz"
        if source.exists():
            values.update({q["identity"]: q["origin"] for q in fit.read(source)["coordinates"]})
        else:
            values.update({slope_id(pair): s for pair, s in zip(PAIRS, (112.5, -112.5), strict=True)})
            if index == 2:
                values.update({slope_id(pair): -values[slope_id(pair)] for pair in PAIRS})
    return np.array(list(values.values()))


def persist_fit(folder, point, objective, receipt, fit_residual):
    fit.save(folder / "point.json.gz", point)
    fit.save(folder / "fit.json", dict(receipt, replay_passed=False, replay_pending=True))
    replayed = replay(point, objective)
    fit.save(folder / "fit-replay.json.gz", replayed)
    receipt["replay"] = {k: replayed[k] for k in ("cost", "native_cost", "physical_cost") if k in replayed}
    if receipt["replay"]:
        error = abs(replayed["cost"] / receipt["cost"] - 1)
        replayed_residual = np.r_[[r["weighted_residual"] for r in replayed["native"]],
                                  physical_residuals(replayed["physical"])]
        receipt.update(replay_relative_error=error, replay_passed=bool(error <= REPLAY_TOL),
                       replay_max_abs_weighted_residual_delta=float(
                           np.max(np.abs(replayed_residual-fit_residual))))
    else:
        receipt.update(replay_relative_error=None, replay_passed=False)
    fit.save(folder / "fit.json", receipt)


def run_start(arm, index, *, pilot=False):
    base, historical = baseline()
    point = arm_point(base, arm)
    folder = SCRATCH / arm / ("pilot" if pilot else str(index))
    starting_values = start_values(point, arm, index)
    if not pilot:
        for earlier in range(index):
            if np.array_equal(starting_values, start_values(point, arm, earlier)):
                fit.save(folder / "fit.json", dict(
                    engine=engine(), start=index, starting_values=starting_values.tolist(),
                    deduplicated_against=earlier, replay_passed=False,
                ))
                return
    objective = Objective(point)
    start = (starting_values - objective.origin) / objective.scale
    history = []
    started = monotonic()

    def evaluate(u):
        try:
            residual = objective.evaluate(u)
        except (RuntimeError, ValueError) as error:
            fit.save(folder / "failure.json", dict(optimizer=u.tolist(), error=str(error)))
            raise
        history.append(dict(optimizer=u.tolist(), **costs(residual), elapsed_s=monotonic()-started))
        fit.save(folder / "history.json.gz", history)
        print(arm, index, len(history), history[-1]["cost"], flush=True)
        return residual

    if arm == BASE or pilot:
        rr = evaluate(start)
        jac = objective.jac(start)
        if pilot:
            fit.save(folder / "timing.json", dict(engine=engine(), seconds=monotonic()-started))
            return
        fit_residual = rr
        point = base
        mask = historical["active_bounds"]
        receipt = dict(cost=historical["cost"], differentiated=costs(rr), fixed=True,
                       reference_fits={label: {k: item[k] for k in ("cost", "evaluations", "optimality", "status")}
                                       for label in ("A", "B")
                                       for item in [fit.read(study.HERE / f"S2-{label}-fit.json")]},
                       **gradients(jac, rr, mask, start, objective.bounds))
        folder = RESULTS / arm
    else:
        result = least_squares(evaluate, start, jac=objective.jac, bounds=objective.bounds,
                               max_nfev=75, ftol=1e-9, xtol=1e-8, gtol=1e-7, x_scale="jac")
        fit_residual = result.fun
        point = objective.endpoint(result.x)
        mask = result.active_mask
        receipt = dict(cost=float(result.cost), status=int(result.status), message=result.message,
                       evaluations=result.nfev, jacobian_evaluations=result.njev,
                       optimality=float(result.optimality),
                       **gradients(result.jac, result.fun, mask, result.x, objective.bounds))
    receipt.update(engine=engine(), start=index, starting_values=starting_values.tolist(),
                   duration_s=monotonic()-started, bounds=bound_rows(point, mask),
                   endpoint_fingerprint=fit.fingerprint(point))
    persist_fit(folder, point, objective, receipt, fit_residual)


def choose_start(receipts):
    passed = [r for r in receipts if r.get("replay_passed")]
    if not passed:
        return None, []
    best = min(r["replay"]["cost"] for r in passed)
    tied = [r for r in passed if (r["replay"]["cost"]-best)/best <= TIE_TOL]
    return min(tied, key=lambda r: (r["status"] <= 0, r["evaluations"], r["start"])), tied


def select(arm):
    folder = RESULTS / arm
    runs = []
    for i in range(3):
        path = SCRATCH / arm / str(i) / "fit.json"
        if path.is_file():
            runs.append(fit.read(path))
        else:
            failure = path.with_name("failure.json")
            runs.append(dict(start=i, replay_passed=False,
                             failure=fit.read(failure) if failure.is_file() else "No completed fit receipt"))
    selected, tied = choose_start(runs)
    spread = {}
    if tied:
        for group in zip(*(r["bounds"] for r in tied), strict=True):
            values = [row["value"] for row in group]
            spread[group[0]["identity"]] = dict(minimum=min(values), maximum=max(values))
    fit.save(folder / "multistart.json.gz", dict(engine=engine(), runs=runs,
             selected=selected["start"] if selected else None, tied=[r["start"] for r in tied],
             tied_coordinate_spread=spread))
    if not selected:
        raise RuntimeError(
            f"No qualifying start for {arm}; failed-start evidence retained in {folder / 'multistart.json.gz'}"
        )
    source = SCRATCH / arm / str(selected["start"])
    for name in ("point.json.gz", "fit-replay.json.gz", "fit.json"):
        fit.save(folder / name, fit.read(source / name))


PRESSURE_GATES = ("Hilliard", "Jou", "absorber", "Dugas", "stripper")
COHORT_COUNTS = dict(zip(
    (*PRESSURE_GATES, "Dugas 40 C", "Dugas 60 C", "historical common", "Wong Hc", "N2O Hc", "MEAHCl"),
    (30, 17, 23, 12, 87, 1, 1, 363, 29, 23, 105), strict=True,
))
RICH_DUGAS = {
    "Dugas 40 C": ("Dugas2011:7 m MEA row 4", 313.15, 4216.),
    "Dugas 60 C": ("Dugas2011:7 m MEA row 8", 333.15, 16157.),
}


@cache
def assessor():
    # The retained standalone script imports its own sibling as "study".
    with patch.dict(sys.modules, {"study": study}):
        return import_module(f"{STUDY}.assess")


def assess_endpoint(folder):
    point = fit.read(folder / "point.json.gz")
    spec = study.ROUTE.bind(point)
    physical = study.Physical(spec, point)
    records = dict(engine=engine(), endpoint_fingerprint=fit.fingerprint(point))
    for name, rows in (
        ("pressure", assessor().pressure_rows(spec)),
        ("physical", physical.rows(spec.model)),
        ("salt", assessor().salt_pressure(point, physical.masses[study.WATER])),
    ):
        records[name] = list(rows)
        fit.save(folder / "assessment.json.gz", records)
    fixed = []
    for t, alpha in product((303.15, 313.15, 323.15), (.15, .30, .45, .60, .75, .90, 1.05)):
        md = dict(dataset="fixed P", identity=f"{t}/{alpha}", T_K=t, wt=.30, alpha=alpha, P_Pa=1e6)
        bubble = study.low.make_bubble_problem(
            physical.template, t, study.feed(physical.masses, .30, alpha), 1e6)
        fixed.append((md, study.low.make_liquid_problem(bubble, 1e6)))
    physical.wong = fixed
    records["fixed_pressure_henry"] = list(physical.rows(spec.model, n2o=False))
    fit.save(folder / "assessment.json.gz", records)


def assessment(arm):
    folder = RESULTS / arm
    assess_endpoint(folder)
    if arm in ARMS:
        receipt = fit.read(folder / "multistart.json.gz")
        for start in receipt["tied"]:
            if start != receipt["selected"]:
                assess_endpoint(SCRATCH / arm / str(start))


def screen(arm):
    folder = RESULTS / arm
    point = fit.read(folder / "point.json.gz")
    spec = study.ROUTE.bind(point)
    record = dict(engine=engine(), endpoint_fingerprint=fit.fingerprint(point), rows=[])
    for w, t, a in product((.25, .30, .35), (303.15, 313.15, 333.15, 353.15, 373.15, 393.15),
                           (.05, .15, .25, .35, .45, .50, .60)):
        row = phase.native_search(study.ROUTE, spec, dict(key=f"{w}/{t}/{a}", wt=w, T=t, a=a, c=1.05),
                                  conditions=True)
        search = row["search"]
        disposition = ("descent" if phase.search_descent(search)
                       else "no_descent" if search.get("completed") and search.get("no_descent_in_trial_set")
                       else "undecided")
        record["rows"].append(dict(wt=w, T_K=t, alpha=a, disposition=disposition, **row))
        fit.save(folder / "screen-tpd.json.gz", record)
    print(arm, summary_tpd(record), flush=True)


def summary_tpd(record):
    rows = record["rows"]
    statuses = Counter(row["disposition"] for row in rows)
    minima = [r["search"]["raw_minimum"] for r in rows
              if isinstance(r["search"].get("raw_minimum"), (int, float))]
    return dict(states=len(rows), descents=statuses["descent"], undecided=statuses["undecided"],
                no_descent=statuses["no_descent"], minimum_raw_tpd_rt=min(minima, default=None))


def available(row, field="predicted"):
    value = row.get(field)
    return (row["status"] == "Available" and row.get("tolerance_met", True)
            and isinstance(value, (int, float)) and math.isfinite(value) and value > 0)


def score(rows, obs="observed", pred="predicted"):
    valid = [r for r in rows if available(r, pred)]
    pairs = [(r[obs], r[pred]) for r in valid]
    stats = study.low.score_series(pairs)
    return dict(stats, requested=len(rows), status_counts=dict(Counter(r["status"] for r in rows)),
                log10_rmse=math.sqrt(np.mean([math.log10(p/o)**2 for o, p in pairs])) if pairs else None,
                aard_display=round(stats["aard_pct"], 1) if pairs else None,
                bias_display=round(stats["signed_bias_pct"], 1) if pairs else None)


@cache
def historical_common():
    hist = [study.read_csv(study.HERE / f"{arm}-pressure.csv")
            for arm in ("P0", "PAS-prime", "S1", "S2")]
    common = set.intersection(*[{r["identity"] for r in rows
                                 if r["cohort"] == "All VLE" and r["status"] == "Available"}
                                for rows in hist])
    if len(common) != 363:
        raise ValueError("Historical common pressure cohort changed")
    return common


def pressure_cohorts(records, canonical_keys):
    pressure = records["pressure"]
    canonical = [r for r in pressure if r["cohort"] == "All VLE"]
    cohorts = {k: [r for r in pressure if r["cohort"] == k] for k in PRESSURE_GATES}
    for name, (identity, temperature, observed) in RICH_DUGAS.items():
        row, = [r for r in cohorts["Dugas"] if r["identity"] == identity]
        if (row["T_K"], row["alpha"], row["observed"]) != (temperature, .496, observed):
            raise ValueError(f"Unexpected rich Dugas source identity: {row}")
        cohorts[name] = [row]
    cohorts["historical common"] = [r for r in canonical if r["identity"] in historical_common()]
    matched = [r for r in canonical if r["identity"] in canonical_keys]
    cohorts.update({"canonical matched": matched,
                    "Jou canonical": [r for r in matched if r["source"] == "Jou1995"],
                    "Aronu": [r for r in matched if r["source"] == "Aronu2011"]})
    return cohorts


def row_basis(row):
    return tuple(row.get(k) for k in ("identity", "source", "loading_rule", "T_K", "wt", "alpha",
                                       "molality", "observed", "observed_Hc"))


def secants(rows):
    trends = {}
    for t in sorted({r["T_K"] for r in rows}):
        group = sorted((r for r in rows if r["T_K"] == t), key=lambda r: r["alpha"])
        first, last = group[0], group[-1]
        if all(available(r, "predicted_Hc") for r in group):
            trends[t] = (last["predicted_Hc"]-first["predicted_Hc"])/(last["alpha"]-first["alpha"])
        else:
            trends[t] = None
    return trends


def native_summaries(replayed):
    groups = dict(
        speciation={"mole_fraction", "amount_ratio"},
        density={"phase_density"},
        Cp={"equilibrium_isobaric_heat_capacity"},
    )
    result = {}
    for k, kinds in groups.items():
        rows = [r for r in replayed["native"] if r["kind"] in kinds]
        valid = [r for r in rows if r["tolerance_met"] and r["status"] == "Available"]
        residual = np.array([r["weighted_residual"] for r in valid])
        result[k] = dict(requested=len(rows), available=len(valid),
                         weighted_rmse=float(np.sqrt(np.mean(residual**2))) if len(residual) else None,
                         half_squared_norm=float(residual @ residual / 2),
                         max_weighted_absolute_residual=float(np.max(np.abs(residual))) if len(residual) else None)
    return result


def admit_new_canonical_rows(rows, baseline_keys, jou_diagnostics):
    diagnoses = {r["identity"]: r for r in jou_diagnostics}
    ledger, admitted, pending, rejected = [], [], [], []
    for row in rows:
        identity = row["identity"]
        if identity in baseline_keys or not available(row):
            ledger.append(row)
            continue
        diagnosis = diagnoses.get(identity, {})
        if diagnosis.get("classification") == "resolved_vapor_bubble":
            admitted.append(identity)
            ledger.append(row)
        elif diagnosis.get("resolved"):
            rejected.append(identity)
            ledger.append(dict(row, status="PhaseDiagnosisRefused"))
        else:
            pending.append(identity)
            ledger.append(dict(row, status="PendingPhaseDiagnosis"))
    return ledger, dict(canonical_new=sorted(admitted), canonical_new_rejected=sorted(rejected),
                        canonical_new_pending=sorted(pending))



def metrics(folder, baseline_records):
    records = fit.read(folder / "assessment.json.gz")
    base_canonical = [r for r in baseline_records["pressure"] if r["cohort"] == "All VLE"]
    base_keys = {r["identity"] for r in base_canonical if available(r)}
    base_cohorts = pressure_cohorts(baseline_records, base_keys)
    cohorts = pressure_cohorts(records, base_keys)
    for name, selector in {
        "Wong Hc": lambda r: r["dataset"] == "Wong",
        "N2O Hc": lambda r: r["dataset"] == "N2O",
    }.items():
        cohorts[name] = [r for r in records["physical"] if selector(r)]
        base_cohorts[name] = [r for r in baseline_records["physical"] if selector(r)]
    cohorts["MEAHCl"] = [r for r in records["salt"] if r["molality"] > 0]
    base_cohorts["MEAHCl"] = [r for r in baseline_records["salt"] if r["molality"] > 0]
    for name, rows in cohorts.items():
        if (len(rows) != COHORT_COUNTS.get(name, len(base_cohorts[name]))
                or list(map(row_basis, rows)) != list(map(row_basis, base_cohorts[name]))):
            raise ValueError(f"Changed source denominator or row basis: {name}")
    stats = {name: score(rows, "observed_Hc", "predicted_Hc") if name.endswith(" Hc") else score(rows)
             for name, rows in cohorts.items()}
    for name in RICH_DUGAS:
        row, = cohorts[name]
        stats[name].update(observed_pa=row["observed"], predicted_pa=row["predicted"] if available(row) else None)
    canonical = [r for r in records["pressure"] if r["cohort"] == "All VLE"]
    if len(canonical) != 441 or list(map(row_basis, canonical)) != list(map(row_basis, base_canonical)):
        raise ValueError("Changed canonical pressure inventory")
    diagnostics = [fit.read(path)["summary"] for path in sorted((folder / "jou").glob("*.json.gz"))]
    admitted, new_rows = admit_new_canonical_rows(canonical, base_keys, diagnostics)
    available_keys = {r["identity"] for r in admitted if available(r)}
    replayed = fit.read(folder / "fit-replay.json.gz")
    water = [r for r in records["salt"] if r["molality"] == 0]
    if len(water) != 5:
        raise ValueError("Changed water-only salt control inventory")
    return dict(cohorts=stats, canonical_inventory_central=score(canonical), canonical_inventory=score(admitted),
                canonical_loss=sorted(base_keys-available_keys), **new_rows,
                measured_wong_secants=secants(cohorts["Wong Hc"]),
                fixed_pressure_wong_secants=secants(records["fixed_pressure_henry"]),
                wong_concentration=score(cohorts["Wong Hc"], "observed_c", "predicted_c"),
                n2o_hx=score(cohorts["N2O Hc"], "observed_Hx", "predicted_Hx"),
                pure_water_salt_control=score(water), native_residual_summaries=native_summaries(replayed))


def effective_values(bounds):
    params = {r["identity"]: r["value"] for r in bounds}
    values = []
    for pair, lo, hi in zip(PAIRS, (-.5, 0.), (.5, 1.), strict=True):
        identity = study.pair_id(pair)
        temperatures = (293.15, 393.15)
        slope = params.get(slope_id(pair), 0.)
        kij = [params[identity] + slope*(1/t-1/slopes.PIVOT) for t in temperatures]
        values.append(dict(identity=identity, temperatures_K=temperatures, kij=kij, interval=(lo, hi),
                           passed=all(lo <= k <= hi and 1-k > 0 for k in kij)))
    return values


def pins(receipt):
    return {r["identity"] for r in receipt["bounds"] if r["pin"]}


def dominance(receipt, candidate, reference, baseline_cost):
    cohort_gates = {}
    improvements = []
    for name, base in reference["cohorts"].items():
        current = candidate["cohorts"][name]
        complete = base["n"] == base["requested"] == current["n"] == current["requested"]
        cohort_gates[name] = dict(complete=complete, aard=bool(
            complete and current["aard_display"] <= base["aard_display"]))
        if name.endswith(" Hc"):
            cohort_gates[name]["abs_bias"] = bool(
                complete and abs(current["bias_display"]) <= abs(base["bias_display"]))
        if name in PRESSURE_GATES and complete and current["aard_display"] < base["aard_display"]:
            improvements.append(name)
    active = pins(receipt)
    replayed = receipt["replay"]
    criteria = dict(
        replay_469=receipt["replay_passed"],
        cost_at_or_below_baseline=replayed.get("cost", math.inf) <= baseline_cost*(1+TIE_TOL),
        releases_at_least_one_baseline_pin=bool(OLD_PINS-active),
        no_new_pin=not (active-OLD_PINS),
        effective_kij_in_range=all(q["passed"] for q in effective_values(receipt["bounds"])),
        all_cohorts_match_or_improve=all(all(gates.values()) for gates in cohort_gates.values()),
        baseline_canonical_coverage=not candidate["canonical_loss"],
        at_least_one_named_vle_improvement=bool(improvements),
        positive_wong_secants=(len(candidate["measured_wong_secants"]) == 3
                               and all(v is not None and v > 0 for v in candidate["measured_wong_secants"].values())),
        five_water_controls_available=candidate["pure_water_salt_control"]["n"] == 5,
    )
    return dict(criteria=criteria, cohort_gates=cohort_gates, improved_named_vle=improvements,
                released=sorted(OLD_PINS-active), retained=sorted(OLD_PINS & active),
                new_pins=sorted(active-OLD_PINS))


def displayed_metrics(record):
    return {name: (r["aard_display"], r["bias_display"], r["n"])
            for name, r in record["cohorts"].items()}


def verify_selected(arm, folder, receipt, runs):
    selected = runs.get("selected")
    if selected is None:
        raise ValueError(f"{arm}: multistart.json.gz has no selected start")
    matched = [r for r in runs.get("runs", ()) if r.get("start") == selected]
    if len(matched) != 1 or not matched[0].get("replay_passed"):
        raise ValueError(f"{arm}: selected start {selected} missing or failed replay in multistart.json.gz")
    expected_fp = matched[0].get("endpoint_fingerprint")
    if receipt.get("start") != selected or receipt.get("endpoint_fingerprint") != expected_fp:
        raise ValueError(f"{arm}: fit.json does not match selected start {selected} ({expected_fp})")
    if fit.fingerprint(fit.read(folder / "point.json.gz")) != expected_fp:
        raise ValueError(f"{arm}: point.json.gz fingerprint does not match selected start {selected}")
    if fit.read(folder / "assessment.json.gz").get("endpoint_fingerprint") != expected_fp:
        raise ValueError(f"{arm}: assessment.json.gz fingerprint does not match selected start {selected}")


def comparison():
    reference_records = fit.read(RESULTS / BASE / "assessment.json.gz")
    reference = metrics(RESULTS / BASE, reference_records)
    baseline_receipt = fit.read(RESULTS / BASE / "fit.json")
    if pins(baseline_receipt) != OLD_PINS or not baseline_receipt["replay_passed"]:
        raise ValueError("Unexpected same-wheel S2-B fit replay or pins")
    baseline_cost = baseline_receipt["replay"]["cost"]
    tables, decisions, all_bounds, csv_rows = {}, {}, [], []
    for arm in (BASE, *ARMS):
        folder = RESULTS / arm
        receipt = fit.read(folder / "fit.json")
        runs = fit.read(folder / "multistart.json.gz") if arm in ARMS else None
        if arm in ARMS:
            verify_selected(arm, folder, receipt, runs)
        arm_metrics = metrics(folder, reference_records)
        tpd = summary_tpd(fit.read(folder / "screen-tpd.json.gz"))
        decision = dominance(receipt, arm_metrics, reference, baseline_cost)
        decision["criteria"]["screening_tpd"] = tpd["states"] == tpd["no_descent"] == 126
        disagreement = []
        if arm in ARMS:
            for idx in runs["tied"]:
                if idx == runs["selected"]:
                    continue
                start_folder = SCRATCH / arm / str(idx)
                alternate = metrics(start_folder, reference_records)
                other_receipt = fit.read(start_folder / "fit.json")
                other_decision = dominance(other_receipt, alternate, reference, baseline_cost)
                changed = [k for k, gate in other_decision["criteria"].items()
                           if decision["criteria"][k] != gate]
                selected_metrics = displayed_metrics(arm_metrics)
                changed_scores = [k for k, value in displayed_metrics(alternate).items()
                                  if selected_metrics[k] != value]
                if changed or changed_scores or other_decision["released"] != decision["released"]:
                    disagreement.append(dict(start=idx, changed_gates=changed, changed_scores=changed_scores,
                                             released=other_decision["released"]))
        decision["criteria"]["cost_tied_endpoints_agree"] = not disagreement
        decision["cost_tied_disagreement"] = disagreement
        decision["early_dominance"] = all(decision["criteria"].values()) if arm in ARMS else None
        diagnostics = sorted((folder / "jou").glob("*.json.gz"))
        decision["jou"] = [fit.read(path)["summary"] for path in diagnostics]
        decision["criteria"]["jou_six_resolved"] = (
            len(diagnostics) == 6 and all(r["resolved"] for r in decision["jou"])
            if diagnostics else None
        )
        decision["eligible_for_full_qualification"] = (
            decision["early_dominance"] and decision["criteria"]["jou_six_resolved"] if arm in ARMS else None
        )
        decision["tpd"] = tpd
        decisions[arm] = decision
        all_bounds.extend(dict(arm=arm, **row) for row in receipt["bounds"])
        tables[arm] = dict(engine=engine(), endpoint_fingerprint=receipt["endpoint_fingerprint"],
                           objective=receipt["replay"], effective_kij=effective_values(receipt["bounds"]),
                           **arm_metrics)
        for name, stat in arm_metrics["cohorts"].items():
            csv_rows.append(dict(arm=arm, cohort=name, requested=stat["requested"], n=stat["n"],
                                 aard_pct=stat["aard_display"], signed_bias_pct=stat["bias_display"],
                                 log10_rmse=stat["log10_rmse"], observed_pa=stat.get("observed_pa"),
                                 predicted_pa=stat.get("predicted_pa")))
    eligible = [arm for arm in ARMS if decisions[arm]["eligible_for_full_qualification"]]
    eligible.sort(key=lambda arm: (len(ARMS[arm]), tables[arm]["objective"]["cost"]))
    before_tpd = [arm for arm in ARMS if all(
        passed for gate, passed in decisions[arm]["criteria"].items()
        if gate not in {"screening_tpd", "jou_six_resolved"}
    )]
    diagnostic_arms = before_tpd or [min(ARMS, key=lambda arm: tables[arm]["objective"]["cost"])]
    defining_inputs = (
        study.HERE / "S2-B-point.json.gz", study.HERE / "S2-B-fit.json",
        study.LOADING / "objective-residuals.csv", study.LOADING / "pressure-scales.csv",
        study.LOADING / "pressure.csv", study.WONG, study.N2O, assessor().SALT,
    )
    fit.save(RESULTS / "comparison.json", dict(
        engine=engine(), baseline_endpoint_fingerprint=BASE_FINGERPRINT, arms=tables,
        inputs_sha256={str(path.relative_to(ROOT)): digest(path) for path in defining_inputs},
    ))
    fit.save(RESULTS / "strict-dominance.json", dict(engine=engine(), arms=decisions,
             eligible_for_full_qualification=eligible, jou_diagnostic_arms=diagnostic_arms))
    for name, rows in (("comparison.csv", csv_rows), ("active-bounds.csv", all_bounds)):
        with (RESULTS / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

def rejected_bubble(candidates):
    """Return direct evidence of instability on an otherwise closed vapor branch."""
    for candidate in candidates:
        if (not candidate or candidate.get("accepted") is not False
                or not candidate["closure"] or not candidate["vapor_connection"]["connected"]
                or not candidate["tpd"]["completed"]):
            continue
        descents = [r for r in candidate["tpd"]["trials"] if r["descent"] and r["tpd_rt"] is not None
                    and r["tpd_rt"] < 0]
        if descents:
            witness = min(descents, key=lambda row: row["tpd_rt"])
            return dict(pressure_pa=candidate["pressure_pa"], residual=candidate["residual"],
                        minimum_dP_drho=candidate["vapor_connection"]["minimum_dP_drho"],
                        tpd_rt=witness["tpd_rt"], trial_phase=witness["phase"])
    return None



def jou_diagnostic(arm, index):
    if index is None:
        raise ValueError("Run each Jou diagnostic row with its own timeout using --case")
    packet = import_module("analyses.paper2.packet-and-salting-out.packet_schema")
    jou = import_module("analyses.paper2.packet-and-salting-out.diagnose_jou")
    directory = RESULTS / arm
    point = fit.read(directory / "point.json.gz")
    baseline()
    signed = fit.read(jou.HERE / "baseline_inputs.json")
    historical_path = jou.HERE / "jou_diagnostics.json.gz"
    if digest(historical_path) != signed[str(historical_path.relative_to(ROOT))]:
        raise ValueError("Historical Jou ledger hash mismatch")
    historical = fit.read(historical_path)
    if (historical["S2_selected"], historical["wheel_sha256"], historical["engine_commit"]) != (
        "B", packet.WHEEL["sha256"], packet.WHEEL["commit"]
    ):
        raise ValueError("Historical Jou ledger originates from a different endpoint or wheel")
    history_path = study.HERE / "S2-pressure-continuation.csv"
    history_key = str(history_path.relative_to(ROOT))
    if digest(history_path) != signed[history_key] or digest(history_path) != historical["continuation_input_sha256"][history_key]:
        raise ValueError("Historical Jou continuation hash mismatch")
    histories = defaultdict(list)
    for row in study.read_csv(history_path):
        histories[row["identity"]].append(row)
    cases = [row for row in historical["rows"] if row["arm"] == "S2"]
    if len(cases) != 6 or len({r["identity"] for r in cases}) != 6:
        raise ValueError("Historical Jou census must bind six distinct S2 rows")
    source_table = [r for r in study.read_csv(jou.HERE / "jou_diagnostics.csv") if r["arm"] == "S2"]
    if [(r["identity"], float(r["temperature_K"]), float(r["loading_mol_per_mol"])) for r in source_table] != [
        (r["identity"], r["temperature_K"], r["alpha"]) for r in cases
    ]:
        raise ValueError("Historical Jou CSV and detailed ledger disagree on source rows")
    source = cases[index]
    spec = study.ROUTE.bind(point)
    fitted, inventory, templates = study.pressure_input(spec)
    binding = (spec, next(iter(fitted.values())), inventory, templates, histories)
    with patch.object(jou, "arm_inputs", return_value=binding):
        result = jou.diagnose((arm, source["original"]))
    outcome = result["outcome"]
    classification = outcome["classification"]
    rejected = rejected_bubble(result["target_bubble_candidates"]) if classification == "undecided" else None
    if rejected is not None:
        # A completed search can reject a closed target before the loading fold.
        # Test the lower-Gibbs dense alternative at that exact bubble pressure.
        probe, _, _ = jou.fixed_pressure(spec, spec.problems[result["identity"]], rejected["pressure_pa"], None)
        split = next((r for r in probe["attempts"] if r.get("closure") and r.get("distinct")
                      and not r["vapor_connection"]["connected"]
                      and r["delta_g_rt_mol"] > r["delta_g_uncertainty_rt_mol"]), None)
        result["matched_rejected_bubble_pressure_probe"] = probe
        if split:
            classification = "unstable_vapor_bubble"
            rejected.update(split_residual=split["residual"], delta_g_rt_mol=split["delta_g_rt_mol"],
                            delta_g_uncertainty_rt_mol=split["delta_g_uncertainty_rt_mol"])
    boundary = (result["branch_end"] or {}).get("boundary")
    old_boundary = (source["branch_end"] or {}).get("boundary")
    if result["feed_mol"] != source["feed_mol"]:
        raise ValueError("Canonical Jou feed changed")
    shared_pressure = result["historical_last_admitted_pa"]
    probes = [p for p in result["fixed_pressure"] if p["pressure_pa"] == shared_pressure]
    old_probes = [p for p in source["fixed_pressure"] if p["pressure_pa"] == shared_pressure]
    near = result["near_boundary"]
    resolved = (classification in {"resolved_vapor_bubble", "unstable_vapor_bubble"} or
                (classification in {"LoadingFold", "VaporKindRefused"}
                 and near["tolerance_met"] and near["vapor_connection"]["connected"]
                 and boundary is not None))
    summary = dict(
        resolved=resolved, identity=result["identity"], T_K=result["temperature_K"], alpha=result["alpha"],
        classification=classification, historical_classification=source["outcome"]["classification"],
        dense_split=outcome["dense_split"], bubble_pa=outcome["bubble_pa"],
        branch_limit_pa=boundary["pressure_pa"] if boundary else None,
        historical_branch_limit_pa=old_boundary["pressure_pa"] if old_boundary else None,
        co2_feed_bracket=boundary["feed_bracket_co2_mol"] if boundary else None,
        near_boundary_residual=near["residual"],
        shared_probe_pa=shared_pressure,
        current_probe_tpd_rt=probes[0].get("witness_tpd_rt") if probes else None,
        historical_probe_tpd_rt=old_probes[0].get("witness_tpd_rt") if old_probes else None,
    )
    if rejected is not None:
        summary.update(continuation_classification=outcome["classification"], rejected_bubble=rejected)
    fit.save(directory / "jou" / f"{index}.json.gz", dict(
        engine=engine(), endpoint_fingerprint=fit.fingerprint(point), historical_wheel=packet.WHEEL,
        historical_point_fingerprint=BASE_FINGERPRINT, historical_history_sha256=signed[history_key],
        historical_diagnostic_sha256=signed[str(historical_path.relative_to(ROOT))],
        summary=summary, diagnostic=result,
    ))

def verify_coordinate_derivatives():
    point = arm_point(baseline()[0], "S2-T-both")
    objective = Objective(point)
    zero = np.zeros(16)
    indices = [next(i for i, row in enumerate(objective.ledger) if row["group"] == group)
               for group in ("absorber", "stripper", "loaded density", "Cp")]
    observations = [objective.observations[i] for i in indices]
    native = study.reg.differentiate(objective.spec.parameters, objective.native_chart, observations,
                                    optimizer=zero, thermochemistry=objective.spec.thermal)
    expected = np.asarray(native.residual_optimizer_gradient).reshape(len(indices), len(zero))
    expected *= objective.weights[indices, None]
    base_physical = objective.physical_r(zero)
    details = []
    for column, pair in enumerate(PAIRS, start=14):
        rows = []
        for h in (2e-4, 1e-4):
            delta = zero.copy()
            delta[column] = h
            native_residuals = []
            for u in (delta, -delta):
                spec = study.ROUTE.bind(objective.endpoint(u))
                predictions = [study.reg.predict(spec.model, obs) for obs in observations]
                if not all(r.status.name == "Available" and r.requested_tolerance_met for r in predictions):
                    raise ValueError("Unavailable native slope derivative reference row")
                native_residuals.append(np.asarray([r.residual for r in predictions]) * objective.weights[indices])
            numerical = (native_residuals[0] - native_residuals[1]) / (2*h)
            physical = (objective.physical_r(delta)-base_physical)/h
            rows.append(dict(step_optimizer=h, step_K=h*objective.scale[column],
                             centered_native_weighted_residual_derivative=numerical.tolist(),
                             max_native_derivative_error=float(np.max(np.abs(numerical-expected[:, column]))),
                             forward_physical_weighted_residual_derivative=physical.tolist()))
        change = np.asarray(rows[1]["forward_physical_weighted_residual_derivative"]) - rows[0][
            "forward_physical_weighted_residual_derivative"]
        details.append(dict(
            identity=slope_id(pair), native_weighted_residual_derivative=expected[:, column].tolist(),
            physical_step_halving_max_delta=float(np.max(np.abs(change))), steps=rows,
        ))
    isothermal = HERE / "results/wheel-qualification-a8a8c44f/slopes.json"
    fit.save(RESULTS / "derivatives.json", dict(
        engine=engine(), native_rows=[objective.ledger[i]["identity"] for i in indices],
        physical_rows=[r["identity"] for r, _ in (*objective.physical.n2o, *objective.physical.wong)],
        slice_0_isothermal_and_caloric_verification=dict(path=str(isothermal.relative_to(ROOT)),
                                                       sha256=digest(isothermal)),
        slopes=details,
    ))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("pilot", "fit", "select", "assess", "tpd", "compare", "jou", "derivatives"))
    parser.add_argument("arm", choices=(BASE, *ARMS), nargs="?", default=BASE)
    parser.add_argument("--start", type=int, choices=range(3), default=0)
    parser.add_argument("--case", type=int, choices=range(6))
    args = parser.parse_args()
    engine()
    if args.operation in ("fit", "pilot"):
        run_start(args.arm, args.start, pilot=args.operation == "pilot")
    elif args.operation == "select":
        select(args.arm)
    elif args.operation == "assess":
        assessment(args.arm)
    elif args.operation == "tpd":
        screen(args.arm)
    elif args.operation == "derivatives":
        verify_coordinate_derivatives()
    elif args.operation == "jou":
        jou_diagnostic(args.arm, args.case)
    else:
        comparison()


if __name__ == "__main__":
    main()

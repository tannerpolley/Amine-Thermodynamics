"""Qualify an explicit aqueous MEA endpoint under the #482 protocols."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from functools import partial
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from math import fsum, isclose, log, sqrt
from multiprocessing import get_context
import os
from pathlib import Path
import sys
from time import monotonic
import warnings

from MEA.solvent_specification import jsonable
from analyses.amines import fit, mea, phase, phase_completion, wheel
from analyses.amines.records import ROOT, read

HERE = Path(__file__).resolve().parent
PROTOTYPES = "analyses.amines.results.prototype"
stripper = import_module(f"{PROTOTYPES}.mea-stripper-gates.evaluate")
screens = import_module(f"{PROTOTYPES}.mea-stripper-gates.qualify")
study = import_module(f"{PROTOTYPES}.epcsaft-salting-out-co2-ion.study")
BASELINE_ARM = "PAS-prime-SO"
BASELINE_POINT = study.HERE / "S2-B-point.json.gz"
BASELINE_FIT = study.HERE / "S2-B-fit.json"
BASELINE_FINGERPRINT = "7337316e789ca3d5ba1c7fdbdaceda0bf5eb2e952f399afc1feb0f3727cd1bd0"
OLD_COMMIT = "38fba6d496b64f932c3235359f86fc4ffa7393cf"
OLD_WHEEL = "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
ENGINE_COMMIT = "a8a8c44fad7e0aa2cd385244a88186dd06c194d1"
ENGINE_WHEEL = "9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08"
PROTOCOLS = {"grid": 2484, "measured": 321, "census": 162, "extension": 432, "measured-completion": 321}
STOCKS = (0.25, 0.30, 0.35)
LOADINGS = tuple(i / 20 for i in range(1, 13))
PRESSURE_KEY = ("cohort", "identity", "loading_rule")
PRESSURE_COORDINATES = ("source", "T_K", "alpha", "wt", "observed")
REPLAY_RTOL = 1e-8
JOU_DIR = ROOT / "analyses/paper2/packet-and-salting-out"
JOU_CSV = JOU_DIR / "jou_diagnostics.csv"
JOU_GZIP = JOU_DIR / "jou_diagnostics.json.gz"
JOU_CASES = ((298.15, 1.170), (298.15, 1.209), (298.15, 1.247),
             (313.15, 1.097), (313.15, 1.132), (313.15, 1.180))
TEMPERATURES = tuple(round(303.15 + 10 * i, 2) for i in range(11))
R2_LIMIT = 393.15
ROW_TOLERANCE = 1e-10
MAX_GZIP_BYTES = 5 * 1024**2


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipt(path):
    return {path.resolve().relative_to(ROOT).as_posix(): digest(path)}


def engine():
    value = dict(version=study.epcsaft.__version__, commit=wheel.engine_commit(),
                 wheel_filename=wheel.locked_archive()[0].name, wheel_sha256=wheel.verify())
    if (value["version"], value["commit"], value["wheel_sha256"]) != ("0.2.2", ENGINE_COMMIT, ENGINE_WHEEL):
        raise ValueError("Qualification requires the #482 locked Engine wheel")
    return value


def endpoint(arm, path):
    point = read(path)
    if arm == BASELINE_ARM:
        verify_baseline()
        if digest(path) != digest(BASELINE_POINT) or fit.fingerprint(point) != BASELINE_FINGERPRINT:
            raise ValueError("PAS-prime-SO requires the exact #463 S2-B endpoint")
    return point


def verify_baseline():
    if (digest(BASELINE_POINT) != "51209d174d2b823d25ce7a81e9161a2106c1e979a1c988089a280de58638cedd"
            or digest(BASELINE_FIT) != "e95533cbea6d4ceb0417cbe27b90e7346b53bacbeda4941841e6f67773485565"
            or study.selected_start() != "B" or read(study.HERE / "summary.json")["S2_selected"] != "B"
            or read(BASELINE_FIT)["wheel"] != OLD_WHEEL):
        raise ValueError("S2-B provenance or #463 selection differs from the design")
    trials = {}
    for label in ("A", "B"):
        history = read(study.HERE / f"S2-{label}-trials.json")
        fit_record = read(study.HERE / f"S2-{label}-fit.json")
        if (len(history["history"]) != fit_record["evaluations"] or history["failures"]
                or not isclose(history["history"][-1]["cost"], fit_record["cost"], rel_tol=REPLAY_RTOL)
                or fit_record["wheel"] != OLD_WHEEL):
            raise ValueError(f"Retained S2-{label} trials differ from the selected-fit evidence")
        trials[label] = {k: fit_record[k] for k in ("replay_cost", "evaluations", "status", "active_bounds", "optimality")}
    return dict(selected="B", trials=trials)


def workers():
    return min(3, int(os.environ.get("AGENT_HEAVY_CORES", "3")))


def r2_refusal(temperature, cause):
    return temperature > R2_LIMIT and "R2 temperature" in (cause or "") and "393.15" in cause


def process_task(state):
    weight, temperature, alpha = state
    row = stripper.process_row(screens.spec, temperature, alpha, weight)
    if r2_refusal(temperature, row.get("cause")):
        row["status"] = "expected R2 refusal"
    return row


def process_summary(rows):
    passed = {(r["unloaded_MEA_mass_fraction"], r["T_K"], r["alpha"]): r
              for r in rows if r["status"] == "passed"}
    loading_pairs = [(passed[w, t, a], passed[w, t, b])
                     for w, t, (a, b) in product(STOCKS, TEMPERATURES, zip(LOADINGS, LOADINGS[1:]))
                     if (w, t, a) in passed and (w, t, b) in passed]
    thermal_pairs = [(passed[w, t, a], passed[w, u, a])
                     for w, a, (t, u) in product(STOCKS, LOADINGS, zip(TEMPERATURES, TEMPERATURES[1:]))
                     if (w, t, a) in passed and (w, u, a) in passed]

    def reversals(pairs, field):
        return [[(r["unloaded_MEA_mass_fraction"], r["T_K"], r["alpha"], r[field]) for r in (a, b)]
                for a, b in pairs if a[field] >= b[field]]

    counts = dict(Counter(r["status"] for r in rows))
    summary = dict(requested=len(rows), counts=counts, adjacent_loading_pairs=len(loading_pairs),
                   adjacent_temperature_pairs=len(thermal_pairs),
                   max_equilibrium_residual=max((r["residual"] for r in passed.values()), default=None),
                   loading_reversals=reversals(loading_pairs, "pCO2_Pa"),
                   temperature_reversals=reversals(thermal_pairs, "pCO2_Pa"),
                   enthalpy_reversals=reversals(thermal_pairs, "system_enthalpy_J_per_mol_MEA"))
    summary["passed"] = (len(rows) == 396 and counts == {"passed": 360, "expected R2 refusal": 36}
                         and len(passed) == 360 and all(t <= R2_LIMIT for _, t, _ in passed)
                         and summary["max_equilibrium_residual"] <= ROW_TOLERANCE
                         and (len(loading_pairs), len(thermal_pairs)) == (330, 324)
                         and not any(summary[k] for k in ("loading_reversals", "temperature_reversals",
                                                           "enthalpy_reversals")))
    return summary


def bind_worker(point, protocol):
    if protocol == "process":
        screens.spec = study.ROUTE.bind(point)
        return
    name = "grid" if protocol == "extension" else protocol.removesuffix("-completion")
    bank = phase_completion.trial_bank("mea", study.ROUTE, "measured" if name == "census" else name)
    phase._bind_search(study.ROUTE, point, bank)
    screens.route = phase_completion.route = study.ROUTE
    screens.spec = phase_completion.spec = phase._spec
    phase_completion.supplied = phase._supplied


def extension_task(state):
    row = screens.grid(state)
    if r2_refusal(row["T"], row.get("cause")):
        row["classification"] = "expected R2 refusal"
    return row


def census_task(request):
    row = screens.census(request)
    amine, water = mea.CENSUS_FEED
    return dict(row, T_K=request["temperature_K"], P_Pa=request["pressure_Pa"],
                feed_mol={study.MEA: amine, study.WATER: water, study.CO2: request["loading"] * amine})


def completion_task(prior):
    try:
        row = screens.measured_completion(prior)
    except (ValueError, RuntimeError, AssertionError) as error:
        row = {k: prior[k] for k in ("T_K", "P_Pa", "feed_mol")}
        row.update(key=prior["identity"], classification="unavailable", cause=f"{type(error).__name__}: {error}")
    if any(t["descent"] for t in row.get("native", {}).get("trials", ())):
        row["classification"] = "descent"
    return row


def with_domain_warnings(calculate, request):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", study.epcsaft.DomainWarning)
        row = calculate(request)
    row["domain_warnings"] = sorted({str(w.message) for w in caught})
    return row


def write_phase(path, record, rows):
    if path.name.endswith("-grid.json.gz"):
        chunks = {}

        def write_chunk(batch):
            chunk = path.with_name(f"{path.name.removesuffix('.json.gz')}-{len(chunks) + 1}.json.gz")
            fit.save(chunk, batch)
            if chunk.stat().st_size > MAX_GZIP_BYTES:
                chunk.unlink()
                if len(batch) == 1:
                    raise ValueError("One grid row exceeds the tracked gzip limit")
                middle = len(batch) // 2
                write_chunk(batch[:middle])
                write_chunk(batch[middle:])
            else:
                chunks[chunk.name] = digest(chunk)

        for start in range(0, len(rows), 600):
            write_chunk(rows[start:start + 600])
        record["chunks"] = chunks
    else:
        record["rows"] = rows
    fit.save(path, record)


def phase_rows(path, record):
    if "rows" in record:
        return record["rows"]
    rows = []
    for name, expected in record["chunks"].items():
        chunk = path.parent / name
        if digest(chunk) != expected:
            raise ValueError(f"Grid chunk {name} failed hash verification")
        rows.extend(read(chunk))
    return rows


def run_protocol(arm, point, stage, output, *, pilot=False):
    tag = f"{stage}-{arm}" if stage == "process" else f"phase-{arm}-{stage}"
    pilot_rows = output / f"phase-{arm}-measured-pilot.json.gz"
    if stage == "process":
        requests, calculate = list(product(STOCKS, TEMPERATURES, LOADINGS)), process_task
    elif stage in ("grid", "extension"):
        requests = study.ROUTE.phase_states() if stage == "grid" else screens.extension_states()
        requests.sort(key=lambda row: row["T"])
        calculate = screens.grid if stage == "grid" else extension_task
    elif stage == "measured-completion":
        source = pilot_rows if pilot else output / f"phase-{arm}-measured.json.gz"
        measured = read(source)
        if measured["endpoint_fingerprint"] != fit.fingerprint(point) or measured["engine"] != engine():
            raise ValueError("Measured parent ledger belongs to a different endpoint or wheel")
        requests, calculate = measured["rows"], completion_task
    else:
        requests = read(screens.REQUESTS / f"{stage}.json.gz")
        calculate = screens.measured if stage == "measured" else census_task
    if stage != "process":
        calculate = partial(with_domain_warnings, calculate)
    if pilot:
        if stage != "measured-completion":
            requests = [requests[i * (len(requests) - 1) // 6] for i in range(7)]
        tag += "-pilot"

    started = monotonic()
    rows = []
    scratch = ROOT / ".pse-runs" / "mea-salting-out-slopes"
    scratch.mkdir(parents=True, exist_ok=True)
    path = output / f"{tag}.json.gz"
    record = dict(arm=arm, engine=engine(), endpoint_fingerprint=fit.fingerprint(point), protocol=stage,
                  requested=len(requests))
    checkpoint = scratch / f"{tag}-{os.getpid()}.jsonl"
    with checkpoint.open("w", buffering=1) as log, ProcessPoolExecutor(
            max_workers=workers(), mp_context=get_context("fork"), initializer=bind_worker,
            initargs=(point, stage)) as pool:
        for row in pool.map(calculate, requests, chunksize=3):
            log.write(json.dumps(jsonable(row), allow_nan=False, separators=(",", ":")) + "\n")
            rows.append(row)
            if len(rows) % 300 == 0:
                print(stage, len(rows), len(requests), flush=True)
    record["seconds"] = monotonic() - started
    if stage == "process":
        record.update(process_summary(rows))
        fit.save(path, dict(record, rows=rows))
    else:
        record["counts"] = dict(Counter(r["classification"] for r in rows))
        write_phase(path, record, rows)
    checkpoint.unlink()
    print(stage, record["counts"], round(record["seconds"], 2),
          Counter(r.get("cause") or r.get("blocker") for r in rows
                  if r.get("cause") or r.get("blocker")).most_common(4), flush=True)


def pressure_assessment():
    # The frozen script imports its sibling by its script-mode name.
    original = sys.modules.get("study")
    sys.modules["study"] = study
    try:
        return import_module(f"{PROTOTYPES}.epcsaft-salting-out-co2-ion.assess")
    finally:
        if original is None:
            del sys.modules["study"]
        else:
            sys.modules["study"] = original


def maybe_float(value):
    return None if value in (None, "") else float(value)


def delta(actual, retained):
    return None if actual is None or retained is None else actual - retained


def comparison(actual, retained, *, scale=None):
    difference = delta(actual, retained)
    relative = (None if difference is None else
                abs(difference) / (abs(retained) if retained else (scale or 1.)))
    return dict(retained=retained, actual=actual, delta=difference, relative_delta=relative)


def residual_record(row, old, quantities):
    return {field: comparison(row.get(field), maybe_float(old.get(field))) for field in quantities}


def metrics(rows, observed="observed", predicted="predicted"):
    ratios = [r[predicted] / r[observed] for r in rows
              if r["status"] == "Available" and r.get(predicted) is not None]
    n = len(ratios)
    return dict(requested=len(rows), available=n, statuses=dict(Counter(r["status"] for r in rows)),
                AARD_pct=100 * fsum(abs(r - 1) for r in ratios) / n if n else None,
                signed_bias_pct=100 * fsum(r - 1 for r in ratios) / n if n else None,
                log_RMSE=sqrt(fsum(log(r)**2 for r in ratios) / n) if n else None)


def secants(rows):
    output = {}
    for temperature in sorted({r["T_K"] for r in rows}):
        clean = sorted((r for r in rows if r["T_K"] == temperature and r["status"] == "Available"),
                       key=lambda r: r["alpha"])
        if len(clean) >= 2:
            low, high = clean[0], clean[-1]
            output[temperature] = {field: (high[field] - low[field]) / (high["alpha"] - low["alpha"])
                                   for field in ("predicted_Hc", "observed_Hc") if field in high}
    return output


def replay(arm, point, output, point_path, fit_path):
    assess = pressure_assessment()
    spec = study.ROUTE.bind(point)
    physical = study.Physical(spec, point)
    recorded_fit = read(fit_path)
    retained_fit = read(BASELINE_FIT)
    ledger, observations, weights = study.fit_rows(spec)
    native = []
    for record, observation, weight, old in zip(ledger, observations, weights, retained_fit["residuals"], strict=True):
        result = study.reg.predict(spec.model, observation)
        residual = float(weight * result.residual) if result.residual is not None else None
        equilibrium_residual = result.convergence.residual if result.convergence else None
        if old["identity"] != record["identity"] or old["observed"] != float(record["observed"]):
            raise ValueError(f"Native fit identity or observation mismatch: {record['identity']}")
        native.append(dict(identity=record["identity"], kind=record["kind"], residual_form=record["residual_form"],
                           observed=old["observed"], weight=float(record["weight"]), scale=observation.scale,
                           prediction=comparison(result.value, old["prediction"], scale=observation.scale),
                           weighted_residual=comparison(residual, old["weighted_residual"]),
                           equilibrium_residual=comparison(equilibrium_residual, old["residual"]),
                           equilibrium_row_tolerance=getattr(observation.problem, "row_tolerance", None),
                           status=result.status.name, tolerance_met=result.requested_tolerance_met, message=result.message))

    henry = list(physical.rows(spec.model))
    pressure = list(assess.pressure_rows(spec))
    salt = list(assess.salt_pressure(point, physical.masses[study.WATER]))
    fixed = []
    for t, a in product((303.15, 313.15, 323.15), (.15, .30, .45, .60, .75, .90, 1.05)):
        md = dict(dataset="fixed P", identity=f"{t}/{a}", T_K=t, wt=.30, alpha=a, P_Pa=1e6)
        bubble = study.low.make_bubble_problem(physical.template, t, study.feed(physical.masses, .30, a), 1e6)
        fixed.append((md, study.low.make_liquid_problem(bubble, 1e6)))
    physical.wong = fixed
    fixed_henry = list(physical.rows(spec.model, n2o=False))
    paths = {name: study.HERE / f"S2-{name}.csv"
             for name in ("pressure", "physical", "salt", "fixed-pressure-Henry")}
    retained_pressure = study.read_csv(paths["pressure"])
    old_henry = study.read_csv(paths["physical"])
    old_salt = study.read_csv(paths["salt"])
    old_fixed = study.read_csv(paths["fixed-pressure-Henry"])

    def bind_rows(rows, old, keys, quantities, coordinates=()):
        before = {tuple(r[k] for k in keys): r for r in old}
        mismatches = []
        for r in rows:
            k = tuple(r[n] for n in keys)
            b = before.pop(k, None)
            if b is None:
                mismatches.append(dict(key=k, cause="unexpected row"))
                continue
            changes = {n: [b[n], r[n]] for n in coordinates if
                       (not isclose(float(b[n]), r[n], rel_tol=1e-12)
                        if isinstance(r[n], (float, int)) else b[n] != r[n])}
            r["retained_status"] = b["status"]
            r["retained_prediction_comparison"] = residual_record(r, b, quantities)
            if changes:
                mismatches.append(dict(key=k, fields=changes))
        return mismatches + [dict(key=k, cause="missing row") for k in before]

    identity_errors = (bind_rows(pressure, retained_pressure, PRESSURE_KEY, ("predicted", "residual"),
                                 PRESSURE_COORDINATES)
                       + bind_rows(henry, old_henry, ("identity",), ("predicted_Hc", "predicted_Hx", "predicted_c",
                                                                   "residual"), ("dataset", "T_K", "wt", "alpha", "P_Pa"))
                       + bind_rows(salt, old_salt, ("identity",), ("predicted", "residual"),
                                   ("T_K", "molality", "observed"))
                       + bind_rows(fixed_henry, old_fixed, ("identity",), ("predicted_Hc", "predicted_c", "residual"),
                                   ("T_K", "wt", "alpha", "P_Pa")))
    for row in pressure:
        retained = row.get("retained_prediction_comparison", {}).get("predicted", {}).get("retained")
        actual, observed = row["predicted"], row["observed"]
        row["signed_relative_pressure_error"] = comparison(
            actual / observed - 1 if actual is not None else None,
            retained / observed - 1 if retained is not None else None)
    old_henry_by_id = {r["identity"]: r for r in old_henry}
    for row in henry:
        b = old_henry_by_id[row["identity"]]
        r = float(study.residuals([row], ("Hc",))[0]) if row["status"] == "Available" else None
        before = log(float(b["predicted_Hc"]) / float(b["observed_Hc"])) / .30
        row["weighted_residual"] = comparison(r, before)
        row["observed_Hc_comparison"] = comparison(row["observed_Hc"], float(b["observed_Hc"]))

    native_good = sum(r["status"] == "Available" and r["tolerance_met"] for r in native)
    physical_good = sum(r["status"] == "Available" for r in henry)
    native_cost = fsum(r["weighted_residual"]["actual"]**2 for r in native) / 2 if native_good == 417 else None
    henry_cost = fsum(r["weighted_residual"]["actual"]**2 for r in henry) / 2 if physical_good == 52 else None
    cost = None if native_cost is None or henry_cost is None else native_cost + henry_cost
    costs = {key: comparison(value, recorded_fit[key]) for key, value in (
        ("replay_cost", cost), ("native_replay_cost", native_cost), ("physical_replay_cost", henry_cost))}
    canonical = [r for r in pressure if r["cohort"] == "All VLE"]
    common = {r["identity"] for r in retained_pressure if r["cohort"] == "All VLE" and r["status"] == "Available"}
    pressure_cohorts = {key: [r for r in pressure if r["cohort"] == key]
                        for key in dict.fromkeys(r["cohort"] for r in pressure)}
    pressure_cohorts["Common VLE"] = [r for r in canonical if r["identity"] in common]
    for source in ("Jou1995", "Aronu2011"):
        pressure_cohorts[source + " canonical"] = [r for r in canonical if r["source"] == source]
    salt_rows = [r for r in salt if r["molality"] > 0]
    water_controls = [r for r in salt if r["molality"] == 0]
    by_henry = {key: [r for r in henry if r["dataset"] == key] for key in ("Wong", "N2O")}
    named = {key: metrics(rows) for key, rows in pressure_cohorts.items()}
    parity = {}
    for label, rows, field in (("pressure", pressure, "predicted"), ("Henry", henry, "predicted_Hc"),
                               ("salt", salt, "predicted"), ("fixed-pressure Henry", fixed_henry, "predicted_Hc")):
        comparisons = [(r["identity"], r["retained_prediction_comparison"][field]) for r in rows if
                       field in r.get("retained_prediction_comparison", {})]
        parity[label] = dict(
            max_relative_delta=max((d["relative_delta"] for _, d in comparisons if d["relative_delta"] is not None),
                                   default=None),
            status_changes=[r["identity"] for r in rows if r["status"] != r.get("retained_status")],
            missed_predictions=[k for k, d in comparisons if d["relative_delta"] is not None
                                and d["relative_delta"] > REPLAY_RTOL],
        )
    expected = {"Hilliard": 30, "Jou": 17, "absorber": 23, "stripper": 87, "Dugas": 12, "Common VLE": 363}
    passed = (not identity_errors and (native_good, physical_good) == (417, 52)
              and all(r["relative_delta"] is not None and r["relative_delta"] <= REPLAY_RTOL for r in costs.values())
              and all(named[k]["requested"] == named[k]["available"] == count for k, count in expected.items())
              and len(canonical) == 441 and len(salt_rows) == 105 and len(water_controls) == 5
              and all(r["status"] == "Available" for r in salt))
    if arm == BASELINE_ARM:
        passed = (passed and all(not r["status_changes"] and not r["missed_predictions"] for r in parity.values())
                  and all(r["prediction"]["relative_delta"] <= REPLAY_RTOL for r in native if r["tolerance_met"]))
    summary = dict(
        passed=passed, native_available=native_good, physical_available=physical_good, costs=costs,
        retained_S2_selection=verify_baseline(),
        max_native_equilibrium_residual=max((r["equilibrium_residual"]["actual"] for r in native
                                            if r["equilibrium_residual"]["actual"] is not None), default=None),
        max_Wong_equilibrium_residual=max((r.get("residual") or 0. for r in by_henry["Wong"]), default=None),
        parity_vs_38fba6d4=parity, identity_errors=identity_errors, pressure_cohorts=named,
        Dugas_0496=[r for r in pressure_cohorts["Dugas"] if r["alpha"] == .496],
        Henry={key: metrics(rows, "observed_Hc", "predicted_Hc") for key, rows in by_henry.items()},
        Wong_CO2_concentration=metrics(by_henry["Wong"], "observed_c", "predicted_c"),
        measured_Wong_secants=secants(by_henry["Wong"]), fixed_pressure_secants=secants(fixed_henry),
        salt=metrics(salt_rows), salt_water_controls=metrics(water_controls))
    sources = (point_path, fit_path, BASELINE_FIT, study.HERE / "S2-A-fit.json",
               study.HERE / "S2-A-trials.json", study.HERE / "S2-B-trials.json", study.HERE / "summary.json",
               study.LOADING / "objective-residuals.csv", study.LOADING / "pressure-scales.csv",
               study.WONG, study.N2O, assess.SALT, *paths.values())
    metadata = dict(arm=arm, engine=engine(), endpoint_fingerprint=fit.fingerprint(point),
                    historical_engine=dict(commit=OLD_COMMIT, wheel_sha256=OLD_WHEEL),
                    source_sha256={k: v for p in sources for k, v in receipt(p).items()})
    fit.save(output / f"replay-{arm}.json.gz", dict(metadata, summary=summary, native_rows=native,
                                                 physical_rows=henry, pressure_rows=pressure, salt_rows=salt,
                                                 fixed_pressure_Henry_rows=fixed_henry))
    print("replay", passed, costs, flush=True)


def condition(row):
    temperature = row.get("T_K", row.get("T"))
    pressure = row.get("P_Pa")
    feed = row.get("feed_mol")
    if temperature is None or pressure is None or feed is None:
        return None
    if isinstance(feed, dict):
        feed = [feed.get(species, 0.) for species in mea.COMPONENT_IDS]
    return temperature, tuple(feed), pressure


def stability_summary(arm, point, output):
    records, conditions, incomplete = {}, set(), {}
    measured_conditions = {}
    missing_conditions = 0
    for stage, requested in PROTOCOLS.items():
        path = output / f"phase-{arm}-{stage}.json.gz"
        record = read(path)
        if record["endpoint_fingerprint"] != fit.fingerprint(point) or record["engine"] != engine():
            raise ValueError(f"{path.name} belongs to a different endpoint or wheel")
        rows = phase_rows(path, record)
        ids = [r.get("key", r.get("identity", r.get("index"))) for r in rows]
        if len(rows) != requested or len(set(ids)) != requested or None in ids:
            raise ValueError(f"{stage} has incomplete or duplicate protocol requests")
        counts = Counter(r["classification"] for r in rows)
        if dict(counts) != record["counts"]:
            raise ValueError(f"{stage} classification totals do not match the rows")
        incomplete[stage] = [k for k, r in zip(ids, rows, strict=True)
                             if r["classification"] in ("descent", "unavailable")]
        if stage == "measured":
            measured_conditions = {k: condition(r) for k, r in zip(ids, rows, strict=True)}
        if stage == "measured-completion":
            if {k: condition(r) for k, r in zip(ids, rows, strict=True)} != measured_conditions:
                raise ValueError("Measured-completion consumes different physical requests")
        else:
            admitted = [condition(r) for r in rows if r["classification"] != "expected R2 refusal"]
            missing_conditions += admitted.count(None)
            conditions.update(c for c in admitted if c is not None)
        records[stage] = dict(requested=requested, counts=dict(counts), seconds=record["seconds"],
                              exact_parent_matches=sum(r.get("exact_parent_reuse", False) for r in rows)
                              if stage == "measured-completion" else None)

    primary = [r["counts"] for stage, r in records.items() if stage != "measured-completion"]
    completion = records["measured-completion"]["counts"]
    admitted = sum(sum(counts.values()) - counts.get("expected R2 refusal", 0) for counts in primary)
    # Completion applies to the measured request itself. Count each request once,
    # using the stronger disposition if either pass has resolved a descent.
    measured = read(output / f"phase-{arm}-measured.json.gz")["rows"]
    second = read(output / f"phase-{arm}-measured-completion.json.gz")["rows"]
    independent = [records[stage]["counts"] for stage in ("grid", "census", "extension")]
    primary_descents = sum(r.get("descent", 0) for r in independent)
    primary_undecided = sum(r.get("unavailable", 0) for r in independent)
    for first, repeated in zip(measured, second, strict=True):
        if first["identity"] != repeated["key"]:
            raise ValueError("Measured-completion changed request order")
        statuses = {first["classification"], repeated["classification"]}
        primary_descents += "descent" in statuses
        primary_undecided += "descent" not in statuses and "unavailable" in statuses
    refusals = sum(c.get("expected R2 refusal", 0) for c in primary)
    return dict(protocol_requests=admitted, unique_physical_conditions=len(conditions),
                requests_without_physical_condition=missing_conditions,
                expected_R2_refusals=refusals, resolved_descents=primary_descents, undecided=primary_undecided,
                protocols=records, affected_identities=incomplete,
                passed=(admitted == 3327 and refusals == 72 and not primary_descents and not primary_undecided
                        and not missing_conditions and completion == {"no descent": 321}))


def retained_jou():
    sources = receipt(JOU_CSV) | receipt(JOU_GZIP)
    if list(sources.values()) != [
        "e8dc82eed455acecb965c9fe5a98f807dcb573b304f42edc795be97511dda098",
        "a73ca945ab4b5aff05abfab1de21e05059e23019425fb91186121186b6515631",
    ]:
        raise ValueError("Retained Jou diagnosis hashes differ from the accepted records")
    details = read(JOU_GZIP)
    history = details["continuation_input_sha256"]
    if (details["engine_commit"] != OLD_COMMIT or details["wheel_sha256"] != OLD_WHEEL
            or details["S2_selected"] != "B" or any(digest(ROOT / p) != h for p, h in history.items())):
        raise ValueError("Retained Jou wheel, selection or continuation history did not match")
    sources.update(history)
    csv_rows = {r["identity"]: r for r in study.read_csv(JOU_CSV) if r["arm"] == "S2"}
    cases = sorted((r for r in details["rows"] if r["arm"] == "S2"), key=lambda r: (r["temperature_K"], r["alpha"]))
    if {r["identity"] for r in cases} != set(csv_rows) or tuple(
            (r["temperature_K"], r["alpha"]) for r in cases) != JOU_CASES:
        raise ValueError("Retained Jou case keys or coordinates differ from the six prescribed cases")
    for row in cases:
        csv = csv_rows[row["identity"]]
        if (csv["classification"] != row["outcome"]["classification"] or
                (float(csv["temperature_K"]), float(csv["loading_mol_per_mol"]),
                 float(csv["unloaded_mea_mass_fraction"]), float(csv["observed_co2_pa"])) !=
                (row["temperature_K"], row["alpha"], row["stock_mass_fraction"], row["observed_co2_pa"])):
            raise ValueError(f"Jou archival CSV and detailed ledger disagree for {row['identity']}")
    return cases, sources


def matched_pressure_split(diagnostic, spec, problem, current, historical):
    pressure = historical["pressure_pa"]
    seed_pressure = current["outcome"]["dense_split"]["pressure_pa"]
    seed = next(a for r in current["fixed_pressure"] if r["pressure_pa"] == seed_pressure
                for a in r["attempts"] if a["declaration"] == "liquid" and a.get("closure"))
    _, _, anchor, _ = diagnostic.loading_path(problem, spec.model)
    probe, parent, _ = diagnostic.fixed_pressure(spec, problem, pressure, anchor)
    liquid = study.low.make_liquid_problem(problem, pressure, anchor)
    flash = copy(liquid)
    eq = diagnostic.eq
    flash.phases = [liquid.phases[0], eq.Phase("co2-rich", kind="liquid", support=spec.parameters.component_ids)]
    start = eq.EquilibriumStart(amounts=seed["amounts_mol"], compositions=seed["composition"],
                                packing_fractions=seed["packing"])
    batch = eq.solve_equilibrium_starts(spec.model, flash, [start],
                                       eq.EquilibriumWorkLimits(attempts=1, attempt_iterations=400, iterations=400))
    split = batch.results[batch.selected if batch.selected is not None else 0]
    record = diagnostic.state(split)
    summary = dict(pressure_Pa=pressure, seed_pressure_Pa=seed_pressure, residual=record["residual"], passed=False,
                   parent_TPD_over_RT=comparison(probe.get("witness_tpd_rt"), historical["parent_tpd_rt"]))
    if parent.success and split.requested_tolerance_met and len(split.amounts) == 2 and min(split.amounts) > 0:
        _, parent_compiled, parent_report = diagnostic.stability(spec.model, liquid, parent, problem)
        _, split_compiled, split_report = diagnostic.stability(spec.model, flash, split, problem)
        parent_g, parent_error = phase.gibbs(parent_compiled, parent, parent_report)
        split_g, split_error = phase.gibbs(split_compiled, split, split_report)
        gibbs, uncertainty = parent_g - split_g, parent_error + split_error
        closure = phase.physical(spec, flash, split)
        summary.update(Gibbs_decrease_over_RT=gibbs, Gibbs_uncertainty_over_RT=uncertainty,
                       density_mol_m3=record["density_mol_m3"],
                       passed=(record["residual"] <= ROW_TOLERANCE and closure["physical_checks_pass"]
                               and phase.distinct_phases(record["composition"], record["density_mol_m3"])
                               and gibbs > uncertainty and probe.get("witness_tpd_rt") is not None
                               and round(probe["witness_tpd_rt"], 5) == round(historical["parent_tpd_rt"], 5)))
    return summary, dict(direct_trials=probe, seeded_split=record)


def jou_case(arm, point, point_path, output, index):
    diagnostic = import_module("analyses.paper2.packet-and-salting-out.diagnose_jou")
    previous, sources = retained_jou()
    replayed = read(output / f"replay-{arm}.json.gz")
    by_id = {r["identity"]: r for r in replayed["pressure_rows"] if r["cohort"] == "All VLE"}
    old = previous[index - 1]
    prior = by_id[old["identity"]]
    if (replayed["endpoint_fingerprint"] != fit.fingerprint(point) or replayed["engine"] != engine()
            or (prior["T_K"], prior["alpha"], prior["wt"], prior["observed"]) !=
            (old["temperature_K"], old["alpha"], old["stock_mass_fraction"], old["observed_co2_pa"])
            or prior["retained_status"] != old["original"]["status"]):
        raise ValueError("Jou replay does not match the archived source case")
    print("Jou", index, prior["identity"], flush=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", study.epcsaft.DomainWarning)
        if arm == BASELINE_ARM:
            current = diagnostic.diagnose(("S2", prior))
        else:
            # Adapt the frozen entry point in this isolated case process.
            # Only the pressure probes are seeded from the historical stall.
            spec = study.ROUTE.bind(point)
            fitted, inventory, templates = study.pressure_input(spec)
            archived_inputs = diagnostic.arm_inputs
            histories = archived_inputs("S2")[-1]
            diagnostic.arm_inputs = lambda _arm: (spec, next(iter(fitted.values())), inventory, templates, histories)
            try:
                current = diagnostic.diagnose((arm, prior))
            finally:
                diagnostic.arm_inputs = archived_inputs

    if current["feed_mol"] != old["feed_mol"]:
        raise ValueError(f"{prior['identity']} canonical Jou feed differs from the retained diagnosis")
    current["arm"] = arm
    current["domain_warnings"] = sorted({str(w.message) for w in caught})
    a = (current["branch_end"] or {}).get("boundary") or {}
    b = old["branch_end"]["boundary"]
    split = current["outcome"]["dense_split"] or {}
    old_split = old["outcome"]["dense_split"]
    c, d = current["outcome"]["classification"], old["outcome"]["classification"]
    paired = dict(
        identity=prior["identity"], T_K=prior["T_K"], alpha=prior["alpha"], observed_CO2_Pa=prior["observed"],
        classification=dict(actual=c, retained=d), boundary_Pa=comparison(a.get("pressure_pa"), b["pressure_pa"]),
        feed_bracket_CO2_mol=dict(actual=a.get("feed_bracket_co2_mol"), retained=b["feed_bracket_co2_mol"]),
        near_branch_residual=comparison(current["near_boundary"]["residual"], old["near_boundary"]["residual"]),
        dense_split_pressure_Pa=comparison(split.get("pressure_pa"), old_split["pressure_pa"]),
        dense_split_residual=comparison(split.get("residual"), old_split["residual"]),
        parent_TPD_over_RT=comparison(split.get("parent_tpd_rt"), old_split["parent_tpd_rt"]),
    )
    same_pressure_precision = (
        a.get("pressure_pa") is not None and round(a["pressure_pa"] / 1e6, 4) == round(b["pressure_pa"] / 1e6, 4)
        and split.get("pressure_pa") is not None
        and round(split["pressure_pa"]/1e6, 4) == round(old_split["pressure_pa"]/1e6, 4))
    paired["parity_at_reported_precision"] = (c == d and same_pressure_precision and split.get("parent_tpd_rt") is not None
                                              and round(split["parent_tpd_rt"], 5) == round(old_split["parent_tpd_rt"], 5))
    paired["resolved"] = (c == "resolved_vapor_bubble" or (
        c in {"LoadingFold", "VaporKindRefused"} and bool(a.get("feed_bracket_co2_mol"))
        and current["near_boundary"]["residual"] <= ROW_TOLERANCE
        and split.get("residual", float("inf")) <= ROW_TOLERANCE
        and split.get("parent_tpd_rt", 0.) < 0.))
    if arm == BASELINE_ARM and paired["resolved"] and c == d and not paired["parity_at_reported_precision"]:
        spec = diagnostic.arm_inputs("S2")[0]
        with warnings.catch_warnings(record=True) as extra:
            warnings.simplefilter("always", study.epcsaft.DomainWarning)
            matched, probes = matched_pressure_split(diagnostic, spec, spec.problems[prior["identity"]], current, old_split)
        current["historical_pressure_probe"] = probes
        current["domain_warnings"] = sorted(set(current["domain_warnings"]) | {str(w.message) for w in extra})
        paired["matched_retained_pressure"] = matched
        paired["resolved"] = matched["passed"]
    fit.save(output / f"jou-{arm}-{index}.json.gz",
             dict(arm=arm, engine=engine(), endpoint_fingerprint=fit.fingerprint(point),
                  old_endpoint_fingerprint=BASELINE_FINGERPRINT, source_sha256=sources | receipt(point_path)
                  | receipt(BASELINE_POINT) | receipt(BASELINE_FIT) | receipt(study.HERE / "summary.json"),
                  comparison=paired, row=current))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "process", "full", "replay", "jou", *PROTOCOLS))
    parser.add_argument("--arm", default=BASELINE_ARM)
    parser.add_argument("--point", type=Path, default=BASELINE_POINT)
    parser.add_argument("--fit", type=Path)
    parser.add_argument("--case", type=int, choices=range(1, 7))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    engine()
    if not args.output.resolve().is_relative_to(ROOT / ".pse-runs") and not args.output.resolve().is_relative_to(HERE / "results"):
        parser.error("--output requires the study results or repository scratch directory")
    point = endpoint(args.arm, args.point)
    if args.stage == "replay":
        fit_path = args.fit or (BASELINE_FIT if args.arm == BASELINE_ARM else None)
        if fit_path is None:
            parser.error("--fit is required to verify replay for a candidate arm")
        replay(args.arm, point, args.output, args.point, fit_path)
        return
    if args.stage == "jou":
        if args.case is None:
            parser.error("Jou requires --case from 1 to 6 so each case has its own time budget")
        jou_case(args.arm, point, args.point, args.output, args.case)
        return
    stages = tuple(PROTOCOLS) if args.stage == "pilot" else tuple(PROTOCOLS)[:-1] if args.stage == "full" else (args.stage,)
    for stage in stages:
        run_protocol(args.arm, point, stage, args.output, pilot=args.stage == "pilot")


if __name__ == "__main__":
    main()

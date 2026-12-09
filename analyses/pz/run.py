"""Run the three Paper 2 calibration arms on the locked Engine."""

import argparse
import os
import math
import signal
import subprocess
import sys
from collections import Counter
from pathlib import Path
from time import sleep
from time import monotonic

from analyses.amines.fit import fingerprint
from .phase_pz import search, stability_item
from .pz import (
    ARMS,
    RESULTS,
    VAPOR,
    WHEEL,
    calibration_diagnostics,
    calibration_replay,
    freeman_check,
    load,
    route_context,
    save,
    seed,
    validation,
)

TRACE_MOLE_FRACTION = 1e-8
TRACE_TPD_MATCH = 1e-8


def fit(arm, label):
    with route_context() as route:
        point = route.start(arm)
        spec = route.bind(point)
        start = seed(point, label)
        tick = monotonic()
        _, report, _ = spec.fit(starts=[start])
        record = dict(
            arm=arm,
            start=label,
            wheel=WHEEL,
            start_fingerprint=fingerprint(point),
            optimizer_start=start,
            elapsed_s=monotonic() - tick,
            report=report,
        )
        if report["physical"] and report["reactions"]:
            endpoint = route.endpoint_mapping(point, report, point["coordinates"])
            record.update(endpoint=endpoint, endpoint_fingerprint=fingerprint(endpoint))
        save(RESULTS / arm / f"{label}.json.gz", record)
        print(
            arm,
            label,
            report["status"],
            report["final_cost"],
            record["elapsed_s"],
            flush=True,
        )


def select(arm):
    """Select only on replayed calibration cost, before scoring hold-outs."""
    candidates = []
    with route_context() as route:
        for label in ("A12", "neutral"):
            f = load(RESULTS / arm / f"{label}.json.gz")
            if "endpoint" not in f:
                continue
            start = route.start(arm)
            point = route.endpoint_mapping(start, f["report"], start["coordinates"])
            if point != f["endpoint"]:
                f.update(endpoint=point, endpoint_fingerprint=fingerprint(point))
                save(RESULTS / arm / f"{label}.json.gz", f)
            d = calibration_replay(route.bind(point))
            if d["cost"] is not None and math.isclose(
                d["cost"], f["report"]["data_cost"], rel_tol=1e-8
            ):
                candidates.append((d["cost"], f))
    if not candidates:
        raise ValueError(f"No replayable calibration endpoint for {arm}")
    record = min(candidates, key=lambda item: item[0])[1]
    if record["report"]["status"] == "limit_reached":
        with route_context() as route:
            point = record["endpoint"]
            spec = route.bind(point)
            tick = monotonic()
            _, report, _ = spec.fit()
            continued = dict(
                arm=arm,
                start=record["start"],
                wheel=WHEEL,
                continued_from=fingerprint(point),
                report=report,
                elapsed_s=monotonic() - tick,
            )
            if report["physical"] and report["reactions"]:
                endpoint = route.endpoint_mapping(point, report, point["coordinates"])
                continued.update(
                    endpoint=endpoint, endpoint_fingerprint=fingerprint(endpoint)
                )
                d = calibration_replay(route.bind(endpoint))
                if (
                    d["cost"] is not None
                    and math.isclose(d["cost"], report["data_cost"], rel_tol=1e-8)
                    and d["cost"] < record["report"]["data_cost"]
                ):
                    record = continued
            save(RESULTS / arm / "continuation.json.gz", continued)
    save(RESULTS / arm / "unpenalized.json.gz", record)
    return record


def refresh_admissions(screen, active, fitted_problems):
    """Refresh cuts with the observed witness at its actual census parent."""
    def allowed(state):
        return "stock" in state or state.get("problem") in fitted_problems

    cuts = {s["key"]: s for s in active if allowed(s)}
    rows = sorted(
        (r for r in screen["rows"] if allowed(r["state"])
         and r.get("deepest_liquid_witness") is not None),
        key=lambda r: r["liquid_descent"],
    )
    for row in rows[:20]:
        state = dict(row["state"], admitted_witness=row["deepest_liquid_witness"])
        if "stock" in state:
            state["key"] = f"{row['T_K']}:{tuple(row['feed'])}:{state['c']}"
        if state["key"] in cuts or len(cuts) < 64:
            cuts[state["key"]] = state
    return list(cuts.values())


def witness_cut(route, spec, state, scale, omitted=None):
    """Declare the admitted liquid trial, optionally on a verified trace face."""
    item, _ = stability_item(route, spec, state, scale)
    (face,) = [
        t for t in item.stability_options.trials if t.name == "admitted liquid descent"
    ]
    if omitted is not None:
        x = list(face.composition_guess)
        if x[omitted] >= TRACE_MOLE_FRACTION:
            raise ValueError("A trace-species face removed a material mole fraction")
        x[omitted] = 0.0
        total = math.fsum(x)
        face.name = "liquid trace-species face"
        face.support = [j for j in face.support if j != omitted]
        face.composition_guess = [v / total for v in x]
    item.stability_options.trials = [face]
    return item


def penalty_cut(route, spec, state, scale):
    """Optimize the actual admitted liquid trial at the moving bubble pressure."""
    from epcsaft import regression as reg

    item = witness_cut(route, spec, state, scale, state.get("verified_omit_trace"))
    faces = item.stability_options.trials
    measure = reg.predict(spec.model, item).stability
    receipt = dict(
        key=state["key"],
        census_tpd=state["admitted_witness"]["tpd"],
        cut_minimum=None if measure is None else measure.raw_minimum,
        cut_available=measure is not None and measure.available,
        cut_cause=None if measure is None else measure.cause,
    )
    if "verified_omit_trace" in state:
        receipt["omitted"] = spec.parameters.component_ids[state["verified_omit_trace"]]
        return item, receipt
    if measure is None or measure.available or measure.raw_minimum is None:
        return item, receipt

    # An unrelated positive trial can stall while the minimizing liquid
    # trial is already stationary. An admitted cut can then be represented
    # by the same extremum on a face omitting a single trace component.
    trials = [
        t
        for t in measure.report.trials
        if t.optimizer.success
        and t.quantities.get("density_side") == 2
        and (t.resolved_descent or t.evidence == "no_resolved_descent")
    ]
    if not trials:
        return item, receipt
    deep = min(trials, key=lambda t: t.quantities["tpd_over_rt"])
    omitted = min(deep.phase.support, key=lambda j: deep.composition[j])
    if (
        abs(deep.quantities["tpd_over_rt"] - measure.raw_minimum) > TRACE_TPD_MATCH
        or deep.composition[omitted] >= TRACE_MOLE_FRACTION
    ):
        return item, receipt
    face = type(faces[0])()
    face.name, face.kind, face.support_declared = (
        "liquid trace-species face",
        faces[0].kind,
        True,
    )
    face.support = [j for j in deep.phase.support if j != omitted]
    item.stability_options.trials = [face]
    retry = reg.predict(spec.model, item).stability
    matched = (
        retry is not None
        and retry.available
        and retry.raw_minimum is not None
        and abs(retry.raw_minimum - measure.raw_minimum) <= TRACE_TPD_MATCH
    )
    if not matched:
        item.stability_options.trials = faces
    return item, dict(
        receipt,
        cause=measure.cause,
        omitted=spec.parameters.component_ids[omitted],
        omitted_mole_fraction=deep.composition[omitted],
        original_minimum=measure.raw_minimum,
        face_minimum=None if retry is None else retry.raw_minimum,
        matched=matched,
    )


def penalty(path):
    job = load(path / "job.json.gz")
    with route_context() as route:
        point = job["point"]
        spec = route.bind(point)
        fitted_problems = {r["problem"] for r in spec.inputs["observations"]["fitted"]}
        observations, readbacks = [], []
        for state in job["active"]:
            if "stock" not in state and state.get("problem") not in fitted_problems:
                raise ValueError(f"Cannot fit a cut at held-out parent {state['key']}")
            item, receipt = penalty_cut(route, spec, state, job["scale"])
            observations.append((item, 1.0))
            readbacks.append(receipt)
        _, report, _ = spec.fit(stability=observations)
        record = dict(
            report=report,
            wheel=WHEEL,
            active_count=len(observations),
            cut_readbacks=readbacks,
            trace_species_faces=[r for r in readbacks if "omitted" in r],
        )
        if report["physical"] and report["reactions"]:
            record["endpoint"] = route.endpoint_mapping(
                point, report, point["coordinates"]
            )
        save(path / "fit.json.gz", record)
        print(
            path.name, report["status"], report["data_cost"], report["stability_cost"],
            flush=True,
        )


def resident_kib(pid):
    """Sum current RSS across the fit leader and all its Linux task children."""
    seen, stack, rss = set(), [pid], 0
    while stack:
        child = stack.pop()
        if child in seen:
            continue
        seen.add(child)
        root = Path(f"/proc/{child}")
        try:
            for line in (root / "status").read_text().splitlines():
                if line.startswith("VmRSS:"):
                    rss += int(line.split()[1])
            for node in (root / "task").glob("*/children"):
                stack.extend(map(int, node.read_text().split()))
        except FileNotFoundError:
            continue
    return rss


def guarded_penalty(path, point, active, scale):
    job = dict(point=point, active=active, scale=scale, trial="admitted liquid witness")
    if (path / "fit.json.gz").is_file() and (path / "memory.json").is_file():
        if (
            job == load(path / "job.json.gz")
            and load(path / "memory.json")["exit_code"] == 0
        ):
            return load(path / "fit.json.gz")
    save(path / "job.json.gz", job)
    proc = subprocess.Popen(
        [sys.executable, "-m", "analyses.pz.run", "penalty", "--path", str(path)],
        start_new_session=True,
    )
    peak, stopped = 0, False
    tick = monotonic()
    try:
        while proc.poll() is None:
            peak = max(peak, resident_kib(proc.pid))
            if peak >= 1024**2:
                stopped = True
                break
            sleep(0.025)
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
        status = proc.wait()
        save(
            path / "memory.json",
            dict(
                peak_aggregate_KiB=peak,
                rss_guard_triggered=stopped,
                exit_code=status,
                elapsed_s=monotonic() - tick,
            ),
        )
    if status:
        raise RuntimeError(
            f"Penalty child exited {status}; peak aggregate RSS {peak} KiB"
        )
    return load(path / "fit.json.gz")


def screened(route, record, path, *, audit=False):
    result = search(route, record["endpoint"], audit=audit)
    result["endpoint_fingerprint"] = fingerprint(record["endpoint"])
    result["vapor_species"] = route.config["vapor_species"]
    save(path, result)
    counts = Counter(r["classification"] for r in result["rows"])
    print(path.name, result["elapsed_s"], len(result["rows"]), counts, flush=True)
    return result


def historical_replay(*, census=False):
    """Replay the unchanged A12 point, changing vapor support alone."""
    from importlib import import_module

    folder = RESULTS / "historical-a12"
    stage0 = import_module("analyses.amines.results.prototype.pz-stage0.run")
    replays = {}
    for label, vapor in (("as-archived", None), ("liquid-only", VAPOR)):
        with route_context(historical=True, vapor=vapor) as route:
            point = route.historical_point()
            path = folder / f"{label}-search.json.gz"
            spec = route.bind(point)
            replay = calibration_replay(spec)
            predictions = route.load(route.config["reference_predictions"])
            replay["archived_max_abs_delta"] = {
                group: max(
                    abs(r["value"] - p["value"])
                    for r, p in zip(replay["rows"], predictions, strict=True)
                    if r["group"] == group
                )
                for group in {r["group"] for r in replay["rows"]}
            }
            replay["endpoint_fingerprint"] = fingerprint(point)
            replay["vapor_species"] = route.config["vapor_species"]
            replay["wheel"] = WHEEL
            replay["diagnostics"] = calibration_diagnostics(route, spec, point, replay)
            # The retained solid method consumes a liquid-only problem.
            replay["freeman"] = freeman_check(route, point)
            replay["freeman_paper1_shared"] = freeman_check(
                route, stage0.fixed_shared_point(point)
            )
            replays[label] = replay
            save(folder / f"{label}-replay.json.gz", replay)
            if census:
                audit = search(route, point, audit=True)
                save(folder / f"{label}-audit.json.gz", audit)
                print(label, "audit", audit["elapsed_s"], len(audit["rows"]), flush=True)
                screened(route, dict(endpoint=point), path)
    records = [
        dict(
            identity=old["identity"],
            group=old["group"],
            unit=old["unit"],
            archived=old["value"],
            corrected=new["value"],
            delta=new["value"] - old["value"],
        )
        for old, new in zip(
            replays["as-archived"]["rows"], replays["liquid-only"]["rows"], strict=True
        )
    ]
    save(folder / "vapor-only-delta.json", dict(rows=records))


def extend_frontier(arm, through, *, from_unpenalized=False):
    """Continue from the December receipts with refreshed cuts and stronger penalties."""
    path = RESULTS / arm
    initial = 0 if from_unpenalized else {"reported": 3, "piperidine-permittivity": 2}[arm]
    if initial == 0:
        current = load(path / "unpenalized.json.gz")
        active = []
        prefix = "grid-only"
    else:
        job = load(path / f"round-{initial}" / "job.json.gz")
        current = load(path / f"round-{initial}" / "fit.json.gz")
        active = job["active"]
        prefix = "extension"
    screen = load(path / f"search-{initial}.json.gz")
    with route_context() as route:
        spec = route.bind(current["endpoint"])
        fitted_problems = {r["problem"] for r in spec.inputs["observations"]["fitted"]}
        for index in range(initial + 1, through + 1):
            if screen["endpoint_fingerprint"] != fingerprint(current["endpoint"]):
                raise ValueError("Cannot resume from a census for a different endpoint")
            if not any(r.get("liquid_descent") is not None for r in screen["rows"]):
                break
            directory = path / f"{prefix}-{index}"
            location = path / f"search-{prefix}-{index}.json.gz"
            cached = load(location) if location.exists() else {}
            if (
                prefix == "extension"
                and cached
                and not cached["unsearched"]
                and (directory / "fit.json.gz").exists()
            ):
                previous_job = load(directory / "job.json.gz")
                previous_fit = load(directory / "fit.json.gz")
                if (
                    fingerprint(previous_job["point"]) == screen["endpoint_fingerprint"]
                    and "endpoint" in previous_fit
                    and fingerprint(previous_fit["endpoint"]) == cached["endpoint_fingerprint"]
                ):
                    # The first reopened round is retained with its original
                    # cuts. Any subsequent fit still filters this cut pool.
                    current, screen, active = previous_fit, cached, previous_job["active"]
                    continue
            active = refresh_admissions(screen, active, fitted_problems)
            if not active:
                break
            result = guarded_penalty(
                directory, current["endpoint"], active,
                0.01 if index == 1 else 0.003 if index < 4 else 0.001,
            )
            if "endpoint" not in result and from_unpenalized:
                from .frontier import trace_repair

                repaired = trace_repair(route, directory, result)
                if repaired is not None:
                    active = repaired
                    location = path / f"search-{prefix}-{index}-trace.json.gz"
                    cached = load(location) if location.exists() else {}
                    result = guarded_penalty(
                        path / f"{prefix}-{index}-trace", current["endpoint"], active,
                        load(directory / "job.json.gz")["scale"],
                    )
            if "endpoint" in result:
                current = result
            stamp = fingerprint(current["endpoint"])
            if cached.get("endpoint_fingerprint") == stamp and not cached["unsearched"]:
                screen = cached
            elif stamp == screen["endpoint_fingerprint"]:
                save(location, dict(screen, unchanged=True))
            else:
                screen = screened(route, current, location)
            if "endpoint" not in result:
                break
    return current, screen, active


def interpolate(anchor, endpoint, fraction):
    """Interpolate in the declared affine PZ chart, respecting every diameter tie."""
    from copy import deepcopy
    from analyses.amines.model import target_identity, with_parameter_values

    point = deepcopy(endpoint)
    changes = {}
    for q, a in zip(point["coordinates"], anchor["coordinates"], strict=True):
        if q["name"] != a["name"]:
            raise ValueError("Cannot interpolate between different coordinate charts")
        v = a["origin"] + fraction * (q["origin"] - a["origin"])
        q["origin"] = v
        for f, t, m in q.get("targets", ()):
            changes[target_identity(point["parameters"], f, t)] = v * m
        if q.get("kind") == "reaction_coordinate":
            rx = next(
                r for r in point["reactions"]["aqueous"] if r["name"] == q["name"]
            )
            rx["correlation"][q["coefficient"]] = v
    point["parameters"] = with_parameter_values(point["parameters"], changes)
    return point


def no_descent(receipt):
    return not receipt["unsearched"] and all(
        r["classification"] == "passed" for r in receipt["rows"]
    )


def retreat(route, endpoint, active, folder):
    from copy import deepcopy
    from . import phase_pz

    trials = phase_pz.banks(route)

    def probe(point, states):
        phase_pz.init_worker(route, point, trials)
        return [phase_pz.evaluate((s, False)) for s in states]

    history = []
    anchors = []
    for family in ("piperazinium", "piperazinium-water", "all"):
        lower = deepcopy(endpoint)
        for q in lower["coordinates"]:
            if (
                q["name"] == "piperazinium/u"
                or family == "all"
                and q["name"].endswith("/u")
            ):
                q["origin"] = q["bounds"][0]
            if family == "piperazinium-water" and q["name"] == "piperazinium/water-k":
                # Raising binary k reduces the cation–water cross well depth.
                q["origin"] = q["bounds"][1]
        for fraction in (0.0, 0.25, 0.5, 0.75):
            anchors.append((family, fraction, interpolate(lower, endpoint, fraction)))
    for family, fraction, anchor in anchors:
        rows = probe(anchor, active)
        history.append(
            dict(reduced_attraction=family, anchor_fraction=fraction, rows=rows)
        )
        if any(r["classification"] != "passed" for r in rows):
            continue
        result = screened(
            route, dict(endpoint=anchor), folder / f"anchor-{family}-{fraction}.json.gz"
        )
        if no_descent(result):
            break
    else:
        save(folder / "retreat.json.gz", dict(history=history, verified_anchor=False))
        return None
    # Locate the last admissible segment on the admitted constraints, then
    # verify the returned endpoint on the entire stock/loading grid.
    high = 1.0
    for i in range(1, 101):
        low = 1 - i / 100
        rows = probe(interpolate(anchor, endpoint, low), active)
        history.append(dict(t=low, rows=rows))
        if all(r["classification"] == "passed" for r in rows):
            break
        high = low
    for _ in range(10):
        t = (low + high) / 2
        rows = probe(interpolate(anchor, endpoint, t), active)
        history.append(dict(t=t, rows=rows))
        if all(r["classification"] == "passed" for r in rows):
            low = t
        else:
            high = t
    point = interpolate(anchor, endpoint, low)
    record = dict(
        endpoint=point,
        report=dict(data_cost=calibration_replay(route.bind(point))["cost"]),
    )
    verified = screened(route, record, folder / "search-retreat.json.gz")
    passed = no_descent(verified)
    save(
        folder / "retreat.json.gz",
        dict(
            history=history,
            verified_anchor=True,
            t=low,
            endpoint=point,
            full_grid_candidate_passed=passed,
            selected_t=low if passed else 0.0,
        ),
    )
    if not passed:
        # The anchor itself has a complete grid receipt and is the verified
        # t=0 result when new descents defeat the active-state segment search.
        point = anchor
        record = dict(
            endpoint=point,
            report=dict(data_cost=calibration_replay(route.bind(point))["cost"]),
        )
        return record, result
    return record, verified


def stable_arm(arm, *, stage="screen"):
    path = RESULTS / arm
    current = load(path / "unpenalized.json.gz")
    with route_context() as route:
        if stage == "stabilize":
            screen = load(path / "search-0.json.gz")
            if screen["endpoint_fingerprint"] != fingerprint(current["endpoint"]):
                raise ValueError(
                    "Initial search and selected calibration endpoint differ"
                )
        else:
            if arm == "reported":
                screened(route, current, path / "audit.json.gz", audit=True)
            screen = screened(route, current, path / "search-0.json.gz")
        if stage == "initial":
            return
        if screen["unsearched"]:
            return
        if arm != "a12-control-12":
            current, screen, active = extend_frontier(arm, 6, from_unpenalized=True)
            if any(r.get("liquid_descent") is not None for r in screen["rows"]):
                solution = retreat(route, current["endpoint"], active, path / "anchor-grid-only")
                if solution is not None:
                    current, screen = solution
        save(
            path / "final.json.gz",
            dict(
                current,
                endpoint_fingerprint=fingerprint(current["endpoint"]),
                search_endpoint=screen["endpoint_fingerprint"],
                zero_descent_verified=no_descent(screen),
                stability_counts=dict(
                    Counter(r["classification"] for r in screen["rows"])
                ),
                liquid_descents=sum(
                    r.get("liquid_descent") is not None for r in screen["rows"]
                ),
            ),
        )


def score(arm):
    with route_context() as route:
        by_point = {}
        for endpoint in ("unpenalized", "final"):
            path = RESULTS / arm / f"{endpoint}.json.gz"
            if not path.exists():
                continue
            record = load(path)
            key = fingerprint(record["endpoint"]), record["report"]["data_cost"]
            if key not in by_point:
                by_point[key] = validation(route, record["endpoint"], key[1])
            scores = by_point[key]
            save(RESULTS / arm / f"validation-{endpoint}.json.gz", scores)
            if arm == "reported" and endpoint == "final":
                save(
                    RESULTS / arm / "freeman.json.gz",
                    freeman_check(route, record["endpoint"]),
                )


def summary():
    import csv
    from collections import defaultdict

    yi = {
        ("Hilliard D.5", "P_CO2"): 18.0,
        ("Ermatchkov 2006", "P_CO2"): 7.8,
        ("Hartono 2021", "P_CO2"): 7.8,
        ("Hartono 2021", "P_tot"): 20.4,
        ("Derks 2005", "P_CO2"): 27.9,
        ("Xu 2011", "P_CO2"): 22.3,
    }
    metrics, stability, endpoints, verdicts = [], [], [], {}
    for arm in ARMS:
        folder = RESULTS / arm
        final_path = folder / "final.json.gz"
        if final_path.exists():
            final = load(final_path)
            retreat_path = folder / "retreat.json.gz"
            retreat_record = load(retreat_path) if retreat_path.exists() else {}
            verdicts[arm] = dict(
                endpoint=final["search_endpoint"],
                zero_descent_verified=final["zero_descent_verified"],
                counts=final["stability_counts"],
                resolved_liquid=final["liquid_descents"],
                penalty_rounds=len(list(folder.glob("round-*/fit.json.gz"))),
                retreat_anchor_verified=retreat_record.get("verified_anchor"),
                retreat_fraction=retreat_record.get("selected_t"),
                tested_retreat_anchors=sum(
                    "anchor_fraction" in h for h in retreat_record.get("history", ())
                ),
                validation=f"{arm}/validation-final.json.gz",
            )
        for path in sorted(folder.glob("validation-*.json.gz")):
            label = path.name.removeprefix("validation-").removesuffix(".json.gz")
            data = load(path)
            groups = defaultdict(list)
            for r in data["rows"]:
                groups[r["campaign"], r["quantity"], "all"].append(r)
                if r["campaign"] == "Ermatchkov 2006":
                    groups[
                        r["campaign"],
                        r["quantity"],
                        "393 K" if r["T_K"] > 380 else "313/353 K",
                    ].append(r)
                if r["campaign"] == "Derks 2005":
                    groups[
                        r["campaign"],
                        r["quantity"],
                        "below 0.89 m" if r["mPZ"] < 0.89 else "at least 0.89 m",
                    ].append(r)
                    groups[
                        r["campaign"],
                        r["quantity"],
                        "loading > 1" if r["alpha_per_PZ"] > 1 else "loading <= 1",
                    ].append(r)
                if r["campaign"] == "Hilliard D.2" and r["quantity"] == "P_PZ":
                    groups[
                        r["campaign"],
                        r["quantity"],
                        "below 2 Pa" if r["observed"] < 2 else "at least 2 Pa",
                    ].append(r)
            for (source, q, part), rows in groups.items():
                passed = [r for r in rows if r["passed"] and r["predicted"] is not None]
                err = [r["predicted"] - r["observed"] for r in passed]
                metric = dict(
                    arm=arm,
                    endpoint=label,
                    campaign=source,
                    quantity=q,
                    subset=part,
                    role=" + ".join(sorted({r["role"] for r in rows})),
                    requested=len(rows),
                    passed=len(passed),
                    missed=sum(
                        not r["passed"] and r["predicted"] is not None for r in rows
                    ),
                    unavailable=sum(r["predicted"] is None for r in rows),
                    unit=rows[0]["unit"],
                    RMSE=math.sqrt(sum(v * v for v in err) / len(err)) if err else None,
                )
                aard = (
                    100
                    * sum(abs(r["predicted"] / r["observed"] - 1) for r in passed)
                    / len(passed)
                    if passed
                    and all(r["observed"] for r in passed)
                    and rows[0]["unit"] == "Pa"
                    else None
                )
                metric["AARD_percent"] = aard if len(passed) == len(rows) else None
                metric["available_row_AARD_percent"] = aard
                metric["Yi_Table_3_percent"] = (
                    yi.get((source, q)) if part == "all" else None
                )
                metrics.append(metric)
            unc = (
                data["diagnostics"]
                .get("uncertainty", {})
                .get("conditional_standard_error", {})
            )
            endpoints.append(
                dict(
                    arm=arm,
                    endpoint=label,
                    data_cost=data["replay"]["cost"],
                    replay_relative_difference=data["replay_relative_difference"],
                    bicarbonate_k_SE=unc.get("piperazinium/bicarbonate-k"),
                )
            )
        for path in sorted(
            list(folder.glob("search*.json.gz"))
            + list(folder.glob("anchor*.json.gz"))
            + list(folder.glob("audit.json.gz"))
        ):
            data = load(path)
            counts = Counter(r["classification"] for r in data["rows"])
            stability.append(
                dict(
                    arm=arm,
                    search=path.name,
                    reused_from_round=data.get("unchanged_since_round"),
                    expected=data["expected"],
                    seconds=data["elapsed_s"],
                    searched=len(data["rows"]),
                    passed=counts["passed"],
                    missed=counts["descent"],
                    optimized_resolved=sum(
                        bool(r.get("optimized_descents")) for r in data["rows"]
                    ),
                    supplied_negative=sum(
                        r.get("supplied", {}).get("minimum") is not None
                        and r["supplied"]["minimum"] < 0
                        for r in data["rows"]
                    ),
                    unavailable=counts["unavailable"] + len(data["unsearched"]),
                    unsearched=len(data["unsearched"]),
                    liquid_descents=sum(
                        r.get("liquid_descent") is not None for r in data["rows"]
                    ),
                    fallback=sum(bool(r.get("fallback")) for r in data["rows"]),
                    parity=sum(
                        r.get("minimum_parity", False)
                        and r.get("descent_parity", False)
                        for r in data["rows"]
                    )
                    if path.name.startswith("audit")
                    else None,
                )
            )
    for file, rows in (("campaigns.csv", metrics), ("stability.csv", stability)):
        if rows:
            with (RESULTS / file).open("w", newline="") as stream:
                writer = csv.DictWriter(
                    stream, fieldnames=rows[0].keys(), lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(rows)
    compact = dict(
        wheel=WHEEL,
        calibration=dict(Hilliard_D5=62, Ermatchkov_NMR=232),
        endpoints=endpoints,
        final_verdicts=verdicts,
        stability=stability,
        penalty_memory={
            str(f.relative_to(RESULTS)): load(f)
            for f in sorted(RESULTS.glob("*/round-*/memory.json"))
        },
        freeman=(
            load(RESULTS / "reported/freeman.json.gz")
            if (RESULTS / "reported/freeman.json.gz").exists()
            else None
        ),
    )
    save(RESULTS / "summary.json", compact)
    save(
        RESULTS / "summary.json.gz",
        dict(
            compact,
            campaigns=metrics,
            source_exclusions={
                "Kamps 2003": "One precipitated row excluded; corrected 2006 temperatures, original measured pressure.",
                "Dugas 2011": "Retained all 43 Table 2 rows; scored the 16 observations at 80/100 C after removing 2009 overlap.",
                "Hartono 2013": "One binary outlier excluded from the 23-row calibration and replayed separately.",
            },
        ),
    )


def main():
    if (
        os.environ.get("AGENT_HEAVY_CORES") != "3"
        or os.environ.get("OMP_NUM_THREADS") != "1"
    ):
        raise ValueError("Set AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "step",
        choices=[
            "fit",
            "penalty",
            "select",
            "screen",
            "initial",
            "stabilize",
            "upstream",
            "historical-replay",
            "historical-census",
            "extend",
            "compare",
            "diagnose",
            "score",
            "summary",
            "all",
        ],
    )
    parser.add_argument("--arm", choices=ARMS)
    parser.add_argument("--start", choices=["A12", "neutral"])
    parser.add_argument("--path", type=Path)
    parser.add_argument("--through", type=int, choices=range(1, 7), default=6)
    parser.add_argument("--from-unpenalized", action="store_true")
    parser.add_argument("--label")
    parser.add_argument("--anchor", action="store_true")
    args = parser.parse_args()
    if args.step in ("historical-replay", "historical-census"):
        historical_replay(census=args.step == "historical-census")
        return
    if args.step == "extend":
        extend_frontier(args.arm, args.through, from_unpenalized=args.from_unpenalized)
        return
    if args.step == "compare":
        from .evidence import compare

        compare()
        return
    if args.step == "diagnose":
        from .frontier import diagnose

        diagnose(args.arm, args.label, anchor=args.anchor)
        return
    if args.step in ("all", "upstream"):
        from .pz import upstream_replay

        with route_context() as route:
            save(RESULTS / "upstream.json.gz", upstream_replay(route))
        if args.step == "upstream":
            return
    if args.step == "summary":
        summary()
        return
    if args.step == "penalty":
        penalty(args.path)
        return
    for arm in (args.arm,) if args.arm else ARMS:
        if args.step in ("all", "fit"):
            for label in (args.start,) if args.start else ("A12", "neutral"):
                fit(arm, label)
        if args.step in ("all", "select"):
            select(arm)
        if args.step in ("all", "screen", "initial", "stabilize"):
            stable_arm(arm, stage=args.step)
        if args.step in ("all", "score"):
            score(arm)
    if args.step == "all":
        summary()


if __name__ == "__main__":
    main()

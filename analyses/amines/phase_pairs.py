"""Recover the lower-Gibbs pairs behind the submitted phase searches."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import copy
import importlib
import math
from multiprocessing import get_context
from pathlib import Path
from time import monotonic, process_time
import warnings

from epcsaft import _core, equilibrium as eq, regression as reg

from . import fit, phase
from .phase_completion import SUBMISSION
from .records import ROOT, read
from .wheel import locked_archive, verify


def solve_record(_compiled, result):
    return dict(message=result.message, amounts_mol=list(result.amounts),
                compositions=[list(result.phase_mole_fractions(i)) for i in range(len(result.amounts))],
                densities_mol_m3=list(result.molar_densities), packings=list(result.packing_fractions),
                residuals=list(result.residuals), iterations=result.iterations,
                requested_tolerance_met=result.requested_tolerance_met,
                topology_event=result.topology_event.name,
                reduced_hessian_minimum=result.reduced_hessian_minimum)


def confirmed(row):
    return next((attempt for attempt in row.get("attempts", ()) if attempt["confirmed"]), None)


def bind(declaration, point, rows, origins):
    global route, spec, states, neighbors
    verify()
    route = fit.route_for(declaration)
    spec = route.bind(point)
    states, neighbors = rows, origins
    warnings.simplefilter("ignore", category=phase.epcsaft.DomainWarning)


def fixed_parent(entry):
    item = phase.stability_row(route, spec, states[entry["key"]], 1.0)
    problem = item.problem
    if item.pressure_reference is not None:
        problem.pressure = type(problem.pressure).fixed(entry["pressure_Pa"])
    assert (problem.temperature.value, problem.pressure.value, list(problem.feed.values)) == (
        entry["temperature_K"], entry["pressure_Pa"], entry["feed_mol"])
    return problem


def continuation(entry, target, parent_g):
    temperature, pressure, feed = entry["temperature_K"], entry["pressure_Pa"], entry["feed_mol"]

    def distance(origin):
        other_feed = origin["feed_mol"]
        return (40 * math.dist([n / sum(feed) for n in feed], [n / sum(other_feed) for n in other_feed])
                + abs(temperature - origin["temperature_K"]) / 40
                + abs(math.log(pressure / origin["pressure_Pa"])) / 4)

    paths = []
    for origin in sorted(neighbors, key=distance)[:4]:
        seed = confirmed(origin)
        guesses = list(zip(seed["phases"], seed["packings"], strict=True))
        coordinate, step, prior = 0.0, 0.25, None
        path = dict(seed=origin["key"], steps=[])
        paths.append(path)
        while True:
            trial = min(coordinate + step, 1.0) if prior is not None else 0.0
            if trial == 0:
                problem = fixed_parent(origin)
            elif trial == 1:
                problem = target
            else:
                problem = fixed_parent(entry)
                T, P, amounts = origin["temperature_K"], origin["pressure_Pa"], origin["feed_mol"]
                problem.temperature = type(problem.temperature).fixed(T + trial * (temperature - T))
                problem.pressure = type(problem.pressure).fixed(math.exp(math.log(P) + trial * math.log(pressure / P)))
                inventory = problem.feed
                inventory.values = [a + trial * (b - a) for a, b in zip(amounts, feed, strict=True)]
                problem.feed = inventory
            latest = []

            def inspect(compiled, solved):
                latest.append(solved)
                return solve_record(compiled, solved)

            try:
                attempt = phase.coexistence(
                    spec, problem, parent_g if trial == 1 else None, guesses, inspect=inspect, start=prior
                )
            except (ValueError, RuntimeError) as error:
                attempt = dict(confirmed=False, message=str(error))
            path["steps"].append(dict(path=trial, T_K=problem.temperature.value, P_Pa=problem.pressure.value,
                                     feed_mol=list(problem.feed.values), pair=attempt))
            if attempt["confirmed"]:
                return paths, True
            if attempt.get("distinct") and attempt["diagnostics"]["physical_checks_pass"]:
                if trial == 1:
                    break
                prior = latest[0]
                guesses = list(zip(attempt["phases"], attempt["packings"], strict=True))
                coordinate, step = trial, min(0.25, 2 * step)
            elif prior is not None and step > 1/64:
                step /= 2
            else:
                break
    return paths, False


def split_starts(spec, problem, original, parent_g, report):
    """Carve a positive fraction of a trial out of the original phase inventory."""
    model = spec.model
    compiled = eq.compile_problem(model, problem)
    support = [i for i in range(len(spec.parameters.component_ids)) if i not in compiled.removed_species]
    native = problem._native(model) if isinstance(problem, eq.Problem) else problem
    phases = native.phases
    native.phases = [phase.assemblage_phase(phases[0], name, "Liquid", support) for name in ("L1", "L2")]
    try:
        return split_start_attempts(spec, native, support, original, parent_g, report)
    finally:
        native.phases = phases


def split_start_attempts(spec, native, support, original, parent_g, report):
    model = spec.model
    pair_compiled = eq.compile_problem(model, native)
    x0, total = original.phase_mole_fractions(0), original.amounts[0]
    trials = [
        t for t in report.trials
        if t.quantities.get("density_side") == 2
        and (t.resolved_descent or t.quantities["tpd_over_rt"] <
             -t.quantities.get("descent_error_estimate_over_rt", math.inf))
    ]
    attempts = []
    for trial in sorted(trials, key=lambda t: t.quantities["tpd_over_rt"])[:3]:
        q, x = trial.quantities, list(trial.composition)
        rho = 1 / q["volume_m3_per_mol"]
        packing = q.get("packing_fraction", rho * model._model.packing_fraction_coefficient(original.temperature, x))
        largest = min(x0[i] / x[i] for i in support if x[i] > 0)
        fractions = [ratio * largest for ratio in (0.01, 0.1, 0.5, 0.9) if 0 < ratio * largest < 1]
        row = dict(seed=trial.seed, composition=x, packing=packing, quantities=dict(q),
                   maximum_fraction=largest, starts=fractions, pairs=[])
        attempts.append(row)
        if not fractions:
            continue
        starts = [
            eq.EquilibriumStart(amounts=[total * (1-f), total * f],
                                compositions=[[(x0[i] - f * x[i]) / (1-f) for i in support], [x[i] for i in support]],
                                packing_fractions=[original.packing_fractions[0], packing])
            for f in fractions
        ]
        limits = eq.EquilibriumWorkLimits(attempts=len(starts), attempt_iterations=400, iterations=400 * len(starts))
        batch = _core.solve_equilibrium_starts(model._model, native, starts, limits)
        row["causes"] = list(batch.causes)
        row["pairs"] = [
            phase.coexistence_result(spec, native, parent_g, pair_compiled, result, inspect=solve_record)
            if result is not None else dict(confirmed=False, message=cause)
            for result, cause in zip(batch.results, batch.causes, strict=True)
        ]
        if any(pair["confirmed"] for pair in row["pairs"]):
            return attempts, True
    return attempts, False


def search_entry(entry):
    verify()
    start = process_time()
    key = entry["key"]
    item = phase.stability_row(route, spec, states[key], 1.0)
    prediction = reg.predict(spec.model, item)
    parent, original = fixed_parent(entry), prediction.solved
    assert original is not None and original.pressure == entry["pressure_Pa"]
    closure = phase.physical(spec, parent, original)
    assert closure["physical_checks_pass"]
    compiled = eq.compile_problem(spec.model, parent)
    report = prediction.stability.report
    parent_g = phase.gibbs(compiled, original, report)
    paths, found = continuation(entry, parent, parent_g)
    row = dict(key=key, T_K=original.temperature, P_Pa=original.pressure, feed_mol=list(parent.feed.values),
               parent=closure, native=phase.trials(report), parent_gibbs_RT_mol=parent_g, continuation=paths)
    if not found:
        state = states[key]
        template = spec.problems[state["problem"]] if "problem" in state else next(
            problem for problem in spec.problems.values() if problem.reactions
        )
        problem = eq.Problem(T=original.temperature, P=original.pressure, feed=eq.Amounts(
            dict(zip(spec.parameters.component_ids, parent.feed.values, strict=True))),
            row_tolerance=parent.row_tolerance, reactions=template.reactions, neutral_reference=template.neutral_reference,
            phases=[eq.Phase("L", kind="liquid", support=route.config["species"])])
        reconstructed = eq.solve_equilibrium(spec.model, problem)
        assert math.dist(original.mole_fractions, reconstructed.mole_fractions) < 1e-10
        assert abs(original.molar_densities[0] / reconstructed.molar_densities[0] - 1) < 1e-10
        row["carved_starts"], found = split_starts(spec, problem, original, parent_g, report)
    return dict(row, outcome="two liquids" if found else "open", cpu_seconds=process_time()-start)


def binary(declaration, point):
    bind(declaration, point, {}, [])
    T, P = 422.04, 1466000.0

    def problem(x):
        parent = spec.problem("zero-liquid", dict(T=T, P=P, water=(1-x)/x))
        spec.problems["binary"] = parent
        return parent, phase.stability_row(route, spec, dict(problem="binary"), 1.0)

    seed_guesses = []
    for x in (0.035, 0.135):
        _, item = problem(x)
        result = eq.solve_equilibrium(spec.model, item.problem)
        seed_guesses.append((list(result.phase_mole_fractions(0)), result.packing_fractions[0]))

    path, previous = [], None
    for x in (0.05, 0.04, 0.06, 0.07, 0.08, 0.10, 0.11, 0.12):
        high, item = problem(x)
        parent = item.problem
        prediction = reg.predict(spec.model, item)
        compiled = eq.compile_problem(spec.model, parent)
        central, report = prediction.solved, prediction.stability.report
        closure = phase.physical(spec, parent, central)
        assert closure["physical_checks_pass"]
        g = phase.gibbs(compiled, central, report)
        latest = []

        def inspect(compiled, solved):
            latest.append(solved)
            evidence = solve_record(compiled, solved)
            if solved.requested_tolerance_met and len(solved.amounts) == 2:
                present = eq.stability_test(compiled, solved).present_phases
                evidence["molar_gibbs_error_terms"] = [
                    {term: values[term] for term in phase.ERROR_TERMS} for values in present]
            return evidence

        candidate = phase.coexistence(spec, parent, g, seed_guesses, inspect=inspect, start=previous)
        row = dict(key=f"binary:{T}:{x}", T_K=T, P_Pa=P, x_MDEA=x, feed_mol=list(parent.feed.values),
                   parent=closure, parent_gibbs_RT_mol=g, native=phase.trials(report), pair=candidate)
        if candidate["confirmed"]:
            row["outcome"] = "two liquids"
            # The lean endpoint is a check off the advancing branch.
            if x != 0.04:
                previous = latest[0]
                seed_guesses = list(zip(candidate["phases"], candidate["packings"], strict=True))
        elif x == 0.12:
            row["carved_starts"], recovered = split_starts(spec, high, central, g, report)
            row["molar_gibbs_error_terms"] = [
                {term: values[term] for term in phase.ERROR_TERMS} for values in report.present_phases]
            if recovered:
                row["outcome"] = "two liquids"
            else:
                assert candidate["diagnostics"]["physical_checks_pass"] and candidate["distinct"]
                assert 0 < candidate["Gibbs_decrease_over_RT_mol"] <= candidate["numerical_error_over_RT_mol"]
                row["outcome"] = "paired Gibbs decrease below numerical resolution"
        else:
            row["outcome"] = "open"
        path.append(row)
    return path


def vapor_pairs(declaration, point, submitted):
    """Check the liquid root of each retained measurement-derived L+V pair."""
    bind(declaration, point, {}, [])
    rows = []
    for entry in submitted["classifications"]:
        if entry["key"].startswith("grid:"):
            continue
        pair = entry["liquid_vapor"]
        liquid, vapor = pair["phases"]
        T, P, tolerance = pair["T_K"], pair["pressure_Pa"], pair["row_tolerance"]
        density = liquid["density_mol_m3"]
        roots = phase.pressure_roots(spec.model, T, P, liquid["x"], density)
        assert entry["feed_mol"] == pair["feed_mol"] and entry["pressure_Pa"] == P and entry["temperature_K"] == T
        assert phase.phase_closure(entry["parent"], P, tolerance)
        assert phase.phase_closure(pair, P, tolerance)
        assert min(pair["amounts_mol"]) > 0 and phase.distinct_phases(
            [liquid["x"], vapor["x"]], [density, vapor["density_mol_m3"]])
        assert any(root["returned"] == "liquid" for root in phase.matched(roots, tolerance, density))
        assert phase.vapor_trace_connected(pair["vapor_trace"], vapor["density_mol_m3"])
        assert pair["Gibbs_decrease_over_RT_mol"] > pair["numerical_error_over_RT_mol"]
        rows.append(dict(key=entry["key"], parent=entry["parent"], liquid_roots=roots, pair=pair,
                         outcome="liquid plus vapor-connected phase"))
    return rows


def recover_descent(entry):
    """Dispatch a new descent using the actual stage's parent and pair evidence."""
    key = entry["key"]
    if pair := confirmed(entry):
        return dict(key=key, outcome="two liquids", pair=pair)
    pair = entry.get("liquid_vapor", {})
    if pair.get("qualified"):
        liquid, _ = pair["phases"]
        T, P, tolerance = pair["T_K"], pair["pressure_Pa"], pair["row_tolerance"]
        roots = phase.pressure_roots(spec.model, T, P, liquid["x"], liquid["density_mol_m3"])
        if (phase.phase_closure(entry["parent"], P, tolerance) and phase.phase_closure(pair, P, tolerance)
                and min(pair["amounts_mol"]) > 0
                and phase.vapor_trace_connected(pair["vapor_trace"], pair["phases"][1]["density_mol_m3"])
                and pair["Gibbs_decrease_over_RT_mol"] > pair["numerical_error_over_RT_mol"]
                and any(root["returned"] == "liquid" for root in phase.matched(roots, tolerance, liquid["density_mol_m3"]))):
            return dict(key=key, outcome="liquid plus vapor-connected phase", pair=pair, liquid_roots=roots)
        return dict(key=key, outcome="open", blocker="L+V pair misses closure, positivity, vapor connection, Gibbs decrease or liquid-root check", pair=pair, liquid_roots=roots)
    state = states[key]
    try:
        if "binary_x" not in state:
            if not entry.get("parent", {}).get("physical_checks_pass"):
                return dict(key=key, outcome="open", blocker="Descent parent is missing closure", evidence=entry)
            row = search_entry(entry)
            if row["outcome"] == "open":
                row["blocker"] = "Descent lacks a distinct, closed lower-Gibbs pair"
            return row
        x = state["binary_x"]
        problem = spec.problem("zero-liquid", dict(T=state["T"], P=state["P"], water=(1 - x) / x))
        spec.problems[key] = problem
        item = phase.stability_row(route, spec, dict(key=key, problem=key), 1.)
        prediction = reg.predict(spec.model, item)
        result = prediction.solved
        closure = phase.physical(spec, item.problem, result)
        row = dict(key=key, T_K=result.temperature, P_Pa=result.pressure, feed_mol=list(item.problem.feed.values),
                   outcome="open", parent=closure)
        if not closure["physical_checks_pass"]:
            return dict(row, blocker="Reactive binary parent misses scaled closure")
        report = prediction.stability.report
        parent_g = phase.gibbs(eq.compile_problem(spec.model, item.problem), result, report)
        carved, recovered = split_starts(spec, problem, result, parent_g, report)
        row.update(parent_gibbs_RT_mol=parent_g, native=phase.trials(report), carved_starts=carved)
        return dict(row, outcome="two liquids") if recovered else dict(
            row, blocker="Reactive binary descent lacks a distinct, closed lower-Gibbs pair")
    except (AssertionError, ValueError, RuntimeError, TypeError, AttributeError) as error:
        return dict(key=key, outcome="open", blocker=f"{type(error).__name__}: {error}", evidence=entry)


def run(amine, name, protocol, target, *, declaration=None, endpoint=None, source=None, workers=3):
    module = importlib.import_module(f"{__package__}.{amine}")
    declaration = declaration if declaration is not None else module.FIT_SETS[name]
    point, selection = fit.retained_endpoint(declaration) if endpoint is None else endpoint
    source = source or declaration["retained"].parent / "phase" / f"{protocol}.json.gz"
    new_screen = endpoint is not None or source != declaration["retained"].parent / "phase" / f"{protocol}.json.gz"
    submitted = read(source)
    assert verify() == submitted["wheel"] and selection["endpoint_fingerprint"] == submitted["endpoint_fingerprint"]
    record = dict(submission=SUBMISSION, wheel=verify(), engine_commit=locked_archive()[0].parent.name.removeprefix("main-"),
                  endpoint_fingerprint=selection["endpoint_fingerprint"], source=source.relative_to(ROOT).as_posix())
    begin = monotonic()
    if new_screen:
        route = fit.route_for(declaration)
        if protocol == "reactive-zero-loading":
            by_key = {r["key"]: dict(T=r["T_K"], P=r["pressure_Pa"], binary_x=r["x_MDEA"])
                      for r in submitted["rows"]}
            candidates = [r for r in submitted["rows"] if phase.search_descent(r["search"])]
            neighbors = []
        else:
            by_key = {r["key"]: r for r in phase.states(route, route.bind(point))}
            classifications = {r["key"]: r for r in submitted.get("classifications", ())}
            candidates = [classifications.get(r["key"], dict(key=r["key"], search=r))
                          for r in submitted["rows"] if r["key"] not in submitted.get("aliases", {})
                          and phase.search_descent(r)]
            neighbors = [r for r in candidates if confirmed(r)]
        record["stage_fingerprint"] = fit.fingerprint(submitted)
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork"), initializer=bind,
                                 initargs=(declaration, point, by_key, neighbors)) as pool:
            record.update(workers=workers, rows=list(pool.map(recover_descent, candidates)))
    elif protocol == "reactive-zero-loading":
        record.update(workers=1, rows=binary(declaration, point))
    elif amine == "mdea":
        record.update(workers=1, rows=vapor_pairs(declaration, point, submitted))
    else:
        route = fit.route_for(declaration)
        by_key = {row["key"]: row for row in phase.states(route, route.bind(point))}
        neighbors = [row for row in submitted["classifications"] if confirmed(row)]
        pending = [row for row in submitted["classifications"] if not confirmed(row) and not row["liquid_vapor"]["qualified"]]
        with ProcessPoolExecutor(max_workers=3, mp_context=get_context("fork"), initializer=bind,
                                 initargs=(declaration, point, by_key, neighbors)) as pool:
            record.update(workers=3, rows=list(pool.map(search_entry, pending)))
    record.update(seconds=monotonic()-begin, outcomes=dict(Counter(r["outcome"] for r in record["rows"])))
    fit.save(target, record)
    print(target, record["outcomes"], round(record["seconds"], 1), flush=True)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amine")
    parser.add_argument("fit_set")
    parser.add_argument("protocol")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.amine, args.fit_set, args.protocol, args.output)


if __name__ == "__main__":
    main()

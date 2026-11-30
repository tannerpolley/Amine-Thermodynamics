"""Replay the finite searches from the submitted phase populations for #441."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import importlib
from multiprocessing import get_context
from pathlib import Path
from time import monotonic, process_time
import warnings

from epcsaft import equilibrium as eq, regression as reg

from . import fit, phase
from .records import ROOT, read
from .wheel import locked_archive, verify

SUBMISSION = "ed13af60e39f1160dc52b87ad386ec5a5ef53e"
FINITE_NEGATIVE = phase.FINITE_NEGATIVE


def trial_bank(amine, route, protocol):
    if protocol == "measured":
        return phase.measured_trial_bank()
    if protocol == "reactive-zero-loading":
        return []
    return phase.phase_trial_banks(amine, route)[protocol]


def bind_worker(declaration, point, bank):
    global route, spec, supplied
    verify()
    route = fit.route_for(declaration)
    spec = route.bind(point)
    supplied = phase.SuppliedTrials(spec, bank)
    warnings.simplefilter("ignore", category=phase.epcsaft.DomainWarning)


def supplied_dispositions(item, state, parent, compiled, *, recorded=None, bank_trials=None):
    supplied_trials = supplied if bank_trials is None else bank_trials
    spec = supplied_trials.spec
    bank = supplied_trials.witnesses
    if isinstance(bank, dict):
        bank = bank.get(state["key"], ())
    support = frozenset(range(len(spec.parameters.component_ids))) - set(compiled.removed_species)
    # Cache by native support for shared banks and by physical trial identities for preparation.
    if supplied_trials.witnesses is bank and support in supplied_trials.by_support:
        phases, repeated, identities = supplied_trials.by_support[support]
    else:
        phases, repeated, identities = supplied_trials.applicable(item, bank, support)
        if supplied_trials.witnesses is bank:
            supplied_trials.by_support[support] = phases, repeated, identities
    evidence = dict(declared=len(bank), excluded=len(bank) - len(repeated), counts={},
                    minimum_tpd_over_rt=None, negative_trials=[], incomplete_trials=[])
    if recorded is not None:
        counts = recorded["supplied_trial_counts"]
        assert counts == dict(available=len(repeated), unavailable=0, not_applicable=evidence["excluded"])
        minimum = recorded.get("supplied_minimum_tpd")
        assert not recorded.get("supplied_trial_evidence") and (minimum is None or minimum >= 0)
        evidence.update(counts={"evaluated": counts["available"]}, minimum_tpd_over_rt=minimum,
                        submitted_dispositions=True)
        return evidence
    if not phases:
        evidence["counts"] = {"evaluated": 0}
        return evidence
    prepared_key = parent.temperature, identities
    if supplied_trials.prepared is None or supplied_trials.prepared[0] != prepared_key:
        supplied_trials.prepared = prepared_key, eq.prepare_supplied_trials(spec.model, parent.temperature, phases)
    options = eq.StabilityOptions()
    options.prepared_trials = supplied_trials.prepared[1]
    report = eq.stability_test(compiled, parent, options)
    if len(report.trials) != len(phases):
        evidence["message"] = report.message
        return evidence
    counts = Counter({"evaluated": 0})
    for index, (trial_index, witness) in enumerate(repeated):
        trial = report.trials[trial_index]
        counts[trial.evidence] += 1
        if trial.evidence != "evaluated":
            evidence["incomplete_trials"].append(dict(index=index, message=trial.message, witness=witness))
            continue
        tpd = trial.quantities["tpd_over_rt"]
        previous = evidence["minimum_tpd_over_rt"]
        evidence["minimum_tpd_over_rt"] = tpd if previous is None else min(tpd, previous)
        if tpd < 0:
            evidence["negative_trials"].append(dict(index=index, witness=witness, quantities=dict(trial.quantities)))
    evidence["counts"] = dict(counts)
    return evidence


def finite_negative(parent, native, bank):
    return (parent["physical_checks_pass"] and phase.no_descent(native["completed"], native["trials"])
            and phase.supplied_complete(bank["counts"], bank["excluded"], bank["declared"])
            and not bank["negative_trials"])


def replay_search(task):
    state, prior, supplied_replay = task
    begin = monotonic()
    output = dict(key=state["key"], submitted={k: prior.get(k) for k in
                  ("status", "message", "value", "raw_minimum", "uncertainty", "completed", "no_descent_in_trial_set")})
    if "binary_x" in state and state.get("reactive"):
        key = state["key"]
        x = state["binary_x"]
        spec.problems[key] = spec.problem("zero-liquid", dict(T=state["T"], P=state["P"], water=(1 - x) / x))
        state = dict(key=key, problem=key)
    metadata = {}
    try:
        item = phase.stability_row(route, spec, state, 1.0, metadata=metadata)
        output.update(metadata)
        prediction = reg.predict(spec.model, item)
        output["prediction"] = phase.stability_payload(prediction)
        if prediction.solved is None or prediction.stability is None:
            return dict(output, error=prediction.message, seconds=monotonic()-begin)
        problem, parent = item.problem, prediction.solved
        if prediction.pressure_reference is not None:
            problem.pressure = type(problem.pressure).fixed(prediction.pressure_reference.value * item.pressure_ratio)
            assert prediction.pressure_reference.value == prior["pressure_Pa"]
        assert problem.pressure.value == parent.pressure
        output.update(T_K=parent.temperature, P_Pa=parent.pressure, feed_mol=list(problem.feed.values),
                      parent=phase.physical(spec, problem, parent))
        report = prediction.stability.report
        trials = phase.trials(report)
        output["native"] = dict(completed=report.completed, no_descent=report.no_descent_in_trial_set,
                                trials=trials)
        compiled = eq.compile_problem(spec.model, problem)
        supplied_parent_closed = True
        if supplied_replay and prior["supplied_trial_counts"]["available"]:
            supplied_parent = eq.solve_equilibrium(spec.model, problem)
            assert supplied_parent.pressure == prior["supplied_parent_pressure_Pa"]
            output["supplied_parent"] = phase.physical(spec, problem, supplied_parent)
            supplied_parent_closed = output["supplied_parent"]["physical_checks_pass"]
        else:
            supplied_parent = parent
        supplied_result = supplied_dispositions(item, state, supplied_parent, compiled,
                                                recorded=prior if supplied_replay == "reuse" else None)
        if supplied_replay == "pilot":
            assert supplied_result["minimum_tpd_over_rt"] == prior.get("supplied_minimum_tpd")
            assert supplied_result["counts"]["evaluated"] == prior["supplied_trial_counts"]["available"]
            supplied_result["submitted_minimum_reproduced"] = True
        output["supplied"] = supplied_result
        if supplied_parent_closed and finite_negative(output["parent"], output["native"], supplied_result):
            output["outcome"] = FINITE_NEGATIVE
    except (ValueError, RuntimeError) as exc:
        output["error"] = str(exc)
    return dict(output, seconds=monotonic()-begin)


def replay_measured(prior):
    begin = monotonic()
    base = dict(key=prior["identity"], T_K=prior["T_K"], P_Pa=prior["P_Pa"], feed_mol=prior["feed_mol"])
    if "parent" not in prior:
        return dict(base, outcome="open", blocker=prior["cause"], seconds=monotonic()-begin)
    problem, bubble_pressure = phase.measured_parent(spec, prior)
    parent = eq.solve_equilibrium(spec.model, problem)
    closure = phase.physical(spec, problem._native(spec.parameters), parent)
    # The submitted counts can be reused only with the identical consumed parent.
    exact = bubble_pressure == prior["bubble_Pa"] and closure == prior["parent"]
    report = eq.stability_test(eq.compile_problem(spec.model, problem), parent, eq.StabilityOptions())
    trials = phase.trials(report)
    bank_size = len(supplied.witnesses) + 1  # The ion-rich trial constructed per measured parent.
    if not exact:
        replay = phase.measured_search(spec, prior, supplied.witnesses)
        assert replay.get("parent") == closure
    else:
        replay = prior
    counts = replay["supplied_counts"]
    supplied_clean = replay["available"] and not replay["descent"]
    base.update(parent=closure, exact_parent_reuse=exact, supplied_counts=counts, supplied_declared=bank_size,
                native=dict(completed=report.completed, no_descent=report.no_descent_in_trial_set, trials=trials))
    if (closure["physical_checks_pass"] and phase.no_descent(report.completed, trials)
            and phase.supplied_complete(counts, 0, bank_size) and supplied_clean):
        base["outcome"] = FINITE_NEGATIVE
    else:
        evidence = dict(counts=counts, excluded=0, declared=bank_size,
                        negative_trials=[prior["identity"]] if replay["descent"] else [])
        base["blocker"] = (phase.completion_blocker(closure, base["native"], evidence)
                           if supplied_clean or evidence["negative_trials"] else replay["cause"])
    return dict(base, seconds=monotonic()-begin)


def replay_task(task):
    begin = process_time()
    if isinstance(task, dict):
        record = replay_measured(task)
    else:
        record = replay_search(task)
    return dict(record, cpu_seconds=process_time()-begin)


def run(amine, name, protocol, target, *, workers=3, declaration=None, endpoint=None, source=None):
    module = importlib.import_module(f"{__package__}.{amine}")
    declaration = declaration if declaration is not None else module.FIT_SETS[name]
    point, selection = fit.retained_endpoint(declaration) if endpoint is None else endpoint
    route = fit.route_for(declaration)
    source = source or declaration["retained"].parent / "phase" / f"{protocol}.json.gz"
    new_screen = endpoint is not None or source != declaration["retained"].parent / "phase" / f"{protocol}.json.gz"
    submitted = read(source)
    assert verify() == submitted["wheel"]
    assert selection["endpoint_fingerprint"] == submitted["endpoint_fingerprint"]
    spec = route.bind(point)
    if protocol == "measured":
        states = []
    elif protocol == "reactive-zero-loading":
        states = [dict(key=r["key"], T=r["T_K"], P=r["pressure_Pa"], binary_x=r["x_MDEA"], reactive=True)
                  for r in submitted["rows"]]
    else:
        states = phase.states(route, spec)
    by_key = {state["key"]: state for state in states}
    aliases = submitted.get("aliases", {})
    if protocol == "measured":
        tasks = submitted["rows"]
    else:
        tasks = [(by_key[row["key"]], row.get("search", row), None) for row in submitted["rows"]
                 if row["key"] not in aliases and (amine != "mdea" or not row["key"].startswith("grid:"))
                 and (protocol == "reactive-zero-loading" or not phase.search_descent(row))]
    if not new_screen and (amine, name, protocol) == ("amp", "reported", "supplied"):
        # The submitted report already accounts for every supplied trial.
        # Replay the supplied parent and native report, and reproduce minima
        # at both ends of each applicable-trial count before reusing counts.
        by_count = {}
        for state, row, _ in tasks:
            by_count.setdefault(row["supplied_trial_counts"]["available"], []).append(state["key"])
        pilots = {key for keys in by_count.values() for key in (keys[0], keys[-1])}
        tasks = [(state, row, "pilot" if state["key"] in pilots else "reuse") for state, row, _ in tasks]
    bank = trial_bank(amine, route, protocol)
    if isinstance(bank, list) and bank and protocol != "measured":
        # Prepared supplied trials are temperature-specific. Reuse them across
        # parents at the same temperature without changing any trial inputs.
        cap_temperatures = {
            r["identity"]: spec.problems[r["initial"]].T
            for role in ("fitted", "comparisons") for r in spec.inputs["observations"][role]
            if r["constructor"] == "saturation_capped_addition_enthalpy"
        }

        def temperature(task):
            state = task[0]
            if "T" in state:
                return state["T"]
            if "problem" in state:
                return spec.problems[state["problem"]].T
            return cap_temperatures[state["cap_record"]]

        tasks.sort(key=temperature)
    record = dict(submission=SUBMISSION, wheel=verify(), engine_commit=locked_archive()[0].parent.name.removeprefix("main-"),
                  endpoint_fingerprint=selection["endpoint_fingerprint"], source=source.relative_to(ROOT).as_posix(),
                  bank_fingerprint=fit.fingerprint(bank), aliases=aliases, workers=workers, rows=[])
    if new_screen:
        record["stage_fingerprint"] = fit.fingerprint(submitted)
    begin = monotonic()
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork"), initializer=bind_worker,
                             initargs=(declaration, point, bank)) as pool:
        for result in pool.map(replay_task, tasks, chunksize=4):
            record["rows"].append(result)
            if len(record["rows"]) % 100 == 0:
                print(amine, name, len(record["rows"]), len(tasks), round(monotonic()-begin, 1), flush=True)
    record.update(seconds=monotonic()-begin, outcomes=dict(Counter(r.get("outcome", "open") for r in record["rows"])))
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

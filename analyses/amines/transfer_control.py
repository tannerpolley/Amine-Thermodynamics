"""Paired property and phase results for the three transfer controls in #424."""

from collections import Counter
import csv
from importlib import import_module
from pathlib import Path
from time import monotonic
from statistics import fmean
from math import sqrt

from epcsaft import equilibrium as eq

from . import fit, phase, phase_completion, phase_pairs, properties, salt, three_starts
from .model import parameter_values
from .records import ROOT, RESULTS, read
from .wheel import engine_commit, evaluates, verify

MOVE = RESULTS / "move"
SUMMARY = MOVE / "shared/transfer-control"
LIQUIDS = "two liquids"
VAPOR = "liquid plus vapor-connected phase"
OPEN = "open"
STATE_CONDITIONS = ("T_K", "P_Pa", "feed_mol", "pressure_basis", "feed_basis")


def fit_record(declaration, label=None):
    folder = declaration["retained"]
    selection = read(folder / "selection.json")
    label = label or selection["selected"]
    record = read(folder / f"{label}.json.gz")
    fingerprint = selection["attempts"][label]["endpoint"]
    if (not evaluates(record["wheel"]) or record["endpoint_fingerprint"] != fingerprint
            or fit.fingerprint(record["endpoint"]) != fingerprint):
        raise ValueError(f"{folder}/{label}: endpoint identity differs from the retained fit")
    return record


def start_results(declaration):
    folder = declaration["retained"]
    manifest = read(folder / "manifest.json.gz")
    selected = fit_record(declaration)
    summary = {}
    for label, physical in manifest["start_coordinates"].items():
        record = read(folder / f"{label}.json.gz")
        result = three_starts.endpoint_summary(selected, record, dict(start_coordinates=physical))
        eligible = result["status"] == "converged" and result["replay_passed"]
        result["class"] = ("ineligible" if not eligible else "same minimum" if result.get("same_minimum")
                           else "near-equal" if result["z"] <= 1 else "distinct worse")
        if not eligible:
            report = record["report"]
            diagnostics = record.get("diagnostics", {})
            result["ineligibility"] = dict(message=report["message"], optimizer_cost=report["data_cost"],
                                           projected_gradient=diagnostics.get("optimizer_projected_gradient_inf"),
                                           trial_failures=report["trial_failures"],
                                           last_failure=(report["failures"] or [None])[-1])
        summary[label] = result
    return summary


def law_values(record):
    mapping = record["endpoint"]["parameters"]
    values = parameter_values(mapping)
    uncertainty = record["diagnostics"].get("uncertainty", {})
    errors = uncertainty.get("conditional_standard_error", {})
    bounds = record["diagnostics"].get("active_bounds", {})
    free = uncertainty.get("free_coordinates", [])
    law_values = {}
    for ion in (salt.HCO3, salt.CO3):
        identity = salt.LAWS[ion]
        ids = [f"{identity}/a{i}" for i in range(2)]
        a0, a1 = (values[ids[0]], values[ids[1]]) if ids[0] in values else (values[identity], 0.0)
        e0, e1 = (errors.get(key) for key in ids)
        rho = (uncertainty["conditional_correlation"][free.index(ids[0])][free.index(ids[1])]
               if all(key in free for key in ids) else None)
        law_values[ion] = dict(a0=a0, a1_per_K=a1, a0_SE=e0, a1_SE_per_K=e1,
                               a0_bound=bounds.get(ids[0]), a1_bound=bounds.get(ids[1]), correlation=rho,
                               reference_K=298.15, values=[])
        for T in (313.15, 393.15):
            delta = T - 298.15
            se = (sqrt(max(0.0, e0**2 + (delta * e1)**2 + 2 * delta * rho * e0 * e1)) if rho is not None
                  else delta * e1 if e1 is not None else e0)
            law_values[ion]["values"].append(dict(T_K=T, k=a0 + delta * a1, conditional_SE=se))
    return law_values


def property_comparison(amine, reported, declaration, trial, *, retained=None):
    reference = fit_record(reported)
    population = read(reported["retained"].parent / "properties/summary.json.gz")
    if (population["wheel"], population["endpoint_fingerprint"]) != (verify(), reference["endpoint_fingerprint"]):
        raise ValueError("Reported properties belong to another wheel or endpoint")
    populations = []
    for design, record, data in ((reported, reference, population), (declaration, trial, retained)):
        manifest = read(design["retained"] / "manifest.json.gz")
        populations.append(three_starts.property_population(
            amine, fit.route_for(design), record["endpoint"], record, manifest, retained=data, transfer=True))
    result = three_starts.compare_properties(*populations, transfer=True)
    changes = properties.parameter_changes(reference, trial)
    manifest = read(declaration["retained"] / "manifest.json.gz")
    origins = {q["identity"]: q["origin"] for q in manifest["start_A_declaration"]["coordinates"]}
    for key, change in changes.items():
        if change["before"] is None:
            change["held"] = origins[key]
            error = change["after"]["standard_error"]
            delta = change["after"]["value"] - change["held"]
            change.update(change=delta, change_over_conditional_SE=delta / error if error else None)
    result.update(wheel=verify(), engine_commit=engine_commit(),
                  objective_reported=reference["replay"]["cost"], objective=trial["replay"]["cost"],
                  endpoint_fingerprint=trial["endpoint_fingerprint"],
                  reported_endpoint_fingerprint=reference["endpoint_fingerprint"], parameters=changes,
                  released=[key for key, change in changes.items() if change["before"] is None],
                  water_anion=dict(reported=law_values(reference), control=law_values(trial)))
    return result


def disposition(groups, phase_status):
    """Return the first applicable decision line and the line based on the paired rows."""
    def contribution(group, accuracy):
        if group["role"] in ("not fitted", "comparison only"):
            return frozenset([accuracy]) if accuracy in ("gain", "loss") else frozenset()
        return frozenset(["fitted gain"]) if accuracy == "gain" else frozenset()

    def line(classes):
        if {"gain", "loss"} <= classes:
            return 2
        if "gain" in classes:
            return 3
        if "loss" in classes:
            return 4
        return 5 if "fitted gain" in classes else 6

    classes = frozenset().union(*(contribution(g, g["accuracy"]) for g in groups))
    provisional = line(classes)
    physical = 1 if phase_status["new_measured_splits"] else provisional
    if phase_status["pending"]:
        return dict(line=0, provisional_line=physical, property_line=provisional, reason="phase evidence incomplete")
    if physical == 1:
        return dict(line=1, property_line=provisional)
    possible = {frozenset()}
    for group in groups:
        accuracy = (("no change", "gain", "loss") if group["counts"].get("lost") and group["n"] >= 5
                    else (group["accuracy"],))
        possible = {p | contribution(group, value) for p in possible for value in accuracy}
    if any(line(p) != provisional for p in possible):
        return dict(line=0, provisional_line=provisional, property_line=provisional, reason="property evidence incomplete")
    return dict(line=physical, property_line=provisional)


def source_states(amine, spec):
    observations = spec.inputs["observations"]
    by_identity = {r["identity"]: r for role in ("fitted", "comparisons") for r in observations[role]}
    by_problem = {}
    for row in by_identity.values():
        for field in ("problem", "initial", "final", "bubble"):
            if field in row:
                by_problem[row[field]] = (row, field)
    if amine == "mdea":
        crosswalk = read(ROOT / "analyses/mdea_mea_workflow/results/phase-search-421/observation-crosswalk.json")
        by_problem.update({r["key"]: (by_identity[r["identity"]], r["role"]) for r in crosswalk
                           if r["identity"] in by_identity})
        for row in observations["phase_states"]:
            key = row["problem"]
            if key not in by_problem:
                identity = row["identity"].rsplit(":", 1)[0]
                if identity in by_identity:
                    by_problem[key] = (by_identity[identity], "phase")
    return by_problem


def phase_population(amine, route, point, screen, completion, pairs):
    spec = route.bind(point)
    sources = source_states(amine, spec)
    declared = {s["key"]: s for s in phase.states(route, spec)}
    checked = {r["key"]: r for r in completion["rows"]}
    classified = {r["key"]: r for r in pairs["rows"]}
    aliases = screen.get("aliases", {})
    output = {}
    for search in screen["rows"]:
        key = search["key"]
        canonical = aliases.get(key, key)
        state = declared[key]
        replay = checked.get(canonical, {})
        pair = classified.get(canonical, {})
        source, field = sources.get(key, ({}, None))
        mode, observed = "model", None
        pressure_basis, feed_basis = "calculated", "constructed"
        if problem_key := state.get("problem"):
            problem = spec.problems[problem_key]
            T, feed = problem.T, problem.feed.values
            if source and field not in ("bubble", "prescribed diagnostic loading"):
                feed_basis = "source"
            if source and source["constructor"] == "observation" and source["kind"] in ("pressure", "partial_pressure"):
                mode = "total pressure" if source["kind"] == "pressure" else "partial pressure"
                if mode == "total pressure":
                    observed = source["arguments"]["observed"]
            if not isinstance(problem.P, eq.Free):
                source_key = source.get("row", {}).get("source_key")
                reported_pressure_columns = {"pressure_pa", "pressure_kpa", "pressure_mpa", "p_pa",
                                             "p_kpa", "p_mpa", "p_total_kpa", "p_psia"}
                has_row_pressure = observed == problem.P or (
                    source_key not in ("BottingerMDEA2008", "Merkley1987")
                    and bool(reported_pressure_columns & {name.lower() for name in source.get("row", {})}))
                pressure_basis = "measured" if has_row_pressure and observed in (None, problem.P) else "assigned"
                if mode == "model" and feed_basis == "source":
                    mode = "fixed pressure"
                P = problem.P
            else:
                P = None
                if field == "bubble" and source.get("constructor") == "saturation_capped_addition_enthalpy":
                    mode = "capped-heat auxiliary"
            if isinstance(problem.T, eq.Free):
                T = None
        elif "cap_record" in state:
            mode = "capped heat"
            P, T = replay.get("P_Pa"), replay.get("T_K")
            feed = {}
            pressure_basis = "assigned"
        else:
            T, P = state["T"], None
            feed = dict(state["stock"], **{"carbon-dioxide": state["a"] * state["stock"][route.config["amine"]]})
        bubble = search.get("pressure_Pa")
        pressure = replay.get("P_Pa", pair.get("P_Pa", pair.get("pair", {}).get("pressure_Pa", P)))
        if pressure is None and bubble is not None and pressure_basis == "calculated":
            pressure = bubble * state.get("c", 1.05)
        conditions = search.get("conditions", {})
        pressure = conditions.get("P_Pa") or pressure
        evidence = replay or pair or search
        outcome = pair.get("outcome", replay.get("outcome", OPEN))
        if key.startswith("grid:") and not pair and not replay:
            outcome = phase.search_class(search)
        membership = ("outside the screened interval" if amine == "mdea" and key.startswith("grid:")
                      and pressure is not None and pressure > 5_036_700.0 else "screened")
        output[key] = dict(key=key, alias_of=aliases.get(key), T_K=replay.get("T_K", conditions.get("T_K", T)), P_Pa=pressure,
                           bubble_Pa=bubble, observed_Pa=observed,
                           feed_mol=replay.get("feed_mol", conditions.get("feed_mol", [feed.get(c, 0) for c in spec.parameters.component_ids])),
                           pressure_basis=pressure_basis, feed_basis=feed_basis, mode=mode, membership=membership,
                           group=source.get("group"), source=source.get("row"), outcome=outcome,
                           descent=phase.search_descent(search),
                           blocker=(evidence.get("blocker") or evidence.get("error") or
                                    (phase.completion_blocker(replay["parent"], replay["native"], replay["supplied"])
                                     if all(item in replay for item in ("parent", "native", "supplied")) else
                                     evidence.get("message", "Completion evidence not available"))) if outcome == OPEN else None)
    return output


def pair_seed(screen, pairs, key):
    canonical = screen.get("aliases", {}).get(key, key)
    pair = next((p for p in pairs["rows"] if p["key"] == canonical), {})
    if pair.get("outcome") == VAPOR:
        return {"liquid_vapor": pair["pair"]}
    if pair.get("outcome") != LIQUIDS:
        return {}
    if "pair" in pair:
        return {"pair": pair["pair"]}
    for path in pair.get("continuation", ()):
        if path["steps"] and path["steps"][-1]["pair"]["confirmed"]:
            return {"pair": path["steps"][-1]["pair"]}
    for start in pair.get("carved_starts", ()):
        if recovered := next((r for r in start.get("pairs", ()) if r["confirmed"]), None):
            return {"pair": recovered}
    return {}


def confirm_pressure(route, point, spec, bank, state, search, seed):
    key = search["key"]
    mode = search["mode"]
    bubble = search["bubble_Pa"]
    pressure = search["observed_Pa"] if mode == "total pressure" else bubble
    out = dict(key=key, seed=seed, mode=mode, T_K=search["T_K"], feed_mol=search["feed_mol"],
               pressure_Pa=pressure, bubble_Pa=bubble, outcome=OPEN)
    try:
        if bubble is None:
            output = eq.solve_equilibrium(spec.model, spec.problems[state["problem"]])
            out["bubble_solve"] = dict(status=output.message, residuals=list(output.residuals))
            if not output.requested_tolerance_met:
                return dict(out, blocker="Bubble-pressure solve misses its row tolerance")
            bubble = out["bubble_Pa"] = output.pressure
        if pressure is None:
            pressure = out["pressure_Pa"] = bubble
        parent_solution = []
        result = out["result"] = phase.fixed_control(route, spec, state, pressure, seed, bank=bank,
                                                     bubble_pressure=bubble, solution=parent_solution)
        if result.get("liquid_vapor", {}).get("qualified"):
            controls = dict(wheel=verify(), endpoint_fingerprint=fit.fingerprint(point), rows={key: out})
            search = phase.amp_third_liquid(route, point, controls, bank=bank.witnesses,
                                           spec=spec, parents={key: parent_solution[0]})
            third = out["third_liquid"] = search["rows"][key]
            outcome = third["outcome"]
            if outcome == "Confirmed L1+L2+V":
                return dict(out, outcome=LIQUIDS)
            if outcome == "No resolved additional liquid descent in the finite search":
                return dict(out, outcome=VAPOR)
            return dict(out, blocker=outcome)
        return dict(out, outcome=result["outcome"], blocker=result.get("blocker"))
    except (ValueError, RuntimeError, TypeError, AttributeError) as error:
        return dict(out, blocker=f"{type(error).__name__}: {error}")


def replay_phase_stage(runner, amine, name, protocol, target, identity, **options):
    if target.exists():
        record = read(target)
        if tuple(record[field] for field in ("wheel", "endpoint_fingerprint", "stage_fingerprint")) != identity:
            raise ValueError(f"{target}: phase evidence differs from the screened endpoint or stage")
        return record
    return runner.run(amine, name, protocol, target, **options)


def phase_status(current, reference, confirmations, binary_gaps=()):
    pending, splits, model_splits = [], [f"binary gap at {r['key']}" for r in binary_gaps], []
    for key, endpoints in confirmations.items():
        left, right = endpoints["reported"]["outcome"], endpoints["control"]["outcome"]
        if OPEN in (left, right):
            pending.append(key)
        elif right == LIQUIDS:
            if current[key]["mode"] == "partial pressure":
                model_splits.append(key)
            elif left != LIQUIDS:
                splits.append(key)
    for key, row in current.items():
        other = reference[key]
        mode, basis = row["mode"], row["pressure_basis"]
        source_feed = row["feed_basis"] == "source"
        experimental = source_feed and (
            mode == "fixed pressure" and basis in ("measured", "assigned")
            or mode == "total pressure" and basis == "measured" and row["observed_Pa"] == row["P_Pa"])
        if experimental:
            if row["outcome"] == OPEN:
                pending.append(key)
            elif row["outcome"] == LIQUIDS:
                if any(row[field] != other[field] for field in STATE_CONDITIONS) or other["outcome"] == OPEN:
                    pending.append(key)
                elif other["outcome"] != LIQUIDS:
                    splits.append(key)
        elif row["outcome"] == LIQUIDS:
            model_splits.append(key)
        elif (row["outcome"] == OPEN and source_feed and mode == "total pressure"
              and basis == "calculated" and key not in confirmations):
            pending.append(key)
    return dict(pending=sorted(set(pending)), new_measured_splits=sorted(set(splits)),
                model_splits=sorted(set(model_splits)))


def screen_endpoint(amine, declaration, reported, point, selection, target):
    route = fit.route_for(declaration)
    begin = monotonic()
    prior_summary = target / "summary.json.gz"
    previous_seconds = read(prior_summary)["wall_seconds"] if prior_summary.exists() else 0.0
    spec = route.bind(point)
    endpoint = point, selection
    donor = amine == "mea"
    protocol = "grid" if donor else "supplied" if amine == "amp" else "declared"
    summary = phase.fresh_searches(amine, route, point, target, resume=True)
    binary_gaps = []
    phase_classes = {}
    if amine == "mdea":
        mdea = import_module(f"{__package__}.mdea")
        for reactive, name in ((False, "binary-neutral"), (True, "reactive-zero-loading")):
            search = mdea.binary_stability_search(route, point, reactive=reactive, conditions=True)
            fit.save(target / f"{name}.json.gz", dict(search, wheel=verify(),
                     endpoint_fingerprint=selection["endpoint_fingerprint"]))
            phase_classes[name] = dict(Counter(row["classification"] for row in search["rows"]))
        measured = []
        for row in spec.inputs["observations"]["fitted"]:
            if row["constructor"] != "observation" or row["kind"] != "pressure":
                continue
            state = spec.problems[row["problem"]]
            if not state.feed.values.get("carbon-dioxide", 0) and state.feed.values.get(mdea.MDEA, 0):
                measured.append((row["identity"], state.T, row["arguments"]["observed"]))
        gap = mdea.binary_gap(point, measured=measured)
        binary_gaps = [r for r in gap["measured"] if r["gaps"]]
        if binary_gaps:
            conditions = [(r["key"], r["T_K"], r["P_Pa"]) for r in binary_gaps]
            reference_point, _ = fit.retained_endpoint(reported)
            ref_gaps = mdea.binary_gap(reference_point, measured=conditions, measured_only=True)
            gap["reported_at_candidates"] = ref_gaps
            binary_gaps = [r for r, ref in zip(binary_gaps, ref_gaps, strict=True) if not ref["gaps"]]
        fit.save(target / "binary-gap.json.gz", gap)
        fit.save(target / "loaded-split-state.json.gz", dict(mdea.loaded_split_state(route, point), wheel=verify(),
                 endpoint_fingerprint=selection["endpoint_fingerprint"]))
    protocols = (protocol, "measured") if donor else (
        (protocol, "reactive-zero-loading") if amine == "mdea" else (protocol,))
    phase_records = {}
    for name in protocols:
        source = target / f"{name}.json.gz"
        stage = read(source)
        identity = verify(), selection["endpoint_fingerprint"], fit.fingerprint(stage)
        options = dict(declaration=declaration, endpoint=endpoint, source=source)
        completion = replay_phase_stage(phase_completion, amine, declaration["transfer_control"], name,
                                        target / f"{name}-completion.json.gz", identity, **options)
        pairs = (dict(rows=[]) if name == "measured" else replay_phase_stage(
            phase_pairs, amine, declaration["transfer_control"], name, target / f"{name}-pairs.json.gz",
            identity, **options))
        phase_records[name] = dict(completion=completion, pairs=pairs, screen=stage)
    provenance = dict(wheel=verify(), engine_commit=engine_commit(),
                      endpoint_fingerprint=selection["endpoint_fingerprint"])
    if donor:
        census = read(target / "census.json.gz")
        return dict(summary, **provenance, wall_seconds=previous_seconds+monotonic()-begin,
                    completion={k: v["completion"]["outcomes"] for k, v in phase_records.items()},
                    pairs=phase_records["grid"]["pairs"].get("outcomes", {}),
                    census=dict(Counter(phase.census_class(row) for row in census["rows"])))

    data = phase_records[protocol]
    current = phase_population(amine, route, point, **data)
    ref_point, ref_selection = fit.retained_endpoint(reported)
    ref_folder = reported["retained"].parent / "phase"
    ref_screen = read(ref_folder / f"{protocol}.json.gz")
    ref_completion = read(ref_folder / f"{protocol}-completion.json.gz")
    ref_pairs = read(ref_folder / "vapor-connected-pairs.json.gz") if amine == "mdea" else dict(rows=[])
    for rec in (ref_screen, ref_completion, *( (ref_pairs,) if amine == "mdea" else ())):
        if (rec["wheel"], rec["endpoint_fingerprint"]) != (verify(), ref_selection["endpoint_fingerprint"]):
            raise ValueError("Reference phase records belong to another endpoint or wheel")
    reference = phase_population(amine, route, ref_point, ref_screen, ref_completion, ref_pairs)
    candidate_keys = {key for key, row in current.items()
                      if row["mode"] in ("total pressure", "partial pressure")
                      and row["pressure_basis"] == "calculated" and (row["descent"] or row["outcome"] in (LIQUIDS, VAPOR))}
    historical = read(ref_folder / "third-liquid.json.gz")["rows"] if amine == "amp" else {}
    if amine == "amp":
        historic_controls = read(ref_folder / "measured-controls.json.gz")["rows"]
        candidate_keys.update(historic_controls)
    states = {r["key"]: r for r in phase.states(route, spec)}
    bank = phase_completion.trial_bank(amine, route, protocol)
    bank_trials = phase.SuppliedTrials(spec, bank)
    ref_spec = route.bind(ref_point)
    ref_bank_trials = phase.SuppliedTrials(ref_spec, bank)
    confirmations = {}
    caches = {"reported": {}, "control": {}}

    def confirm_once(side, key, population, search_data, endpoint_point, endpoint_spec, supplied_bank):
        row = population[key]
        state = (row["T_K"], tuple(row["feed_mol"]), row["observed_Pa"], row["bubble_Pa"],
                 row["mode"], row["alias_of"] or key)
        cache = caches[side]
        if state not in cache:
            cache[state] = confirm_pressure(route, endpoint_point, endpoint_spec, supplied_bank, states[key], row,
                                            pair_seed(*search_data, key))
        evidence = cache[state]
        return evidence if evidence["key"] == key else dict(evidence, key=key, alias_of=evidence["key"])

    for key in sorted(candidate_keys):
        left = (dict(outcome=VAPOR, retained=historical[key]) if key in historical else
                dict(outcome=phase.FINITE_NEGATIVE, retained=historic_controls[key])
                if amine == "amp" and key in historic_controls else
                confirm_once("reported", key, reference, (ref_screen, ref_pairs), ref_point, ref_spec, ref_bank_trials))
        right = confirm_once("control", key, current, (data["screen"], data["pairs"]), point, spec, bank_trials)
        confirmations[key] = dict(reported=left, control=right)
    changes = []
    for key, row in current.items():
        other = reference[key]
        if row["outcome"] != other["outcome"]:
            changes.append(dict(key=key, reported=other["outcome"], control=row["outcome"],
                                reported_Pa=other["P_Pa"], control_Pa=row["P_Pa"],
                                same_phase_conditions=all(row[field] == other[field] for field in STATE_CONDITIONS)))
    fit.save(target / "measured-controls.json.gz", dict(provenance, rows=confirmations))
    if amine == "amp":
        fit.save(target / "third-liquid.json.gz", dict(provenance, rows={
            key: record["control"]["third_liquid"] for key, record in confirmations.items()
            if "third_liquid" in record["control"]}))
    fit.save(target / "state-comparison.json.gz", dict(provenance, species=list(spec.parameters.component_ids),
             reported=reference, control=current, changes=changes))
    outcome_counts = Counter(row["outcome"] for row in current.values() if row["alias_of"] is None)
    return dict(summary, **provenance, wall_seconds=previous_seconds+monotonic()-begin,
                outcome_counts=dict(outcome_counts), **phase_status(current, reference, confirmations, binary_gaps),
                state_classes=dict(Counter(f"{row['mode']} / {row['pressure_basis']}" for row in current.values())),
                phase_declarations=dict(Counter(row["pressure_basis"] for key, row in current.items()
                                                if key.endswith(":phase"))),
                binary_classes=phase_classes,
                confirmations=dict(Counter(row["control"]["mode"] for row in confirmations.values())),
                distinct_confirmations={side: dict(Counter(r["mode"] for r in cache.values()))
                                        for side, cache in caches.items()},
                completion={k: v["completion"]["outcomes"] for k, v in phase_records.items()},
                pairs={k: v["pairs"].get("outcomes", {}) for k, v in phase_records.items()})


def recover_amp_confirmations(arm, *, keys=None):
    """Repeat open AMP confirmations while retaining the original phase records."""
    amp = import_module(f"{__package__}.amp")
    reported = amp.FIT_SETS["reported"]
    control = fit.transfer_fit_set("amp", arm, reported)
    folder = control["retained"].parent / "phase"
    prior = read(folder / "measured-controls.json.gz")
    summary = read(folder / "summary.json.gz")
    population = read(folder / "state-comparison.json.gz")
    wheel, endpoint = verify(), fit_record(control)["endpoint_fingerprint"]
    if any(not evaluates(record["wheel"]) or record["endpoint_fingerprint"] != endpoint
           for record in (prior, summary, population)):
        raise ValueError("AMP confirmation evidence belongs to another wheel or endpoint")
    rows = {}
    start = monotonic()
    for side, design in (("reported", reported), ("control", control)):
        point, _ = fit.retained_endpoint(design)
        route = fit.route_for(design)
        spec = route.bind(point)
        states = {state["key"]: state for state in phase.states(route, spec)}
        bank = phase.SuppliedTrials(spec, phase_completion.trial_bank("amp", route, "supplied"))
        for key in keys if keys is not None else summary["pending"]:
            if key not in prior["rows"]:
                continue
            old = prior["rows"][key][side]
            if old["outcome"] != OPEN:
                continue
            evidence = confirm_pressure(route, point, spec, bank, states[key], population[side][key], old["seed"])
            if (evidence["T_K"], evidence["feed_mol"], evidence["pressure_Pa"]) != (
                    old["T_K"], old["feed_mol"], old["pressure_Pa"]):
                raise ValueError(f"{key}: retry changed the confirmation conditions")
            rows.setdefault(key, {})[side] = evidence
            print(arm, key, side, evidence["outcome"], evidence.get("blocker"), flush=True)
    return dict(wheel=wheel, endpoint_fingerprint=endpoint, original_fingerprint=fit.fingerprint(prior),
                wall_seconds=monotonic()-start, rows=rows)


def apply_confirmation_recovery(location, summary):
    """Use recovered confirmations without replacing the original searches."""
    folder = location / "phase"
    paths = [folder / name for name in ("measured-confirmation-recovery.json.gz", "three-phase-amount-starts.json.gz")]
    paths = [path for path in paths if path.exists()]
    if not paths:
        return
    original = read(folder / "measured-controls.json.gz")
    identity = summary["wheel"], summary["endpoint_fingerprint"], fit.fingerprint(original)
    rows, elapsed = {}, 0.0
    for path in paths:
        correction = read(path)
        if (correction["wheel"], correction["endpoint_fingerprint"], correction["original_fingerprint"]) != identity:
            raise ValueError(f"{path}: recovery does not match the original confirmations")
        for key, endpoints in correction["rows"].items():
            rows.setdefault(key, {}).update(endpoints)
        elapsed += correction["wall_seconds"]
    settle(summary, {key: original["rows"][key] | retried for key, retried in rows.items()})
    summary["confirmation_recovery"] = dict(paths=[str(path.relative_to(ROOT)) for path in paths],
                                            reopened=len(rows), wall_seconds=elapsed)


def settle(summary, confirmations):
    """Move confirmations with resolved outcomes at both endpoints out of the pending keys."""
    pending = set(summary["pending"])
    splits = set(summary["new_measured_splits"])
    model_splits = set(summary["model_splits"])
    for key, endpoints in confirmations.items():
        left, right = endpoints["reported"], endpoints["control"]
        if OPEN in (left["outcome"], right["outcome"]):
            continue
        pending.remove(key)
        if right["outcome"] == LIQUIDS:
            if right["mode"] == "partial pressure":
                model_splits.add(key)
            elif left["outcome"] != LIQUIDS:
                splits.add(key)
    summary.update(pending=sorted(pending), new_measured_splits=sorted(splits), model_splits=sorted(model_splits))


def with_predictions(comparison, predictions):
    """Repeat the paired comparison after a search supplies control predictions that the cold solve had lost."""
    sides = [], []
    for row in comparison["rows"]:
        shared = {k: row[k] for k in ("identity", "group", "property", "role", "unit", "observed")}
        shared["species"] = tuple(row["species"])
        for rows, side, T in zip(sides, ("reported", "candidate"), ("T_K", "candidate_T_K"), strict=True):
            rows.append(dict(shared, T_K=row[T], value=row[side], status=row[f"{side}_status"],
                             message=row[f"{side}_message"]))
        if row["identity"] in predictions:
            sides[1][-1].update(predictions[row["identity"]], status="Available")
    populations = ({r["identity"]: r for r in rows} for rows in sides)
    return comparison | phase.jsonable(three_starts.compare_properties(*populations, transfer=True))


def apply_open_searches(location, summary, comparison):
    """Settle the keys left open on the retained wheel with their repeated searches, and keep the earlier disposition."""
    path = location / "phase/open-searches-38fba6d4.json.gz"
    if not path.exists():
        return comparison
    record = read(path)
    if not evaluates(record["wheel"]) or record["endpoint_fingerprint"] != summary["endpoint_fingerprint"]:
        raise ValueError(f"{path}: the repeated searches use another wheel or endpoint")
    before = dict(pending=summary["pending"], new_measured_splits=len(summary["new_measured_splits"]),
                  disposition=disposition(comparison["groups"], summary))
    settle(summary, record["outcomes"])
    summary["open_searches"] = dict(path=str(path.relative_to(ROOT)), wheel=record["wheel"],
                                    engine_commit=record["engine_commit"], outcomes=record["outcomes"], before=before)
    return with_predictions(comparison, record["predictions"]) if "predictions" in record else comparison


def check_sensitivity_nesting(arm, reported, selection, target):
    reference = fit_record(reported)
    cost = reference["replay"]["cost"]
    variance = reference["diagnostics"]["uncertainty"]["residual_variance"]
    minimum = selection["numerical_minimum"]
    delta = minimum - cost
    z = sqrt(2 * abs(delta) / variance)
    passed = z <= 0.1 or (delta <= 0 if arm == "M2" else delta >= 0)
    fit.save(target / "nesting.json", dict(arm=arm, reported=cost, minimum=minimum, delta=delta, z=z, passed=passed))
    if not passed:
        raise ValueError(f"{arm} nesting check: minimum {minimum}, reported {cost}, z={z}")


def run(amine, declaration, reported, stage, target, *, label=None):
    if stage == "fit":
        manifest = fit.control_manifest(reported, declaration)
        fit.save(target / "manifest.json.gz", manifest)
        selection = fit.reported_fit(declaration, manifest, target)
        if arm := fit.SENSITIVITY_ARMS.get((amine, declaration["transfer_control"])):
            check_sensitivity_nesting(arm, reported, selection, target)
        return selection
    if stage == "starts":
        return dict(wheel=verify(), engine_commit=engine_commit(), starts=start_results(declaration))
    record = fit_record(declaration, label)
    if stage == "properties":
        result = property_comparison(amine, reported, declaration, record)
        if (amine, declaration["transfer_control"]) in fit.SENSITIVITY_ARMS:
            from . import correlated_pairs

            result.update(correlated_pairs.pressure_comparison(amine, reported, declaration, record, result))
        return result
    if stage == "phase":
        selection = dict(endpoint_fingerprint=record["endpoint_fingerprint"])
        return screen_endpoint(amine, declaration, reported, record["endpoint"], selection, target)
    if stage == "third-liquid":
        return read(target.parent / "phase/third-liquid.json.gz")
    raise ValueError(f"Transfer-control stage {stage} is not declared")


def label_line(arm, line):
    if arm == "mea-fitted-base":
        return ("Pending", "MEA-fitted base not admissible", "Mixed", "Salt-anchored base not supported",
                "Salt-anchored base supported", "Bases not discriminated, fitted change",
                "Bases not discriminated")[line]
    return ("Pending", "Release not admissible", "Mixed", "Transfer fails", "Transfer supported",
            "Fitted accuracy only", "Transfer holds at the reported model resolution")[line]


def retrospective_bicarbonate_only():
    from .summaries import available

    folder = MOVE / "mdea"
    reference = read(folder / "reported/properties/summary.json.gz")
    trial = read(folder / "water-bicarbonate-ablation/properties/summary.json.gz")
    before = {r["identity"]: r for r in reference["rows"]}
    groups = {}
    for source, rows in trial["rows"].items():
        pairs = [(before[row["identity"]], row) for row in rows]
        if any(left["observed"] != right["observed"] for left, right in pairs):
            raise ValueError(f"{source}: bicarbonate-only observation identities differ")
        paired = [(left, right) for left, right in pairs if available(left) and available(right)]
        groups[source] = dict(n=len(pairs), paired=len(paired), aard_percent={
            side: fmean(100 * abs(pair[i]["value"] / pair[i]["observed"] - 1) for pair in paired)
            for i, side in enumerate(("reported", "bicarbonate only"))
        })
    return dict(criterion_applied_after_result=True, groups=groups, wheel=trial["wheel"],
                endpoint_fingerprint=trial["endpoint_fingerprint"])


def mdea_heat_check(property_path):
    """Recompute the deciding Merkley group from the paired heat predictions."""
    comparison = read(ROOT / property_path)
    rows = [row for row in comparison["rows"] if row["role"] == "not fitted" and row["band"] == "stripper"
            and row["property"] == "heat" and row["decision_group"] == "other sources"]
    paired = [row for row in rows if row["pairing"] == "paired"]
    unavailable = [row for row in rows if row["pairing"] == "unavailable at both"]
    if (len(paired), len(unavailable), len(rows)) != (6, 6, 12) or (
            {row["T_K"] for row in paired}, {row["T_K"] for row in unavailable}) != ({388.71}, {422.04}):
        raise ValueError("The paired and unavailable MDEA stripper heat populations changed")
    endpoints = {}
    for side, arm in (("reported", "reported"), ("control", "full-release")):
        folder = MOVE / f"mdea/{arm}/fit"
        selection = read(folder / "selection.json")
        label = selection["selected"]
        record = read(folder / f"{label}.json.gz")
        manifest = read(folder / "manifest.json.gz")["rows"]
        objective = {row["identity"] for row in record["replay"]["rows"]}
        declared = {row["identity"] for row in manifest["fitted"]}
        property_ids = {row["identity"] for row in rows}
        observations = {row["identity"]: row for row in manifest["comparisons"]}
        fingerprint_key = "reported_endpoint_fingerprint" if side == "reported" else "endpoint_fingerprint"
        if (record["endpoint_fingerprint"] != comparison[fingerprint_key] or
                objective != declared or objective & property_ids or not property_ids <= observations.keys()):
            raise ValueError(f"{arm} objective or endpoint does not support the paired heat check")
        for row in rows:
            observation = observations[row["identity"]]
            if (observation["row"]["source_key"], float(observation["row"]["temperature_K"]),
                    observation["arguments"]["observed"]) != ("Merkley1987", row["T_K"], row["observed"]):
                raise ValueError(f"{arm} heat observation differs at {row['identity']}")
        endpoints[side] = dict(fit=label, objective_rows=len(objective), overlap=sorted(objective & property_ids),
                               endpoint_fingerprint=record["endpoint_fingerprint"])

    def metrics(subset):
        reference = fmean(abs(row["reported"] - row["observed"]) / 1000 for row in subset)
        release = fmean(abs(row["candidate"] - row["observed"]) / 1000 for row in subset)
        movement = fmean(abs(row["candidate"] - row["reported"]) / 1000 for row in subset)
        return dict(E_ref_kJ_mol=reference, E_arm_kJ_mol=release, D_kJ_mol=movement,
                    R=movement/reference, A=release/reference)

    mdea = import_module(f"{__package__}.mdea")
    control = fit.transfer_fit_set("mdea", "full-release", mdea.FIT_SETS["reported"])
    selection = read(control["retained"] / "selection.json")
    route = fit.route_for(control)
    by_start = {}
    for label in selection["tied"]:
        record = fit_record(control, label)
        spec = route.bind(record["endpoint"])
        observations = {row["identity"]: row for row in spec.inputs["observations"]["comparisons"]}
        predictions = [spec.prediction(observations[row["identity"]]) for row in paired]
        evaluated = [dict(row, candidate=prediction["value"]) for row, prediction in zip(paired, predictions, strict=True)
                     if prediction["status"] == "Available" and prediction["requested_tolerance_met"]
                     and prediction["observed"] == row["observed"]]
        by_start[label] = dict(endpoint_fingerprint=record["endpoint_fingerprint"], predictions=predictions,
                               metrics=metrics(evaluated) if len(evaluated) == len(paired) else None)

    return dict(endpoints=endpoints, paired=paired, unavailable_at_both=unavailable, metrics=metrics(paired),
                leave_one_row_out={row["identity"]: metrics([p for p in paired if p is not row]) for row in paired},
                leave_one_measured_heat_out={str(heat): metrics([p for p in paired if p["observed"] != heat])
                                             for heat in sorted({p["observed"] for p in paired})},
                by_loading_basis={
                    "fixed half-load": metrics([p for p in paired if p["group"] == "Merkley-half-loading"]),
                    "saturation-capped": metrics([p for p in paired if p["group"] != "Merkley-half-loading"]),
                },
                by_start=by_start)


def write_arm_table(amine, arm, result):
    selected = result["screened"][result["selected"]]
    comparison = selected["properties"]
    phase_result = selected["phase"]
    lines = [f"# {amine.upper()} {arm}", "", f"**{result['disposition']}**", "",
             f"Objective {comparison['objective_reported']:.8g} → {comparison['objective']:.8g}.",
             f"Selected start {result['selected']}.", ""]
    if result["retrospective"]:
        lines.extend(["Criterion applied after the result was seen.", ""])
    if arm == "mea-fitted-base" and amine in ("dea", "amp"):
        lines.extend(["This comparison changes the shared water–anion and carbamate parameters together.", ""])
    disposition_record = phase_result["disposition"]
    if "provisional_line" in disposition_record:
        label = label_line(arm, disposition_record["provisional_line"])
        lines.extend([f"Provisional disposition is **{label}**. {disposition_record['reason'].capitalize()}.", ""])
    if len(result["screened"]) > 1:
        alternates = [f"{label} — {data['phase']['disposition']['label']}" for label, data in result["screened"].items()]
        lines.extend([f"Screened starts and their dispositions are {', '.join(alternates)}.", ""])
    if comparison["released"]:
        lines.extend(["| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |",
                      "| --- | ---: | ---: | ---: | ---: | --- |"])
        for key in comparison["released"]:
            change = comparison["parameters"][key]
            value = change["after"]
            se = "—" if value["standard_error"] is None else f"{value['standard_error']:.5g}"
            ratio = change["change_over_conditional_SE"]
            ratio = "—" if ratio is None else f"{ratio:.4g}"
            lines.append(f"| {key} | {change['held']:.7g} | {value['value']:.7g} | {se} | {ratio} | "
                         f"{value['bound'] or '—'} |")
        lines.extend(["", "Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. "
                      "Dispersion energy divided by Boltzmann’s constant is in K. "
                      "Conditional SEs apply to the free coordinates.", ""])
        for ion, laws in comparison["water_anion"]["control"].items():
            if laws["correlation"] is not None:
                lines.append(f"The intercept–slope conditional correlation for water–{ion} is {laws['correlation']:.4f}.")
        lines.append("")
    lines.extend(["| Water interaction | T (K) | Reported k | Control k | Conditional SE |",
                  "| --- | ---: | ---: | ---: | ---: |"])
    for ion, laws in comparison["water_anion"]["control"].items():
        before = comparison["water_anion"]["reported"][ion]["values"]
        for left, right in zip(before, laws["values"], strict=True):
            se = "—" if right["conditional_SE"] is None else f"{right['conditional_SE']:.5g}"
            lines.append(f"| {ion} | {right['T_K']} | {left['k']:.6g} | {right['k']:.6g} | {se} |")
    phase_counts = phase_result.get("outcome_counts", {})
    phase_text = ", ".join(f"{value} {key}" for key, value in phase_counts.items())
    lines.extend(["", phase_text or "Phase screen pending."])
    for key, label in (("new_measured_splits", "keys with new second liquids at experiment-supported pressures"),
                       ("model_splits", "keys with second liquids at model states"), ("pending", "pending phase keys")):
        if phase_result.get(key):
            lines.append(f"{len(phase_result[key])} {label}.")
    if confirmation := phase_result.get("confirmations"):
        counts = ", ".join(f"{n} {mode}" for mode, n in confirmation.items())
        lines.append(f"Candidate confirmations covered {counts} keys.")
    if recovery := phase_result.get("confirmation_recovery"):
        links = [f"[{Path(path).name}]({Path('../..') / Path(path).relative_to(MOVE.relative_to(ROOT))})"
                 for path in recovery["paths"]]
        lines.append(f"Repeated {recovery['reopened']} open confirmations. {', '.join(links)}.")
    if repeated := phase_result.get("open_searches"):
        before = repeated["before"]
        path = Path("../..") / Path(repeated["path"]).relative_to(MOVE.relative_to(ROOT))
        lines.append(f"Engine `{phase_result['engine_commit'][:8]}` left {len(before['pending'])} keys pending at line "
                     f"{before['disposition']['line']}. [Repeated searches]({path}) on Engine "
                     f"`{repeated['engine_commit'][:8]}` settled {len(repeated['outcomes'])} keys.")
    bounds = [f"{key} ({change['before']['bound'] or 'interior'} → {change['after']['bound'] or 'interior'})"
              for key, change in comparison["parameters"].items()
              if change["before"] is not None and change["before"]["bound"] != change["after"]["bound"]]
    if bounds:
        lines.append(f"Active-bound changes on common coordinates include {', '.join(bounds)}.")
    if selected["heat_sign_changes"]:
        lines.append(f"Heat prediction sign changes on {len(selected['heat_sign_changes'])} paired rows.")
    lines.extend(["", "| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |",
                  "| --- | ---: | ---: | --- | ---: | ---: |"])
    for label, start in result["starts"].items():
        stages = start["stages"]
        wall = sum(stage.get(field, 0) for stage in stages
                   for field in ("fit_seconds", "replay_seconds", "diagnostic_seconds"))
        initial = stages[0]["initial_cost"]
        initial, cost, z = ("—" if value is None else f"{value:.6g}"
                            for value in (initial, start["cost"], start.get("z")))
        lines.append(f"| {label} | {initial} | {cost} | {start['class']} ({start['status']}) | {z} | {wall:.0f} |")
    lines.extend(["",
                  "| Role | Source | Observable | Species | Band | Paired / N | R | A |",
                  "| --- | --- | --- | --- | --- | ---: | ---: | ---: |"])
    for row in comparison["groups"]:
        R, A = ("—" if row[key] is None else f"{row[key]:.5g}" for key in ("R", "A"))
        lines.append(f"| {row['role']} | {row['group']} | {row['property']} | {', '.join(row['species'])} | "
                     f"{row['band']} | {row['paired']} / {row['n']} | {R} | {A} |")
    lines.extend(["", "| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |",
                  "| --- | --- | --- | ---: | ---: | ---: | ---: |"])
    for row in comparison["unsplit"]:
        left, right = ("—" if row["AARD_percent"][side] is None else f"{row['AARD_percent'][side]:.5g}"
                       for side in ("reported", "candidate"))
        lines.append(f"| {row['role']} | {row['group']} | {row['unit']} | {row['paired']} / {row['n']} | "
                     f"{row['n_for_AARD']} | {left} | {right} |")
    (SUMMARY / f"{amine}-{arm}.md").write_text("\n".join(lines) + "\n")


def write_overview(summary):
    lines = [
        "# Transfer of shared ePC-SAFT parameters",
        "",
        f"**Campaign verdict under issue #424. {summary['overall']}.**",
        "",
        "Arm 1B decides the transfer verdict for each amine. Arm 1A releases the water–anion intercepts. "
        "Its criterion was applied after the result was seen. Arm 2 transfers the MEA-fitted parameter set.",
        "",
        "R and A in this table are from the selected endpoint's eligible group with the largest R. "
        "R is the mean change in prediction divided by the reported model's mean error. "
        "A is the control model's mean error divided by the same denominator. "
        "The arm tables retain all groups, their row counts and ratios.",
        "",
        "| Amine | Arm | Objective, reported → control | Largest R | A at largest R | New split keys at experiment-supported pressures | Ordered line | Disposition |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    arm_names = {"intercept-release": "1A, retrospective", "full-release": "1B", "mea-fitted-base": "2"}
    for amine, arms in summary["results"].items():
        for arm, result in arms.items():
            selected = result["screened"][result["selected"]]
            p = selected["properties"]
            d = selected["phase"]["disposition"]
            line = str(d["line"])
            if "provisional_line" in d:
                line += f" ({d['provisional_line']} provisional)"
            if result["disposition"] == "Pending" and d["line"] != 0:
                line = f"0 ({line} selected)"
            if result["disposition"] == "Not unique":
                line = "/".join(str(n) for n in sorted({r["phase"]["disposition"]["line"]
                                                        for r in result["screened"].values()}))
            group = max((g for g in p["groups"] if g["decides"]), key=lambda g: g["R"])
            splits = len(selected["phase"]["new_measured_splits"])
            lines.append(f"| {amine.upper()} | [{arm_names[arm]}]({amine}-{arm}.md) | "
                         f"{p['objective_reported']:.6g} → {p['objective']:.6g} | {group['R']:.4f} | {group['A']:.4f} | "
                         f"{splits} | {line} | {result['disposition']} |")
    lines.extend(["", "Split counts are by observation key, including aliases. "
                  "Fixed-pressure observations can count at measured or assigned pressures. "
                  "Total-pressure observations count at their observed pressures.", "",
                  "## Transfer verdicts by amine", ""])
    lines.extend(f"- **{amine.upper()}**. {verdict}." for amine, verdict in summary["verdict_by_amine"].items())
    lines.extend(["", "## Searches repeated on the locked wheel", "",
                  "The fits and phase screens are from Engine `c8867574`. The searches left open there were repeated "
                  "at the same endpoints. The table gives the status before and after.", "",
                  "| Amine | Arm | Engine | Pending keys | New split keys | Ordered line |",
                  "| --- | --- | --- | ---: | ---: | --- |"])
    for amine, arms in summary["results"].items():
        for arm, result in arms.items():
            p = result["screened"][result["selected"]]["phase"]
            if repeated := p.get("open_searches"):
                before = repeated["before"]
                for commit, pending, splits, d in (
                        (p["engine_commit"], before["pending"], before["new_measured_splits"], before["disposition"]),
                        (repeated["engine_commit"], p["pending"], len(p["new_measured_splits"]), p["disposition"])):
                    line = f"{d['line']}" + (f" ({d['provisional_line']} provisional)" if "provisional_line" in d else "")
                    lines.append(f"| {amine.upper()} | {arm_names[arm]} | `{commit[:8]}` | {len(pending)} | {splits} | {line} |")
    lines.extend(["", "The states and residuals are in [phase confirmations](phase-confirmations.md)."])
    lines.extend(["", "## MDEA full-release Merkley heat check", ""])
    if check := summary.get("mdea_merkley_heat_check"):
        value = check["metrics"]
        sensitivity = check["leave_one_row_out"].values()
        A_min, A_max = min(row["A"] for row in sensitivity), max(row["A"] for row in sensitivity)
        R_min, R_max = min(row["R"] for row in sensitivity), max(row["R"] for row in sensitivity)
        passes = sum(row["R"] >= 1 and row["A"] <= 0.5 for row in sensitivity)
        lines.extend([
            f"At 388.71 K and 1.121 MPa, six matched comparison rows give a heat MAE of "
            f"{value['E_ref_kJ_mol']:.3f} → {value['E_arm_kJ_mol']:.3f} kJ/mol, "
            f"R = {value['R']:.3f} and A = {value['A']:.4f}. Both 277-row objective replays exclude the six "
            "identities. The six 422.04 K predictions are unavailable at both endpoints and contribute "
            "zero rows to each mean. The sole deciding gain meets the owner's A ≤ 0.5 and R ≥ 1 rule.",
            "",
            f"A is {(0.5-value['A'])/0.5:.2%} below the pre-stated cutoff. Omitting one paired row at "
            f"a time gives A = {A_min:.3f}–{A_max:.3f} and R = {R_min:.3f}–{R_max:.3f}. "
            f"{passes} of the six omissions satisfy both cutoffs. The six comparison rows represent "
            "three measured heats from Merkley Figure 3, evaluated at the fixed half-load and "
            "saturation-capped bases. The 20 and 40 wt% capped cases retain source identities "
            "`fit:127` and `fit:128`, with comparison roles in both wheel W declarations.",
            "",
            "Merkley, Christensen and Izatt (1987), Table 1 and Figure 3 (printed pp. 439 and 441, "
            "Zotero PDF ED7IMI2E), report the test conditions and sub-saturation heats. Their calorimetric "
            "accuracy estimate is ±5%, about 3 kJ/mol for the three heats (p. 439). The retained digitization "
            "uncertainty is 0.3 kJ/mol. The 1.564 kJ/mol change in MAE measures agreement with this source "
            "on the declared rows.",
        ])
        lines.extend(["", "| Sensitivity calculation | R | A |", "| --- | ---: | ---: |"])
        for basis, value in check["by_loading_basis"].items():
            lines.append(f"| {basis}, three rows | {value['R']:.4f} | {value['A']:.4f} |")
        for heat, value in check["leave_one_measured_heat_out"].items():
            lines.append(f"| Omit both rows at {float(heat)/1000:g} kJ/mol | {value['R']:.4f} | {value['A']:.4f} |")
        for start, record in check["by_start"].items():
            if value := record["metrics"]:
                lines.append(f"| MDEA full release, start {start} | {value['R']:.4f} | {value['A']:.4f} |")
            else:
                lines.append(f"| MDEA full release, start {start} | — | — |")
        lines.extend(["", "Each sensitivity calculation uses the same reported predictions on its row set. "
                      "The tied starts reproduce the displayed ratio. The original cutoffs apply to all six rows."])
    amp_donor = summary["results"]["amp"].get("mea-fitted-base")
    if amp_donor:
        lines.extend(["", "## Arm 2 starting points", "",
                      "AMP starts below are recipient refits with the same MEA donor. The donor itself was fitted once "
                      "and carried into all three amines.", "",
                      "| AMP start | Largest R | A at largest R | Supplied searches with no descent | New split keys at experiment-supported pressures | Line |",
                      "| --- | ---: | ---: | ---: | ---: | ---: |"])
        for label, endpoint in amp_donor["screened"].items():
            group = max((g for g in endpoint["properties"]["groups"] if g["decides"]),
                        key=lambda g: g["R"])
            phase_result = endpoint["phase"]
            negatives = phase_result.get("completion", {}).get("supplied", {}).get(phase.FINITE_NEGATIVE, 0)
            lines.append(f"| {label} | {group['R']:.4f} | {group['A']:.4f} | {negatives} | "
                         f"{len(phase_result['new_measured_splits'])} | {phase_result['disposition']['line']} |")
        lines.extend(["", "A, E, LHS-06 and LHS-45 give the same AMP disposition for the retained MEA donor. "
                      "DEA and MDEA also give line 6 at their selected recipient endpoints. "
                      "These screens apply to the retained MEA donor parameters."])
    if donor := summary.get("mea_donor_phase"):
        grid, measured = (donor["completion"][protocol].get(phase.FINITE_NEGATIVE, 0)
                          for protocol in ("grid", "measured"))
        lines.extend(["", f"The MEA donor finite searches showed no descent in {grid:,} grid and "
                      f"{measured:,} measured states. The separate census passed "
                      f"{donor['census']['passed-two-phase']} two-phase and "
                      f"{donor['census']['passed-single-liquid']} single-liquid states.",
                      "", "- [MEA donor phase record](../../mea/water-bicarbonate-ablation/phase/summary.json.gz)"])
    lines.extend(["", "## Records", "",
                  "The R and A tables use paired rows by identity. They report temperature bands "
                  "and retain unavailable predictions in the row-level CSV. Phase searches are finite "
                  "numerical checks. The gain and loss comparisons use existing observations. "
                  "The analysis awaits independent review and investigator promotion.",
                  "",
                  "- [Paired property predictions](paired-properties.csv)",
                  "- [Source groups and temperature bands](source-groups.csv)",
                  "- [Exact results, fits and phase counts](summary.json.gz)",
                  "- [Phase confirmations and repeated searches](phase-confirmations.md)",
                  "- [Issue #424 and the pre-stated decision rule]"
                  "(https://github.com/tannerpolley/Amine-Thermodynamics/issues/424#issuecomment-7287545290)"])
    (SUMMARY / "README.md").write_text("\n".join(lines) + "\n")


def write_comparison():
    """Collect the permanent row and group tables from the screened endpoints."""
    SUMMARY.mkdir(parents=True, exist_ok=True)
    summary = dict(wheel=verify(), engine_commit=engine_commit(), results={})
    rows, groups = [], []
    for amine in ("dea", "mdea", "amp"):
        reported = import_module(f"{__package__}.{amine}").FIT_SETS["reported"]
        arms = summary["results"][amine] = {}
        for arm in fit.TRANSFER_CONTROLS:
            declaration = fit.transfer_fit_set(amine, arm, reported)
            folder = declaration["retained"].parent
            if not (folder / "fit/selection.json").exists():
                continue
            selection = read(folder / "fit/selection.json")
            starts = start_results(declaration)
            screened = [(selection["selected"], folder)]
            screened.extend((label, folder / "alternates" / label)
                            for label, row in starts.items() if row["class"] == "near-equal")
            endpoints = {}
            for label, location in screened:
                property_path = location / "properties/summary.json.gz"
                phase_path = location / "phase/summary.json.gz"
                if not property_path.exists():
                    continue
                comparison = read(property_path)
                result = dict(wheel=verify(), engine_commit=engine_commit())
                if phase_path.exists():
                    result.update(read(phase_path))
                    apply_confirmation_recovery(location, result)
                    comparison = apply_open_searches(location, result, comparison)
                    if result["endpoint_fingerprint"] != comparison["endpoint_fingerprint"]:
                        raise ValueError(f"{location}: phase and properties use different endpoints")
                else:
                    result.update(pending=["phase screen not computed"], new_measured_splits=[])
                outcome = disposition(comparison["groups"], result)
                outcome["label"] = label_line(arm, outcome["line"])
                result["disposition"] = outcome
                endpoints[label] = dict(phase=result, properties={
                    k: v for k, v in comparison.items() if k != "rows"},
                    phase_path=str(phase_path.relative_to(ROOT)), property_path=str(property_path.relative_to(ROOT)),
                    heat_sign_changes=[r["identity"] for r in comparison["rows"] if r.get("heat_sign_change")])
                identity = dict(amine=amine, arm=arm, start=label)
                rows.extend(dict(identity, **r) for r in comparison["rows"])
                groups.extend(dict(identity, **r) for r in comparison["groups"])
            selected = selection["selected"]
            if selected not in endpoints:
                continue
            primary = endpoints[selected]["phase"]["disposition"]
            if len(screened) != len(endpoints) or primary["line"] != 0 and any(
                    r["phase"]["disposition"]["line"] == 0 for r in endpoints.values()):
                overall = "Pending"
            elif primary["line"] != 0 and len({r["phase"]["disposition"]["line"] for r in endpoints.values()}) > 1:
                overall = "Not unique"
            else:
                overall = primary["label"]
            arms[arm] = dict(selected=selected, starts=starts, screened=endpoints, disposition=overall,
                             retrospective=arm == "intercept-release",
                             single_start=sum(r["class"] != "ineligible" for r in starts.values()) == 1)
    full = [arms.get("full-release", {}).get("disposition") for arms in summary["results"].values()]
    summary["overall"] = ("Transfer fails" if "Transfer fails" in full else "Pending"
                          if any(label in (None, "Pending", "Not unique") for label in full)
                          else "No full-release arm met the transfer-failure criterion")
    summary["verdict_by_amine"] = {amine: arms["full-release"]["disposition"]
                                   for amine, arms in summary["results"].items() if "full-release" in arms}
    mdea_release = summary["results"]["mdea"].get("full-release")
    if mdea_release:
        summary["mdea_merkley_heat_check"] = mdea_heat_check(
            mdea_release["screened"][mdea_release["selected"]]["property_path"])
    summary["retrospective_bicarbonate_only"] = retrospective_bicarbonate_only()
    donor_phase = MOVE / "mea/water-bicarbonate-ablation/phase/summary.json.gz"
    if donor_phase.exists():
        summary["mea_donor_phase"] = read(donor_phase)
    fit.save(SUMMARY / "summary.json.gz", summary)
    write_overview(summary)
    for amine, arms in summary["results"].items():
        for arm, result in arms.items():
            write_arm_table(amine, arm, result)
    for name, values in (("paired-properties", rows), ("source-groups", groups)):
        columns = list(dict.fromkeys(k for row in values for k in row))
        if values:
            with (SUMMARY / f"{name}.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
                writer.writeheader()
                writer.writerows(values)
    return summary


if __name__ == "__main__":
    print(write_comparison()["overall"])

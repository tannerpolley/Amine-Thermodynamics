"""Paired property and phase results for the three transfer controls in #424."""

from collections import Counter
import csv
from importlib import import_module
from time import monotonic
from statistics import fmean
from math import sqrt

from epcsaft import equilibrium as eq

from . import fit, phase, phase_completion, phase_pairs, properties, salt, three_starts
from .model import parameter_values
from .records import ROOT, RESULTS, read
from .wheel import verify

MOVE = RESULTS / "move"
SUMMARY = MOVE / "shared/transfer-control"
LIQUIDS = "two liquids"
VAPOR = "liquid plus vapor-connected phase"
OPEN = "open"


def fit_record(declaration, label=None):
    folder = declaration["retained"]
    selection = read(folder / "selection.json")
    label = label or selection["selected"]
    record = read(folder / f"{label}.json.gz")
    fingerprint = selection["attempts"][label]["endpoint"]
    if (record["wheel"] != verify() or record["endpoint_fingerprint"] != fingerprint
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
    result.update(wheel=verify(), engine_commit=three_starts.ENGINE,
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
        result = out["result"] = phase.fixed_control(route, spec, state, pressure, seed, bank=bank,
                                                     bubble_pressure=bubble)
        if result.get("liquid_vapor", {}).get("qualified"):
            controls = dict(wheel=verify(), endpoint_fingerprint=fit.fingerprint(point), rows={key: out})
            third = out["third_liquid"] = phase.amp_third_liquid(route, point, controls, bank=bank.witnesses)["rows"][key]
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
    provenance = dict(wheel=verify(), engine_commit=three_starts.ENGINE,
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

    pending, splits, model_splits, changes = [], [f"binary gap at {r['key']}" for r in binary_gaps], [], []
    for key in sorted(candidate_keys):
        row = current[key]
        left = (dict(outcome=VAPOR, retained=historical[key]) if key in historical else
                dict(outcome=phase.FINITE_NEGATIVE, retained=historic_controls[key])
                if amine == "amp" and key in historic_controls else
                confirm_once("reported", key, reference, (ref_screen, ref_pairs), ref_point, ref_spec, ref_bank_trials))
        right = confirm_once("control", key, current, (data["screen"], data["pairs"]), point, spec, bank_trials)
        confirmations[key] = dict(reported=left, control=right)
        if OPEN in (left["outcome"], right["outcome"]):
            pending.append(key)
        elif right["outcome"] == LIQUIDS:
            if row["mode"] == "partial pressure":
                model_splits.append(key)
            elif left["outcome"] != LIQUIDS:
                splits.append(key)
    for key, row in current.items():
        other = reference[key]
        matched = ((row["T_K"], row["P_Pa"], row["feed_mol"], row["pressure_basis"], row["feed_basis"]) ==
                   (other["T_K"], other["P_Pa"], other["feed_mol"], other["pressure_basis"], other["feed_basis"]))
        if row["outcome"] != other["outcome"]:
            changes.append(dict(key=key, reported=other["outcome"], control=row["outcome"],
                                reported_Pa=other["P_Pa"], control_Pa=row["P_Pa"],
                                same_phase_conditions=matched))
        experimental = row["feed_basis"] == "source" and row["pressure_basis"] == "measured" and (
            row["mode"] == "fixed pressure" or row["mode"] == "total pressure" and row["observed_Pa"] == row["P_Pa"])
        if experimental and (row["outcome"] == OPEN or row["outcome"] == LIQUIDS and (
                not matched or other["outcome"] == OPEN)):
            pending.append(key)
        elif experimental and row["outcome"] == LIQUIDS and other["outcome"] != LIQUIDS:
            splits.append(key)
        elif not experimental and row["outcome"] == LIQUIDS:
            model_splits.append(key)
    fit.save(target / "measured-controls.json.gz", dict(provenance, rows=confirmations))
    if amine == "amp":
        fit.save(target / "third-liquid.json.gz", dict(provenance, rows={
            key: record["control"]["third_liquid"] for key, record in confirmations.items()
            if "third_liquid" in record["control"]}))
    fit.save(target / "state-comparison.json.gz", dict(provenance, species=list(spec.parameters.component_ids),
             reported=reference, control=current, changes=changes))
    outcome_counts = Counter(row["outcome"] for row in current.values() if row["alias_of"] is None)
    return dict(summary, **provenance, wall_seconds=previous_seconds+monotonic()-begin,
                outcome_counts=dict(outcome_counts), pending=sorted(set(pending)),
                new_measured_splits=sorted(set(splits)), model_splits=sorted(set(model_splits)),
                state_classes=dict(Counter(f"{row['mode']} / {row['pressure_basis']}" for row in current.values())),
                phase_declarations=dict(Counter(row["pressure_basis"] for key, row in current.items()
                                                if key.endswith(":phase"))),
                binary_classes=phase_classes,
                confirmations=dict(Counter(row["control"]["mode"] for row in confirmations.values())),
                distinct_confirmations={side: dict(Counter(r["mode"] for r in cache.values()))
                                        for side, cache in caches.items()},
                completion={k: v["completion"]["outcomes"] for k, v in phase_records.items()},
                pairs={k: v["pairs"].get("outcomes", {}) for k, v in phase_records.items()})


def run(amine, declaration, reported, stage, target, *, label=None):
    if stage == "fit":
        manifest = fit.control_manifest(reported, declaration)
        fit.save(target / "manifest.json.gz", manifest)
        return fit.reported_fit(declaration, manifest, target)
    if stage == "starts":
        return dict(wheel=verify(), engine_commit=three_starts.ENGINE, starts=start_results(declaration))
    record = fit_record(declaration, label)
    if stage == "properties":
        return property_comparison(amine, reported, declaration, record)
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
        lines.extend(["| Released coordinate | Value | Conditional SE | Active bound |",
                      "| --- | ---: | ---: | --- |"])
        for key in comparison["released"]:
            value = comparison["parameters"][key]["after"]
            se = "—" if value["standard_error"] is None else f"{value['standard_error']:.5g}"
            lines.append(f"| {key} | {value['value']:.7g} | {se} | {value['bound'] or '—'} |")
        lines.extend(["", "Water–anion intercepts and slopes refer to 298.15 K.", ""])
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
    for key, label in (("new_measured_splits", "second liquids at measured states"),
                       ("model_splits", "second liquids at model states"), ("pending", "pending phase keys")):
        if phase_result.get(key):
            lines.append(f"{len(phase_result[key])} {label}.")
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


def write_comparison():
    """Collect the permanent row and group tables from the screened endpoints."""
    SUMMARY.mkdir(parents=True, exist_ok=True)
    summary = dict(wheel=verify(), engine_commit=three_starts.ENGINE, results={})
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
                result = dict(wheel=verify(), engine_commit=three_starts.ENGINE)
                if phase_path.exists():
                    result.update(read(phase_path))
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
    summary["retrospective_bicarbonate_only"] = retrospective_bicarbonate_only()
    donor_phase = MOVE / "mea/water-bicarbonate-ablation/phase/summary.json.gz"
    if donor_phase.exists():
        summary["mea_donor_phase"] = read(donor_phase)
    fit.save(SUMMARY / "summary.json.gz", summary)
    for amine, arms in summary["results"].items():
        for arm, result in arms.items():
            write_arm_table(amine, arm, result)
    for name, values in (("paired-properties", rows), ("source-groups", groups)):
        columns = list(dict.fromkeys(k for row in values for k in row))
        if values:
            with (SUMMARY / f"{name}.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=columns)
                writer.writeheader()
                writer.writerows(values)
    return summary


if __name__ == "__main__":
    print(write_comparison()["overall"])

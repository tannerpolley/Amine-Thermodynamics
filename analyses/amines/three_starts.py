"""Replay the submitted amine fits from three distinct starts (issue #427)."""

import argparse
from collections import defaultdict
from copy import copy
from importlib import import_module
from itertools import combinations
from math import dist, fsum, log, sqrt
from pathlib import Path
from time import monotonic

from epcsaft import equilibrium as eq, regression as reg

from . import fit, properties
from .model import row_manifest
from .records import ROOT, read
from .wheel import verify

SUBMISSION = "ed13af60e39f1160dc52b87ad386ec5a5a5ef53e"
ENGINE = "c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3"
WHEEL = "48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c"
PRESSURE_STATES = {
    "mea": ("vle_obs_0036-pco2", "vle_obs_0252-pco2"),
    "dea": ("lal-1985:14", "lawson-1976:30"),
    "mdea": ("comparison:16", "comparison:78"),
    "amp": ("hartono-2021:3", "hartono-2021:61"),
}
START_SELECTION = {
    "mea": "Reuse W's B and LHS-21 from the submitted MEA alternate starts.",
    "dea": ("W's alternate B is only 0.07447 scaled RMS from A. Use draws 16 and 23 from the #440 "
            "DEA manifest at 5023dbc44, extended to the submitted box with slopes 900 and -950 K "
            "and DEAH+–CO2 k values -0.95 and 0.95."),
    "mdea": ("Use Stage 0 draws 28 and 46 from census-S at c246ea847 in the submitted box. "
             "Displace draw 46 in a0, k(MDEAH+, CO2), k(MDEAH+, HCO3-), and MDEAH+ diameter, "
             "preserving the other four coordinates."),
    "amp": "Reuse W's LHS-06 and LHS-45 from the submitted AMP alternate starts.",
}


def provenance():
    if verify() != WHEEL:
        raise ValueError("Issue #427 requires the submitted Engine wheel")
    return dict(wheel=WHEEL, engine_commit=ENGINE, submission_commit=SUBMISSION)


def run_start(fit_set, start_directory, label):
    declaration = read(start_directory / "manifest.json.gz")
    source = read(fit_set["retained"] / "manifest.json.gz")
    point = declaration["start_A_declaration"]
    if (declaration["wheel"] != verify() or point != source["start_A_declaration"]
            or row_manifest(fit.bind_fit(fit_set, point)) != source["rows"]
            or declaration["rows"] != source["rows"]):
        raise ValueError("The run must preserve the submitted fit declaration and rows")
    path = start_directory / f"{label}.json.gz"
    attempt = fit.attempt(fit_set, declaration, label, path)
    return fit.continue_fit(fit_set, declaration, label, path, attempt)


def read_start(spec, native, start, path):
    chart = reg.evaluate_coordinates(spec.parameters, native, start, [], thermochemistry=spec.thermal)
    size = len(native)
    physical = []
    for i, (coordinate, u) in enumerate(zip(native, start, strict=True)):
        # The Engine chart groups parameter targets before reaction targets.
        # Invert a nonzero target derivative to recover each coordinate.
        readbacks = [value * coordinate.scale / derivative
                     for value, derivative in zip(chart.physical, chart.map[i::size], strict=True)
                     if derivative]
        expected = coordinate.origin + coordinate.scale * u
        if not readbacks or any(abs(x - expected) > 1e-12 * (coordinate.upper - coordinate.lower)
                                for x in readbacks):
            raise ValueError(f"{path}: Engine start readback differs in coordinate {i}")
        physical.append(readbacks[0])
    normalized = [(x - q.lower) / (q.upper - q.lower) for q, x in zip(native, physical, strict=True)]
    if not all(-1e-12 <= x <= 1 + 1e-12 for x in normalized):
        raise ValueError(f"{path}: optimizer readback lies outside the coordinate bounds")
    return physical, normalized


def run_records(fit_set, source, labels, reported):
    manifest = read(source / "manifest.json.gz")
    for key in ("wheel", "start_A_declaration", "rows"):
        if manifest[key] != reported[key]:
            raise ValueError(f"{source}: submitted {key} differs")
    coords = manifest["start_A_declaration"]["coordinates"]
    spec = fit.bind_fit(fit_set, manifest["start_A_declaration"])
    native = spec.coordinates()
    for label in labels:
        path = source / f"{label}.json.gz"
        attempt = read(path)
        start = manifest["starts"][label]["optimizer"]
        if (attempt["wheel"] != WHEEL or attempt["manifest_fingerprint"] != fit.fingerprint(manifest)
                or attempt["optimizer_start"] != start or attempt["start"] != label):
            raise ValueError(f"{path}: mismatched start provenance")
        physical, normalized = read_start(spec, native, start, path)
        yield label, (attempt, dict(
            source=str(path.relative_to(ROOT)), source_fingerprint=fit.fingerprint(attempt),
            start_coordinates=dict(zip((q["identity"] for q in coords), physical, strict=True)),
            normalized_start=normalized,
        ))


def endpoint_summary(baseline, record, start):
    report = record["report"]
    cost = record.get("replay", {}).get("cost")
    base_cost = baseline["replay"]["cost"]
    variance = baseline["diagnostics"]["uncertainty"]["residual_variance"]
    stages = []
    stage = record
    while stage is not None:
        stages.append({k: stage[k] for k in ("fit_seconds", "replay_seconds", "diagnostic_seconds") if k in stage}
                      | {k: stage["report"][k] for k in ("iterations", "status", "initial_cost", "final_cost")})
        stage = stage.get("previous_stage")
    result = dict(start, stages=stages[::-1], status=report["status"], cost=cost,
                  replay_passed=record.get("replay_passed", False),
                  endpoint_fingerprint=record.get("endpoint_fingerprint"))
    if cost is None:
        return result
    active = record["diagnostics"].get("active_bounds")
    changes = properties.parameter_changes(baseline, record)
    bounds = {q["identity"]: q["bounds"] for q in baseline["endpoint"]["coordinates"]}
    for key, value in changes.items():
        value["bounds"] = bounds[key]
    scaled_changes = [abs(q["change_over_reported_se"]) for q in changes.values()
                      if q["change_over_reported_se"] is not None]
    delta = cost - base_cost
    z = sqrt(2 * abs(delta) / variance)
    tau = 1e-10
    same_bounds = active == baseline["diagnostics"]["active_bounds"]
    movement = max(scaled_changes, default=0)
    eligible = report["status"] == "converged" and result["replay_passed"] and active is not None
    return dict(result, eligible=eligible, delta_cost=delta, z=z, active_bounds=active, parameter_changes=changes,
                max_change_over_reported_se=movement,
                ties_reported=eligible and same_bounds and z <= 0.1 and movement <= 0.2,
                same_minimum=eligible and same_bounds and abs(delta) <= tau * base_cost
                and movement <= 2 * sqrt(2 * tau * base_cost / variance))


def quantity(declaration):
    kind = declaration["kind"]
    if declaration["constructor"] in ("addition_enthalpy", "saturation_capped_addition_enthalpy"):
        return "heat"
    if kind == "partial_pressure" and "carbon-dioxide" in declaration["arguments"].get("species", ()):
        return "CO2 partial pressure"
    if kind == "pressure" and declaration["group"] == "Kiepe":
        return "CO2–water total pressure"
    if kind == "pressure" and declaration["group"] not in ("binary", "Kuranov-binary", "Cai"):
        return "loaded total pressure"
    if kind in ("mole_fraction", "amount_ratio") and declaration["group"] not in ("binary", "Cai"):
        return "speciation"
    if kind == "phase_density":
        return "density"
    return None


def property_population(amine, route, point, fit_record, manifest, *, retained=None, transfer=False):
    measured = {row["identity"]: row for population in manifest["rows"].values() for row in population}
    records = retained or properties.property_rows(route, point, fit_record["replay"]["rows"])
    rows = [dict(r, property=quantity(measured[r["identity"]])) for r in records["rows"]]
    if transfer:
        if amine == "mdea":
            extra = (retained["additional_Kuranov_72"] if retained else
                     properties.kuranov_72(route.bind(point))[1])
            declaration = properties.kuranov_72(route.bind(point), predict=False)[0]
            measured[extra["identity"]] = declaration
            rows.append(dict(extra, T_K=393.15, role=declaration["role"]))
        for row in rows:
            declaration = measured[row["identity"]]
            kind = declaration["kind"]
            if declaration["constructor"] in ("addition_enthalpy", "saturation_capped_addition_enthalpy"):
                kind = "heat"
            row.update(property=kind, species=tuple(declaration["arguments"].get("species", ())))
        return {r["identity"]: r for r in rows}
    if amine != "mea":
        return {r["identity"]: r for r in rows if r["property"]}
    mea = import_module("analyses.amines.mea")
    if retained:
        extended = {name: read(retained["directory"] / f"{name}.json.gz")
                    for name in ("expanded-pressure", "caloric-and-species", "heat-comparison", "wagner")}
    else:
        extended = mea.display_properties(route, point, fit_record)
    # The archived comparison record already uses the same written population as
    # the forward producer. Fit rows are retained through property_rows above.
    pressure = extended["expanded-pressure"]
    additions = [r for r in pressure["rows"] if r["group"] == "Table S6 additions"]
    for r in additions + pressure["hot_wagner"] + extended["wagner"]["rows"]:
        rows.append(dict(r, property="CO2 partial pressure", T_K=r["row"]["temperature_K"], role="not fitted"))
    temperatures = {target["identity"]: obs["request"]["temperature"]["value"]
                    for obs in mea.load_state_packet()["observations"] for target in obs["targets"]}
    for r in extended["caloric-and-species"]["species"]:
        if r["identity"] not in measured:
            rows.append(dict(r, property="speciation", T_K=temperatures[r["identity"]],
                             role="not fitted", group="source species", unit="1", value=r["predicted"]))
    for r in extended["heat-comparison"]["rows"]["rows"]:
        rows.append(dict(r, property="heat", identity=r["record_id"], role="not fitted",
                         group=r["source"], unit="J/mol", status=r["status"].capitalize(),
                         value=None if r["predicted_kJ_mol"] is None else 1000 * r["predicted_kJ_mol"],
                         observed=1000 * r["observed_kJ_mol"]))
    return {r["identity"]: r for r in rows if r["property"]}


def compare_properties(baseline, candidate, pressure_se=None, *, transfer=False):
    if baseline.keys() != candidate.keys():
        raise ValueError("The property populations must have identical row identities")
    if transfer:
        return transfer_property_comparison(baseline, candidate)
    groups = defaultdict(list)
    for key, before in baseline.items():
        after = candidate[key]
        T, observed, unit, role, prop, source = (before[k] for k in (
            "T_K", "observed", "unit", "role", "property", "group"))
        if any(after[k] != before[k] for k in ("T_K", "observed", "unit", "role", "property", "group")):
            raise ValueError(f"{key}: property row declaration differs")
        band = "absorber" if T is not None and T <= 353.2 else "stripper" if T is not None and T >= 370 else None
        if band is None:
            continue
        available = all(r["status"] == "Available" and r["value"] is not None for r in (before, after))
        measured = (prop.endswith("pressure") and observed > 0) or not prop.endswith("pressure")
        row = dict(identity=key, group=source, property=prop, band=band, T_K=T, role=role, unit=unit,
                   observed=observed, reported=before["value"], candidate=after["value"],
                   reported_status=before["status"], candidate_status=after["status"],
                   reported_message=before.get("message"), candidate_message=after.get("message"))
        if available and measured:
            base, other = before["value"], after["value"]
            factor = 100 / observed if prop.endswith("pressure") else 0.001 if prop == "heat" else 1
            se = pressure_se.get(key)
            row.update(paired=abs(other - base) * factor, reported_deviation=abs(base - observed) * factor,
                       candidate_deviation=abs(other - observed) * factor,
                       shift_over_prediction_se=abs(other - base) / (base * se / 100) if se else None,
                       heat_sign_change=prop == "heat" and base * other < 0)
        groups[prop, band, role, unit].append(row)
    summary = []
    for (prop, band, role, unit), group in sorted(groups.items()):
        pairs = [r for r in group if "paired" in r]
        stats_unit = "%" if prop.endswith("pressure") else "kJ/mol" if prop == "heat" else unit
        counts = dict(property=prop, band=band, role=role, unit=stats_unit, n=len(group), paired=len(pairs))
        if pairs:
            means = {k: fsum(r[k] for r in pairs) / len(pairs) for k in
                     ("paired", "reported_deviation", "candidate_deviation")}
            yardstick = means["reported_deviation"]
            coverage = [r["shift_over_prediction_se"] for r in pairs if r["shift_over_prediction_se"] is not None]
            counts.update(mean_paired=means["paired"], max_paired=max(r["paired"] for r in pairs),
                          reported_deviation=yardstick, candidate_deviation=means["candidate_deviation"],
                          deviation_change=means["candidate_deviation"] - yardstick,
                          ratio=means["paired"] / yardstick if yardstick else None,
                          max_shift_over_prediction_se=max(coverage, default=None),
                          heat_sign_changes=sum(r["heat_sign_change"] for r in pairs))
        summary.append(counts)
    return dict(bands=summary, rows=[r for group in groups.values() for r in group])


def paired_aard(rows):
    from statistics import fmean

    paired = [r for r in rows if r["pairing"] == "paired" and r["observed"] != 0]
    return len(paired), {
        side: 100 * fmean(abs(r[side] / r["observed"] - 1) for r in paired) if paired else None
        for side in ("reported", "candidate")
    }


def transfer_property_comparison(baseline, candidate):
    """Pair all declared observables on the reported temperature bands."""
    from collections import Counter
    from statistics import fmean

    from .summaries import available

    source_groups = defaultdict(list)
    for key, before in baseline.items():
        after = candidate[key]
        fields = ("observed", "unit", "role", "group", "property", "species")
        if any(before[k] != after[k] for k in fields):
            raise ValueError(f"{key}: property row declaration differs")
        T = before["T_K"]
        band = ("unavailable temperature" if T is None else
                "absorber" if T <= 353.2 else "stripper" if T >= 370 else "between")
        observed, unit, role, source, kind, species = (before[k] for k in fields)
        left, right = available(before), available(after)
        pairing = "paired" if left and right else "lost" if left else "gained" if right else "unavailable at both"
        row = dict(identity=key, group=source, property=kind, species=species, role=role, band=band,
                   unit=unit, T_K=T, candidate_T_K=after["T_K"], observed=observed, pairing=pairing,
                   reported=before["value"], candidate=after["value"],
                   reported_status=before["status"], candidate_status=after["status"],
                   reported_message=before.get("message"), candidate_message=after.get("message"))
        source_groups[role, kind, unit, species, band, source].append(row)
    groups = defaultdict(list)
    for key, rows in source_groups.items():
        if sum(row["pairing"] == "paired" for row in rows) < 5:
            role, kind, unit, _, band, _ = key
            key = (role, kind, unit, (), band, "other sources")
        groups[key].extend(rows)
    summary = []
    for (role, kind, unit, species, band, source), rows in sorted(groups.items()):
        if source == "other sources":
            species = tuple(sorted({name for row in rows for name in row["species"]}))
        paired = [r for r in rows if r["pairing"] == "paired"]
        counts = Counter(r["pairing"] for r in rows)
        relative = kind in ("pressure", "partial_pressure", "phase_density", "equilibrium_isobaric_heat_capacity")
        relative &= all(r["observed"] != 0 for r in rows)
        energy = kind in ("heat", "residual_excess_enthalpy")
        for row in rows:
            row.update(decision_group=source, normalization="relative" if relative else "absolute")
        for row in paired:
            observed, ref, arm = (row[k] for k in ("observed", "reported", "candidate"))
            factor = 1 / abs(observed) if relative else 0.001 if energy else 1
            row.update(d=abs(arm - ref) * factor, e_ref=abs(ref - observed) * factor,
                       e_arm=abs(arm - observed) * factor,
                       heat_sign_change=kind == "heat" and ref * arm < 0)
        means = [fmean(r[k] for r in paired) for k in ("d", "e_ref", "e_arm")] if paired else [None] * 3
        D, E_ref, E_arm = means
        R, A = (D / E_ref, E_arm / E_ref) if E_ref else (None, None)
        deciding = len(paired) >= 5 and E_ref not in (None, 0) and band != "unavailable temperature"
        summary.append(dict(role=role, property=kind, unit=unit, species=species, band=band, group=source,
                            mean_unit="relative" if relative else unit.replace("J/", "kJ/", 1) if energy else unit,
                            n=len(rows), paired=len(paired), counts=dict(counts), D=D, E_ref=E_ref, E_arm=E_arm,
                            R=R, A=A, decides=deciding, material_movement=deciding and R >= 1,
                            accuracy=("gain" if A <= 0.5 else "loss" if A >= 2 else "no change")
                            if deciding and R >= 1 else "no change"))
    unsplit = defaultdict(list)
    for (role, _, unit, _, _, source), rows in source_groups.items():
        unsplit[role, source, unit].extend(rows)
    source_summary = []
    for (role, source, unit), rows in sorted(unsplit.items()):
        n_for_aard, aard = paired_aard(rows)
        source_summary.append(dict(role=role, group=source, unit=unit, n=len(rows),
                                   paired=sum(r["pairing"] == "paired" for r in rows),
                                   n_for_AARD=n_for_aard, AARD_percent=aard))
    return dict(rows=[r for rows in source_groups.values() for r in rows], groups=summary, unsplit=source_summary)


def loading_shifts(reported, candidate, measured_ranges):
    """Linearize the pressure change on the reported loading isotherm."""
    mea = isinstance(reported, dict)
    if mea:
        reported, candidate = reported["pressure"], candidate["pressure"]
        reported = [r for r in reported if r["sampling"] == "grid"]
        candidate = [r for r in candidate if r["sampling"] == "grid"]
    else:
        # The retained transfer curves are confined to the measured loading interval.
        reported = [r for r in reported if r["unit"] == "Pa"]
        candidate = [r for r in candidate if r["unit"] == "Pa"]
    tkey = "temperature_K" if mea else "T_K"
    akey = "analytical_loading" if mea else "loading"
    groups = defaultdict(list)
    for before, after in zip(reported, candidate, strict=True):
        if any(before[key] != after[key] for key in ("curve", tkey, akey)):
            raise ValueError("Loading isotherm coordinates changed")
        groups[before["curve"], before[tkey]].append((before, after))
    output = []
    for (curve, temperature), pairs in groups.items():
        band = "absorber" if temperature <= 353.2 else "stripper" if temperature >= 370 else None
        if band is None:
            continue
        pairs.sort(key=lambda pair: pair[0][akey])
        # The MEA display grid extends to zero loading and beyond the measured points.
        if mea:
            measured = measured_ranges.get(round(temperature - 273.15), ())
            if not measured:
                continue
            lower, upper = min(measured), max(measured)
        else:
            lower, upper = pairs[0][0][akey], pairs[-1][0][akey]
        for (left, _), (center, other), (right, _) in zip(pairs, pairs[1:], pairs[2:]):
            alpha = center[akey]
            if not lower <= alpha <= upper or not left[akey] < alpha < right[akey]:
                continue
            if any(not (row["value"] and row["value"] > 0 and row["status"].lower() == "available")
                   for row in (left, center, other, right)):
                continue
            slope = log(right["value"] / left["value"]) / (right[akey] - left[akey])
            if slope > 0:
                output.append(dict(curve=curve, band=band, T_K=temperature, loading=alpha,
                                   reported_Pa=center["value"], candidate_Pa=other["value"],
                                   d_log_p_d_loading=slope,
                                   shift_mol_per_mol=log(other["value"] / center["value"]) / slope))
    return output


def representative_states(amine, route, point, common_pressures=None):
    """Calculate properties at measured pressure-state feeds for which other data may be absent."""
    spec = route.bind(point)
    observations = [r for rows in spec.inputs["observations"].values() for r in rows]
    if amine == "mea":
        from . import mea

        templates, population = mea.pressure_inputs(mea.PRESSURE_INPUTS)
        _, additions = mea.pressure_additions(spec, templates, population)
        observations += additions
    by_id = {r["identity"]: r for r in observations}
    states = {}
    for identity in PRESSURE_STATES[amine]:
        problem = spec.problems[by_id[identity]["problem"]]
        feed = problem.feed.values
        bubble = eq.solve_equilibrium(spec.model, problem)
        state = dict(T_K=problem.T, feed_mol=feed, bubble_admitted=bubble.requested_tolerance_met,
                     bubble_message=bubble.message)
        states[identity] = state
        if not bubble.requested_tolerance_met:
            continue
        species = spec.parameters.component_ids
        pressure = common_pressures[identity] if common_pressures is not None else bubble.pressure
        state.update(bubble_Pa=bubble.pressure, heat_pressure_Pa=pressure,
                     CO2_partial_pressure_Pa=bubble.pressure *
                     dict(zip(species, bubble.phase_mole_fractions(1), strict=True))["carbon-dioxide"],
                     bubble_liquid_species=dict(zip(species, bubble.phase_mole_fractions(0), strict=True)))
        if amine == "mea":  # Both heat bands have the retained interval-calorimetry comparison.
            continue
        final = copy(problem)
        final.P = pressure
        liquid = copy(problem.phases[0])
        liquid.amount = eq.Free()
        liquid.composition_guess = bubble.phase_mole_fractions(0)
        liquid.packing_guess = bubble.packing_fractions[0]
        final.phases = [liquid]
        initial = copy(final)
        initial.phases = [copy(liquid)]
        carbon = feed["carbon-dioxide"]
        unloaded = dict(feed, **{"carbon-dioxide": 0.})
        initial.feed = eq.Amounts(unloaded)
        total = fsum(unloaded.values())
        initial.phases[0].composition_guess = {key: value / total for key, value in unloaded.items()}
        heat = reg.predict(spec.model, reg.addition_enthalpy(
            spec.parameters, initial, final, {"carbon-dioxide": 1.0}, carbon, problem.T, pressure,
            phase="vapor", observed=0., form="difference", scale=1.))
        state.update(heat_kJ_per_mol_CO2=heat.value / 1000 if heat.status.name == "Available" else None,
                     heat_status=heat.status.name, heat_message=heat.message)
    return states


def summarize(amine, fit_set, target, additional):
    tick = monotonic()
    sources = fit_set["retained"]
    manifest = read(sources / "manifest.json.gz")
    _, selection = fit.retained_endpoint(fit_set)
    incumbent = selection["selected"]
    attempts = dict(run_records(fit_set, sources, [incumbent], manifest))
    for directory, labels in additional:
        for label, data in run_records(fit_set, directory, labels, manifest):
            if label in attempts:
                raise ValueError(f"Duplicate start identity {label}")
            attempts[label] = data
    base, _ = attempts[incumbent]
    distances = {f"{a} / {b}": dist(x[1]["normalized_start"], y[1]["normalized_start"]) / sqrt(len(x[1]["normalized_start"]))
                 for (a, x), (b, y) in combinations(attempts.items(), 2)}
    if len(attempts) != 3 or min(distances.values()) < 0.42:
        raise ValueError("Three pairwise distances of at least 0.42 are required")
    endpoints = {label: endpoint_summary(base, *record) for label, record in attempts.items()}
    eligible = {label: r["cost"] for label, r in endpoints.items() if r.get("eligible")}
    numerical_lowest = min(eligible, key=eligible.get)
    baseline_dir = sources.parent / "properties"
    baseline_props = read(baseline_dir / "summary.json.gz")
    if baseline_props["endpoint_fingerprint"] != base["endpoint_fingerprint"] or baseline_props["wheel"] != verify():
        raise ValueError("The yardstick comes from the submitted fit and wheel")
    route = fit.route_for(fit_set)
    population = property_population(amine, route, base["endpoint"], base, manifest,
                                     retained=dict(baseline_props, directory=baseline_dir))
    pressure_se = ({r["identity"]: r["relative_se_percent"] for r in
                    read(baseline_dir / "uncertainty-and-activities.json.gz")["fitted_pressure_bands"]}
                   if amine == "mea" else {})
    measured_ranges = defaultdict(list)
    if amine == "mea":
        from .mea import pressure_series

        for row in read(baseline_dir / "expanded-pressure.json.gz")["pressure_population"].values():
            measured_ranges[pressure_series(row)].append(float(row["CO2_loading"]))
    result = dict(provenance(), start_selection=START_SELECTION[amine], start_distances=distances, endpoints=endpoints,
                  reported=incumbent, numerical_lowest=numerical_lowest,
                  lower_distinct_minimum=numerical_lowest != incumbent and not endpoints[numerical_lowest]["ties_reported"],
                  residual_variance=base["diagnostics"]["uncertainty"]["residual_variance"])
    fit.save(target / "summary.json.gz", result)
    for label, (record, _) in attempts.items():
        if label == incumbent or not endpoints[label].get("eligible"):
            continue
        pair_path = target / f"{label}-property-differences.json.gz"
        if pair_path.exists():
            pair = read(pair_path)
            if (pair["wheel"] != verify() or pair["endpoint"] != record["endpoint_fingerprint"]
                    or pair["reported"] != base["endpoint_fingerprint"]):
                raise ValueError(f"{pair_path}: mismatched comparison endpoints")
        else:
            candidate = property_population(amine, route, record["endpoint"], record, manifest)
            curves = properties.reported_curves(amine, route, record["endpoint"])["curves"]
            pair = dict(provenance(), endpoint=record["endpoint_fingerprint"], reported=base["endpoint_fingerprint"],
                        loading_shifts=loading_shifts(baseline_props["curves"], curves, measured_ranges),
                        **compare_properties(population, candidate, pressure_se))
            fit.save(pair_path, pair)
        endpoints[label]["property_bands"] = pair["bands"]
        fit.save(target / "summary.json.gz", result)
    exemplar = representative_states(amine, route, base["endpoint"])
    common_pressures = {key: row["bubble_Pa"] for key, row in exemplar.items()}
    states = {incumbent: exemplar}
    for label, (record, _) in attempts.items():
        if label != incumbent and endpoints[label].get("eligible"):
            states[label] = representative_states(amine, route, record["endpoint"], common_pressures)
    fit.save(target / "representative-states.json.gz", dict(provenance(), states=states,
             endpoint_fingerprints={label: endpoints[label]["endpoint_fingerprint"] for label in states}))
    result["summary_wall_seconds"] = monotonic() - tick
    fit.save(target / "summary.json.gz", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amine", choices=("mea", "dea", "mdea", "amp"))
    parser.add_argument("stage", choices=("fit", "summary", "descent"))
    parser.add_argument("target", type=Path)
    parser.add_argument("attempts", nargs="*", metavar="DIRECTORY:LABEL[,LABEL]")
    args = parser.parse_args()
    provenance()
    fit_set = import_module(f"{__package__}.{args.amine}").FIT_SETS["reported"]
    target = args.target.resolve()
    if args.stage == "fit":
        for label in args.attempts:
            attempt = run_start(fit_set, target, label)
            print(label, attempt["report"]["status"], attempt.get("replay", {}).get("cost"), flush=True)
    else:
        additional = [(Path(d).resolve(), names.split(",")) for d, names in
                      (value.split(":") for value in args.attempts)]
        if args.stage == "summary":
            summarize(args.amine, fit_set, target, additional)
        else:
            source, (label,) = additional[0]
            attempt = read(source / f"{label}.json.gz")
            route = fit.route_for(fit_set)
            tick = monotonic()
            trials = [fit.descent_probe(route, attempt, fractions=(fraction,))
                      for fraction in (1., 0.5, 0.125, 0.03125, 0.0078125)]
            result = dict(trials[0], **provenance(), seconds=monotonic() - tick)
            result["trials"] = [trial for result in trials for trial in result["trials"]]
            fit.save(target / f"{label}-descent.json.gz", result)


if __name__ == "__main__":
    main()

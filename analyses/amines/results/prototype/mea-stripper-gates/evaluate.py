"""Replay fixed endpoints and screen the process envelope and donor substitutions."""

import argparse
from collections import Counter, defaultdict
import copy
import math
import warnings

from analyses.amines import amp, dea, fit, mea, phase, properties
from analyses.amines.model import evaluate, parameter_values, with_parameter_values
from analyses.amines.wheel import verify
import epcsaft
from epcsaft import equilibrium as eq

from .qualify import DECLARATION, HERE, PROTOTYPES, csv_rows, endpoint, stock

LABELS = ("P0", *PROTOTYPES)


def selected(folder, file, label):
    return [r for r in csv_rows(HERE.parent / folder / f"{file}.csv")
            if r["arm"] == label and r["selected"] == "True"]


def replay(label):
    folder, arm = PROTOTYPES[label]
    point = endpoint(label)
    spec = fit.route_for(DECLARATION).bind(point)
    fitted = {r["identity"]: r for r in spec.inputs["observations"]["fitted"]}
    templates, _ = mea.pressure_inputs(mea.PRESSURE_INPUTS)
    candidates = [t for banks in templates.values() for t in banks]
    canonical = {r["observation_id"]: r for r in csv_rows(mea.PRESSURE_INPUTS["canonical"])}
    template_row = next(r for r in fitted.values() if r["kind"] == "partial_pressure")
    p_rows = selected(folder, "pressure", arm)
    pressures = {}
    by_condition = {}
    for old in p_rows:
        key = old["identity"]
        a = float(old["loading_mol_CO2_per_mol_MEA"]) if old["loading_mol_CO2_per_mol_MEA"] else None
        tag = key, a
        if tag not in by_condition:
            original = fitted.get(key)
            original_alpha = None
            if original and original["kind"] == "partial_pressure":
                feed = spec.problems[original["problem"]].feed.values
                # The retained analytical feed uses reaction seed extents.
                original_alpha = (feed["carbon-dioxide"] + feed["carbamate-anion"]
                                  + feed["bicarbonate-anion"] + feed["carbonate-anion"]) / (
                                      feed["monoethanolamine"] + feed["protonated-monoethanolamine"] + feed["carbamate-anion"])
            if original and (a is None or math.isclose(a, original_alpha, abs_tol=1e-12)):
                row = original
            else:
                temperature = float(old["T_K"])
                source = dict(canonical.get(key.removesuffix("-pco2"), {}),
                              CO2_loading=a, source_key=old["source"],
                              temperature_reported_C=temperature - 273.15,
                              MEA_weight_fraction=float(old["unloaded_MEA_mass_fraction"]))
                if old["source"] in ("Hilliard2008", "Xu2011"):
                    source["temperature_measured_C"] = source["temperature_reported_C"]
                template = min(candidates, key=lambda t: (abs(t[1]["temperature"]["value"] - temperature),
                                                          abs(t[0] - a)))[1]
                identity = f"{key}@{a}"
                row = mea.pressure_record(spec, template_row, identity, mea.source_feed_request(template, source),
                                          float(old["observed_Pa"]), old["source"], old["group"])
            by_condition[tag] = row
        row = by_condition[tag]
        pressures.setdefault(key, {})[old.get("scoring_loading", "retained")] = row
    target_rows = []
    old_obj = selected(folder, "objective-residuals", arm)
    for old in old_obj:
        key = old["identity"]
        if old["kind"] == "partial_pressure":
            row = pressures[key]["GC first" if label == "PAS-prime" else "retained"]
        else:
            row = fitted[key]
        if "observed" in row["arguments"]:
            assert float(old["observed"]) == row["arguments"]["observed"]
        target_rows.append(dict(row, weight=float(old["weight"]), identity=key))
    new_obj = evaluate(spec, target_rows)
    objectives = [
        dict(identity=o["identity"], kind=o["kind"], expected=float(o["objective_contribution"]),
             actual=n.get("cost"), expected_prediction=float(o["replay_prediction"]), actual_prediction=n.get("value"),
             status=n["status"], message=n["message"], convergence=n.get("convergence"),
             tolerance_met=n["requested_tolerance_met"])
        for o, n in zip(old_obj, new_obj, strict=True)
    ]
    comparison_rows = [pressures[o["identity"]][o.get("scoring_loading", "retained")] for o in p_rows]
    results = evaluate(spec, comparison_rows)
    comparisons = [
        dict(identity=o["identity"], scoring_loading=o.get("scoring_loading", "retained"),
             expected_Pa=float(o["predicted_Pa"]), actual_Pa=n.get("value"),
             relative_difference=abs(n["value"] / float(o["predicted_Pa"]) - 1) if n["value"] is not None else None,
             status=n["status"], tolerance_met=n["requested_tolerance_met"], message=n["message"],
             convergence=n.get("convergence"))
        for o, n in zip(p_rows, results, strict=True)
    ]
    prior = float(selected(folder, "starts", arm)[0]["replay_objective"])
    actual = math.fsum(r["actual"] for r in objectives) if all(r["actual"] is not None for r in objectives) else None
    return dict(wheel=verify(), label=label, expected_total=prior, actual_total=actual,
                objective_relative_difference=abs(actual / prior - 1) if actual is not None else None,
                max_pressure_relative_difference=max((r["relative_difference"] for r in comparisons
                                                      if r["relative_difference"] is not None), default=None),
                refused_objectives=sum(r["actual"] is None for r in objectives),
                refused_pressures=sum(not r["tolerance_met"] for r in comparisons),
                objective_rows=objectives, pressure_rows=comparisons)


def bubble(spec, T, alpha, weight):
    template = next(spec.problems[row["problem"]] for row in spec.inputs["observations"]["fitted"]
                    if row["kind"] == "partial_pressure")
    ids = spec.parameters.component_ids
    feed = eq.Amounts({"monoethanolamine": 1., "water": stock(spec, weight), "carbon-dioxide": alpha})
    return eq.Problem(T=T, P=eq.Free(2e4), feed=feed, reactions=template.reactions,
                      neutral_reference=template.neutral_reference, row_tolerance=1e-10,
                      phases=[eq.Phase("L", kind="liquid", support=ids),
                              eq.Phase("V", kind="vapor", support=ids[:3], amount=eq.Pinned(0.))])


def process_row(spec, T, alpha, weight):
    row = dict(T_K=T, alpha=alpha, unloaded_MEA_mass_fraction=weight)
    problem = bubble(spec, T, alpha, weight)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", epcsaft.DomainWarning)
        try:
            result = eq.solve_equilibrium(spec.model, problem)
            row.update(message=result.message, requested_tolerance_met=result.requested_tolerance_met,
                       residual=result.convergence.residual)
            if not result.requested_tolerance_met:
                row["status"] = "unavailable"
                return row
            P = result.pressure
            native = problem._native(spec.parameters)
            check = phase.physical(spec, native, result)
            masses = [c["fixed"]["molar_mass"]["value"]["magnitude"] for c in spec.inputs["endpoint"]["components"]]
            liquid, vapor = (result.phase_mole_fractions(i) for i in range(2))
            rho_l, rho_v = result.molar_densities
            state = spec.model.state(T, rho=rho_l, x=liquid)
            gas = spec.model.state(T, rho=rho_v, x=vapor)
            observable = properties.observable("SystemEnthalpy", 0)
            (enthalpy, _), = properties.first_actions(spec.model, problem, result, [observable],
                                                     [(0., 0., [0.] * len(masses))])[0]
            slopes = [s.pressure_density_derivative for s in (state, gas)]
            row.update(bubble_Pa=P, pCO2_Pa=P * vapor[0], liquid_x=list(liquid), vapor_y=list(vapor),
                       liquid_density_kg_m3=rho_l * math.fsum(x * m for x, m in zip(liquid, masses, strict=True)),
                       liquid_density_mol_m3=rho_l, vapor_density_mol_m3=rho_v,
                       liquid_residual_enthalpy_J_mol=state.residual_enthalpy, system_enthalpy_J_per_mol_MEA=enthalpy,
                       pressure_density_derivatives=slopes, closure=check,
                       liquid_species_mol_per_mol_MEA=dict(zip(spec.parameters.component_ids,
                                                               (result.amounts[0] * x for x in liquid), strict=True)))
            sane = (check["physical_checks_pass"] and min(liquid) > 0 and min(vapor[:3]) > 0
                    and not any(vapor[3:]) and 0 < row["pCO2_Pa"] < P and rho_l > rho_v > 0
                    and min(slopes) > 0 and math.isfinite(enthalpy))
            row["status"] = "passed" if sane else "failed physical sanity"
            return row
        except (ValueError, RuntimeError) as error:
            row.update(status="unavailable", cause=str(error))
            return row
        finally:
            row["domain_warnings"] = sorted({str(w.message) for w in caught})


def process(label):
    spec = fit.route_for(DECLARATION).bind(endpoint(label))
    rows = [process_row(spec, round(303.15 + 10 * j, 2), i / 20, w)
            for w in (0.25, 0.30, 0.35) for j in range(11) for i in range(1, 13)]
    passed = [r for r in rows if r["status"] == "passed"]
    grouped = defaultdict(list)
    for row in passed:
        grouped[row["T_K"], row["unloaded_MEA_mass_fraction"]].append(row)
    pairs = [(a, b) for group in grouped.values() for a, b in zip(group, group[1:])
             if math.isclose(b["alpha"] - a["alpha"], .05)]
    heating = defaultdict(list)
    for row in passed:
        heating[row["alpha"], row["unloaded_MEA_mass_fraction"]].append(row)
    thermal_pairs = [(a, b) for group in heating.values() for a, b in zip(group, group[1:])
                     if math.isclose(b["T_K"] - a["T_K"], 10)]
    return dict(wheel=verify(), label=label, counts=dict(Counter(r["status"] for r in rows)),
                max_equilibrium_residual=max((r["residual"] for r in passed), default=None),
                adjacent_loading_pairs=len(pairs), loading_reversals=[
                    [a["T_K"], a["unloaded_MEA_mass_fraction"], a["alpha"], b["alpha"]]
                    for a, b in pairs if a["pCO2_Pa"] >= b["pCO2_Pa"]],
                adjacent_temperature_pairs=len(thermal_pairs), temperature_reversals=[
                    [a["alpha"], a["unloaded_MEA_mass_fraction"], a["T_K"], b["T_K"]]
                    for a, b in thermal_pairs if a["pCO2_Pa"] >= b["pCO2_Pa"]],
                enthalpy_reversals=[
                    [a["alpha"], a["unloaded_MEA_mass_fraction"], a["T_K"], b["T_K"]]
                    for a, b in thermal_pairs if a["system_enthalpy_J_per_mol_MEA"] >= b["system_enthalpy_J_per_mol_MEA"]],
                rows=rows)


def transfer(amine, module):
    declaration = module.FIT_SETS["reported"]
    baseline_point, selection = fit.retained_endpoint(declaration)
    original = parameter_values(baseline_point["parameters"])
    cases = {}
    cases_to_run = [(label, False) for label in LABELS]
    if amine == "amp":
        cases_to_run += [(label, True) for label in PROTOTYPES]
    for label, fixed_amp in cases_to_run:
        point = copy.deepcopy(baseline_point)
        donor = parameter_values(endpoint(label)["parameters"])
        if label != "P0":
            fit.transfer_donor(amine, point, endpoint(label)["parameters"], held_only=True)
        if fixed_amp:
            # Evaluate the old free diameter even though it is below the revised donor floor.
            diameters = {k: v for k, v in original.items()
                         if k.startswith("component/carbamate-anion/") and k.endswith("_diameter")}
            point["parameters"] = with_parameter_values(point["parameters"], diameters)
            point["coordinates"] = copy.deepcopy(baseline_point["coordinates"])
        case = label + "-fixed-diameter" if fixed_amp else label
        changed = {k: v for k, v in parameter_values(point["parameters"]).items() if v != original[k]}
        spec = fit.bind_fit(declaration, point)
        fitted = spec.inputs["observations"]["fitted"]
        comparisons = spec.inputs["observations"]["comparisons"]
        rows = []
        for cohort, records, predictions in (
            ("fitted", fitted, evaluate(spec, fitted)),
            ("comparisons", comparisons, [spec.prediction(r) for r in comparisons]),
        ):
            for r, v in zip(records, predictions, strict=True):
                accepted = v["status"] == "Available" and v.get("requested_tolerance_met", True)
                if cohort == "fitted":
                    assert accepted == ("cost" in v)
                kind = r["kind"] if r["constructor"] == "observation" else r["constructor"]
                rows.append(dict(identity=r["identity"], group=r["group"], kind=kind, cohort=cohort,
                                 observed=v.get("observed"), prediction=v.get("value"), cost=v.get("cost"),
                                 accepted=accepted, status=v["status"], message=v.get("message")))
        fit_rows = [r for r in rows if r["cohort"] == "fitted"]
        cases[case] = dict(changes=changed, rows=rows, fitted_rows=len(fit_rows),
                            fitted_refusals=sum(not r["accepted"] for r in fit_rows),
                            cost=math.fsum(r["cost"] for r in fit_rows) if all(r["accepted"] for r in fit_rows) else None)
        if amine == "amp":
            coordinate = next(q for q in point["coordinates"] if q["identity"] == "AMPCOO-segment-diameter")
            cases[case].update(amp_diameter_floor=donor["component/carbamate-anion/segment_diameter"],
                                amp_lift_to_floor=coordinate["origin"] - original["component/carbamate-anion/segment_diameter"],
                                amp_diameter_below_floor_A=max(0.0, donor["component/carbamate-anion/segment_diameter"] -
                                                               coordinate["origin"]))
        print(amine, case, {k: v for k, v in cases[case].items() if k != "rows"}, flush=True)
    return dict(wheel=verify(), retained_endpoint=selection["endpoint_fingerprint"], cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=("replay", "process", "transfer"))
    args = parser.parse_args()
    if args.check == "transfer":
        for amine, module in (("dea", dea), ("amp", amp)):
            fit.save(HERE / f"transfer-{amine}.json.gz", transfer(amine, module))
    else:
        calculate, labels = (replay, PROTOTYPES) if args.check == "replay" else (process, LABELS)
        for label in labels:
            result = calculate(label)
            print(label, {k: v for k, v in result.items() if not k.endswith("rows")}, flush=True)
            fit.save(HERE / f"{args.check}-{label}.json.gz", result)

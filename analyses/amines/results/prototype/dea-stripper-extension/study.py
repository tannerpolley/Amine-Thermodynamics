"""DEA stripper prototype on the pinned Engine. Run from the repository root."""
import argparse
from collections import Counter
from copy import deepcopy
import csv
from itertools import product
import math
from pathlib import Path

import numpy as np
from epcsaft import equilibrium as eq

from analyses.amines.dea import DIETHANOLAMINE as DEA, FIT_SETS, WATER, RepairedDEA
from analyses.amines.fit import attempt, fingerprint, read, retained_endpoint, save
from analyses.amines.model import ROOT, parameter_values, row_manifest, target_identity
from analyses.amines.phase import native_search, search_descent
from analyses.amines.wheel import verify

HERE = Path(__file__).resolve().parent
REFERENCE = ROOT / "data/reference/DEA"
FIT = FIT_SETS["reported"]
CO2, CARB, CAT, BIC = (
    "carbon-dioxide", "carbamate-anion", "protonated-diethanolamine", "bicarbonate-anion"
)
DOMAIN = [293.15, 478.15]
BASE, SELECTION = retained_endpoint(FIT)
MASS = {
    row["component_id"]: row["fixed"]["molar_mass"]["value"]["magnitude"]
    for row in BASE["parameters"]["components"]
}


def water(w):
    return (1-w)/w * MASS[DEA]/MASS[WATER]


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def extra_pressure(spec):
    template = next(row for row in spec.inputs["observations"]["fitted"] if row["group"] == "Lal")
    lal_water = spec.problems[template["problem"]].feed.values[WATER]
    sources = [
        (HERE / "KennardMeisen1984_TablesIII-V.csv", "KM", "T_C", "p_CO2_kPa", 1000),
        (REFERENCE / "KennardMeisen1984_TableVI_CO2.csv", "KM-VI", "T_C", "p_CO2_kPa", 1000),
        (REFERENCE / "Lee1972_TableII_CO2.csv", "Lee", "T_C", "p_CO2_psia", 6894.757293168),
        (REFERENCE / "HajiSulaiman1998_Table2_CO2.csv", "HajiSulaiman", "T_K", "p_CO2_kPa", 1000),
    ]
    records, invalid = [], []
    for path, group, temp, pressure, multiplier in sources:
        source_rows = read_csv(path)
        for i, row in enumerate(source_rows, 1):
            t = float(row[temp]) + (273.15 if temp == "T_C" else 0)
            key = f"{group}:{i}"
            stock = water(float(row["DEA_wt_percent"])/100) if "DEA_wt_percent" in row else lal_water
            alpha = (float(row["loading_g_CO2_per_g_DEA"])*MASS[DEA]/MASS[CO2]
                     if "DEA_wt_percent" in row else float(row["alpha_mol_CO2_per_mol_DEA"]))
            try:
                observed = float(row[pressure])*multiplier
            except ValueError:
                invalid.append(dict(identity=key, group=group, row=row, T_K=t, unit="Pa",
                                    status="InvalidPrintedPressure", role="comparison only", loading=alpha))
                continue
            p_guess = float(row["total_pressure_kPa"])*1000 if group == "KM" else observed+1e5
            spec.problems[key] = spec.problem("loaded-bubble", dict(T=t, P=p_guess, alpha=alpha, water=stock))
            flag = ""
            if group == "KM":
                # The within-isotherm screen does not verify the Table II subtraction.
                # Table V row 52 passes with 73.1 kPa printed versus 64.2 kPa from Table II.
                delta = p_guess/1000-observed/1000
                cohort = [float(r["total_pressure_kPa"])-float(r["p_CO2_kPa"])
                          for r in source_rows if (r["table"], r["T_C"]) == (row["table"], row["T_C"])]
                if delta <= 0 or abs(delta-np.median(cohort)) > 2:
                    flag = "Printed pressure subtraction inconsistent within isotherm"
            admitted = group == "KM" and 373.15 <= t <= 413.15 and int(row["DEA_wt_percent"]) in (20, 30) and not flag
            records.append(dict(
                template, identity=key, group=group, problem=key, row=row,
                arguments=dict(template["arguments"], observed=observed),
                weight=0, role="comparison only", data_flag=flag, eligible=admitted,
                basis=("Printed pCO2 = measured total pressure minus unloaded aqueous DEA vapor pressure"
                       if group == "KM" else "Retained source partial pressure"),
            ))
    return records, invalid


def arcis_records(spec):
    template = next(row for row in spec.inputs["observations"]["fitted"] if row["group"] == "Carson")
    records = []
    for row in read_csv(HERE / "Arcis2012_ThermoML_heat.csv"):
        key = f'Arcis:{row["thermoml_dataset"]}:{row["source_row"]}'
        t, p, alpha, w = map(float, (row["T_K"], row["P_kPa"], row["thermoml_CO2_value"], row["DEA_mass_fraction"]))
        p *= 1000
        state = dict(T=t, P=p, alpha=alpha, water=water(w))
        spec.problems[key+":zero"] = spec.problem("zero-liquid", state)
        spec.problems[key+":liquid"] = spec.problem("loaded-liquid", state)
        spec.problems[key+":bubble"] = spec.problem("loaded-bubble", state)
        spec.problems[key+":split"] = spec.problem("loaded-flash", state)
        observed = -1000*float(row["positive_heat_release_kJ_mol_CO2"])
        records.append(dict(
            template, identity=key, group="Arcis", row=row, initial=key+":zero",
            final=key+":liquid", arguments=dict(template["arguments"], amount=alpha,
                observed=observed, T=t, P=p, scale=1000*float(row["expanded_uncertainty_kJ_mol_CO2"])),
            basis="Conditional interpretation: analytical injected loading and negative integral heat of solution",
            role="comparison only", weight=0, eligible=t == 372.9 and alpha <= 0.25,
        ))
    return records


class StudyRoute(RepairedDEA):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.config["calculation_interval_K"] = DOMAIN

    def bind(self, point):
        spec = super().bind(point)
        groups = spec.inputs["observations"]
        flash = deepcopy(spec.spec["templates"]["loaded-bubble"])
        flash["P"] = "$P"
        flash["phases"][1].pop("amount")
        spec.spec["templates"]["loaded-flash"] = flash
        more, self.invalid = extra_pressure(spec)
        admitted = [row for row in more if row["eligible"]] if point.get("prototype") else []
        for row in admitted:
            row.update(role="fitted", weight=1/(len(admitted)*0.12**2))
        groups["fitted"].extend(admitted)
        groups["comparisons"].extend(row for row in more if row not in admitted)
        heat = arcis_records(spec)
        hot_heat = [row for row in heat if row["eligible"]] if point.get("prototype") else []
        for row in hot_heat:
            row.update(role="fitted", weight=1/len(hot_heat))
        groups["fitted"].extend(hot_heat)
        groups["comparisons"].extend(row for row in heat if row not in hot_heat)
        assert sum(row["group"] == "Lawson-394K" for row in groups["comparisons"]) == 7
        assert not any(row["group"] == "Lawson-394K" for row in groups["fitted"])
        return spec


def coordinates(arm):
    point = deepcopy(BASE)
    point["prototype"] = arm
    values = parameter_values(point["parameters"])
    donor = read(ROOT / "analyses/amines/results/move/mea/reported/fit/manifest.json.gz")
    chart = {q["identity"]: q for q in donor["start_A_declaration"]["coordinates"]}
    for ending in ("segment_diameter", "dispersion_energy_over_k"):
        key = f"component/{CARB}/{ending}"
        q = deepcopy(chart[key])
        q["origin"] = values[key]
        if ending == "segment_diameter":
            q["bounds"] = [4.5, 7.5]
        point["coordinates"].append(q)
    point["coordinates"].append(dict(
        identity="HCO3-DEAH-k_ij", targets=[["k_ij", [BIC, CAT], 1.0]],
        origin=values[f"pair/{BIC}/{CAT}/k_ij"], scale=0.05, bounds=[-1.0, 1.0],
    ))
    if arm == "D2":
        point["coordinates"].append(dict(
            identity="DEACOO-water-slope", targets=[["k_ij_reciprocal_temperature_slope", [CARB, WATER], 1.0]],
            origin=0.0, scale=40.0, bounds=[-160.0, 160.0],
        ))
    return point


def fit_start(arm, label):
    route = StudyRoute(FIT["declaration"], reference_pressure_pa=FIT["reference_pressure_pa"])
    point = coordinates(arm)
    if arm == "D2":
        selected = read(HERE / "D1-selection.json")
        point = deepcopy(read(HERE / f'D1-{selected["start"]}.json.gz')["endpoint"])
        point["coordinates"].append(coordinates("D2")["coordinates"][-1])
        point["prototype"] = "D2"
        pairs = point["parameters"]["pairs"]
        donor = next(p for p in pairs if {p["component_id_a"], p["component_id_b"]} == {CAT, WATER})
        recipient = next(p for p in pairs if {p["component_id_a"], p["component_id_b"]} == {CARB, WATER})
        node = deepcopy(next(c for c in donor["coefficients"] if c["family"] == "k_ij_reciprocal_temperature_slope"))
        node["identity"] = f"pair/{CARB}/{WATER}/k_ij/reciprocal_temperature_slope"
        node["value"]["magnitude"] = 0.0
        node["provenance"] = dict(source_id="dea-stripper-extension-459",
                                  locator="https://github.com/tannerpolley/Amine-Thermodynamics/issues/459")
        node.pop("source_sha256", None)
        recipient["coefficients"].append(node)
    spec = route.bind(point)
    controls = dict(read(FIT["retained"] / "A.json.gz")["controls"], maximum_elapsed_time_seconds=540)
    offset = {
        "k-DEAH-water": 0.04, "k-DEACOO-water": 0.12, "hydrolysis-a": 0.35,
        "hydrolysis-enthalpy-shift": -2000.0, "k-DEAH-water-slope": 20.0,
        "k-DEAH-CO2": -0.10, f"component/{CARB}/segment_diameter": -0.27,
        f"component/{CARB}/dispersion_energy_over_k": 42.0, "HCO3-DEAH-k_ij": -0.25,
        "DEACOO-water-slope": 45.0,
    }
    start = [
        (min(q["bounds"][1], max(q["bounds"][0], q["origin"]+offset[q["identity"]]))-q["origin"])/q["scale"]
        if label == "B" else 0.0 for q in point["coordinates"]
    ]
    decl = dict(wheel=verify(), start_A_declaration=point, fit_controls=controls,
                starts={label: dict(optimizer=start)}, diagnostic_starts={}, rows=row_manifest(spec))
    save(HERE / f"{arm}-{label}-manifest.json.gz", decl)
    record = attempt(FIT | dict(route=StudyRoute), decl, label, HERE / f"{arm}-{label}.json.gz")
    if "endpoint" in record:
        allowed = {target_identity(point["parameters"], family, target)
                   for q in point["coordinates"] for family, target, _ in q.get("targets", [])}
        before, after = map(parameter_values, (BASE["parameters"], record["endpoint"]["parameters"]))
        assert after.keys() - before.keys() <= allowed and not before.keys() - after.keys()
        assert all(a == after[k] for k, a in before.items() if k not in allowed)
    print(arm, label, record["report"]["status"], record.get("replay_passed"),
          record.get("replay", {}).get("cost"), flush=True)


def select(arm):
    attempts = [(label, read(HERE / f"{arm}-{label}.json.gz")) for label in ("A", "B")]
    eligible = [item for item in attempts if item[1].get("replay_passed")]
    if not eligible:
        print(f"{arm}: neither endpoint replays", flush=True)
        return
    converged = [item for item in eligible if item[1]["report"]["status"] == "converged"]
    label, record = min(converged or eligible, key=lambda item: item[1]["replay"]["cost"])
    save(HERE / f"{arm}-selection.json", dict(
        start=label, fingerprint=record["endpoint_fingerprint"], cost=record["replay"]["cost"],
        converged=bool(converged),
        starts={lab: dict(status=r["report"]["status"], fit_seconds=r["fit_seconds"],
                          initial_cost=r["report"]["initial_cost"], final_cost=r["report"]["final_cost"],
                          replay=r.get("replay_passed"), replay_cost=r.get("replay", {}).get("cost"))
                for lab,r in attempts},
    ))


def arm_point(arm):
    if arm == "D0":
        return BASE
    result = read(HERE / f"{arm}-selection.json")
    return read(HERE / f'{arm}-{result["start"]}.json.gz')["endpoint"]


def assess_heat(spec, row):
    key = row["identity"]
    bubble = eq.solve_equilibrium(spec.model, spec.problems[key+":bubble"])
    if not bubble.requested_tolerance_met:
        return dict(identity=key, group="Arcis", row=row["row"], unit=row["unit"],
                    observed=row["arguments"]["observed"], status="BubbleRefusal",
                    message=bubble.message, convergence=bubble.convergence.residual)
    imposed = row["arguments"]["P"]
    supported = row if imposed >= bubble.pressure else dict(row, final=key+":split")
    prediction = spec.prediction(supported)
    prediction.update(bubble_P_Pa=bubble.pressure, measured_P_Pa=imposed,
                      heat_phase="liquid" if supported is row else "liquid + vapor")
    return prediction


def assess(arm):
    point = arm_point(arm)
    route = StudyRoute(FIT["declaration"], reference_pressure_pa=FIT["reference_pressure_pa"])
    spec = route.bind(point)
    results = list(route.invalid)
    for records in spec.inputs["observations"].values():
        if not isinstance(records, list):
            continue
        for row in records:
            pred = assess_heat(spec, row) if row["group"] == "Arcis" else spec.prediction(row)
            problem = spec.problems[row.get("problem", row.get("initial"))]
            alpha = problem.feed.values.get(CO2, 0)
            if row["group"] == "Arcis":
                alpha = row["arguments"]["amount"]
            pred.update(T_K=problem.T, loading=alpha, role=row["role"], data_flag=row.get("data_flag"))
            results.append(pred)
    caloric = read(ROOT / "analyses/dea_transfer/inputs/caloric.json")
    dea_cp = next(d[DEA] for d in caloric.values() if isinstance(d, dict) and DEA in d)
    for row in read_csv(REFERENCE / "Maham1997_Table1_DEA_cp.csv"):
        t, observed = float(row["T_K"]), float(row["cp_J_per_mol_K"])
        state = spec.model.state(t, P=1e5, x={DEA: 1.0}, phase="liquid")
        results.append(dict(identity=f'Maham:{row["source_row"]}', group="Maham", row=row,
                            T_K=t, unit="J/(mol K)", observed=observed, status="Available",
                            value=state.residual_isobaric_heat_capacity + np.polynomial.polynomial.polyval(
                                t-dea_cp["enthalpy_entropy_anchor_k"], dea_cp["coefficients"]),
                            role="thermal input replay"))
    for row in read_csv(HERE / "Arcis2012_ThermoML_density.csv"):
        w,t,p,rho = map(float, (row["DEA_mass_fraction"], row["T_K"], row["P_kPa"], row["density_kg_m3"]))
        state = spec.model.state(t, P=p*1000, x={DEA: 1/(1+water(w)), WATER: water(w)/(1+water(w))}, phase="liquid")
        results.append(dict(identity=f'Arcis-density:{row["source_row"]}', group="Arcis-density",
                            row=row, T_K=t, unit="kg/m3", observed=rho, status="Available",
                            value=state.molar_density*(MASS[DEA]+water(w)*MASS[WATER])/(1+water(w)),
                            role="comparison only"))
    assert len({r["identity"] for r in results}) == len(results)
    save(HERE / f"{arm}-observations.json.gz", dict(wheel=verify(), fingerprint=fingerprint(point), rows=results))
    print(arm, len(results), Counter(row["status"] for row in results), flush=True)


def envelope(arm):
    point = arm_point(arm)
    route = StudyRoute(FIT["declaration"], reference_pressure_pa=FIT["reference_pressure_pa"])
    spec = route.bind(point)
    rows = []
    for w, t, alpha in product((.15, .20, .25, .30, .35),
                               (303.15, 323.15, 343.15, 363.15, 383.15, 393.15, 403.15),
                               (.05, .15, .30, .45, .60)):
        key = f"{w}/{t}/{alpha}"
        state = dict(key=key, T=t, a=alpha, stock={DEA: 1.0, WATER: water(w)}, c=1.05)
        p_guess = 1e5*math.exp((t-373.15)/33)+1e4*alpha
        problem = spec.problem("loaded-bubble", dict(T=t, alpha=alpha, water=water(w), P=p_guess))
        result = eq.solve_equilibrium(spec.model, problem)
        record = dict(key=key, wt=w, T_K=t, loading=alpha, bubble_status=str(result.solver_status),
                      bubble_message=result.message, bubble_tolerance=result.requested_tolerance_met)
        if result.requested_tolerance_met:
            idx = list(spec.parameters.component_ids).index(CO2)
            record.update(P_Pa=result.pressure, pCO2_Pa=result.pressure*result.phase_mole_fractions(1)[idx])
        record["bubble_residual"] = getattr(result.convergence, "residual", None)
        screen = native_search(route, spec, state, conditions=True)
        record.update(screen=screen, descent=search_descent(screen["search"]))
        rows.append(record)
    save(HERE / f"{arm}-phase.json.gz", dict(wheel=verify(), fingerprint=fingerprint(point), rows=rows))
    print(arm, "phase", len(rows), Counter((r["bubble_tolerance"], r["screen"]["search"]["status"], bool(r["descent"])) for r in rows), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("fit", "select", "assess", "phase"))
    cli.add_argument("arm", choices=("D0", "D1", "D2"))
    cli.add_argument("label", nargs="?", choices=("A", "B"))
    args = cli.parse_args()
    if args.stage == "fit":
        fit_start(args.arm, args.label)
    else:
        {"select": select, "assess": assess, "phase": envelope}[args.stage](args.arm)

"""Isolated AMP endpoint, calorimetry observations, and native regression."""

from copy import copy, deepcopy
from collections import Counter
import csv
import json
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))

import epcsaft
from epcsaft import equilibrium as eq
from analyses.amines import amp, fit
from analyses.amines.model import parameter_values, target_identity
from analyses.amines.wheel import verify

WATER, AMP, CO2 = "water", "aminomethylpropanol", "carbon-dioxide"
CARBAMATE = "carbamate-anion"
FIT_SET = amp.FIT_SETS["reported"]
HOLDOUT = "hartono-2021-supplemental"


def rows(name):
    with (HERE / name).open() as handle:
        return list(csv.DictReader(handle))


def attach_cp(spec):
    raw = json.loads((HERE / "ideal-gas-cp.json").read_text())
    absolute = [offset + sum(group[0] * group[j + 1] for group in raw["groups"].values())
                for j, offset in enumerate(raw["constant_corrections"])]
    anchor = raw["anchor_K"]
    centered = [sum(absolute[j] * comb(j, k) * anchor ** (j-k) for j in range(k, len(absolute)))
                for k in range(len(absolute))]
    assert 130 < centered[0] < 133
    intervals = list(spec.thermal.component_intervals)
    i = list(spec.parameters.component_ids).index(AMP)
    pressure = spec.thermal.standard_pressure
    intervals[i] = [epcsaft.IdealInterval(
        *raw["engine_interval_K"], True, True,
        epcsaft.IdealCorrelation(epcsaft.IdealPolynomial(centered, anchor, 0.0, 0.0), pressure),
    )]
    spec.thermal = epcsaft.ThermochemistryRecord(pressure, intervals)
    spec.model = epcsaft.Mixture(spec.parameters, thermochemistry=spec.thermal)
    return centered


def liquid(bubble, P, result=None):
    from importlib import import_module
    checks = import_module("analyses.amines.results.prototype.low-hanging-checks.run")
    return checks.make_liquid_problem(bubble, P, result)


def heat_records(spec):
    pressure = {}
    by_temperature = {}
    for row in spec.inputs["observations"]["fitted"]:
        if row["group"] == "loaded-pressure":
            source = row["row"]
            T = int(source["T_K"])
            alpha = float(source["alpha_mol_CO2_per_mol_AMP"])
            pressure.setdefault((T, alpha), float(source["P_total_kPa"]) * 1000)
            by_temperature.setdefault(T, set()).add(alpha)
    template = spec.problems["hartono-2021:0:problem"]
    source_parameters = spec.inputs["observations"]["fitted"][0]["observation_parameters"]
    source = rows("hartono-2021-heats.csv")
    result = []
    for row in source:
        name, T, alpha = row["id"], int(row["T_K"]), float(row["alpha"])
        source_limit = row["u_dH_kJ_mol"].startswith("≥")
        alpha_initial = max(a for a in by_temperature[T] if a < alpha)
        if source_limit:
            # The small dose is unresolved at the printed loading precision.
            alpha_initial = alpha - 0.001
        P = pressure[T, alpha]
        for stage, a in (("initial", alpha_initial), ("final", alpha)):
            problem = copy(template)
            problem.T = T
            feed = dict(template.feed.values)
            feed[CO2] = feed[AMP] * a
            problem.feed = eq.Amounts(feed)
            spec.problems[f"{name}:{stage}"] = liquid(problem, P)
        enriched = dict(row, alpha_initial=alpha_initial, P_Pa=P,
                        interval="near-endpoint surrogate" if source_limit else "preceding Table 7 loading")
        result.append(dict(
            identity=name, group="hartono-2021-incremental-heat", row=enriched,
            constructor="addition_enthalpy", kind="addition_enthalpy",
            observation_parameters=source_parameters, initial=f"{name}:initial", final=f"{name}:final",
            arguments=dict(observed=-1000 * float(row["minus_dH_kJ_mol"]), form="difference",
                           scale=1000 * float(row["u_dH_kJ_mol"].rstrip("b").lstrip("≥")),
                           feed={CO2: 1.0}, amount=feed[AMP] * (alpha - alpha_initial),
                           T=T, P=P, phase="vapor"),
            weight=1.0, unit="J/mol CO2", temperature_domain=[298.15, 393.2],
            basis="Incremental isothermal common-pressure heat per mol of added CO2",
            role="comparison only" if source_limit else "fitted",
        ))
    return result


def binding(point, *, extension=False):
    route = fit.route_for(FIT_SET)
    if extension:
        route.config["calculation_interval_K"] = [298.15, 403.15]
    spec = route.bind(point)
    attach_cp(spec)
    return route, spec


def standalone(point):
    point = deepcopy(point)
    values = parameter_values(point["parameters"])
    for q in point["coordinates"]:
        if q["identity"] == "AMPCOO-segment-diameter":
            q["bounds"][0] = 3.5
    for identity, family, target, bounds, scale in (
        ("AMPCOO-dispersion-energy", "dispersion_energy_over_k", CARBAMATE, [50, 500], 50),
        ("AMPCOO-water-k", "k_ij", [CARBAMATE, WATER], [-0.7, 0.6], 0.1),
    ):
        point["coordinates"].append(dict(
            identity=identity, targets=[[family, target, 1.0]], bounds=bounds,
            origin=values[target_identity(point["parameters"], family, target)], scale=scale,
        ))
    return point


def classify(row):
    if row["group"] == HOLDOUT:
        return "hot-holdout"
    if row["group"] in {"kundu", "tong-baseline"}:
        return "comparison"
    return "fit"


def run_fit(selected):
    point, _ = fit.retained_endpoint(FIT_SET)
    start_point = standalone(point)
    route, spec = binding(start_point)
    heats = heat_records(spec)
    spec.inputs["observations"]["fitted"] = [
        r for r in spec.inputs["observations"]["fitted"] if classify(r) == "fit"
    ] + [r for r in heats if r["role"] == "fitted"]
    records = spec.inputs["observations"]["fitted"]
    print(Counter((r["group"], r["kind"]) for r in records), flush=True)
    spec.spec["optimizer"].update(workers=3, maximum_iterations=95, maximum_elapsed_time_seconds=1800)
    shift = {"AMPCOO-segment-diameter": -1.4, "AMPCOO-dispersion-energy": 0.75,
             "AMPCOO-water-k": 0.75, "AMP-hydrolysis-a": 0.5}
    starts = [[0.0] * len(start_point["coordinates"]),
              [shift.get(q["identity"], 0.0) for q in start_point["coordinates"]]]
    first_data_path = amp.FIT_SETS["first-data"]["endpoint"]
    first_data = standalone(fit.read(first_data_path))
    origins = {q["identity"]: q["origin"] for q in first_data["coordinates"]}
    starts.append([(origins[q["identity"]]-q["origin"])/q["scale"] for q in start_point["coordinates"]])
    baselines = ["reported A0", "perturbed A0", str(first_data_path.relative_to(HERE.parents[4]))]
    attempts = []
    for i, start in enumerate(starts, 1):
        path = HERE / f"A1-start-{i}.json.gz"
        if selected and i not in selected:
            attempts.append(fit.read(path))
            continue
        print(f"Start {i}", flush=True)
        _, report, _ = spec.fit(starts=[start])
        payload = dict(start=start, report=report, wheel=verify(), initialization=baselines[i-1])
        if report["physical"] and report["reactions"]:
            payload["endpoint"] = endpoint = route.endpoint_mapping(start_point, report, start_point["coordinates"])
            _, replay = binding(endpoint)
            all_heats = heat_records(replay)
            replay.inputs["observations"]["fitted"] = [
                r for r in replay.inputs["observations"]["fitted"] if classify(r) == "fit"
            ] + [r for r in all_heats if r["role"] == "fitted"]
            payload["replay"] = fit.replay(replay)
        fit.save(path, payload)
        attempts.append(payload)
        print(report["status"], report["final_cost"], payload.get("replay", {}).get("cost"), flush=True)
    eligible = [(a["replay"]["cost"], i+1) for i, a in enumerate(attempts)
                if a.get("replay", {}).get("cost") is not None]
    if eligible:
        cost, i = min(eligible)
        fit.save(HERE / "selection.json", dict(start=i, cost=cost, attempted=len(attempts), wheel=verify()))


if __name__ == "__main__":
    run_fit({int(value) for value in sys.argv[1:]})

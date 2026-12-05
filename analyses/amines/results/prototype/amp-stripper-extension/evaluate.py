"""Replay the two AMP arms against measurements and a finite process envelope."""

from collections import Counter
from copy import copy
import csv
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from itertools import product
import math
import sys

from scipy.optimize import brentq

from study import AMP, CO2, WATER, HERE, FIT_SET, binding, classify, eq, epcsaft, fit, heat_records, rows
from analyses.amines.model import evaluate, parameter_values
from analyses.amines.phase import trials

checks = import_module("analyses.amines.results.prototype.low-hanging-checks.run")
sle = import_module("analyses.amines.results.prototype.pz-fosbol-sle.run")


def write(name, data):
    fields = list(dict.fromkeys(key for row in data for key in row))
    with (HERE / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def failed(result):
    return dict(status="available" if result.success and result.requested_tolerance_met else "unresolved",
                diagnostic=result.message, max_abs_residual=checks.max_abs_residual(result))


class Arm:
    def __init__(self, label, point):
        self.label, self.point = label, point
        _, self.spec = binding(point, extension=label == "A1")
        self.ids = list(self.spec.parameters.component_ids)
        self.masses = {c["component_id"]: c["fixed"]["molar_mass"]["value"]["magnitude"]
                       for c in point["parameters"]["components"]}
        self.template = self.spec.problems["hartono-2021:0:problem"]
        thermal = self.spec.thermal
        intervals = list(thermal.component_intervals)
        for species, lower, upper in ((CO2, 293.0, 1200.0), (WATER, 273.15, 404.0)):
            index = self.ids.index(species)
            record, = intervals[index]
            intervals[index] = [epcsaft.IdealInterval(lower, upper, True, True, record.correlation)]
        self.thermal = epcsaft.ThermochemistryRecord(thermal.standard_pressure, intervals)
        self.caloric_model = epcsaft.Mixture(self.spec.parameters, thermochemistry=self.thermal)
        self.co2 = checks.build_pure_species_model(point, self.thermal, CO2)
        self.water = checks.build_pure_species_model(point, self.thermal, WATER)

    def problem(self, T, w, a, guess):
        feed = {AMP: 1.0, WATER: (1-w) * self.masses[AMP] / (w * self.masses[WATER])}
        p = copy(self.template)
        p.T, p.P = T, eq.Free(guess)
        if a:
            feed[CO2] = a
        else:
            active = {WATER, AMP, "hydronium-cation", "hydroxide-anion", "protonated-aminomethylpropanol"}
            p.reactions = [r for r in p.reactions if set(r.stoichiometry) <= active]
            p.phases = [copy(ph) for ph in p.phases]
            for ph in p.phases:
                ph.support = tuple(s for s in ph.support if s in active)
                ph.composition_guess = {WATER: 0.999, AMP: 0.001} if ph.kind == "vapor" else {WATER: feed[WATER] / sum(feed.values()), AMP: 1 / sum(feed.values())}
        if T < 298.15:
            p.reactions = sle.widened(p.reactions)
        p.feed = eq.Amounts(feed)
        return p

    @lru_cache(maxsize=512)
    def bubble(self, T, w, a, guess=100_000.0):
        problem = self.problem(T, w, a, guess)
        result = checks.solve_with_fallback(self.spec.model, problem)
        row = failed(result)
        if row["status"] == "available":
            vapor = result.phase_mole_fractions(1)
            row.update(P_Pa=result.pressure, p_CO2_Pa=result.pressure * vapor[self.ids.index(CO2)],
                       y_water=vapor[self.ids.index(WATER)], y_AMP=vapor[self.ids.index(AMP)],
                       rho_L_kg_m3=sum(x*self.masses[s] for x,s in zip(result.phase_mole_fractions(0),self.ids,strict=True))
                       * result.molar_densities[0])
        return problem, result, row

    def caloric(self, problem, P, bubble=None):
        pl = checks.make_liquid_problem(problem, P, bubble)
        model, ids = self.caloric_model, self.ids
        if CO2 not in pl.feed.values:
            ids = [species for species in self.ids if species in pl.phases[0].support]
            parameters = epcsaft.Parameters.from_mapping(self.point["parameters"], components=ids)
            assert list(parameters.component_ids) == ids
            thermal = epcsaft.ThermochemistryRecord(self.thermal.standard_pressure,
                [self.thermal.component_intervals[self.ids.index(species)] for species in ids])
            model = epcsaft.Mixture(parameters, thermochemistry=thermal)
            reference = copy(pl.neutral_reference)
            ratios = {s: m for s,m in reference.solute_molality_ratios.items() if s in ids}
            ratios["hydroxide-anion"] = ratios["hydronium-cation"] + ratios["protonated-aminomethylpropanol"]
            reference.solute_molality_ratios = ratios
            pl.neutral_reference = reference
        result = checks.solve_with_fallback(model, pl)
        row = failed(result)
        if row["status"] != "available":
            return row, pl, result
        compiled = eq.compile_problem(model, pl)
        directions = [0.0] * len(ids)
        if CO2 in ids:
            directions[ids.index(CO2)] = 1.0
        kinds = eq.SolvedStateObservableKind
        batch = eq.solved_state_first_actions(
            compiled, result,
            [eq.SolvedStateObservable(kinds.SystemEnthalpy, 0),
             eq.SolvedStateObservable(kinds.EquilibriumIsobaricHeatCapacity, 0)],
            [eq.SolvedStateActionDirection(0.0 if CO2 in ids else 1.0, 0.0, directions, [])],
        )[0]
        h, cp = batch.results
        row.update(H_status=h.status.name, H_diagnostic=h.diagnostic_message,
                   Cp_status=cp.status.name, Cp_diagnostic=cp.diagnostic_message)
        if h.status.name == "Available":
            row["H_J"] = h.value
            if CO2 in pl.feed.values:
                gas_h = self.co2.state(pl.T, P=P, phase="vapor", derived_properties=True).total_enthalpy
                row["dH_abs_kJ_mol"] = (h.action-gas_h)/1000
        if cp.status.name == "Available":
            mass = sum(n*self.masses[s] for s,n in pl.feed.values.items())
            row["Cp_eq_kJ_kg_K"] = cp.value * sum(pl.feed.values.values()) / (mass * 1000)
        return row, pl, result

    def duty(self, w):
        def at(T, a):
            problem, result, row = self.bubble(T, w, a)
            if row["status"] != "available":
                raise ValueError(row)
            return problem, result, row

        def root(T, target):
            return brentq(lambda a: at(T, a)[2]["p_CO2_Pa"] - target, .001, .95, xtol=1e-8)

        T_hot, T_cold, approach = 393.15, 313.15, 10.0
        rich, lean = root(T_cold, 5_000), root(T_hot, 10_000)
        if rich <= lean:
            raise ValueError(f"Nonpositive loading swing: {rich=} {lean=}")
        delta = rich - lean
        pb, rb, b = at(T_hot, rich)
        P = max(1e5, 1.05*b["P_Pa"])
        rich_h = self.caloric(pb, P, rb)[0]["H_J"]
        pl, rl, _ = at(T_hot, lean)
        lean_h = self.caloric(pl, P, rl)[0]["H_J"]
        gas_h = self.co2.state(T_hot, P=P, phase="vapor", derived_properties=True).total_enthalpy
        mid = (rich+lean)/2
        mid_T = (T_hot+T_cold)/2
        pm, rm, bm = at(mid_T, mid)
        cp = self.caloric(pm, max(1e5, 1.05*bm["P_Pa"]), rm)[0]["Cp_eq_kJ_kg_K"]
        mass = sum(n*self.masses[s] for s,n in pm.feed.values.items())
        sat = eq.solve_equilibrium(self.water, self.water.saturation(T_hot))
        if failed(sat)["status"] != "available":
            raise ValueError(failed(sat))
        def water_h(phase):
            return self.water.state(T_hot, P=sat.pressure, phase=phase, derived_properties=True).total_enthalpy
        r = rb.phase_mole_fractions(1)
        steam = r[self.ids.index(WATER)]/r[self.ids.index(CO2)]
        conversion = self.masses[CO2]*1e6
        q_des = ((lean_h-rich_h)/delta + gas_h)/conversion
        q_vap = steam*(water_h("vapor")-water_h("liquid"))/conversion
        q_sens = cp * 1000 * approach * mass / (delta*conversion)
        return dict(status="available", w_AMP=w, alpha_rich=rich, alpha_lean=lean, approach_K=approach,
                    hot_liquid_P_Pa=P, Cp_eq_mid_kJ_kg_K=cp, steam_mol_per_mol_CO2=steam,
                    Q_des_GJ_t=q_des, Q_vap_GJ_t=q_vap, Q_sens_GJ_t=q_sens, Q_total_GJ_t=q_des+q_vap+q_sens)


def stable(arm, problem, result):
    trial_problem = copy(problem)
    trial_problem.phases = [
        eq.Phase("trial-liquid", kind="liquid", support=arm.ids),
        eq.Phase("trial-vapor", kind="vapor", support=(WATER, AMP, CO2)),
    ]
    options = eq.StabilityOptions()
    options.trials = trial_problem._native(arm.caloric_model).phases
    native = eq.stability_test(eq.compile_problem(arm.caloric_model, problem), result, options)
    trial_rows = trials(native)
    counts = Counter(t["evidence"] for t in trial_rows)
    return dict(status="completed" if native.completed else "incomplete",
                message=native.message, no_descent=native.no_descent_in_trial_set,
                evidence=dict(counts), trials=trial_rows)


def pka(point):
    reaction = next(r for group in point["reactions"].values() for r in group if r["name"] == "AMP-dissociation")
    c = reaction["correlation"]
    values = []
    for row in rows("kim-2011-pka.csv"):
        T = float(row["T_K"])
        calc = c["a"] + c["b"]/T + c["c"]*math.log(T/c["reference_temperature"])
        h = epcsaft.GAS_CONSTANT_J_PER_MOL_K*(-c["b"]+c["c"]*T)/1000
        values.append(dict(row, Fit_A_pKa=-calc/math.log(10), Fit_A_minus_protonation_enthalpy_kJ_mol=h,
                           Kim_pKa=-float(row["ln_K_dissociation_molal"])/math.log(10)
                           if row["ln_K_dissociation_molal"] else None,
                           outside_Hamborg_window=T > 353.22))
    return values


def replay_roles(arm, measurements, heat):
    if arm.label == "A0":
        return {r["identity"]: r["role"] for r in measurements} | {
            r["identity"]: "comparison" for r in heat
        }
    return {r["identity"]: classify(r) for r in measurements} | {
        r["identity"]: r["role"] for r in heat
    }


def partial_pressure_row(arm, row):
    _, _, prediction = arm.bubble(float(row["T_K"]), float(row["w_AMP"]), float(row["alpha"]))
    return dict(row, **prediction)


def morlando_pressure_increments(records):
    unloaded = {
        (r["T_K"], r["w_AMP"]): float(r["P_Pa"])
        for r in records if float(r["alpha"]) == 0 and r.get("P_Pa") not in (None, "")
    }
    result = []
    for row in records:
        baseline = unloaded.get((row["T_K"], row["w_AMP"]))
        pressure = row.get("P_Pa")
        increment = float(pressure) - baseline if baseline is not None and pressure not in (None, "") else None
        result.append(dict(row, predicted_delta_P_Pa=increment))
    return result


def assess(arm):
    out = {}
    spec = arm.spec
    measurements = [r for r in spec.inputs["observations"]["fitted"] + spec.inputs["observations"]["comparisons"]
                    if r["kind"] in {"pressure", "partial_pressure", "amount_ratio", "mole_fraction"}]
    native_heat = heat_records(spec)
    observations = measurements + native_heat
    roles = replay_roles(arm, measurements, native_heat)
    out["fit-replay"] = [
        dict(row, role=roles[row["identity"]], T_K=spec.problems[obs.get("problem", obs.get("initial"))].T)
        for row, obs in zip(evaluate(spec, observations), observations, strict=True)
    ]
    out["hot-vle"] = []
    for row in rows("hartono-2020-hot-vle.csv"):
        _, _, b = arm.bubble(float(row["T_K"]), float(row["w_AMP"]), float(row["alpha"]),
                             float(row["P_total_kPa"])*1000)
        out["hot-vle"].append(dict(row, **b))
    out["partial-vle"] = [partial_pressure_row(arm, row) for row in rows("hartono-2020-partial-vle.csv")]
    out["morlando"], out["digitized-heat"] = [], []
    for row in rows("morlando-2025-table2.csv"):
        T,w,a,P = (float(row[k]) for k in ("T_K","w_AMP","alpha","P_total_kPa"))
        P *= 1000
        pb, _, b = arm.bubble(T,w,a,P)
        heat = {}
        if row["minus_dH_kJ_mol"]:
            previous = float(row["alpha_initial"])
            h0 = arm.caloric(arm.problem(T,w,previous,P),P)[0]
            h1 = arm.caloric(pb,P)[0]
            heat.update(initial_caloric_status=h0.get("H_status",h0["status"]),
                        final_caloric_status=h1.get("H_status",h1["status"]))
            if "H_J" in h0 and "H_J" in h1:
                gas = arm.co2.state(T,P=P,phase="vapor",derived_properties=True).total_enthalpy
                heat["predicted_minus_dH_kJ_mol"] = (gas - (h1["H_J"]-h0["H_J"])/(a-previous))/1000
        out["morlando"].append(dict(row, **b, **heat))
    out["morlando"] = morlando_pressure_increments(out["morlando"])
    for row in rows("mehdizadeh-2013-figure6.csv"):
        T,w,a = (float(row[k]) for k in ("T_K","w_AMP","alpha"))
        if row["id"].startswith("arcis"):
            out["digitized-heat"].append(dict(row,status="unmatched pressure",diagnostic="Figure 6 omits row pressure for the integral flow measurement"))
            continue
        pb,rb,b = arm.bubble(T,w,a)
        if b["status"] == "available":
            P = rb.pressure
            c,_,_ = arm.caloric(pb,P,rb)
            out["digitized-heat"].append(dict(row,liquid_P_Pa=P,**c))
        else:
            out["digitized-heat"].append(dict(row,**b))
    out["liquid-cp"] = []
    for row in rows("liquid-cp.csv"):
        P = 1e6*float(row["P_MPa"])
        pb = arm.problem(float(row["T_K"]),float(row["w_AMP"]),float(row["alpha"]),P)
        # 293.15 K is below the executable fit declaration but inside the R4 source window.
        c, _, _ = arm.caloric(pb, P)
        original = ("OutsideInterval" if float(row["T_K"]) < 298.0 else
                    "ReferenceUnavailable" if float(row["alpha"]) == 0 else "Available")
        out["liquid-cp"].append(dict(row, original_caloric_status=original, **c))
    liquid = sle.from_spec(spec, arm.point)
    b = -6010 / epcsaft.GAS_CONSTANT_J_PER_MOL_K
    liquid.laws[sle.ICE] = (liquid.lnq(273.15,0.0)[sle.ICE] - b/273.15,b,0.0)
    ice_path = sle.HERE / "fosbol_2011_sle.csv"
    ice = [r for r in sle.read_rows(ice_path, sha256(ice_path.read_bytes()).hexdigest()) if r["table"]=="2"]
    assert len(ice)==14
    out["ice"] = []
    for row in ice:
        try:
            w = float(row["w_AMP"])
            t = sle.temperature(liquid, 0.0, w, solid=sle.ICE)
            out["ice"].append(dict(row, status="available", predicted_K=t, error_K=t-float(row["T_K"])))
        except (ValueError, RuntimeError) as error:
            out["ice"].append(dict(row, status="unresolved", diagnostic=str(error)))
    out["envelope"], out["phase"] = [], []
    temps = [303.15,313.15,333.15,353.15,373.15,393.15]
    if arm.label == "A1":
        temps.append(403.15)
    w_grid, a_grid = [0.20,0.268,0.30,0.35], [0.05,0.2,0.35,0.5,0.65]
    for T,w,a in product(temps,w_grid,a_grid):
        identity = dict(T_K=T,w_AMP=w,alpha=a)
        pb,rb,b = arm.bubble(T,w,a)
        row = dict(identity, **b)
        screen = w in (0.20,0.35) and a in (0.05,0.35,0.65) and T in (303.15,353.15,393.15,403.15)
        if b["status"] == "available":
            P = max(1e5,1.05*b["P_Pa"])
            c,pl,rl = arm.caloric(pb,P,rb)
            row.update(liquid_P_Pa=P, original_caloric_status="OutsideInterval" if T>400 else "Available",
                       **{f"liquid_{k}":v for k,v in c.items()})
            if screen:
                out["phase"].append(dict(identity, P_Pa=P, **(stable(arm,pl,rl) if c["status"]=="available" else c)))
        elif screen:
            out["phase"].append(dict(identity,status="parent-unresolved",message=b["diagnostic"]))
        out["envelope"].append(row)
    out["curves"] = []
    for T,a in product([313.0,333.0,353.0,373.0,393.0],[i/40 for i in range(2,39)]):
        _,_,b = arm.bubble(T,.268,a)
        row = dict(T_K=T,w_AMP=.268,alpha=a,**b)
        if T <= 353 and b["status"] == "available":
            pb,rb,_ = arm.bubble(T,.268,a)
            c,_,_ = arm.caloric(pb,rb.pressure,rb)
            row.update(dH_abs_kJ_mol=c.get("dH_abs_kJ_mol"),heat_status=c.get("H_status",c["status"]))
        out["curves"].append(row)
    out["duty"] = []
    for w in w_grid:
        try:
            out["duty"].append(arm.duty(w))
        except (KeyError, ValueError, RuntimeError) as error:
            out["duty"].append(dict(status="unresolved",w_AMP=w,diagnostic=str(error)))
    return out


def main(labels):
    point, selection = fit.retained_endpoint(FIT_SET)
    write("pka-comparison.csv",pka(point))
    for label in labels:
        if label=="A1":
            chosen = fit.read(HERE/"selection.json")
            selected = fit.read(HERE/f"A1-start-{chosen['start']}.json.gz")
            arm_point = selected["endpoint"]
            base = parameter_values(point["parameters"])
            changed = {k:[v,parameter_values(arm_point["parameters"])[k]] for k,v in base.items()
                       if abs(v-parameter_values(arm_point["parameters"])[k])>1e-12}
            assert all(AMP in k or "carbamate-anion" in k for k in changed), changed
            fit.save(HERE/"parameter-changes.json", changed)
        else:
            arm_point = point
        print(f"Evaluating {label}",flush=True)
        data = assess(Arm(label,arm_point))
        for name, records in data.items():
            if name in ("phase","fit-replay"):
                fit.save(HERE/f"{label}-{name}.json.gz",records)
            else:
                write(f"{label}-{name}.csv", records)
            print(name,len(records),flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ["A0","A1"])

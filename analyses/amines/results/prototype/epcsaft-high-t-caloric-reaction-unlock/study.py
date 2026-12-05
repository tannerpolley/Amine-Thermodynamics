"""Issue 464 bounded caloric and equilibrium replay on the locked Engine."""

import copy
import csv
import gzip
import json
import math
import runpy
import sys
import warnings
from importlib import import_module
from pathlib import Path

import epcsaft
import numpy as np
from epcsaft import equilibrium as eq
from numpy.polynomial import Polynomial

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))
SUITE = runpy.run_path(str(HERE.parent / "amine-suite-stripper-blends/run.py"))
BASE = SUITE["BASE"]
CESAR = import_module("analyses.amines.results.prototype.cesar1-epcsaft-vs-enrtl.model")
W, CO2, AMP, PZ = CESAR.W, CESAR.CO2, CESAR.AMP, CESAR.PZ
ABS, STRIP = SUITE["ABS"], SUITE["STRIP"]
UPPER = 423.15
def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def iapws_ideal_cp(t):
    """IAPWS R6-95 (2018), Eq. 5 and Table 1, with R on the molar basis."""
    n = np.array([.012436, .97315, 1.27950, .96956, .24873])
    u = np.array([1.28728967, 3.53734222, 7.74073708, 9.24437796, 27.5075105])
    x = 647.096 * u / np.asarray(t)[..., None]
    return (.46151805 * 18.015268) * (4.00632 + np.sum(n * x**2 * np.exp(-x) / (-np.expm1(-x))**2, axis=-1))


def declaration_interval(record, pressure):
    coefficients = np.array(record["constant_corrections"])
    for count, *values in record["groups"].values():
        coefficients += count * np.array(values)
    anchor = record["anchor_K"]
    form = epcsaft.IdealPolynomial(Polynomial(coefficients)(Polynomial([anchor, 1])).coef, anchor, 0, 0)
    return [epcsaft.IdealInterval(*record["engine_interval_K"], True, True,
                                epcsaft.IdealCorrelation(form, pressure))]


def extended_water(span):
    """Keep the lower Shomate law and match H and S at the 400 K join."""
    (old,) = span
    a, b, c, d, e, f, g, h = old.correlation.form.coefficients
    t = old.upper / 1000
    cp = a + b*t + c*t*t + d*t**3 + e/t**2
    enthalpy = 1000 * (a*t + b*t*t/2 + c*t**3/3 + d*t**4/4 - e/t + f - h)
    enthalpy += old.correlation.form.formation_enthalpy
    entropy = a*math.log(t) + b*t + c*t*t/2 + d*t**3/3 - e/(2*t*t) + g
    grid = np.linspace(400, 500, 1001)
    x = (grid - 400) / 100
    terms = np.column_stack([x**k for k in range(1, 6)])
    higher = np.linalg.lstsq(terms, iapws_ideal_cp(grid) - cp, rcond=None)[0]
    coefficients = [cp, *(higher / 100.**np.arange(1, 6))]
    verification = np.linspace(400, 500, 10001)
    assert max(abs(Polynomial(coefficients)(verification - 400) / iapws_ideal_cp(verification) - 1)) < 1e-6
    hi = epcsaft.IdealPolynomial(coefficients, 400, enthalpy, entropy)
    lower = epcsaft.IdealInterval(old.lower, 400, True, False, old.correlation)
    return [lower, epcsaft.IdealInterval(400, 500, True, True,
                                      epcsaft.IdealCorrelation(hi, old.correlation.source_pressure))]


def thermal_record(model):
    intervals = {}
    for entry in model["thermal_refs"]:
        spec = entry["spec"]
        pressure = spec.thermal.standard_pressure
        assert pressure == 100000
        for cid, span in zip(spec.parameters.component_ids, spec.thermal.component_intervals, strict=True):
            if span:
                intervals.setdefault(cid, span)
    intervals[W] = extended_water(intervals[W])
    records = json.loads((HERE / "ideal-gas-cp.json").read_text())
    amp = json.loads((HERE.parent / "amp-stripper-extension/ideal-gas-cp.json").read_text())
    for cid, record in ((PZ, records[PZ]), (AMP, amp)):
        intervals[cid] = declaration_interval(record, pressure)
    return epcsaft.ThermochemistryRecord(pressure, [intervals.get(cid, []) for cid in model["params"].component_ids])


def widen_problem(problem, upper=UPPER):
    problem = copy.copy(problem)
    reactions = []
    for reaction in problem.reactions:
        r = copy.copy(reaction)
        law = r.correlation
        fields = ("a", "b", "c", "d", "e", "f", "reference_temperature", "standard_state_id")
        r.correlation = eq.ReactionLogPolynomial(
            **{k: getattr(law, k) for k in fields},
            temperature_min=law.temperature_min, temperature_max=max(upper, law.temperature_max),
        )
        reactions.append(r)
    problem.reactions = reactions
    return problem


def widen_model(model, upper=UPPER):
    original = dict(model["domains"])
    model["original_domains"] = original
    model["domains"] = {k: (lo, max(upper, hi)) for k, (lo, hi) in original.items()}
    if "template" in model:
        model["template"] = widen_problem(model["template"], upper)
    else:
        model["reactions"] = copy.deepcopy(model["reactions"])
        for reaction in model["reactions"]:
            lo, hi = model["domains"][reaction["name"]]
            reaction["correlation"].update(temperature_min=lo, temperature_max=hi)
    return model


def cesar_model(models, upper=UPPER):
    coefficients = json.loads((CESAR.HERE / "fits.json").read_text())["C2a"]["x"]
    model = CESAR.Model(*coefficients).b
    predecessor = {
        r["name"]: (r["correlation"]["temperature_min"], r["correlation"]["temperature_max"])
        for r in model["reactions"]
    }
    donor_domains = {k: v for k, v in SUITE["reaction_window"](models["amp"]).items()
                     if k in {"R1", "R2", "R3"}}
    for donor in ("amp", "pz"):
        for r in models[donor]["point"]["reactions"]["aqueous"]:
            name = r["name"]
            if name not in {"R1", "R2", "R3"}:
                donor_domains[f"{donor}-{name}"] = (
                    r["correlation"]["temperature_min"], r["correlation"]["temperature_max"])
    assert donor_domains.keys() == predecessor.keys()
    model["domains"] = donor_domains
    model["thermal_refs"] = [models["amp"]]
    # Widen a deep copy of the cached reaction dictionaries using the donor laws' bounds.
    widen_model(model, upper)
    model["original_domains"] = predecessor
    model["donor_domains"] = donor_domains
    # Issue 461's PZ-specific bubble factory assumes MDEA. The generic
    # assembler already declares the correct AMP and PZ vapor support.
    model["template"] = BASE["make_blend_bubble"](model, 313.15, {W: 55., AMP: 5., PZ: 2.5, CO2: 1.})
    return model


def pure(model, component, thermal):
    idx = list(model["params"].component_ids).index(component)
    params = epcsaft.Parameters.from_mapping(model["mapping"], components=[component])
    return epcsaft.Pure(params, thermochemistry=epcsaft.ThermochemistryRecord(
        thermal.standard_pressure, [thermal.component_intervals[idx]]))


def water_check(model):
    thermal = thermal_record(model)
    water = pure(model, W, thermal)
    old_water = BASE["build_pure_species_model"](
        model["thermal_refs"][0]["point"], model["thermal_refs"][0]["spec"].thermal, W)
    data = []
    with warnings.catch_warnings(record=True):
        for t in (373.15, *STRIP, 423.15, 500.):
            sat = eq.solve_equilibrium(water, water.saturation(t))
            assert sat.requested_tolerance_met, sat.message
            v, l = [water.state(t, P=sat.pressure, phase=p, derived_properties=True)
                    for p in ("vapor", "liquid")]
            old = old_water.state(t, P=sat.pressure, phase="vapor", derived_properties=True)
            residual = v.residual_enthalpy - l.residual_enthalpy
            total = v.total_enthalpy - l.total_enthalpy
            relative = None if old.total_enthalpy is None else abs(v.total_enthalpy / old.total_enthalpy - 1)
            assert abs(total-residual) < 1e-8 and (relative is None or relative < 1e-6)
            if t <= 393.15:
                old_liquid = old_water.state(t, P=sat.pressure, phase="liquid", derived_properties=True)
                assert abs(l.total_enthalpy/old_liquid.total_enthalpy - 1) < 1e-6
                assert abs(v.total_isobaric_heat_capacity/old.total_isobaric_heat_capacity - 1) < 1e-6
            data.append(dict(T_K=t, pressure_kPa=sat.pressure/1000, residual_latent_J_mol=residual,
                             total_latent_J_mol=total, closure_J_mol=total-residual,
                             vapor_H_J_mol=v.total_enthalpy, liquid_H_J_mol=l.total_enthalpy,
                             old_vapor_H_J_mol=old.total_enthalpy, relative_vapor_H_change=relative,
                             vapor_Cp_J_mol_K=v.total_isobaric_heat_capacity,
                             ideal_Cp_J_mol_K=v.total_isobaric_heat_capacity-v.residual_isobaric_heat_capacity,
                             iapws_ideal_Cp_J_mol_K=float(iapws_ideal_cp(t))))
    return data


def screen(model, fractions, label, water):
    feed, n = SUITE["feed_wt"](model, fractions)
    record = thermal_record(model)
    thermal = epcsaft.Mixture(model["params"], thermochemistry=record)
    co2 = pure(model, CO2, record)
    conversion = 1e6 * BASE["M_CO2"]
    cache, cases, caloric = {}, [], []

    def evaluate(t, alpha):
        key = t, alpha
        if key not in cache:
            row, pb, res = SUITE["solve"](model, t, dict(feed, **{CO2: alpha*n}),
                                         1e4 if t < 360 else 2e5)
            row["original_reaction_extrapolation"] = "|".join(
                k for k, (lo, hi) in model["original_domains"].items() if not lo <= t <= hi)
            cache[key] = dict(case=label, alpha=alpha, **row), pb, res
        return cache[key]

    def endpoint(t, alpha, name):
        if alpha is None:
            SUITE["TPD"].append(dict(case=label, T_K=t, endpoint=name, completed=False, status="no pressure root"))
            return None
        state = evaluate(t, alpha)
        SUITE["stability"](model, state, case=label, endpoint=name, alpha=alpha)
        return state

    rich, rich_status = SUITE["close_loading"](evaluate, ABS, 5.)
    absorber = endpoint(ABS, rich, "absorber")
    for t in STRIP:
        lean, lean_status = SUITE["close_loading"](evaluate, t, 10.)
        bottom = endpoint(t, lean, "strip lean exit")
        hot = endpoint(t, rich, "strip rich top")
        out = dict(case=label, T_strip_K=t, fractions=json.dumps(fractions), alpha_rich=rich,
                   alpha_lean=lean, absorber_status=rich_status, lean_status=lean_status,
                   stripper_status="endpoint unavailable")
        cases.append(out)
        for code, state in (("absorber", absorber), ("lean", bottom), ("hot_rich", hot)):
            if state is not None:
                out.update({f"{code}_{k}": v for k, v in state[0].items()
                            if k.startswith("y_") or k in {"status", "P_total_kPa", "p_CO2_kPa",
                                                          "max_row_residual", "original_reaction_extrapolation"}})
        if rich is None or lean is None:
            continue
        capacity = (rich-lean)*n
        out.update(capacity_mol_per_kg_unloaded=capacity, capacity_mol_per_mol=rich-lean,
                   absorber_target_error_Pa=(absorber[0]["p_CO2_kPa"] - 5.) * 1000,
                   lean_target_error_Pa=(bottom[0]["p_CO2_kPa"] - 10.) * 1000)
        if capacity <= 0 or hot[0]["status"] != "available":
            out["stripper_status"] = "nonpositive swing" if capacity <= 0 else "hot rich bubble unavailable"
            continue
        pressure = max(1e5, 1.05*hot[2].pressure)
        jump = water[t]["total_latent_J_mol"]
        out["Q_vap_GJ_t"] = hot[0][f"y_{W}"] / hot[0][f"y_{CO2}"] * jump / conversion

        def calorics(state, p, name):
            result = SUITE["liquid_caloric"](model, thermal, state, p)
            caloric.append(dict(case=label, T_strip_K=t, endpoint=name, alpha=state[0]["alpha"],
                                T_K=state[0]["T_K"], P_kPa=p/1000, **result))
            return result

        hr = calorics(hot, pressure, "rich")["H_J"]
        hl = calorics(bottom, pressure, "lean")["H_J"]
        with warnings.catch_warnings(record=True) as caught:
            hv = co2.state(t, P=pressure, phase="vapor", derived_properties=True).total_enthalpy
        out.update(hot_liquid_P_kPa=pressure/1000, co2_vapor_H_J_mol=hv,
                   co2_warnings=SUITE["warning_text"](caught))
        if hr is not None and hl is not None and hv is not None:
            out["Q_des_GJ_t"] = (hl + capacity*hv - hr) / capacity / conversion
        alpha_mid = (rich+lean)/2
        mid = evaluate((ABS+t)/2, alpha_mid)
        if mid[0]["status"] == "available":
            cp = calorics(mid, max(1e5, 1.05*mid[2].pressure), "midpoint")["Cp_J_per_apparent_mol"]
            if cp is not None:
                extensive_cp = cp * (sum(feed.values()) + alpha_mid*n)
                out["Cp_mid_kJ_kg_loaded_K"] = extensive_cp / (1 + alpha_mid*n*BASE["M_CO2"]) / 1000
                out["Q_sens_GJ_t"] = extensive_cp*10 / capacity / conversion
        out["stripper_status"] = "partial caloric evidence"
        duties = ("Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
        if all(k in out for k in duties):
            out["Q_total_GJ_t"] = sum(out[k] for k in duties)
            out["stripper_status"] = "available"
    return cases, [r for r, _, _ in cache.values()], caloric


def run_screen(models):
    single = SUITE["single"]
    solvents = {}
    for label, key, fraction in (("MEA P0", "mea", .30), ("MEA PAS′", "pas", .30),
                                 ("DEA", "dea", .30), ("MDEA", "mdea", .50), ("AMP", "amp", .30)):
        model = widen_model(single(models[key]))
        solvents[label] = model, {model["a1"]: fraction}
    for label, names, wa, wb in (("MEA+MDEA", ("mea", "mdea"), .15, .35),
                                 ("DEA+MDEA", ("dea", "mdea"), .15, .35),
                                 ("MDEA+PZ", ("mdea", "pz"), .45, .05)):
        base, pair, value = SUITE["prepared_blend"](models, names)
        model = widen_model(SUITE["set_cross"](base, pair, value))
        solvents[label] = model, {model["a1"]: wa, model["a2"]: wb}
    solvents["CESAR1"] = cesar_model(models), {AMP: .266, PZ: .128}
    water = water_check(solvents["MEA P0"][0])
    write_csv(HERE / "water_closure.csv", water)
    SUITE["dump"](HERE / "reaction_windows.json", {
        label: {
            "prior_K": model["original_domains"], "prototype_K": model["domains"],
            **({"donor_K": model["donor_domains"]} if "donor_domains" in model else {}),
        }
        for label, (model, _) in solvents.items()
    })
    files = {k: [] for k in ("stripper_duty", "stripper_states", "stripper_caloric")}
    probes = []
    for label, (model, fractions) in solvents.items():
        stock, n = SUITE["feed_wt"](model, fractions)
        for t in (303.15, UPPER):
            row, _, _ = SUITE["solve"](model, t, dict(stock, **{CO2: .25*n}), 1e4 if t < 360 else 2e5)
            probes.append(dict(case=label, alpha=.25, **row))
        write_csv(HERE / "reaction_endpoint_probes.csv", probes)
        rows = screen(model, fractions, label, {r["T_K"]: r for r in water})
        for (filename, cumulative), records in zip(files.items(), rows, strict=True):
            cumulative.extend(records)
            write_csv(HERE / (filename + ".csv"), cumulative)
        print(label, [(r["stripper_status"], r.get("Q_total_GJ_t")) for r in rows[0]], flush=True)
        (HERE / "stripper_tpd.json.gz").write_bytes(
            gzip.compress(json.dumps(SUITE["TPD"], allow_nan=False).encode(), mtime=0))
    assert len(files["stripper_duty"]) == 27 and len(SUITE["TPD"]) == 63


if __name__ == "__main__":
    print(SUITE["verify"](), flush=True)
    run_screen(SUITE["load_models"]())

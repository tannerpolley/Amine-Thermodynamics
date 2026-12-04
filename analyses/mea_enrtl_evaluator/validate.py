"""Compare the mea_enrtl parameter sets with retained MEA measurements and write results/.

Run from the repository root:
    uv run --project mea_enrtl python analyses/mea_enrtl_evaluator/validate.py
"""

import csv
import json
import sys
import time
from pathlib import Path

import casadi as ca
import numpy as np

import mea_enrtl
from mea_enrtl import model as core

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OBSERVATIONS = ROOT / "data/reference/MEA/observations"
RESULTS = HERE / "results"
ZHANG, LOCAL, NINE = "zhang_que_chen_2011", "local_6param_packet_v1", "zhang_que_chen_2011_nine_species"
M_MEA, M_H2O = 0.06108, 0.01802

# Role of each source in the two parameter fits (Zhang, Que and Chen 2011 Table 9; packet payload `inputs`)
VLE_SOURCES = {
    "Jou_1995": ("fitted", "fitted"),
    "Hilliard_2008": ("fitted", "fitted"),
    "Aronu_2011": ("not fitted", "fitted"),
    "Xu_2011": ("fitted", "not fitted"),
    "Mamun_2005": ("fitted", "fitted"),
}
SPECIATION = {
    "Bottinger_2007": ("MEA + MEAH^+", "MEACOO^-", "HCO3^-"),
    "Jakobsen_2005": ("MEA", "MEAH^+", "MEACOO^-", "HCO3^-"),
    "Matin_2012": ("MEA", "MEAH^+", "MEACOO^-", "HCO3^-"),
}


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with open(RESULTS / name, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in row.items()} for row in rows)


def feed(loading, w_mea=0.30):
    n_mea = w_mea / M_MEA
    return {"CO2": loading * n_mea, "MEA": n_mea, "H2O": (1 - w_mea) / M_H2O}


def zhang_parameters():
    return json.loads((core._PARAMETERS / f"{ZHANG}.json").read_bytes())


def nine_species_parameters():
    par, extra = zhang_parameters(), json.loads((HERE / "nine_species_extension.json").read_bytes())
    par["identity"] = NINE
    par["species"] += extra["species"]
    par["reactions"] += extra["reactions"]
    par["born_radius_angstrom"] |= extra["born_radius_angstrom"]
    par["standard_state_J_kmol"]["aqueous_infinite_dilution_molality"] |= extra["aqueous_infinite_dilution_molality"]
    return par


def error_summary(predicted, observed):
    ratio = np.array(predicted) / np.array(observed)
    return {
        "n": len(ratio),
        "MAPE_percent": 100 * float(np.mean(np.abs(ratio - 1))),
        "bias_percent": 100 * float(np.mean(ratio - 1)),
        "log_RMSE": float(np.sqrt(np.mean(np.log(ratio) ** 2))),
    }


def compare_vle(models):
    """CO2 pressure errors. Scored rows have 0.1 < loading < 0.6 and T <= 125 C, as in the packet fit."""
    points, summary = [], []
    for source in VLE_SOURCES:
        for k, row in enumerate(read(OBSERVATIONS / f"vapor_liquid_equilibrium/{source}_VLE.csv"), 1):
            t_c, loading = float(row["temperature"]), float(row["CO2_loading"])
            w_mea = float(row.get("MEA_weight_fraction_calculation") or row["MEA_weight_fraction"])
            point = {
                "source": source, "row": k, "T_C": t_c, "MEA_mass_fraction": w_mea, "loading": loading,
                "observed_kPa": float(row["CO2_pressure"]), "scored": 0.1 < loading < 0.6 and t_c <= 125,
            }
            for identity, model in models.items():
                state = model.solve(t_c + 273.15, feed(loading, w_mea))
                point[f"{identity}_kPa"] = state.fugacity_CO2_Pa / 1000
            points.append(point | {"in_validated_domain": state.in_validated_domain})
    for identity in models:
        for source in [*VLE_SOURCES, "pooled"]:
            rows = [p for p in points if p["scored"] and source in (p["source"], "pooled")]
            role = "" if source == "pooled" else VLE_SOURCES[source][identity == LOCAL]
            inside = [p for p in rows if p["in_validated_domain"]]
            summary.append(
                {"model": identity, "source": source, "role": role}
                | error_summary([p[f"{identity}_kPa"] for p in rows], [p["observed_kPa"] for p in rows])
                | {
                    "n_in_domain": len(inside),
                    "MAPE_in_domain_percent": error_summary(
                        [p[f"{identity}_kPa"] for p in inside], [p["observed_kPa"] for p in inside]
                    )["MAPE_percent"],
                }
            )
    write("vle_points.csv", points)
    write("vle_summary.csv", summary)
    return {(r["model"], r["source"]): r for r in summary}


def compare_dugas(models):
    rows = [r for r in read(ROOT / "analyses/amines/results/prototype/mea-loading-error/dugas.csv") if r["arm"] == "P0"]
    table = []
    for row in rows:
        T, loading = float(row["T_K"]), float(row["loading_mol_CO2_per_mol_MEA"])
        entry = {"identity": row["identity"], "T_K": T, "loading": loading,
                 "MEA_mass_fraction": float(row["unloaded_MEA_mass_fraction"]), "observed_Pa": float(row["observed_Pa"])}
        for identity, model in models.items():
            value = model.solve(T, feed(loading, entry["MEA_mass_fraction"])).fugacity_CO2_Pa
            entry |= {f"{identity}_Pa": value, f"{identity}_error_percent": 100 * (value / entry["observed_Pa"] - 1)}
        table.append(entry)
    write("dugas.csv", table)
    return table, {k: error_summary([r[f"{k}_Pa"] for r in table], [r["observed_Pa"] for r in table]) for k in models}


def compare_speciation(models):
    """Mean absolute error in true mole fraction over every reported MEA, MEAH+, MEACOO- and HCO3- value."""
    summary = []
    for identity, model in models.items():
        for source, columns in SPECIATION.items():
            errors = []
            for row in read(OBSERVATIONS / f"liquid_speciation/{source}_ChEq.csv"):
                state = model.solve(float(row["temperature"]) + 273.15, feed(float(row["CO2_loading"]), float(row["MEA_weight_fraction"])))
                x = {k.replace("^", ""): v for k, v in state.true_mole_fractions.items()}
                x["MEA + MEAH+"] = x["MEA"] + x["MEAH+"]
                errors += [x[c.replace("^", "")] - float(row[c]) for c in columns if row[c] != ""]
            summary.append({"model": identity, "source": source, "n": len(errors), "MAE_mole_fraction": float(np.mean(np.abs(errors))),
                            "bias_mole_fraction": float(np.mean(errors)), "max_abs_error": float(np.max(np.abs(errors)))})
    write("speciation_summary.csv", summary)
    return {(r["model"], r["source"]): r for r in summary}


def liquid_enthalpy_function(par):
    """H = -R T^2 d/dT [sum n_i mu_i0/(RT) + n Gex*/(RT)] at fixed true amounts, in J."""
    T, n = ca.SX.sym("T"), ca.SX.sym("n", len(par["species"]))
    gibbs, _ = core._activity_expressions(par, n, T)
    total = ca.dot(n, core.standard_gibbs_rt(par, T)) + gibbs
    return ca.Function("H", [T, n], [-core.R * T**2 * ca.gradient(total, T)])


def compare_absorption_heat(models):
    """Heat released per mole CO2 between successive loadings of each calorimeter run, Zhang parameters."""
    T = ca.SX.sym("T")
    rows = read(OBSERVATIONS / "calorimetry/Kim_2007_calorimetry_30wt.csv")
    points, summary = [], []
    for identity, par in ((ZHANG, zhang_parameters()), (NINE, nine_species_parameters())):
        enthalpy = liquid_enthalpy_function(par)
        gas = core._formation_gibbs_rt(par["standard_state_J_kmol"]["ideal_gas"]["CO2"], T)
        gas_enthalpy = ca.Function("Hg", [T], [-core.R * T**2 * ca.gradient(gas, T)])

        def total(T_K, loading):
            amounts = feed(loading)
            state = models[identity].solve(T_K, amounts)
            scale = sum(amounts.values())
            return float(enthalpy(T_K, scale * np.array(list(state.true_amounts.values())))), amounts["CO2"]

        previous = {}
        for row in rows:
            T_K, loading = float(row["temperature_degC"]) + 273.15, float(row["CO2_loading_endpoint_mol_per_mol_MEA"])
            run = (row["temperature_degC"], row["source_run_id_reported"])
            start = previous.get(run, 1e-6)  # zero loading is outside the model
            (h1, co2_1), (h0, co2_0) = total(T_K, loading), total(T_K, start)
            heat = -((h1 - h0) / (co2_1 - co2_0) - float(gas_enthalpy(T_K))) / 1000
            previous[run] = loading
            points.append({"model": identity, "T_C": float(run[0]), "run": run[1], "loading_start": start, "loading_end": loading,
                           "observed_kJ_mol": float(row["dHdiff_kJ_per_mol_CO2_reported"]), "predicted_kJ_mol": heat,
                           "first_point_omitted_by_source": row["first_point_omitted_from_integration"] == "true"})
        for t_c in (40.0, 80.0, 120.0):
            at_t = [p for p in points if p["model"] == identity and p["T_C"] == t_c]
            for subset, chosen in (("all", at_t), ("loading < 0.45, without first points omitted by the source",
                                                   [p for p in at_t if p["loading_end"] < 0.45 and not p["first_point_omitted_by_source"]])):
                error = np.array([p["predicted_kJ_mol"] - p["observed_kJ_mol"] for p in chosen])
                summary.append({"model": identity, "T_C": t_c, "subset": subset, "n": len(error), "MAE_kJ_mol": float(np.abs(error).mean()),
                                "bias_kJ_mol": float(error.mean()), "mean_observed_kJ_mol": float(np.mean([p["observed_kJ_mol"] for p in chosen]))})
    write("enthalpy_points.csv", points)
    write("enthalpy_summary.csv", summary)
    return {(r["model"], r["T_C"], r["subset"] == "all"): r for r in summary}


def compare_grid(models):
    grid, parity = [], []
    for t_c in (40.0, 60.0, 80.0, 120.0):
        states = {k: [m.solve(t_c + 273.15, feed(a)) for a in np.linspace(0.05, 0.55, 51)] for k, m in models.items()}
        for k, loading in enumerate(np.linspace(0.05, 0.55, 51)):
            entry = {"T_C": t_c, "loading": float(loading)}
            for identity in models:
                pressures = [s.fugacity_CO2_Pa / 1000 for s in states[identity]]
                entry |= {f"{identity}_kPa": pressures[k], f"{identity}_increasing": k == 0 or pressures[k] > pressures[k - 1]}
            grid.append(entry)
            if k % 5 == 0:
                six, nine = states[ZHANG][k], states[NINE][k]
                parity.append({
                    "T_C": t_c, "loading": float(loading), "six_species_kPa": six.fugacity_CO2_Pa / 1000, "nine_species_kPa": nine.fugacity_CO2_Pa / 1000,
                    "pressure_difference_percent": 100 * (six.fugacity_CO2_Pa / nine.fugacity_CO2_Pa - 1),
                    "max_mole_fraction_difference": max(abs(v - nine.true_mole_fractions[s]) for s, v in six.true_mole_fractions.items()),
                    "x_CO3--": nine.true_mole_fractions["CO3--"], "x_OH-": nine.true_mole_fractions["OH-"],
                })
    write("grid_monotonicity.csv", grid)
    write("nine_species_parity.csv", parity)
    return all(v for row in grid for k, v in row.items() if k.endswith("_increasing")), parity


def check_consistency(models):
    table = []
    for identity, model in models.items():
        euler, gibbs_duhem, asymmetry = [], [], []
        for t_c in (40, 60, 80, 120):
            for loading in (0.1, 0.2, 0.3, 0.4, 0.5):
                T = t_c + 273.15
                x = model.solve(T, feed(loading)).true_mole_fractions
                values, ln_gamma = np.array(list(x.values())), np.array(list(model.activity_coefficients(T, x).values()))
                n = ca.SX.sym("n", len(values))
                H = ca.Function("H", [n], [ca.jacobian(model._ln_gamma(T, n), n)])(values).full()
                euler.append(abs(values @ ln_gamma - model.excess_gibbs_rt(T, x)))
                gibbs_duhem.append(np.abs(values @ H).max())
                asymmetry.append(np.abs(H - H.T).max() / np.abs(H).max())
        table.append({"model": identity, "states": len(euler), "max_Euler_residual": max(euler),
                      "max_Gibbs_Duhem_residual": max(gibbs_duhem), "max_relative_asymmetry": max(asymmetry)})
    write("thermodynamic_consistency.csv", table)
    return {r["model"]: r for r in table}


def check_dissociation():
    """ln Ka of MEAH+ on the molality scale from the standard states, against Kim et al. (2011) Table 7."""
    par = nine_species_parameters()
    names = [s["name"] for s in par["species"]]
    Y = ca.DM.zeros(len(names))
    table = []
    for row in read(OBSERVATIONS / "reaction_constants/Kim_2011_MEA_dissociation_constants.csv"):
        T = float(row["temperature_K"])
        mu = dict(zip(names, core.standard_gibbs_rt(par, T).full().ravel()))
        infinite = float(core.ln_gamma_infinite_dilution(par, T, Y, names.index("MEA"), names.index("H2O")))
        ln_ka = -(mu["MEA"] + mu["H3O+"] - mu["MEAH+"] - mu["H2O"]) - infinite + np.log(1 / M_H2O)
        table.append({"T_K": T, "observed_ln_Ka": float(row["ln_Ka"]), "model_ln_Ka": ln_ka, "difference": ln_ka - float(row["ln_Ka"])})
    write("mea_dissociation.csv", table)
    return table


def check_henry_reference():
    """Effect of the printed water Henry coefficients and of the mixed-solvent rule at 40 C, 30 wt% MEA, loading 0.3."""
    T = 313.15
    printed, alternative = zhang_parameters(), zhang_parameters()
    # Yan and Chen (2010) coefficients as listed in Akula et al. (2023), Table D2
    alternative["henry_CO2"]["H2O"] = {"a": 100.65, "b": -6167.7, "c": -10.191, "d": -0.01}
    result = {}
    for key, par in (("printed", printed), ("alternative", alternative)):
        state = core.MeaEnrtlModel(par, key).solve(T, feed(0.3))
        henry = float(np.exp(float(core._ln_henry(par["henry_CO2"]["H2O"], T))))
        aqueous = state.true_mole_fractions["CO2"] * np.exp(state.ln_gamma["CO2"]) * henry
        result[key] = {"H": henry, "p": state.fugacity_CO2_Pa, "x": state.true_mole_fractions["CO2"], "ratio": state.fugacity_CO2_Pa / aqueous}
    return result


def benchmark(models, count=10_000):
    """30-90 C, 20-40 wt% MEA, loading 0.05-0.55, uniformly sampled with a fixed seed."""
    samples = np.random.default_rng(452).uniform([303.15, 0.20, 0.05], [363.15, 0.40, 0.55], (count, 3))
    table = []
    for identity, model in models.items():
        durations, iterations, residuals = [], [], []
        for T, w_mea, loading in samples:
            amounts = feed(loading, w_mea)
            start = time.perf_counter()
            try:
                state = model.solve(T, amounts)
            except mea_enrtl.ConvergenceError:
                continue
            durations.append(1000 * (time.perf_counter() - start))
            iterations.append(state.iterations)
            residuals.append(state.residual)
        table.append({"model": identity, "states": count, "converged": len(durations), "median_ms": float(np.median(durations)),
                      "p95_ms": float(np.quantile(durations, 0.95)), "max_ms": max(durations), "median_iterations": int(np.median(iterations)),
                      "max_iterations": max(iterations), "max_residual": max(residuals)})
    write("benchmark_10k.csv", table)
    return {r["model"]: r for r in table}


def main():
    RESULTS.mkdir(exist_ok=True)
    presets = {k: mea_enrtl.load(k) for k in (ZHANG, LOCAL)}
    models = presets | {NINE: core.MeaEnrtlModel(nine_species_parameters(), "nine-species comparison")}
    dugas_rows, dugas = compare_dugas(models)
    r = {
        "presets": presets,
        "consistency": check_consistency(models),
        "vle": compare_vle(models),
        "dugas": dugas,
        "dugas_errors": [row[f"{ZHANG}_error_percent"] for row in dugas_rows],
        "speciation": compare_speciation(models),
        "heat": compare_absorption_heat(models),
        "dissociation": check_dissociation(),
        "henry": check_henry_reference(),
        "benchmark": benchmark(presets),
    }
    r["monotonic"], r["parity"] = compare_grid(models)
    failures = [f"{k}: {b['converged']} of {b['states']} converged" for k, b in r["benchmark"].items() if b["converged"] != b["states"]]
    failures += [f"{k}: median {b['median_ms']:.2f} ms exceeds 1 ms" for k, b in r["benchmark"].items() if b["median_ms"] > 1]
    failures += [] if r["monotonic"] else ["p_CO2 does not increase with loading everywhere on the grid"]
    return r, failures


def table(header, rows):
    lines = [header, ["---"] * len(header), *rows]
    return "\n".join("| " + " | ".join(map(str, line)) + " |" for line in lines)


def write_report(r, failures):
    identities = (ZHANG, LOCAL, NINE)
    vle, heat, henry = r["vle"], r["heat"], r["henry"]
    vle_rows = [
        [s.replace("_", " "), vle[ZHANG, s]["n"], *[f"{vle[k, s]['MAPE_percent']:.0f} ({vle[k, s]['bias_percent']:+.0f})" for k in identities],
         vle[ZHANG, s]["role"] or "-", vle[LOCAL, s]["role"] or "-"]
        for s in [*VLE_SOURCES, "pooled"]
    ]
    dugas_rows = [["Dugas and Rochelle 2011 (7 m MEA, 40 and 60 °C)", r["dugas"][ZHANG]["n"],
                   *[f"{r['dugas'][k]['MAPE_percent']:.0f} ({r['dugas'][k]['bias_percent']:+.0f})" for k in identities], "not fitted", "not fitted"]]
    speciation_rows = [[s.replace("_", " "), r["speciation"][ZHANG, s]["n"], *[f"{r['speciation'][k, s]['MAE_mole_fraction']:.4f}" for k in identities], zhang_role, li_role]
                       for s, zhang_role, li_role in (("Bottinger_2007", "not fitted", "not fitted"), ("Jakobsen_2005", "fitted", "fitted"), ("Matin_2012", "not fitted", "fitted"))]
    heat_rows = [[f"{t:.0f}", a["n"], f"{a['MAE_kJ_mol']:.1f} ({a['bias_kJ_mol']:+.1f})", b["n"], f"{b['MAE_kJ_mol']:.1f} ({b['bias_kJ_mol']:+.1f})", f"{b['mean_observed_kJ_mol']:.0f}"]
                 for t in (40.0, 80.0, 120.0) for a, b in [(heat[ZHANG, t, True], heat[ZHANG, t, False])]]
    bench_rows = [[k, f"{b['converged']} of {b['states']}", f"{b['median_ms']:.2f}", f"{b['p95_ms']:.2f}", f"{b['max_ms']:.2f}", f"{b['median_iterations']} ({b['max_iterations']})"]
                  for k, b in r["benchmark"].items()]
    worst = max(r["parity"], key=lambda p: abs(p["pressure_difference_percent"]))
    worst_x = max(p["max_mole_fraction_difference"] for p in r["parity"])
    ka = max(abs(row["difference"]) for row in r["dissociation"])
    loaded = r["presets"][ZHANG].solve(313.15, feed(0.5))
    hot = [p for p in read(RESULTS / "enthalpy_points.csv") if p["model"] == ZHANG and p["T_C"] == "120"
           and float(p["loading_end"]) < 0.45 and p["first_point_omitted_by_source"] == "False"]
    gaps = [float(p["predicted_kJ_mol"]) - float(p["observed_kJ_mol"]) for p in hot]
    below, odd = sum(g < 0 for g in gaps), hot[int(np.argmax(np.abs(gaps)))]
    share = 100 * max(map(abs, gaps)) / sum(map(abs, gaps))
    total = sum(loaded.true_amounts.values())
    h_shift = 100 * (henry["alternative"]["x"] / henry["printed"]["x"] - 1)
    p_shift = 100 * (henry["alternative"]["p"] / henry["printed"]["p"] - 1)
    better = [s.replace("_", " ") for s in VLE_SOURCES if vle[ZHANG, s]["MAPE_percent"] < vle[LOCAL, s]["MAPE_percent"]]
    worse = [s.replace("_", " ") for s in VLE_SOURCES if s.replace("_", " ") not in better]
    checks = "All numerical checks passed." if not failures else "**Numerical checks that failed:** " + "; ".join(failures) + "."

    text = f"""# MEA eNRTL evaluator: comparison with measurements

`mea_enrtl` computes the liquid equilibrium of MEA-H2O-CO2 with two parameter sets. Both converge
from a cold start on all {r['benchmark'][ZHANG]['states']:,} sampled absorber states in about {max(b['median_ms'] for b in r['benchmark'].values()):.1f} ms each. Against {vle[ZHANG, 'pooled']['n']} CO2
pressure measurements from five sources, the mean absolute error is {vle[ZHANG, 'pooled']['MAPE_percent']:.0f} % for `{ZHANG}`
and {vle[LOCAL, 'pooled']['MAPE_percent']:.0f} % for `{LOCAL}`. {checks}

`validate.py` generates this page and the CSV files beside it. Run it from the repository root with
`uv run --project mea_enrtl python analyses/mea_enrtl_evaluator/validate.py`.

## Parameter sets

| | `{ZHANG}` | `{LOCAL}` |
|---|---|---|
| Origin | Zhang, Que and Chen (2011), reduced from nine to six true species | local fit of six reaction parameters |
| Equilibrium constants | standard-state Gibbs energies | fitted ln K, enthalpy and heat capacity change |
| Activity coefficients | exact derivatives of the excess Gibbs energy | permittivity, molar volume and ionic charge fractions held constant |
| CO2 reference | Henry constants in water and MEA, mixed-solvent rule | Henry constant in water |
| Gibbs-Duhem relation | satisfied to rounding error | not satisfied, residual up to {r['consistency'][LOCAL]['max_Gibbs_Duhem_residual']:.2f} |
| SHA-256 of the parameter file | `{r['presets'][ZHANG].fingerprint}` | `{r['presets'][LOCAL].fingerprint}` |

The Gibbs-Duhem residual is the largest component of the sum of x_i d(ln gamma_i)/dn_j for one mole of
true species, over 20 states at 40-120 °C and loading 0.1-0.5. Euler's relation, which equates the sum of
x_i ln gamma_i with the molar excess Gibbs energy, holds to rounding error for both sets. The local set
inherits its residual from the derivative convention under which its parameters were fitted.

## CO2 pressure

Mean absolute percentage error, with the mean signed error in parentheses. Scored rows have
0.1 < loading < 0.6 and temperature up to 125 °C. The model value is the CO2 fugacity and is compared
directly with the reported partial pressure; no gas-phase correction is applied.

{table(["Source", "n", "Zhang, six species", "Local", "Zhang, nine species", "Role in Zhang fit", "Role in local fit"], vle_rows + dugas_rows)}

Zhang is closer for {", ".join(better)}; the local set is closer for {", ".join(worse)} and for the six Dugas states.
Zhang is below {sum(e < 0 for e in r['dugas_errors'])} of the six Dugas pressures, by up to {abs(min(r['dugas_errors'])):.0f} % at 40 °C and loading 0.50. Most of the sources were used in one fit or the other, as the
last two columns show. Those rows measure how well each model correlates its data. Only the rows
marked "not fitted" test a prediction, and each is one laboratory's data set.

`vle_points.csv` holds every row, including those outside the scored range. `vle_summary.csv` adds the
error restricted to the declared domain of 20-120 °C, loading 0.05-0.60 and 15-40 wt% MEA.

CO2 pressure increases with loading at every step from 0.05 to 0.55 at 40, 60, 80 and 120 °C for all three
models (`grid_monotonicity.csv`).

## Liquid speciation

Mean absolute error in true mole fraction against NMR measurements. Böttinger reports MEA and MEAH+
as one sum.

{table(["Source", "Values", "Zhang, six species", "Local", "Zhang, nine species", "Role in Zhang fit", "Role in local fit"], speciation_rows)}

The errors of the three models are nearly equal, so these data do not distinguish them.

## Heat of absorption

The liquid enthalpy of the Zhang set is H = -R T² d/dT [sum n_i mu_i°/(RT) + nGex*/(RT)] at fixed true
amounts. The heat released between two successive loadings of a calorimeter run is the liquid enthalpy
change less that of the added ideal-gas CO2. This includes the reaction, dissolution and excess
contributions. Kim and Svendsen (2007) measured it at 30 wt% MEA, and Zhang used these data in the fit.
Values are mean absolute error in kJ/mol CO2, with the mean signed error in parentheses.

{table(["T, °C", "n", "All points", "n", "Loading < 0.45 *", "Mean measured *"], heat_rows)}

\\* Also leaves out the first points that the source excluded from its own integration.

Agreement is close at 40 and 80 °C below loading 0.45. Above that loading the measured heat falls steeply, and a
small shift in loading produces a large error. At 120 °C the model is below {below} of the {len(hot)} points in the restricted
set, and one reading of {float(odd['observed_kJ_mol']):.1f} kJ/mol at loading {float(odd['loading_end']):.2f} supplies {share:.0f} % of their total absolute error.
The local set is left out because its activity coefficients are not the derivatives of its excess Gibbs energy, so this
enthalpy expression does not describe it. `enthalpy_points.csv` lists each point.

## Six species compared with nine

The packaged Zhang set omits H3O+, OH- and CO3--. `nine_species_extension.json` restores them with the
published standard states. The largest change in CO2 pressure is {abs(worst['pressure_difference_percent']):.1f} %, at {worst['T_C']:.0f} °C and loading {worst['loading']:.2f}.
The largest change in any mole fraction is {worst_x:.4f}, which is the omitted carbonate. Both are small beside the errors above.
The nine-species standard states also give ln Ka of MEAH+ within {ka:.2f} of Kim et al. (2011) from 25 to 90 °C
(`mea_dissociation.csv`).

## Speed and convergence

States were sampled uniformly over 30-90 °C, 20-40 wt% MEA and loading 0.05-0.55. Each solve starts from the
feed alone and ends at a scaled residual of 1e-12 or less. Times are for one thread on the development workstation.

{table(["Parameter set", "Converged", "Median ms", "95th percentile ms", "Maximum ms", "Median (maximum) iterations"], bench_rows)}

## Use in MEA-Absorption-Column#92

```python
import mea_enrtl

model = mea_enrtl.load("{ZHANG}")  # compile once, at import or model setup
state = model.solve(T_liquid, {{"CO2": x_CO2, "MEA": x_MEA, "H2O": x_H2O}})  # apparent mole fractions

f_CO2 = state.fugacity_CO2_Pa   # Pa, for the CO2 driving force
a_H2O = state.activity_H2O      # multiply by the water saturation pressure
C_true = {{k: v * rho_mol_l for k, v in state.true_amounts.items()}}  # rho_mol_l in apparent mol/m3
```

Pin the wheel by SHA-256 and record `model.identity` and `model.fingerprint` with each column result.
`solve` needs positive amounts of all three components; a loading of 1e-6 works and zero raises `ValueError`.
Handle `ConvergenceError` explicitly. Check `state.in_validated_domain`, which flags an extrapolation but does not stop it.

**True concentrations.** `ABS_Column.py:194` computes `Cl_true` as the true mole fraction times the apparent
molar density. Reaction reduces the number of moles, so this overstates every true concentration. At 40 °C,
30 wt% MEA and loading 0.5, one apparent mole becomes {total:.3f} true moles and the overstatement is {100 * (1 / total - 1):.0f} %.
`state.true_amounts` is per apparent mole, so multiplying it by the apparent density gives the correct value.

## Limits

- These comparisons are with literature measurements of equilibrium. They do not test the column model, kinetics or mass transfer.
- The CO2 fugacity of the Zhang set uses the mixed-solvent Henry rule, as published, while its reactions use
  the aqueous reference state. The two are not identical: at 40 °C, 30 wt% MEA and loading 0.3 the published rule gives
  {henry['printed']['ratio']:.2f} times the fugacity implied by the aqueous reference state.
- Zhang and Chen (2011) print the last Henry coefficient for CO2 in water with two digits (-0.012). With the Yan and Chen (2010)
  coefficients listed by Akula et al. (2023), the free CO2 mole fraction rises by {h_shift:.0f} % and the CO2
  pressure by {p_shift:.1f} % at the same state. The free CO2 concentration is therefore the less certain output, and it enters any
  Henry constant the column derives as fugacity over concentration.
- The steam tables and PC-SAFT vapor corrections used by the authors are replaced by vapor-pressure correlations with a
  second virial coefficient. The reference pressure of 101325 Pa is not printed in the papers.
- The partial molar volume of CO2 in MEA extrapolates the Brelvi-O'Connell correlation beyond its density range.
- The local set keeps its 300 Å Born radius and zero ion-pair interaction parameters. These are fitted-model choices, not physical radii.
- The package gives no liquid density, viscosity, heat capacity or gas-phase properties (`model.unsupported`).
"""
    (RESULTS / "README.md").write_text(text, encoding="utf-8")


if __name__ == "__main__":
    results, failed = main()
    write_report(results, failed)
    if failed:
        sys.exit("\n".join(failed))

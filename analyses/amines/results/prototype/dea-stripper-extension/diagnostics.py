"""Retain isotherm sweeps and one-at-a-time pressure sensitivity checks."""
import argparse
from copy import deepcopy
import math

import numpy as np
from epcsaft import equilibrium as eq, regression as reg

from analyses.amines.dea import bubble
from analyses.amines.fit import fingerprint, save
from analyses.amines.wheel import verify
from study import BASE, CO2, DEA, FIT, HERE, MASS, REFERENCE, WATER, StudyRoute, arm_point, read_csv

ISOTHERMS = (
    ("Lawson", (310.93, 366.48, 394.26)),
    ("Lal", (313.15, 373.15)),
    ("SeoHong", (313.15, 333.15, 353.15)),
    ("Lee", (323.15, 348.15, 373.15)),
    ("KM 10%", (373.15, 413.15, 453.15, 478.15)),
    ("KM 20%", (373.15, 413.15, 453.15, 478.15)),
    ("KM 30%", (373.15, 413.15, 453.15, 478.15)),
)


def solve_bubble(spec, t, water, alpha, guess):
    problem = spec.problem("loaded-bubble", dict(T=t, water=water, alpha=alpha, P=guess))
    solution = eq.solve_equilibrium(spec.model, problem)
    data = dict(residual=solution.convergence.residual, message=solution.message,
                status=str(solution.solver_status), tolerance_met=solution.requested_tolerance_met)
    if solution.requested_tolerance_met:
        idx = list(spec.parameters.component_ids).index(CO2)
        x = dict(zip(spec.parameters.component_ids, solution.phase_mole_fractions(0), strict=True))
        data.update(P_Pa=solution.pressure, pCO2_Pa=solution.pressure*solution.phase_mole_fractions(1)[idx],
                    liquid_co2_partition={k: x[k] / (x[CO2]+x["carbamate-anion"]
                                          + x["bicarbonate-anion"]+x["carbonate-anion"])
                                          for k in (CO2, "carbamate-anion", "bicarbonate-anion", "carbonate-anion")})
    return data


def rows_of(spec):
    return spec.inputs["observations"]["fitted"] + spec.inputs["observations"]["comparisons"]


def curves(arm, route, spec, point):
    output = []
    for series, temperatures in ISOTHERMS:
        for t in temperatures:
            cohort = []
            for row in rows_of(spec):
                name = row["group"]
                if name == "KM":
                    name += f' {row["row"]["DEA_wt_percent"]}%'
                problem = spec.problems[row.get("problem", row.get("initial"))]
                if (name == series or (series == "Lawson" and name == "Lawson-394K")) and abs(t-problem.T) < .025:
                    if not row.get("data_flag"):
                        cohort.append(problem)
            assert cohort, (series, t)
            t = cohort[0].T
            stock = cohort[0].feed.values[WATER]
            assert all(abs(p.feed.values[WATER]-stock) < 1e-8 and p.T == t for p in cohort)
            loading = [p.feed.values[CO2] for p in cohort]
            guess = 1e5
            for alpha in np.linspace(min(loading), max(loading), 33):
                result = solve_bubble(spec, t, stock, alpha, guess)
                output.append(dict(series=series, T_K=t, DEA_mass_fraction=MASS[DEA]/(MASS[DEA]+MASS[WATER]*stock),
                                   loading=float(alpha), **result))
                guess = result.get("P_Pa", guess)
    save(HERE / f"{arm}-curves.json.gz", dict(wheel=verify(), fingerprint=fingerprint(point), rows=output))


def reactions(route):
    wanted = {"DEA-dissociation": 323.15, "carbamate-hydrolysis": 331.0}
    fitted = {law["name"]: law["correlation"] for law in BASE["reactions"]["aqueous"]}
    output = []
    # Oscarson et al. (1989), Table 3 and Eq. 7, reversed to DEA dissociation.
    gas_constant = 8.314462618
    anchor = 298.2
    b, c = -31111.0/gas_constant, 35.524/gas_constant
    def oscarson(t):
        return -8.88*math.log(10) + b*(1/t-1/anchor) + c*math.log(t/anchor)

    for name, ceiling in wanted.items():
        law = fitted[name]
        assert law["c"] == law["e"] == law["f"] == 0.0
        for t in (313.15, ceiling, 353.15, 373.15, 394.261111, 403.15, 413.15, 453.15, 478.15):
            ln_k = law["a"] + law["b"]/t + law["d"]*t
            delta = law["b"]*(1/t-1/ceiling) + law["d"]*(t-ceiling)
            output.append(dict(reaction=name, temperature_K=t, source_ceiling_K=ceiling, ln_K=ln_k,
                               K_over_K_at_ceiling=math.exp(delta),
                               standard_enthalpy_kJ_mol=8.314462618*(-law["b"]+law["d"]*t*t)/1000,
                               Aroua_source_inverse_ln_K=math.log(10)*(5.12-1781/t)
                               if name == "carbamate-hydrolysis" else None,
                               Oscarson_calorimetric_dissociation_ln_K=oscarson(t)
                               if name == "DEA-dissociation" else None))
    states = []
    template = route.bind(BASE)
    alternative = deepcopy(BASE)
    law = next(r["correlation"] for r in alternative["reactions"]["aqueous"]
               if r["name"] == "DEA-dissociation")
    law.update(a=oscarson(law["reference_temperature"])-b/law["reference_temperature"], b=b, c=c, d=0.0)
    oscarson_model = route.bind(alternative)
    for row in rows_of(template):
        if not (row["group"] == "Lal" and row["arguments"]["observed"] < 50
                or row["group"] == "SeoHong" and row["row"]["T_C"] == "80"):
            continue
        p = template.problems[row["problem"]]
        t = p.T
        alpha, stock = (p.feed.values[g] for g in (CO2, WATER))
        pressure = row["arguments"]["observed"]
        probes = {
            "base": solve_bubble(template, t, stock, alpha, pressure+1e5),
            "Oscarson_dissociation": solve_bubble(oscarson_model, t, stock, alpha, pressure+1e5),
        }
        for fraction in (.97, 1.03):
            probes[f"loading_x{fraction}"] = solve_bubble(template, t, stock, alpha*fraction, pressure+1e5)
        for name in wanted:
            for change in (-.1, .1):
                trial = deepcopy(BASE)
                law = next(reaction["correlation"] for reaction in trial["reactions"]["aqueous"]
                           if reaction["name"] == name)
                law["a"] += change
                spec = route.bind(trial)
                probes[f"{name}:delta_lnK={change}"] = solve_bubble(spec, t, stock, alpha, pressure+1e5)
        states.append(dict(identity=row["identity"], group=row["group"], T_K=t, loading=alpha,
                           observed_Pa=pressure, probes=probes))
    save(HERE / "reaction-audit.json", dict(
        wheel=verify(), laws=output, sensitivity=states,
        Oscarson_source=dict(doi="10.1016/0040-6031(89)87124-2", locator="Tables 3–4, Eq. 7, pp. 124–125",
                             calorimetry_interval_K=[299.9, 422.1], protonation_anchor_K=anchor),
    ))


def neutral_vle(arm, spec, point):
    results = []
    for filename, group in (
        ("Horstmann2002_Table1_pure_DEA.csv", "Horstmann pure"),
        ("Horstmann2002_Table4_water_DEA_365K.csv", "Horstmann binary"),
        ("Klepacova2011_Table4_pure_DEA.csv", "Klepacova pure"),
    ):
        for row in read_csv(REFERENCE / filename):
            item = bubble(spec.parameters, dict(x_water=0, **{k: v for k, v in row.items() if k != "x_water"})
                          if "x_water" not in row else row)
            prediction = reg.predict(spec.model, item)
            results.append(dict(identity=f'{group}:{row["source_row"]}', group=group, row=row,
                                T_K=float(row["T_K"]), unit="Pa", role="neutral VLE comparison",
                                observed=1000*float(row["P_kPa"]), value=prediction.value,
                                status=prediction.status.name, requested_tolerance_met=prediction.requested_tolerance_met,
                                message=prediction.message))
    save(HERE / f"{arm}-neutral-vle.json.gz", dict(wheel=verify(), fingerprint=fingerprint(point), rows=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=("D0", "D1", "D2"))
    args = parser.parse_args()
    route = StudyRoute(FIT["declaration"], reference_pressure_pa=FIT["reference_pressure_pa"])
    point = arm_point(args.arm)
    spec = route.bind(point)
    if args.arm == "D0":
        reactions(route)
    neutral_vle(args.arm, spec, point)
    curves(args.arm, route, spec, point)

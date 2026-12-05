"""Replay all pressure/property rows and screen finite MEA fluid stability."""

import argparse
from collections import Counter
from copy import copy
from itertools import product
import math

from analyses.amines.phase import native_search

from study import (
    CO2, HERE, LOADING, MEAH, REFERENCE, ROUTE, WATER, Physical, eq, feed, fit, low,
    model, parameter_values, point_for, pressure_input, read_csv, readiness, record_for, reg,
    verify, with_parameter_values, write_csv,
)

SALT = REFERENCE / "observations/ionic_activity/lee_lee_1998_mea_hcl_vapor_pressure.csv"
ARMS = ("P0", "PAS-prime", "S1", "S2")


def record_result(row, solve, predicted):
    row.update(status="Available" if solve.requested_tolerance_met else "ToleranceMiss",
               message=solve.message, residual=solve.convergence.residual, predicted=predicted)
    return row


def salt_pressure(point, water_mass):
    model = low.build_meahcl_model(point)
    for source in read_csv(SALT):
        m, t, p = (float(source[key]) for key in (
            "molality_mol_per_kg", "temperature_K", "vapor_pressure_kPa"))
        feed = {WATER: 1/water_mass}
        if m > 0:
            feed.update({MEAH: m, low.salt.CL: m})
        problem = eq.Problem(
            T=t, P=eq.Free(p*1000), feed=eq.Amounts(feed),
            phases=[eq.Phase("L", kind="liquid", support=list(feed), composition_guess=feed),
                    eq.Phase("V", kind="vapor", support=[WATER], amount=eq.Pinned(0.))],
            row_tolerance=1e-10,
        )
        row = dict(identity=source["record_id"], molality=m, T_K=t, observed=p)
        try:
            solution = eq.solve_equilibrium(model, problem)
            yield record_result(row, solution, solution.pressure/1000)
        except (RuntimeError, ValueError) as error:
            yield dict(row, status=type(error).__name__, message=str(error))


def pressure_rows(spec):
    fitted, inventory, templates = pressure_input(spec)
    template = next(iter(fitted.values()))
    assert len(inventory) == 441
    score = [r for r in read_csv(LOADING / "pressure.csv")
             if r["arm"] == "PAS-prime" and r["selected"] == "True"
             and r["scoring_loading"] == "GC first" and r["quantity"] == "CO2 partial pressure"]
    named = {}
    for row in score:
        dataset = row["group"]
        if dataset == "existing fitted":
            dataset = {"Hilliard2008": "Hilliard", "Jou1995": "Jou"}[row["source"]]
        if dataset == "Dugas":
            continue
        named[row["identity"]] = (dataset, float(row["loading_mol_CO2_per_mol_MEA"]))
    assert Counter(k for k, _ in named.values()) == {
        "Hilliard": 30, "Jou": 17, "absorber": 23, "stripper": 87}

    def result(row, dataset, loading_rule, native):
        pred = readiness.pressure_prediction(spec, template, templates, row, native)
        return dict(identity=row["identity"], source=row["source"], T_K=row["T_K"],
                    wt=row["MEA_mass_fraction"], alpha=row["loading"], cohort=dataset,
                    loading_rule=loading_rule, observed=row["observed"], predicted=pred.get("value"),
                    status=pred["status"], residual=(pred.get("convergence") or {}).get("residual"),
                    message=pred.get("message", ""), tolerance_met=pred.get("requested_tolerance_met", False))

    for row in inventory.values():
        identity = row["identity"]
        canonical = result(row, "All VLE", "canonical", fitted.get(identity))
        yield canonical
        if row["source"].startswith("Dugas"):
            yield dict(canonical, cohort="Dugas")
        if identity in named:
            group, alpha = named.pop(identity)
            if math.isclose(row["loading"], alpha, abs_tol=1e-12):
                yield dict(canonical, cohort=group, loading_rule="GC first")
            else:
                yield result(dict(row, loading=alpha,
                                  coordinates=dict(row["coordinates"], CO2_loading=alpha)),
                             group, "GC first", None)
    assert not named, named


def assess(arm):
    point = point_for(arm)
    spec = ROUTE.bind(point)
    physical = Physical(spec, point)
    pressure = list(pressure_rows(spec))
    assert Counter(r["cohort"] for r in pressure) == {
        "All VLE": 441, "Hilliard": 30, "Jou": 17, "absorber": 23, "stripper": 87, "Dugas": 12}
    write_csv(f"{arm}-pressure.csv", pressure)
    write_csv(f"{arm}-physical.csv", physical.rows(spec.model))
    salts = list(salt_pressure(point, physical.masses[WATER]))
    assert len(salts) == 110 and sum(r["molality"] > 0 for r in salts) == 105
    write_csv(f"{arm}-salt.csv", salts)
    fixed = []
    for t, a in product((303.15, 313.15, 323.15), (.15, .30, .45, .60, .75, .90, 1.05)):
        md = dict(dataset="fixed P", identity=f"{t}/{a}", T_K=t, wt=.30, alpha=a, P_Pa=1e6)
        bubble = low.make_bubble_problem(physical.template, t, feed(physical.masses, .30, a), 1e6)
        fixed.append((md, low.make_liquid_problem(bubble, 1e6)))
    physical.wong = fixed
    write_csv(f"{arm}-fixed-pressure-Henry.csv", physical.rows(spec.model, n2o=False))
    print(arm, Counter((p["cohort"], p["status"]) for p in pressure), flush=True)


def phase(arm):
    point = point_for(arm)
    spec = ROUTE.bind(point)
    rows = []
    for w, t, a in product((.25, .30, .35), (303.15, 313.15, 333.15, 353.15, 373.15, 393.15),
                           (.05, .15, .25, .35, .45, .50, .60)):
        screen = native_search(ROUTE, spec, dict(key=f"{w}/{t}/{a}", wt=w, T=t, a=a, c=1.05),
                               conditions=True)
        rows.append(dict(wt=w, T_K=t, alpha=a, **screen))
    fit.save(HERE / f"{arm}-tpd.json.gz", dict(wheel=verify(), fingerprint=fit.fingerprint(point), rows=rows))
    print(arm, Counter(r["search"]["status"] for r in rows), flush=True)


def diagnose_pressure(arm):
    """Follow the accepted P0 bubble branch toward the endpoint at failed states."""
    endpoint = point_for(arm)
    base = point_for("P0")
    before, after = map(parameter_values, (base["parameters"], endpoint["parameters"]))
    spec = ROUTE.bind(base)
    fitted, inventory, templates = pressure_input(spec)
    failed = [r for r in read_csv(HERE / f"{arm}-pressure.csv")
              if r["cohort"] == "All VLE" and r["status"] not in ("Available", "OutsideDeclaredDomain")]
    rows = []
    for row in failed:
        source = inventory[row["identity"]]
        record = record_for(spec, source, next(iter(fitted.values())), templates, source["loading"])
        problem = spec.problems[record["problem"]]
        seed = None
        for fraction in (i/20 for i in range(21)):
            mapping = with_parameter_values(endpoint["parameters"], {
                k: before.get(k, 0.) + fraction*(v-before.get(k, 0.))
                for k, v in after.items() if v != before.get(k, 0.)
            })
            mdl = model(mapping, spec.thermal)
            result = eq.solve_equilibrium(mdl, problem, start=seed)
            metadata = dict(identity=row["identity"], fraction=fraction, T_K=problem.T,
                            alpha=source["loading"], P_Pa=result.pressure,
                            packing=list(result.packing_fractions))
            rows.append(record_result(metadata, result, None))
            if not result.requested_tolerance_met:
                break
            if len(result.packing_fractions) != len(problem.phases):
                metadata["status"] = "PhaseBranchUnavailable"
                break
            seeded = copy(problem)
            seeded.phases = [copy(phase) for phase in problem.phases]
            seeded.P = eq.Free(result.pressure)
            for i, phase in enumerate(seeded.phases):
                phase.composition_guess = result.phase_mole_fractions(i)
                phase.packing_guess = result.packing_fractions[i]
            observation = reg.observation(mdl.parameters, "partial_pressure", seeded,
                                          observed=source["observed"], form="log_ratio",
                                          phase=seeded.phases[1].name, species=[CO2])
            pred = reg.predict(mdl, observation)
            metadata.update(branch_status=pred.status.name, branch_message=pred.message, predicted=pred.value)
            seed = result
    if rows:
        write_csv(f"{arm}-pressure-continuation.csv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("assess", "phase", "diagnose"))
    cli.add_argument("arm", choices=ARMS)
    args = cli.parse_args()
    {"assess": assess, "phase": phase, "diagnose": diagnose_pressure}[args.stage](args.arm)

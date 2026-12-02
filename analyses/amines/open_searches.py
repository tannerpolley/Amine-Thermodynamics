"""Repeat the three open searches of #424 on the locked wheel.

AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python -m analyses.amines.open_searches [output folder]
"""

from pathlib import Path
import sys

from epcsaft import equilibrium as eq
import numpy as np
from scipy.optimize import brentq

from . import amp, fit, mdea, phase
from .phase_completion import trial_bank
from .records import RESULTS, read
from .transfer_control import LIQUIDS, OPEN, confirm_pressure, recover_amp_confirmations
from .wheel import engine_commit, verify

MOVE = RESULTS / "move"
AMP_KEYS = ("hartono-2021:0:problem", "hartono-2021:1:problem")
MDEA_KEY = "comparison:113:problem"


NAME = "open-searches-38fba6d4.json.gz"


def provenance(point):
    return dict(wheel=verify(), engine_commit=engine_commit(), endpoint_fingerprint=fit.fingerprint(point))


def three_phases(route, spec, key, control):
    """Close L1+L2+V at the observed pressure from the L1+L2 pair.

    The pair lies below the L+V parent in Gibbs energy and has a vapor descent, but the solve with three free amounts
    loses a phase. With n mol of vapor withdrawn, the two liquids left have a bubble pressure. The n at which it equals
    the observed pressure, with the vapor in the composition of its own incipient phase, is the three-phase state.
    """
    parent = control["result"]["liquid_vapor"]
    problem = phase.stability_row(route, spec, dict(key=key, problem=key), 1.).problem
    fixed, variable = type(problem.pressure).fixed, type(problem.pressure).variable
    P, feed = control["pressure_Pa"], list(problem.feed.values)
    problem.pressure = fixed(P)
    template, pair_solution = problem.phases[0], []
    support = [spec.parameters.component_ids.index(c) for c in route.config["vapor_species"]]
    seed = control["seed"]["pair"]
    liquids = list(zip(seed["phases"], seed["packings"], strict=True))
    gas = parent["phases"][1]["x"], parent["packings"][1]
    pair = phase.coexistence(spec, problem, (parent["Gibbs_over_RT_mol"], parent["error"]), liquids,
                             inspect=lambda *solution: pair_solution.append(solution))
    out = dict(pair=pair, bubble=[], outcome=OPEN)
    if not pair["confirmed"]:
        return out
    out["pair_vapor_search"] = search(pair_solution[0], template, "Vapor", support)

    def declared(pinned):
        return [*(phase.assemblage_phase(template, name, "Liquid", template.support, guess)
                  for name, guess in zip(("L1", "L2"), liquids, strict=True)),
                phase.assemblage_phase(template, "V", "Vapor", support, gas, pinned=pinned)]

    seeds = {0.: (liquids, gas)}

    def bubble(n):
        """Solve the two liquids left by n mol of vapor against an incipient vapor of the withdrawn composition."""
        nonlocal liquids, gas
        liquids, gas = seeds[min(seeds, key=lambda known: abs(known-n))]
        for _ in range(20):
            problem.phases, problem.pressure = [template], fixed(P)
            problem.feed.values = [total - n*y for total, y in zip(feed, gas[0], strict=True)]
            split = phase.coexistence(spec, problem, None, liquids)
            if not split.get("distinct"):
                break
            liquids = list(zip(split["phases"], split["packings"], strict=True))
            problem.phases, problem.pressure = declared(True), variable(P)
            solved = eq.solve_equilibrium(spec.model, problem)
            if not solved.requested_tolerance_met or len(solved.amounts) != 3:
                break
            withdrawn, gas = gas[0], (solved.phase_mole_fractions(2), solved.packing_fractions[2])
            change = max(abs(new-old) for new, old in zip(gas[0], withdrawn, strict=True))
            if change < 1e-12:
                out["bubble"].append(dict(vapor_mol=n, pressure_Pa=solved.pressure,
                                          max_abs_residual=max(map(abs, solved.residuals))))
                seeds[n] = (list(zip(map(solved.phase_mole_fractions, range(2)), solved.packing_fractions[:2], strict=True)),
                            gas)
                return solved
        return None

    below = above = None
    for n in np.arange(0., sum(feed), .5).tolist():
        if solved := bubble(n):
            if solved.pressure < P:
                below = n
                break
            above = n
    if below is None or above is None:
        return out
    n = brentq(lambda n: bubble(n).pressure - P, above, below, xtol=1e-9)
    solved = bubble(n)
    compiled = eq.compile_problem(spec.model, problem)
    present = phase.jsonable(eq.stability_test(compiled, solved).present_phases)
    problem.feed.values = feed
    amounts = [*solved.amounts[:2], n]
    formulas = [spec.spec["element_formulas"][c] for c in spec.parameters.component_ids]
    phases = [phase.phase(spec.model, solved.temperature, P, amount, rho, solved.phase_mole_fractions(i), formulas)
              for i, (amount, rho) in enumerate(zip(amounts, solved.molar_densities, strict=True))]
    roots = [phase.pressure_roots(spec.model, solved.temperature, P, p["x"], p["density_mol_m3"]) for p in phases]
    state = out["state"] = dict(
        support="L1+L2+V", pressure_Pa=solved.pressure, amounts_mol=amounts, residuals=list(solved.residuals),
        phases=phases, balances=phase.balances(feed, phases, formulas), roots=roots,
        Gibbs_over_RT_mol=sum(amount*q["g_over_rt"] for amount, q in zip(amounts, present, strict=True)),
        error=sum(amount*q[term] for amount, q in zip(amounts, present, strict=True) for term in phase.ERROR_TERMS))
    state["physical_checks_pass"] = phase.phase_closure(state, P, problem.row_tolerance)
    state["root_checks_pass"] = all(
        any(r["returned"] == side for r in phase.matched(found, problem.row_tolerance))
        for side, found in zip(("liquid", "liquid", "vapor"), roots, strict=True))
    state["qualified"] = state["physical_checks_pass"] and state["root_checks_pass"] and min(amounts) > 0
    phase.qualify_third_liquid(state, parent["Gibbs_over_RT_mol"], parent["error"])
    state["Gibbs_decrease_from_pair_over_RT_mol"] = pair["split_Gibbs_over_RT_mol"] - state["Gibbs_over_RT_mol"]
    if state["qualified"]:
        out["outcome"] = LIQUIDS
    problem.phases, problem.pressure = [template], fixed(P)
    start = eq.EquilibriumStart(amounts=amounts, packing_fractions=list(solved.packing_fractions), compositions=[
        [p["x"][i] for i in q.support] for p, q in zip(phases, declared(False), strict=True)])
    out["free_amount_solve"] = phase.amp_assemblage(spec, problem, "L1+L2+V", declared(False), start=start)
    return out


def search(solution, template, kind, support):
    options = eq.StabilityOptions()
    options.trials = [phase.assemblage_phase(template, "trial", kind, support)]
    options.plane_value_errors = True
    report = eq.stability_test(*solution, options)
    return dict(completed=report.completed, no_descent=report.no_descent_in_trial_set, message=report.message,
                trials=phase.trials(report))


def amp_searches():
    record = recover_amp_confirmations("full-release", keys=AMP_KEYS)
    design = fit.transfer_fit_set("amp", "full-release", amp.FIT_SETS["reported"])
    point, _ = fit.retained_endpoint(design)
    route = fit.route_for(design)
    spec = route.bind(point)
    reported = amp.FIT_SETS["reported"]
    reported_point, _ = fit.retained_endpoint(reported)
    reported_route = fit.route_for(reported)
    reported_spec = reported_route.bind(reported_point)
    states = {s["key"]: s for s in phase.states(reported_route, reported_spec)}
    bank = phase.SuppliedTrials(reported_spec, trial_bank("amp", reported_route, "supplied"))
    population = read(design["retained"].parent / "phase/state-comparison.json.gz")["reported"]
    outcomes = {}
    for key in AMP_KEYS:
        row = record["rows"][key]
        row["reported"] = confirm_pressure(reported_route, reported_point, reported_spec, bank, states[key],
                                           population[key], {})
        row["three_phases"] = three_phases(route, spec, key, row["control"])
        outcomes[key] = dict(reported=dict(outcome=row["reported"]["outcome"], mode=row["reported"]["mode"]),
                             control=dict(outcome=row["three_phases"]["outcome"], mode=row["control"]["mode"]))
    return dict(record, outcomes=outcomes, **provenance(point))


def saturation(spec, problem, start, kind):
    """Solve the saturation pressure with the incipient CO2-rich phase declared on one density side."""
    native = problem._native(spec.parameters)
    phases = native.phases
    for index, p in enumerate(phases):
        x = start.phase_mole_fractions(index)
        p.composition_guess, p.packing_guess = [x[i] for i in p.support], start.packing_fractions[index]
    phases[1].kind = getattr(type(phases[1].kind), kind)
    native.phases, native.pressure = phases, type(native.pressure).variable(start.pressure)
    solved = eq.solve_equilibrium(spec.model, native)
    out = dict(incipient_kind=kind, start_pressure_Pa=start.pressure, message=solved.message,
               requested_tolerance_met=solved.requested_tolerance_met, pressure_Pa=solved.pressure,
               residuals=list(solved.residuals), closed=False)
    if solved.requested_tolerance_met and solved.pressure is not None:
        checks = phase.physical(spec, native, solved)
        incipient = checks["phases"][1]
        roots = phase.pressure_roots(spec.model, solved.temperature, solved.pressure, incipient["x"],
                                     incipient["density_mol_m3"])
        out.update(checks, amounts_mol=list(solved.amounts), incipient_roots=roots, closed=checks["physical_checks_pass"])
    return out


def mdea_search():
    reported = mdea.FIT_SETS["reported"]
    design = fit.transfer_fit_set("mdea", "intercept-release", reported)
    folder = design["retained"].parent
    point, _ = fit.retained_endpoint(design)
    reported_point, _ = fit.retained_endpoint(reported)
    points = dict(reported=reported_point, near_equal=read(folder / "fit/LHS-46-displaced.json.gz")["endpoint"])
    route = fit.route_for(design)
    spec = route.bind(point)
    population = read(folder / "phase/state-comparison.json.gz")
    observation = next(r for r in spec.inputs["observations"]["comparisons"] if r["identity"] == "comparison:113")
    out = dict(provenance(point), key=MDEA_KEY, alias="comparison:113:0:phase",
               cold=spec.prediction(observation), starts={}, searches={})
    for label, start_point in points.items():
        source = route.bind(start_point)
        solved = eq.solve_equilibrium(source.model, source.problems[MDEA_KEY])
        out["starts"][label] = [saturation(spec, spec.problems[MDEA_KEY], solved, kind) for kind in ("Vapor", "Liquid")]
    closed = [row for rows in out["starts"].values() for row in rows if row["closed"]]
    if not closed:
        return dict(out, outcomes={})
    saturation_Pa = dict(control=closed[0]["pressure_Pa"], reported=population["reported"][MDEA_KEY]["bubble_Pa"])
    for side, endpoint in (("reported", reported_point), ("control", point)):
        bound = route.bind(endpoint)
        state = next(s for s in phase.states(route, bound) if s["key"] == MDEA_KEY)
        bank = phase.SuppliedTrials(bound, trial_bank("mdea", route, "declared"))
        bubble = saturation_Pa[side]
        row = dict(population[side][MDEA_KEY], bubble_Pa=bubble)
        out["searches"][side] = dict(
            saturation_Pa=bubble,
            above_saturation=phase.fixed_control(route, bound, state, 1.05*bubble, None, bank=bank, bubble_pressure=bubble),
            observed=confirm_pressure(route, endpoint, bound, bank, state, row, {}))
    settled = {side: dict(outcome=row["observed"]["outcome"], mode=row["observed"]["mode"])
               for side, row in out["searches"].items()}
    return dict(out, outcomes={MDEA_KEY: settled, out["alias"]: settled},
                predictions={"comparison:113": dict(value=closed[0]["pressure_Pa"], message=closed[0]["message"])})


def main():
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else MOVE
    fit.save(target / "mdea/intercept-release/phase" / NAME, mdea_search())
    fit.save(target / "amp/full-release/phase" / NAME, amp_searches())


if __name__ == "__main__":
    main()

"""Follow the native Jou bubble branch and test its dense-fluid alternative."""

import argparse
import csv
import gzip
import importlib
import json
import math
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from functools import cache
from hashlib import sha256
from pathlib import Path

import numpy as np

from analyses.amines import phase
from analyses.amines.wheel import engine_commit, verify

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SALTING = ROOT / "analyses/amines/results/prototype/epcsaft-salting-out-co2-ion"
study = importlib.import_module(f"analyses.amines.results.prototype.{SALTING.name}.study")
eq = study.eq
ARMS = ("S1", "S2")
TOL = 1e-10


def finite(value):
    return value if value is not None and math.isfinite(value) else None


def state(result):
    return dict(
        success=result.success, tolerance_met=result.requested_tolerance_met,
        message=result.message, residual=finite(result.convergence.residual),
        pressure_pa=result.pressure, density_mol_m3=list(result.molar_densities),
        packing=list(result.packing_fractions), amounts_mol=list(result.amounts),
        composition=[list(result.phase_mole_fractions(i)) for i in range(len(result.amounts))],
    )


def with_co2(problem, feed_co2):
    other = copy(problem)
    other.feed = eq.Amounts(dict(problem.feed.values, **{study.CO2: feed_co2}))
    return other


def bubble_at_temperature(problem, model):
    # Native continuation tests whether the dilute-connected high-temperature
    # root can be cooled into the target, using identical chemistry and feed.
    anchor = copy(problem)
    anchor.T = 333.15
    anchor.P = eq.Free(14e6)
    initial = eq.solve_equilibrium(model, anchor)
    evidence = {"anchor_K": anchor.T, "anchor": state(initial), "steps": []}
    if not initial.success:
        return evidence, None
    destination = copy(problem)
    destination.P = anchor.P
    path = eq.continue_equilibrium(
        model, anchor, destination,
        eq.Continuation(initial_step=0.025, minimum_step=2.5e-4,
                        max_steps=80, max_retries_per_step=8),
        start_result=initial,
    )
    evidence.update(
        success=path.success, stop=path.stop.name, cause_stop=getattr(path.cause_stop, "name", None),
        message=path.message, attempted_fraction=path.attempted_path,
        steps=[dict(T_K=anchor.T + f*(problem.T-anchor.T), **state(result))
               for f, result in zip(path.path_values, path.states, strict=True)],
        last_attempt=state(path.last_result) if path.last_result is not None else None,
    )
    if path.success:
        return evidence, path.states[-1]
    # Native temperature charts can decline this reactive declaration. Walk
    # the same path with adjacent native solves, retaining the first refusal.
    current = initial
    evidence["adjacent_steps"] = []
    for temperature in (*np.arange(332.15, problem.T, -1.0), problem.T):
        step = copy(problem)
        step.T, step.P = float(temperature), eq.Free(current.pressure)
        trial = eq.solve_equilibrium(model, step, start=current)
        evidence["adjacent_steps"].append(dict(T_K=step.T, **state(trial)))
        if not trial.success or len(trial.amounts) != 2:
            return evidence, None
        current = trial
    return evidence, current


def with_phase_seeds(problem, model, liquid, vapor_x, vapor_packing, pressure, *, kind):
    seeded = copy(problem)
    seeded.P = eq.Free(pressure)
    seeded.phases = [copy(p) for p in problem.phases]
    if liquid.amounts:
        seeded.phases[0].composition_guess = liquid.phase_mole_fractions(0)
        seeded.phases[0].packing_guess = liquid.packing_fractions[0]
    seeded.phases[1].composition_guess = {k: vapor_x[k] for k in seeded.phases[1].support}
    seeded.phases[1].packing_guess = vapor_packing
    seeded.phases[1].kind = kind
    return eq.solve_equilibrium(model, seeded)


def loading_path(problem, model):
    # Vary only declared feed CO2. Other analytical/micromolar feed amounts
    # remain exactly those of the original observation.
    target = problem.feed.values[study.CO2]
    attempts = []
    start = None
    steps = (0.90, 1.0, 1.05, 1.075, 1.085, 1.095, 1.105, 1.12, 1.145, 1.17, 1.20)
    starts = []
    searches = []
    end = None
    for feed in (*(n for n in steps if n < target), target):
        step = with_co2(problem, float(feed))
        if start is None:
            step.P = eq.Free(3e6)
        candidate = eq.solve_equilibrium(model, step, start=start)
        attempts.append(dict(feed_co2_mol=float(feed), **state(candidate)))
        if not candidate.success or len(candidate.amounts) != 2:
            if start is None:
                raise ValueError("Loading continuation failed to admit the lean anchor")
            # A step can miss the Newton basin before the path reaches a
            # boundary. Let the native loading-bracket solver recover or
            # classify this failed step from an admitted nearby result.
            for seed in list(reversed(starts[-3:])):
                candidate = eq.solve_equilibrium(
                    model, step, start=seed, work_limit=20_000, branch_end_work_limit=50_000,
                )
                searches.append(dict(feed_co2_mol=float(feed), anchor=state(seed), target=state(candidate)))
                end = candidate.branch_end
                if end is not None or candidate.success:
                    break
            if not candidate.success or len(candidate.amounts) != 2:
                break
            attempts.append(dict(feed_co2_mol=float(feed), **state(candidate)))
        start = candidate
        starts.append(candidate)
        if feed == target:
            return attempts, None, start, start
    evidence = dict(target_attempt=state(candidate), boundary=None, branch_end_searches=searches)
    if end is not None:
        bracket = list(end.feed_bracket_mol)
        evidence["boundary"] = dict(
            condition=end.condition.name, pressure_pa=end.limiting_pressure_pa,
            feed_bracket_co2_mol=bracket, limiting_feed_mol=list(end.limiting_feed_mol),
        )
        # Verify the phase pair immediately below the boundary. The end record
        # itself deliberately does not publish an admitted physical state.
        below = with_co2(problem, min(bracket) - 2e-5)
        nearby = eq.solve_equilibrium(model, below, start=start)
        evidence["below_boundary"] = dict(feed_co2_mol=below.feed.values[study.CO2], **state(nearby))
        if nearby.success and len(nearby.amounts) == 2:
            start = nearby
    return attempts, evidence, start, None


def stability(model, problem, result, bubble):
    trial = copy(problem)
    trial.phases = [
        eq.Phase("trial-liquid", kind="liquid", support=bubble.phases[0].support),
        eq.Phase("trial-vapor", kind="vapor", support=bubble.phases[1].support),
    ]
    options = eq.StabilityOptions()
    options.trials = trial._native(model).phases
    compiled = eq.compile_problem(model, problem)
    report = eq.stability_test(compiled, result, options)
    records = []
    for native in report.trials:
        q = native.quantities
        records.append(dict(
            phase=native.phase.kind.name, seed=native.seed, evidence=native.evidence,
            descent=native.resolved_descent, tpd_rt=finite(q.get("tpd_over_rt")),
            branch_side=q.get("density_side"), rho_mol_m3=finite(q.get("molar_density_mol_m3")),
            composition=list(native.composition), message=native.message,
        ))
    return dict(completed=report.completed, message=report.message, trials=records), compiled, report


def connect(model, problem, result):
    trace, connected = phase.dilute_vapor_connection(
        model, problem.T, result.phase_mole_fractions(1), result.molar_densities[1],
    )
    minimum = min((v for v in trace["dP_drho"] if v is not None), default=None)
    return dict(connected=connected, minimum_dP_drho=finite(minimum), trace=trace)


def fixed_pressure(spec, bubble, pressure, start):
    model = spec.model
    liquid = study.low.make_liquid_problem(bubble, pressure, start)
    parent = eq.solve_equilibrium(model, liquid)
    out = dict(pressure_pa=pressure, parent=state(parent), attempts=[])
    if not parent.success:
        return out, parent, None
    out["tpd"], compiled, report = stability(model, liquid, parent, bubble)
    witnesses = [t for t in report.trials if t.resolved_descent and t.split_coordinates]
    if not witnesses:
        return out, parent, None
    witness = min(witnesses, key=lambda t: t.quantities["tpd_over_rt"])
    out["witness_tpd_rt"] = witness.quantities["tpd_over_rt"]
    parent_g, parent_err = phase.gibbs(compiled, parent, report)
    x = dict(zip(model.component_ids, witness.composition, strict=True))
    packing = math.exp(witness.split_coordinates[-1])
    for branch, support in (("vapor", bubble.phases[1].support), ("liquid", bubble.phases[0].support)):
        flash = copy(liquid)
        bulk = copy(liquid.phases[0])
        bulk.composition_guess = parent.phase_mole_fractions(0)
        bulk.packing_guess = parent.packing_fractions[0]
        second = eq.Phase("co2-rich", kind=branch, support=support,
                          composition_guess={k: x[k] for k in support}, packing_guess=packing)
        flash.phases = [bulk, second]
        try:
            split = eq.solve_equilibrium(model, flash)
            record = dict(declaration=branch, **state(split))
            out["attempts"].append(record)
            if not split.success or len(split.amounts) != 2 or min(split.amounts) <= 0:
                continue
            record["vapor_connection"] = connect(model, flash, split)
            record["tpd"], compiled, split_report = stability(model, flash, split, bubble)
            split_g, split_err = phase.gibbs(compiled, split, split_report)
            record.update(
                delta_g_rt_mol=parent_g-split_g, delta_g_uncertainty_rt_mol=parent_err+split_err,
                closure=phase.physical(spec, flash, split)["physical_checks_pass"],
                distinct=phase.distinct_phases(record["composition"], record["density_mol_m3"]),
            )
        except (RuntimeError, ValueError) as error:
            out["attempts"].append(dict(declaration=branch, error=str(error)))
    return out, parent, (x, packing)


def qualified_bubble(spec, problem, candidate):
    if candidate is None or not candidate.success or len(candidate.amounts) != 2:
        return None
    record = state(candidate)
    record["vapor_connection"] = connect(spec.model, problem, candidate)
    record["closure"] = phase.physical(spec, problem, candidate)["physical_checks_pass"]
    if (record["residual"] is None or record["residual"] > TOL or not record["closure"]
            or not record["vapor_connection"]["connected"]
            or candidate.molar_densities[0] <= candidate.molar_densities[1] * (1 + phase.COINCIDENCE)
            or not phase.distinct_phases(record["composition"], record["density_mol_m3"])
            or candidate.amounts[0] <= 0 or candidate.amounts[1] != 0):
        return record
    # Check both neutral-vapor and all-species liquid directions at the exact
    # candidate pressure using the incumbent reactive liquid.
    liquid = study.low.make_liquid_problem(problem, candidate.pressure, candidate)
    parent = eq.solve_equilibrium(spec.model, liquid)
    record["tpd_parent"] = state(parent)
    if parent.success:
        record["tpd"] = stability(spec.model, liquid, parent, problem)[0]
        trials = record["tpd"]["trials"]
        record["accepted"] = record["tpd"]["completed"] and not any(
            t["descent"] or t["evidence"] in {"unresolved", "indeterminate",
                                             "negative_plane_without_positive_donor"} for t in trials
        )
    return record


@cache
def arm_inputs(arm):
    spec = study.ROUTE.bind(study.point_for(arm))
    fit_rows, inventory, templates = study.pressure_input(spec)
    histories = defaultdict(list)
    for row in study.read_csv(SALTING / f"{arm}-pressure-continuation.csv"):
        histories[row["identity"]].append(row)
    return spec, next(iter(fit_rows.values())), inventory, templates, histories


def diagnose(case):
    arm, retained = case
    spec, template, inventory, templates, histories = arm_inputs(arm)
    identity = retained["identity"]
    source = inventory[identity]
    study.record_for(spec, source, template, templates, source["loading"])
    problem = spec.problems[identity]
    model = spec.model
    loading, end, anchor, candidate = loading_path(problem, model)
    warm, warm_candidate = bubble_at_temperature(problem, model)
    history = histories[identity]
    stall_pa = next(float(r["P_Pa"]) for r in reversed(history) if r["P_Pa"])
    boundary = end and end["boundary"]
    limit_pa = boundary["pressure_pa"] if boundary else stall_pa
    # Probe the retained stall, the current branch end, and the corresponding
    # experimental cell-pressure scale, with a lower-pressure vapor control.
    pressures = sorted({5e6, stall_pa, 0.98*limit_pa, 1.02*limit_pa,
                        7e6 if problem.T < 300 else 12e6, round(source["observed"], -6)})
    flashes, guesses = [], []
    for pressure in pressures:
        flash, parent, witness = fixed_pressure(spec, problem, pressure, anchor)
        flashes.append(flash)
        if witness is not None and witness[1] >= 0.1 and pressure >= 0.98*limit_pa:
            guesses.append((pressure, parent, witness[0], witness[1]))
    # Two dense initializations from native fixed-P TPD and one nearly pure
    # dense CO2 start if the pressure probe returned no such liquid trial.
    if not guesses:
        x = {study.CO2: 0.999, study.WATER: 0.00099, study.MEA: 0.00001}
        _, parent, _ = fixed_pressure(spec, problem, limit_pa, anchor)
        guesses.append((limit_pa, parent, x, 0.24))
    dense = []
    candidates = [qualified_bubble(spec, problem, item) for item in (candidate, warm_candidate)]
    for pressure, parent, x, packing in sorted(guesses, key=lambda v: abs(v[0]-limit_pa))[:2]:
        seeded = with_phase_seeds(problem, model, parent, x, packing, pressure, kind="vapor")
        condensed = with_phase_seeds(problem, model, parent, x, packing, pressure, kind="liquid")
        dense_record = dict(seed_pressure_pa=pressure, seed_packing=packing,
                            vapor_declaration=state(seeded), liquid_declaration=state(condensed))
        if condensed.success and len(condensed.amounts) == 2:
            dense_record["liquid_declaration"]["vapor_connection"] = connect(model, problem, condensed)
        dense.append(dense_record)
        candidates.append(qualified_bubble(spec, problem, seeded))
    accepted = next((r for r in candidates if r and r.get("accepted")), None)
    near_problem = with_co2(problem, (end["below_boundary"]["feed_co2_mol"]
                            if end and end.get("below_boundary", {}).get("success")
                            else next(r["feed_co2_mol"] for r in reversed(loading) if r["success"])))
    near = dict(feed_co2_mol=near_problem.feed.values[study.CO2], **state(anchor),
                vapor_connection=connect(model, near_problem, anchor))
    dense_splits = [
        (flash, r) for flash in flashes for r in flash["attempts"]
        if r.get("closure") and r.get("distinct") and not r["vapor_connection"]["connected"]
        and r["delta_g_rt_mol"] > r["delta_g_uncertainty_rt_mol"]
    ]
    witness_flash, split = min(dense_splits, key=lambda v: abs(v[0]["pressure_pa"]-limit_pa),
                               default=(None, None))
    if accepted:
        idx = list(model.component_ids).index(study.CO2)
        pc = accepted["pressure_pa"] * accepted["composition"][1][idx]
        outcome = dict(classification="resolved_vapor_bubble", bubble_pa=accepted["pressure_pa"],
                       predicted_co2_pa=pc, ard_pct=abs(pc/source["observed"]-1)*100)
    else:
        outcome = dict(classification=boundary["condition"] if boundary else "undecided",
                       bubble_pa=None, predicted_co2_pa=None, ard_pct=None)
    if witness_flash is None:
        # Above the classified boundary the native liquid declaration can
        # admit a distinct CO2-rich phase even when the vapor declaration
        # refuses it. Keep its density and Gibbs/TPD evidence separately.
        witness_flash, split = min(
            ((flash, r) for flash in flashes for r in flash["attempts"]
             if r.get("declaration") == "liquid" and r.get("closure") and r.get("distinct")
             and r["delta_g_rt_mol"] > r["delta_g_uncertainty_rt_mol"]
             and flash["pressure_pa"] >= limit_pa
             and any(a.get("declaration") == "vapor" and "vapor branch not admitted" in a.get("message", "")
                     for a in flash["attempts"])),
            key=lambda v: v[0]["pressure_pa"], default=(None, None),
        )
    outcome.update(
        dense_split=dict(pressure_pa=witness_flash["pressure_pa"], residual=split["residual"],
                         density_mol_m3=split["density_mol_m3"], delta_g_rt_mol=split["delta_g_rt_mol"],
                         parent_tpd_rt=witness_flash["witness_tpd_rt"]) if split else None,
    )
    print(arm, identity, outcome, flush=True)
    return dict(
        arm=arm, identity=identity, source_locator=source["locator"], temperature_K=problem.T,
        alpha=source["loading"], stock_mass_fraction=source["MEA_mass_fraction"],
        observed_co2_pa=source["observed"], original=retained, historical_end=history[-1],
        historical_last_admitted_pa=stall_pa, feed_mol=problem.feed.values,
        outcome=outcome, loading_path=loading, branch_end=end, near_boundary=near,
        temperature_path=warm, dense_seeds=dense, fixed_pressure=flashes,
        target_bubble_candidates=candidates,
    )


def write_ledger(rows):
    entries = []
    for row in rows:
        outcome = row["outcome"]
        endpoint = row["branch_end"] or {}
        boundary = endpoint.get("boundary") or {}
        near = row["near_boundary"]
        split = outcome["dense_split"] or {}
        # The refused result has no admitted state. The native message
        # reports its separately evaluated stable root and slope witness.
        rejected = next((r["vapor_declaration"] for r in row["dense_seeds"]
                         if "sole stable root" in r["vapor_declaration"]["message"]), {})
        continued = next((r for r in row["target_bubble_candidates"]
                          if r and not r["vapor_connection"]["connected"]), {})
        root = re.search(r"sole stable root ([0-9.]+) mol/m3 lies above the negative-slope sample ([0-9.]+)",
                         rejected.get("message", ""))
        entries.append(dict(
            arm=row["arm"], identity=row["identity"], temperature_K=row["temperature_K"],
            loading_mol_per_mol=row["alpha"], unloaded_mea_mass_fraction=row["stock_mass_fraction"],
            observed_co2_pa=row["observed_co2_pa"], original_status=row["original"]["status"],
            original_residual=row["original"]["residual"], original_signature=row["original"]["message"],
            historical_last_admitted_pa=row["historical_last_admitted_pa"],
            historical_end_signature=row["historical_end"]["message"], classification=outcome["classification"],
            branch_limit_pa=boundary.get("pressure_pa"),
            branch_feed_bracket_co2_mol=json.dumps(boundary.get("feed_bracket_co2_mol")),
            near_branch_pa=near["pressure_pa"], near_branch_residual=near["residual"],
            near_branch_aqueous_rho_mol_m3=near["density_mol_m3"][0],
            near_branch_second_rho_mol_m3=near["density_mol_m3"][1],
            continued_target_pa=continued.get("pressure_pa"),
            continued_target_residual=continued.get("residual"),
            continued_target_aqueous_rho_mol_m3=continued.get("density_mol_m3", [None, None])[0],
            continued_target_co2_rich_rho_mol_m3=continued.get("density_mol_m3", [None, None])[1],
            continued_target_min_dp_drho=continued.get("vapor_connection", {}).get("minimum_dP_drho"),
            rejected_target_residual=rejected.get("residual"),
            rejected_target_rho_mol_m3=float(root[1]) if root else None,
            rejected_target_negative_slope_rho_mol_m3=float(root[2]) if root else None,
            flash_pa=split.get("pressure_pa"), flash_residual=split.get("residual"),
            flash_aqueous_rho_mol_m3=split.get("density_mol_m3", [None, None])[0],
            flash_co2_rich_rho_mol_m3=split.get("density_mol_m3", [None, None])[1],
            flash_parent_tpd_rt=split.get("parent_tpd_rt"), flash_gibbs_decrease_rt_mol=split.get("delta_g_rt_mol"),
            bubble_pa=outcome["bubble_pa"], predicted_co2_pa=outcome["predicted_co2_pa"],
            ard_pct=outcome["ard_pct"],
        ))
    with (HERE / "jou_diagnostics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, entries[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(entries)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, choices=(1, 2, 3), default=1)
    args = cli.parse_args()
    cases = [
        (arm, r) for arm in ARMS for r in study.read_csv(SALTING / f"{arm}-pressure.csv")
        if r["cohort"] == "All VLE" and r["status"] not in {"Available", "OutsideDeclaredDomain"}
    ]
    if [arm for arm, _ in cases] != ["S1"]*3 + ["S2"]*6:
        raise ValueError("Unexpected original Jou failure census")
    if args.workers == 1:
        rows = list(map(diagnose, cases))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            rows = list(pool.map(diagnose, cases))
    continuation_inputs = {
        (SALTING / f"{arm}-pressure-continuation.csv").relative_to(ROOT).as_posix(): sha256(
            (SALTING / f"{arm}-pressure-continuation.csv").read_bytes()
        ).hexdigest()
        for arm in ARMS
    }
    payload = dict(engine_commit=engine_commit(), wheel_sha256=verify(),
                   S2_selected=study.selected_start(),
                   continuation_input_sha256=continuation_inputs, rows=rows)
    raw = (json.dumps(payload, allow_nan=False, separators=(",", ":")) + "\n").encode()
    (HERE / "jou_diagnostics.json.gz").write_bytes(gzip.compress(raw, mtime=0))
    write_ledger(rows)


if __name__ == "__main__":
    main()

"""Stage 0 equilibrium probes on the pinned epcsaft wheel, #455."""
import csv
import gzip
import hashlib
import json
import math
import time
import os
import sys
from collections import Counter
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np  # noqa: E402
from epcsaft import Mixture, Parameters, Pure, equilibrium as eq  # noqa: E402
from analyses.amines import wheel  # noqa: E402

FIT = HERE.parents[1] / "move/mdea/reported/fit/A.json.gz"
INPUT = HERE / "inputs"
WHEEL = "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
HASHES = {
    "deea.json": "a8d00fe1f3eda812295ef619e858129388262a62eef71095ce6adf63e3ace91a",
    "parameters-ternary.json": "313a3566590becbe8a4ad4efa551981b429c0e2aef70c5e83a8ea0e327a347f7",
    "reactions.json": "9c6800fe5099a2ce233ec95fcb08bec7554e64e4c3072b1c2cfd3c3612459406",
    "table-s1-ch3coona.csv": "a38ba2309841efbe1c6414ecee1824424e0fb078c8b5e96e7be15fb617fb9311",
}
FIT_HASH = "e955c252bc664459fbf03cf9e27050b1ef4f5b86be3bc7d792949e8fcbcf2bc0"
DEEA = "diethylethanolamine"
T_GRID = (293.15, 313.15, 333.15, 353.15, 373.15, 393.15)
W_GRID = (.1, .3, .5, .7, .9)
SPECIES = ("water", "1-butanol", "sodium-cation", "acetate-anion", "acetic-acid",
           "hydrogen-cation", "hydroxide-anion")
VOLATILES = (0, 1, 4)
CHARGE = np.array([0, 0, 1, -1, 0, 1, -1])
ELEMENTS = np.array([[0, 4, 0, 2, 2, 0, 0], [2, 10, 0, 3, 4, 1, 1],
                     [1, 1, 0, 2, 2, 0, 1], [0, 0, 1, 0, 0, 0, 0]])
T_ION = 298.15
P_ION = 100000.
ROW = 1e-10


def verify_inputs():
    if version("epcsaft") != "0.1.2" or wheel.verify() != WHEEL:
        raise ValueError("The installed Engine differs from #455's qualified wheel")
    paths = {INPUT / name: digest for name, digest in HASHES.items()} | {FIT: FIT_HASH}
    for path, expected in paths.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Input hash mismatch for {path}")


def native_solve(mix, problem, row, timings):
    """Keep native diagnostics, actual state and timing independently of acceptance."""
    begin = time.perf_counter()
    try:
        compiled = eq.compile_problem(mix, problem)
        result = compiled.solve()
    except (ValueError, RuntimeError) as error:
        row.update(status="unavailable", message=f"{type(error).__name__}: {error}")
        return None, None
    finally:
        timings[row["case"]] = time.perf_counter() - begin
    row.update(status="passed" if result.success else "missed", message=result.message,
               solver_status=result.solver_status, row_tolerance_met=result.requested_tolerance_met,
               residual=result.convergence.residual, classified_residuals=result.classified_residuals,
               P_pa=result.pressure, amounts_mol=result.amounts, rho_mol_m3=result.molar_densities,
               x=[result.phase_mole_fractions(i) for i in range(len(result.amounts))])
    return compiled, result


def liquid_start(phase, result, i):
    return replace(phase, composition_guess=result.phase_mole_fractions(i), packing_guess=result.packing_fractions[i])


def ionic_problem():
    mix = Mixture(Parameters.from_json(INPUT / "parameters-ternary.json"))
    with (INPUT / "table-s1-ch3coona.csv").open() as stream:
        source = next(csv.DictReader(line for line in stream if not line.startswith("#")))
    n = [(float(source[f"aq_{c}"]) + float(source[f"org_{c}"])) / (2 * mass)
         for c, mass in zip(("water", "1-butanol", "salt"), (18.01528, 74.1216, 82.03379))]
    feed = np.array([*n, n[2], 0., 0., 0.]) / (sum(n) + n[2])
    s = feed[2]
    aq = [0., .01, 1.5*s, 1.5*s, 1e-7, 1e-12, 1e-6]
    org = [.3, 0., s/10, s/10, 1e-7, 1e-12, 1e-8]
    aq[0], org[1] = 1 - sum(aq), 1 - sum(org)
    chem = json.loads((INPUT / "reactions.json").read_text())["reactions"]
    common = eq.ReactionReference(eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution)
    problem = eq.Problem(
        T=T_ION, P=P_ION, feed=eq.Amounts(dict(zip(SPECIES, feed))), row_tolerance=ROW,
        reactions=[eq.Reaction(r["stoichiometry"], name=name, reference=common,
                               correlation=eq.ReactionLogPolynomial(-r["pK"]*math.log(10), 0, 0, 0,
                                   T_ION, T_ION, T_ION, f"molality-pK-{name}")) for name, r in chem.items()],
        neutral_reference=eq.NeutralReference(solvent="water", standard_molality_mol_per_kg=1.,
                                              solute_molality_ratios={s: 1. for s in SPECIES[1:]}),
        phases=[eq.Phase(name, kind="liquid", support=SPECIES, composition_guess=x)
                for name, x in (("aqueous", aq), ("organic", org))])
    return mix, problem, chem


def ionic_solve(rows, timings, name, mix, problem, chem):
    row = {"case": name, "feed_mol": problem.feed.values, "T_K": T_ION,
           "declared_P_pa": problem.P.guess if isinstance(problem.P, eq.Free) else problem.P,
           "pressure_free": isinstance(problem.P, eq.Free),
           "phase_names": [p.name for p in problem.phases],
           "supports": [list(p.support) for p in problem.phases],
           "amount_specs": ["free" if isinstance(p.amount, eq.Free) else p.amount.value for p in problem.phases],
           "initial_x": [list(p.composition_guess) for p in problem.phases],
           "initial_packing": [p.packing_guess for p in problem.phases]}
    rows.append(row)
    _, res = native_solve(mix, problem, row, timings)
    if res is None or not res.amounts:
        return res
    xs = np.array(row["x"])
    n = np.array(res.amounts)
    feed = np.array([problem.feed.values[s] for s in SPECIES])
    row["CHONa_balance_mol"] = (ELEMENTS @ (n @ xs - feed)).tolist()
    row["charge_per_mol"] = (xs @ CHARGE).tolist()
    liquid = [i for i, p in enumerate(problem.phases) if p.kind == "liquid"]
    potentials = []
    reaction_errors = []
    row["phase_P_pa"] = []
    for i, (x, rho) in enumerate(zip(xs, res.molar_densities)):
        state = mix.state(T_ION, rho=rho, x=x)
        row["phase_P_pa"].append(state.pressure)
        mu = np.full(len(x), np.nan)
        mask = x > 0
        mu[mask] = np.log(x[mask]*rho) + np.array(state.residual_chemical_potential_over_rt)[mask]
        potentials.append(mu)
        if i in liquid:
            errors = []
            for (name, r), ref in zip(chem.items(), res.neutral_reference_diagnostics, strict=True):
                nu = np.array([r["stoichiometry"].get(s, 0) for s in SPECIES])
                target = (-r["pK"]*math.log(10) + (sum(nu)-nu[0])*math.log(.01801528)
                          + ref.terminal_contraction)
                errors.append(float(nu @ mu - target))
            reaction_errors.append(errors)
    row["reaction_errors_RT"] = reaction_errors
    if len(liquid) == 2:
        d = potentials[1] - potentials[0]
        row["neutral_liquid_delta_mu_RT"] = d[list(VOLATILES)].tolist()
        row["ionic_transfer_errors_RT"] = [d[2]+d[3], d[5]-d[2], d[6]-d[3]]
        row["electric_potential_difference_V"] = res.electric_potential_difference_v
        row["liquid_max_dx"] = float(max(abs(xs[0]-xs[1])))
    if problem.phases[-1].kind == "vapor":
        row["vapor_transfer_errors_RT"] = [(potentials[-1]-potentials[i])[list(VOLATILES)].tolist() for i in liquid]
    row["phase_pressure_rel_errors"] = [p/res.pressure-1 for p in row["phase_P_pa"]]
    checks = [max(abs(x) for x in row["CHONa_balance_mol"]), max(abs(xs @ CHARGE)),
              max(abs(np.ravel(reaction_errors))), *map(abs, row.get("neutral_liquid_delta_mu_RT", [])),
              *map(abs, row.get("ionic_transfer_errors_RT", [])),
              *map(abs, np.ravel(row.get("vapor_transfer_errors_RT", [])))]
    row["checks_passed"] = (max(checks) <= ROW and max(map(abs, row["phase_pressure_rel_errors"])) <= 1e-8
                            and min(n[liquid]) > 0 and
                            (len(liquid) == 1 or row["liquid_max_dx"] > .01) and
                            all(n[i] > 0 if isinstance(p.amount, eq.Free) else n[i] == 0
                                for i, p in enumerate(problem.phases)))
    if not row["checks_passed"]:
        row["status"] = "missed"
    return res


def vapor_start(mix, result, i):
    x = result.phase_mole_fractions(i)
    state = mix.state(T_ION, rho=result.molar_densities[i], x=x)
    fugacity = [result.pressure*x[j]*math.exp(state.log_fugacity_coefficient[j]) for j in VOLATILES]
    pressure = sum(fugacity)
    vapor = eq.Phase("vapor", kind="vapor", support=[SPECIES[j] for j in VOLATILES],
                     amount=eq.Pinned(0), composition_guess=[f/pressure for f in fugacity])
    return eq.Free(pressure), vapor


def ionic_probe(timings):
    rows = []
    mix, base, chem = ionic_problem()

    def run(name, problem):
        return ionic_solve(rows, timings, name, mix, problem, chem)

    lle = run("ionic_LLE_1bar", base)
    if not lle or not lle.amounts:
        for case in ("ionic_VLLE_bubble", "ionic_VLLE_flash", "fallback"):
            rows.append({"case": case, "status": "unavailable", "message": "No liquid tie line for initialization"})
        return rows
    liquids = [liquid_start(p, lle, i) for i, p in enumerate(base.phases)]
    p0, vapor = vapor_start(mix, lle, 0)
    bubble = run("ionic_VLLE_bubble", replace(base, P=p0, phases=[*liquids, vapor]))

    def paired_bubbles(tag, pair):
        pressures = []
        for i, phase in enumerate(base.phases):
            guess, v = vapor_start(mix, pair, i)
            liquid = liquid_start(phase, pair, i)
            single_feed = eq.Amounts(dict(zip(SPECIES, pair.phase_mole_fractions(i))))
            bubble_result = run(f"{tag}_{phase.name}", replace(base, feed=single_feed, P=guess, phases=[liquid, v]))
            if bubble_result and bubble_result.success:
                pressures.append(bubble_result.pressure)
        return sum(pressures)/2 if len(pressures) == 2 else None

    next_p = paired_bubbles("fallback_1bar", lle)
    # Recover a self-consistent pressure using the two-step route alone.
    for step in (1, 2):
        if next_p is None:
            break
        local = run(f"fallback_LLE_{step}", replace(base, P=next_p, phases=liquids))
        if not local or not local.success:
            break
        next_p = paired_bubbles(f"fallback_{step}", local)
    if bubble and bubble.success:
        # Construct a feed strictly inside this three-phase triangle at fixed T,P.
        # Add 0.1 mol saturated vapor to the original analytical feed, perturb the
        # vapor seed using the 1 bar liquid fugacities, and free all phase amounts.
        y = np.array(bubble.phase_mole_fractions(2))
        totals = np.array(list(base.feed.values.values())) + .1*y
        feed = eq.Amounts(dict(zip(SPECIES, totals)))
        run("ionic_VLLE_flash_added_vapor", replace(base, P=bubble.pressure, feed=feed,
                                       phases=[*liquids, replace(vapor, amount=eq.Free())]))
        run("ionic_VLLE_flash", replace(base, P=.99*bubble.pressure,
                                       phases=[*liquids, replace(vapor, amount=eq.Free())]))
    else:
        # The independent single-liquid bubbles supply a physical flash pressure.
        single = next((r for r in rows if r["case"].startswith("fallback_") and r.get("P_pa")), {})
        run("ionic_VLLE_flash", replace(base, P=single.get("P_pa", p0.guess),
                                       phases=[*liquids, replace(vapor, amount=eq.Free())]))
    return rows


def binary_model(deea, water, kij):
    """Select the neutral water terms of the frozen endpoint; preserve sigma(T)."""
    doc = dict(deea, components=list(deea["components"]), topology={
        key: list(deea["topology"][key]) for key in ("sites", "edges")})
    component = next(c for c in water["components"] if c["component_id"] == "water")
    families = {"segment_count", "dispersion_energy_over_k"}
    doc["components"].append(dict(component, coefficients=[c for c in component["coefficients"]
                                                          if c["family"] in families]))
    doc["correlations"] = [c for c in water["correlations"] if c.get("component_id") == "water"
                           and c["family"] == "segment_diameter"]
    doc["sources"] = deea["sources"] + water["sources"]
    # Keep domains attached to the selected neutral water terms. Domains of
    # discarded electrolyte and amine records do not apply to this binary.
    doc["domains"] = deea["domains"] + [domain for domain in water["domains"] if domain["domain_id"]
                                        in {"mea-diagnostic-293-15-to-393-15-k", "mea-candidate-293-15-to-393-15-k"}]
    topo = doc["topology"]
    topo["sites"].extend(s for s in water["topology"]["sites"] if s["component_id"] == "water")
    topo["edges"].extend(e for e in water["topology"]["edges"]
                         if all(e[k]["component_id"] == "water" for k in ("endpoint_a", "endpoint_b")))
    deea_self, water_self = topo["edges"]
    for donor, acceptor in ((deea_self, water_self), (water_self, deea_self)):
        inputs = {key: [e[key]["identity"] for e in (donor, acceptor)] for key in ("energy_over_k", "volume")}
        topo["edges"].append({"endpoint_a": donor["endpoint_a"], "endpoint_b": acceptor["endpoint_b"],
                              "source": {"kind": "combining-rule", "rule_id": "wolbach-sandler", "inputs": inputs}})
    doc["pairs"] = [{"component_id_a": DEEA, "component_id_b": "water", "coefficients": [
        {"identity": "deea/water/k_ij", "family": "k_ij", "value": {"magnitude": kij, "unit": "dimensionless"}}]}]
    return Mixture(Parameters.from_mapping(doc))


def neutral_potentials(model, T, result):
    values = []
    for i, rho in enumerate(result.molar_densities):
        x = np.array(result.phase_mole_fractions(i))
        state = model.state(T, rho=rho, x=x)
        values.append(np.log(x*rho) + state.residual_chemical_potential_over_rt)
    return np.array(values)


def binary_row(mix, T, w, kij, pure_pressure, timings):
    deea_mass, water_mass = mix.parameters.molar_masses
    x = (w / deea_mass) / (w / deea_mass + (1-w) / water_mass)
    feed = eq.Amounts({DEEA: x, "water": 1-x})
    prefix = f"binary_T{T}_w{w}_k{kij}"
    rows = []

    def solve(step, problem):
        row = {"case": f"{prefix}_{step}", "step": step, "T_K": T, "kij": kij,
               "w_DEEA": w, "feed_x_DEEA": x}
        rows.append(row)
        return native_solve(mix, problem, row, timings)

    L = eq.Phase("L", kind="liquid")
    bubble = eq.bubble_point(T=T, liquid=L, feed=feed)
    bubble.P = eq.Free(pure_pressure)
    bubble.row_tolerance = ROW
    _, b = solve("homogeneous_bubble", bubble)
    # A returned homogeneous bubble may be metastable. Test the globally
    # admissible bubble separately when two distinct liquids coexist.
    pressure = max(101325., 1.05*b.pressure) if b and b.pressure else 101325.
    base = eq.Problem(T=T, P=pressure, phases=[L], feed=feed, row_tolerance=ROW)
    phases = [eq.Phase(label, kind="liquid", composition_guess=[u, 1-u])
              for label, u in (("water-rich", .002), ("DEEA-rich", .98))]

    def stability(compiled, result, row):
        start = time.perf_counter()
        report = eq.stability_test(compiled, result)
        timings[row["case"]+"_stability"] = time.perf_counter() - start
        row.update(stability=report.descent, stability_message=report.message,
                   liquid_witnesses=sum(t.phase.kind.name == "Liquid" for t in report.witnesses),
                   trials=[{"phase": t.phase.kind.name, "seed": t.seed, "evidence": t.evidence,
                            "tpd_RT": t.quantities.get("tpd_over_rt"),
                            "error_RT": t.quantities.get("descent_error_estimate_over_rt"),
                            "x": t.composition} for t in report.trials])

    def liquids_at(pressure, tag):
        fixed = replace(base, P=pressure)
        compiled, single = solve(f"{tag}single_liquid", fixed)
        if single and single.success:
            stability(compiled, single, rows[-1])
        compiled, lle = solve(f"{tag}LLE", replace(fixed, phases=phases))
        if not lle or len(lle.amounts) != 2:
            return None
        row = rows[-1]
        stability(compiled, lle, row)
        xs = np.array(row["x"])
        row["liquid_dx"] = abs(xs[0, 0]-xs[1, 0])
        row["deea_balance_mol"] = np.dot(lle.amounts, xs[:, 0]) - x
        mu = neutral_potentials(mix, T, lle)
        row["liquid_delta_mu_RT"] = (mu[1] - mu[0]).tolist()
        if single and single.success:
            row["split_minus_single_G_RT"] = lle.objective - single.objective
        row["distinct_split"] = bool(row["liquid_dx"] > 1e-5 and min(lle.amounts) > 0)
        if not (row["distinct_split"] and max(abs(mu[1]-mu[0])) <= ROW
                and abs(row["deea_balance_mol"]) <= ROW and row.get("split_minus_single_G_RT", 0) < 0):
            row["status"] = "missed"
        return lle if row["distinct_split"] else None

    lle = liquids_at(pressure, "initial_")
    equilibrium_bubble = b.pressure if b and b.success else None
    if lle:
        ls = [liquid_start(phase, lle, i) for i, phase in enumerate(phases)]
        liquid_x = lle.phase_mole_fractions(0)
        f = mix.state(T, rho=lle.molar_densities[0], x=liquid_x).log_fugacity_coefficient
        fugacity = [pressure*u*math.exp(phi) for u, phi in zip(liquid_x, f)]
        vapor = eq.Phase("V", kind="vapor", amount=eq.Pinned(0),
                         composition_guess=[v/sum(fugacity) for v in fugacity])
        _, vlle = solve("VLLE_bubble", replace(base, phases=[*ls, vapor], P=eq.Free(sum(fugacity))))
        equilibrium_bubble = vlle.pressure if vlle and vlle.success else None
        if equilibrium_bubble:
            mu = neutral_potentials(mix, T, vlle)
            rows[-1]["vapor_transfer_errors_RT"] = (mu[:2] - mu[2]).tolist()
            if max(abs(mu[:2]-mu[2]).flat) > ROW or min(vlle.amounts[:2]) <= 0 or vlle.amounts[2] != 0:
                rows[-1]["status"] = "missed"
    if equilibrium_bubble is not None:
        target = max(101325., 1.05*equilibrium_bubble)
        if abs(target-pressure) > ROW*target:
            liquids_at(target, "target_")
            tag = "target_"
        else:
            tag = "initial_"
        for row in rows:
            row["equilibrium_bubble_P_pa"] = equilibrium_bubble
            row["target_P_pa"] = target
            row["at_target"] = row["step"].startswith(tag)
    return rows


def deea_probe(timings):
    deea = json.loads((INPUT / "deea.json").read_text())
    with gzip.open(FIT) as stream:
        water = json.load(stream)["endpoint"]["parameters"]
    pure = Pure(Parameters.from_mapping(deea))
    pressures = {}
    rows = []
    for T in T_GRID:
        problem = pure.saturation(T)
        problem.row_tolerance = ROW
        row = {"case": f"pure_{T}", "step": "pure_saturation", "T_K": T}
        rows.append(row)
        _, result = native_solve(pure, problem, row, timings)
        if result and result.success:
            pressures[T] = result.pressure
            row["liquid_rho_kg_m3"] = result.molar_densities[0]*pure.parameters.molar_masses[0]
            mu = neutral_potentials(pure, T, result)
            row["vapor_transfer_errors_RT"] = (mu[1] - mu[0]).tolist()
            if max(abs(mu[1]-mu[0])) > ROW or result.molar_densities[0] <= result.molar_densities[1]:
                row["status"] = "missed"
    for kij in (0., -.05, .05):
        mix = binary_model(deea, water, kij)
        for T in T_GRID if kij == 0. else (293.15, 353.15):
            for w in W_GRID:
                rows.extend(binary_row(mix, T, w, kij, pressures.get(T), timings))
    return rows


def csv_write(name, rows):
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, separators=(",", ":"), allow_nan=False)
                             if isinstance(v, (dict, list)) else v for k, v in row.items()})


def summarize(ionic, binary):
    singles = [r for r in binary if r.get("at_target") and r["step"].endswith("single_liquid")]
    baseline = [r for r in binary if r.get("at_target") and r["step"].endswith("LLE")]
    comparisons = []
    for T, k in dict.fromkeys((r["T_K"], r["kij"]) for r in baseline):
        grp = [r for r in baseline if r["T_K"] == T and r["kij"] == k]
        tie = next((r for r in grp if r["w_DEEA"] == .5), {})
        changes = [r["split_minus_single_G_RT"] for r in grp if "split_minus_single_G_RT" in r]
        liquid_descent = sum(r.get("liquid_witnesses", 0) > 0 for r in singles if r["T_K"] == T and r["kij"] == k)
        comparisons.append({"single_liquids_with_descent": liquid_descent, "T_K": T, "kij": k, "distinct_splits": sum(r.get("distinct_split", False) for r in grp),
                            "feeds": len(grp), "P_pa": tie.get("target_P_pa"), "bubble_P_pa": tie.get("equilibrium_bubble_P_pa"),
                            "tie_x_DEEA_at_w_0.5": [x[0] for x in tie.get("x", [])],
                            "dG_split_RT_range": [min(changes), max(changes)] if changes else None,
                            "split_stability": dict(Counter(r.get("stability", "unavailable") for r in grp))})
    parity = {}
    for prefix in ("fallback_1bar", "fallback_1", "fallback_2"):
        phases = [r for r in ionic if r["case"] in (f"{prefix}_aqueous", f"{prefix}_organic") and r.get("x")]
        if len(phases) != 2:
            parity[prefix] = {"status": "unavailable"}
            continue
        p, q = phases
        parity[prefix] = {"bubble_pressures_pa": [p["P_pa"], q["P_pa"]], "delta_P_pa": q["P_pa"]-p["P_pa"],
                          "max_delta_y": max(abs(np.array(p["x"][1]) - q["x"][1]))}
    return {"engine_commit": wheel.engine_commit(), "wheel_sha256": WHEEL, "version": version("epcsaft"),
            "input_sha256": HASHES | {"Fit A.json.gz": FIT_HASH}, "ionic_species": list(SPECIES),
            "ionic_reactions": ["HAc", "H2O"], "binary_species": [DEEA, "water"],
            "ionic_outcomes": {r["case"]: r["status"] for r in ionic}, "fallback": parity,
            "homogeneous_bubble_diagnostics": dict(Counter(r["message"].split(":")[0] for r in binary
                                                        if r["step"] == "homogeneous_bubble")),
            "binary_outcomes": {step: dict(Counter(r["status"] for r in binary if r["step"] == step))
                                for step in dict.fromkeys(r["step"] for r in binary)},
            "pure_DEEA": [{key: r.get(key) for key in ("T_K", "P_pa", "liquid_rho_kg_m3", "status")}
                          for r in binary if r["step"] == "pure_saturation"],
            "binary_results": comparisons}


def main():
    begin = time.perf_counter()
    verify_inputs()
    timings = {}
    ionic = ionic_probe(timings)
    binary = deea_probe(timings)
    csv_write("three_phase_probe.csv", ionic)
    csv_write("deea_water_probe.csv", binary)
    summary = summarize(ionic, binary)
    summary["timing_s"] = {"total": time.perf_counter()-begin, "calls": timings}
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

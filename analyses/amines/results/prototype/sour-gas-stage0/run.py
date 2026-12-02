"""Evaluate the #453 frozen MDEA/H2S probe and retain each attempted state."""

import csv
from hashlib import sha256
from itertools import combinations, groupby, product
import json
from math import isfinite, log
from pathlib import Path
from statistics import fmean, median
import sys
import warnings

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))

from analyses.amines.mdea import H, HCO3, MDEA, MDEAH, OH, W  # noqa: E402
from analyses.amines.records import read  # noqa: E402
from analyses.amines.salt import k_node, law_node, set_pair  # noqa: E402
from analyses.amines.wheel import ROOT, engine_commit, evaluates, verify  # noqa: E402
import epcsaft  # noqa: E402
from epcsaft import equilibrium as eq  # noqa: E402

H2S, HS = "hydrogen-sulfide", "hydrosulfide-anion"
NEUTRALS = (W, MDEA, H2S)
FROZEN = (W, MDEA, MDEAH, H, OH)
SPECIES = (*FROZEN, H2S, HS)
CHARGES = {W: 0, MDEA: 0, MDEAH: 1, H: 1, OH: -1, H2S: 0, HS: -1}
ARD_LIMIT = 45.0
SWEEP_LOADINGS = (0.2, 0.5, 0.8, 1.0, 1.4)
SWEEP_TEMPERATURES = (313.15, 333.15, 353.15, 373.15, 393.15)


def component_mass(component):
    return component["fixed"]["molar_mass"]["value"]["magnitude"]


def new_component(template, component, label, source, properties, mass, provenance):
    """Build only the new species. The template supplies the Engine units."""
    values = {
        "segment_count": properties["segment_count"],
        "segment_diameter": source["segment_diameter_A"],
        "dispersion_energy_over_k": source["dispersion_energy_over_k_K"],
        "solvation_factor": 1.0,
    }
    sigma = values["segment_diameter"]
    fixed = {
        "molar_mass": {"value": {"magnitude": mass, "unit": "kilogram / mole"}},
        "charge_number": {
            "value": {"magnitude": source["charge"], "unit": "elementary-charge"}
        },
    }
    if source["charge"]:
        values.update(
            debye_huckel_diameter=sigma * properties["DH_over_sigma"],
            born_diameter=sigma * properties["Born_over_sigma"],
            packing_diameter=sigma * properties["packing_over_sigma"],
        )
    coefficients = []
    for old in template["coefficients"]:
        family = old["family"]
        if family not in values and not family.startswith("dielectric_"):
            continue
        coefficients.append(
            dict(
                family=family,
                identity=f"component/{component}/{family}",
                value={
                    **old["value"],
                    "magnitude": values.get(family, old["value"]["magnitude"]),
                },
                provenance=provenance,
            )
        )
    return dict(
        component_id=component,
        name=label,
        aliases=[label],
        fixed=fixed,
        coefficients=coefficients,
    )


def model_and_reactions(inputs, *, arm="baseline"):
    frozen = inputs["frozen_fit"]
    path = ROOT / frozen["path"]
    if sha256(path.read_bytes()).hexdigest() != frozen["sha256"]:
        raise ValueError("Frozen Fit A hash differs from the Stage 0 declaration")
    record = read(path)
    if not evaluates(record["wheel"]):
        raise ValueError("Locked Engine is unqualified to replay Fit A")
    endpoint = record["endpoint"]
    mapping = endpoint["parameters"]
    components = {c["component_id"]: c for c in mapping["components"]}
    water_mass = component_mass(components[W])
    adopted = inputs["stage0_projection"]
    wangler = inputs["wangler_transcription"]
    source_id = "wangler-stage0"
    mapping["sources"].append(
        dict(
            source_id=source_id,
            citation="Wangler et al. (2018), DOI 10.1016/j.fluid.2017.12.033",
            use_basis="Transcribed coefficients and declared Stage 0 transfers",
        )
    )

    def provenance(locator):
        return dict(source_id=source_id, locator=locator)

    neutral = wangler["components"]["H2S"]
    sulfide = wangler["components"]["HS-"]
    acid_mass = adopted["H2S"]["molar_mass_kg_per_mol"]
    hs_properties = dict(adopted["HS-"])
    if arm == "HS-segment-count-1":
        hs_properties["segment_count"] = 1.0
    if arm == "HS-Born-diameter-half":
        hs_properties["Born_over_sigma"] *= 0.5
    mapping["components"] = [components[k] for k in FROZEN] + [
        new_component(
            components["carbon-dioxide"],
            H2S,
            "H2S",
            neutral,
            neutral,
            acid_mass,
            provenance(
                neutral["locator"] + "; Stage 0 neutral gas permittivity convention"
            ),
        ),
        new_component(
            components[HCO3],
            HS,
            "HS-",
            sulfide,
            hs_properties,
            acid_mass - component_mass(components[H]) + water_mass,
            provenance(sulfide["locator"] + "; Stage 0 salt tie"),
        ),
    ]
    mapping["correlations"] = [
        c for c in mapping["correlations"] if c["component_id"] in FROZEN
    ]
    mapping["reaction_correlations"] = [
        c
        for c in mapping["reaction_correlations"]
        if c["reaction_id"] in frozen["retained_reactions"]
    ]
    mapping["pairs"] = [
        p
        for p in mapping["pairs"]
        if {p["component_id_a"], p["component_id_b"]} <= set(FROZEN)
    ]
    topology = mapping["topology"]
    topology["sites"] = [s for s in topology["sites"] if s["component_id"] in FROZEN]
    topology["edges"] = [
        e
        for e in topology["edges"]
        if all(e[end]["component_id"] in FROZEN for end in ("endpoint_a", "endpoint_b"))
    ]
    topology["no_cross_association"] = [
        x
        for x in topology["no_cross_association"]
        if all(v in FROZEN for k, v in x.items() if k.startswith("component_id"))
    ]

    pairs = wangler["pairs"]
    prescribed_zeros = ({W, H2S}, {MDEA, H2S})
    for a, b in combinations(sorted(SPECIES), 2):
        if {a, b} <= set(FROZEN) or CHARGES[a] * CHARGES[b] > 0:
            continue
        identity = f"pair/{a}/{b}/k_ij"
        if {a, b} == {HS, W} and arm != "water-HS-kij-zero":
            a0, a1, _, _ = pairs["H2O,HS-"]
            node = law_node(
                identity,
                a0,
                a1,
                pairs["reference_temperature_K"],
                provenance(pairs["locator"]),
            )
        else:
            key = "H2O,H2S" if {a, b} == {W, H2S} else "MDEA,H2S"
            k = pairs[key][0] if {a, b} in prescribed_zeros else 0.0
            locator = (
                pairs["locator"]
                if {a, b} in prescribed_zeros
                else "Stage 0 zero for unsourced active pairs"
            )
            node = k_node(mapping, identity, k, provenance(locator))
        set_pair(mapping, a, b, node)

    remaining = [
        eq.Reaction(
            r["stoichiometry"],
            name=r["name"],
            correlation=eq.ReactionLogPolynomial(**r["correlation"]),
            reference=eq.ReactionReference(
                getattr(eq.ReferenceSourceBasis, r["reference"]["source_basis"]),
                r["reference"]["reference_pressure_pa"],
            ),
        )
        for r in endpoint["reactions"]["aqueous"]
        if r["name"] in frozen["retained_reactions"]
    ]
    dissociation = wangler["first_dissociation"]
    a, b, c, d = dissociation["coefficients"]
    t_ref = pairs["reference_temperature_K"]
    basis = eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution
    state = "aqueous-mole-fraction-infinite-dilution-water-v1"
    if arm == "equivalent-molality-K":
        basis = eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution
        state = "aqueous-molality-infinite-dilution-water-v1"
        a -= log(water_mass)
    remaining.append(
        eq.Reaction(
            {H2S: -1, W: -1, H: 1, HS: 1},
            name="H2S-first-dissociation",
            correlation=eq.ReactionLogPolynomial(
                a + c * log(t_ref),
                b,
                c,
                d,
                t_ref,
                *dissociation["calculation_range_K"],
                state,
            ),
            reference=eq.ReactionReference(basis, frozen["reference_pressure_Pa"]),
        )
    )
    return (
        epcsaft.Mixture(epcsaft.Parameters.from_mapping(mapping)),
        remaining,
        water_mass,
        component_mass(components[MDEA]),
    )


def read_probe():
    with (HERE / "kuranov_1996_kamps_2001_probe.csv").open(newline="") as handle:
        return [
            dict(
                case=r["row_id"],
                series=r["source"],
                kind="experiment",
                isotherm_K=int(r["isotherm_K"]),
                T_K=float(r["temperature_K"]),
                m_MDEA=float(r["m_MDEA_mol_per_kg_water"]),
                m_H2S=float(r["m_H2S_mol_per_kg_water"]),
                p_total_exp_Pa=float(r["ten_times_total_pressure_MPa"]) * 1e5,
                p_H2S_exp_Pa=float(r["p_H2S_exp_Pa"]) if r["p_H2S_exp_Pa"] else None,
            )
            for r in csv.DictReader(handle)
        ]


def sweep_rows(probe):
    stocks = {r["series"]: r["m_MDEA"] for r in probe}
    return [
        dict(
            case=f"{series}-sweep-{T}-{loading}",
            series=series,
            kind="sweep",
            isotherm_K=round(T),
            T_K=T,
            m_MDEA=m_mdea,
            m_H2S=loading * m_mdea,
            p_total_exp_Pa=None,
            p_H2S_exp_Pa=None,
        )
        for (series, m_mdea), T, loading in product(
            stocks.items(), SWEEP_TEMPERATURES, SWEEP_LOADINGS
        )
    ]


def solve(model, reactions, water_mass, state, start):
    water = 1 / water_mass
    amine, acid = state["m_MDEA"], state["m_H2S"]
    extent = 0.9 * min(amine, acid)
    seed_amounts = {
        W: water - extent,
        MDEA: amine - extent,
        H2S: acid - extent,
        MDEAH: extent,
        HS: extent,
        H: 1e-8,
        OH: 1e-8,
    }
    seed_total = sum(seed_amounts.values())
    liquid_seed = {k: v / seed_total for k, v in seed_amounts.items()}
    vapor_seed = {W: 0.1, MDEA: 1e-4, H2S: 0.8999}
    pressure_seed = state["p_total_exp_Pa"] or 1e5 * (0.5 + 5 * acid / amine)
    reference = eq.NeutralReference(
        solvent=W,
        standard_molality_mol_per_kg=1.0,
        solute_molality_ratios={s: 0.125 for s in SPECIES if s != W},
    )
    history = []
    domain_warnings = []
    admitted = None
    seeds = [("continuation", start)] if start else []
    seeds.append(("stoichiometric", (pressure_seed, liquid_seed, vapor_seed)))
    for name, (pressure, liquid, vapor) in seeds:
        problem = eq.Problem(
            T=state["T_K"],
            P=eq.Free(pressure),
            feed=eq.Amounts({W: water, MDEA: amine, H2S: acid}),
            phases=[
                eq.Phase("L", kind="liquid", support=SPECIES, composition_guess=liquid),
                eq.Phase(
                    "V",
                    kind="vapor",
                    support=NEUTRALS,
                    amount=eq.Pinned(0.0),
                    composition_guess=vapor,
                ),
            ],
            reactions=reactions,
            neutral_reference=reference,
        )
        with warnings.catch_warnings(record=True) as emitted:
            warnings.simplefilter("always", epcsaft.DomainWarning)
            result = eq.solve_equilibrium(model, problem)
        for item in emitted:
            if issubclass(item.category, epcsaft.DomainWarning):
                domain_warnings.extend(str(item.message).split("; "))
            else:
                warnings.warn_explicit(
                    item.message, item.category, item.filename, item.lineno
                )
        history.append(f"{name}: {result.solver_status} ({result.message})")
        if result.pressure is not None:
            admitted = result
        if result.success and result.requested_tolerance_met:
            break
    if admitted is not None:
        result = admitted
    order = model.component_ids
    tolerance_met = result.requested_tolerance_met
    out = dict(
        status="unavailable",
        solver_attempts=" | ".join(history),
        requested_tolerance_met=tolerance_met,
        max_scaled_residual=max(
            (abs(v) for v in result.classified_residuals if isfinite(v)), default=None
        ),
        domain_warnings=" | ".join(dict.fromkeys(domain_warnings)),
    )
    if result.pressure is None:
        return out, None
    x = dict(zip(order, result.phase_mole_fractions(0), strict=True))
    y = dict(zip(order, result.phase_mole_fractions(1), strict=True))
    liquid_amount, vapor_amount = result.amounts
    out.update(
        status="passed" if result.success and tolerance_met else "missed",
        p_total_pred_Pa=result.pressure,
        p_H2S_pred_Pa=y[H2S] * result.pressure,
        y_H2S=y[H2S],
        liquid_density_mol_m3=result.molar_densities[0],
        vapor_density_mol_m3=result.molar_densities[1],
        vapor_amount_mol=vapor_amount,
        acid_as_HS_fraction=liquid_amount * x[HS] / acid,
        sulfur_balance_mol=liquid_amount * (x[HS] + x[H2S]) - acid,
        amine_balance_mol=liquid_amount * (x[MDEAH] + x[MDEA]) - amine,
        charge_balance_mol=liquid_amount * sum(CHARGES[s] * x[s] for s in SPECIES),
    )
    if out["status"] == "passed":
        return out, (result.pressure, x, {s: y[s] for s in NEUTRALS})
    return out, None


def calculate(inputs, states, arm):
    model, reactions, water_mass, amine_mass = model_and_reactions(inputs, arm=arm)
    starts = {}
    rows = []
    for state in sorted(
        states, key=lambda r: (r["kind"], r["series"], r["isotherm_K"], r["m_H2S"])
    ):
        key = (state["kind"], state["series"], state["isotherm_K"])
        values, seed = solve(model, reactions, water_mass, state, starts.get(key))
        if seed:
            starts[key] = seed
        row = result_row(state, values, arm, amine_mass)
        if row["status"] == "passed" and state["kind"] == "experiment":
            p_total = row["p_total_pred_Pa"] / row["p_total_exp_Pa"]
            row["total_relative_error_pct"] = 100 * (p_total - 1)
            row["partial_ARD_lower_bound_pct"] = 100 * max(
                0.0, row["p_H2S_pred_Pa"] / row["p_total_exp_Pa"] - 1
            )
            if row["p_H2S_exp_Pa"] is not None:
                row["partial_relative_error_pct"] = 100 * (
                    row["p_H2S_pred_Pa"] / row["p_H2S_exp_Pa"] - 1
                )
        rows.append(row)
    return rows


def result_row(state, values, arm, amine_mass):
    m_amine = state["m_MDEA"]
    return {
        **state,
        **values,
        "arm": arm,
        "loading_mol_per_mol": state["m_H2S"] / m_amine,
        "w_MDEA": m_amine * amine_mass / (1 + m_amine * amine_mass),
    }


def diagnose_vapor_branch(inputs, failed, sweep):
    """Try adjacent states on the same pressure and composition branches."""
    from analyses.amines.phase import dilute_vapor_connection

    model, reactions, water_mass, amine_mass = model_and_reactions(inputs)
    rows = []
    for T, load, next_load in (
        (373.15, 1.3, 1.35),
        (358.15, 1.4, 1.4),
        (388.15, 1.4, 1.4),
        (393.15, 1.4, 1.4),
    ):
        source = {
            **failed,
            "case": f"branch-seed-{T}-{load}",
            "T_K": T,
            "isotherm_K": round(T),
            "m_H2S": load * failed["m_MDEA"],
            "kind": "branch-diagnostic",
        }
        values, seed = solve(model, reactions, water_mass, source, None)
        row = result_row(source, values, "baseline-branch-seed", amine_mass)
        if seed:
            y = [seed[2].get(s, 0) for s in model.component_ids]
            with warnings.catch_warnings():
                # The solve already records domain warnings for this state.
                warnings.simplefilter("ignore", epcsaft.DomainWarning)
                trace, connected = dilute_vapor_connection(
                    model, T, y, row["vapor_density_mol_m3"]
                )
            row["vapor_connected_to_dilute"] = connected
            row["minimum_vapor_dP_drho_Pa_m3_per_mol"] = min(trace["dP_drho"])
        rows.append(row)
        target = {
            **failed,
            "case": f"branch-retry-from-{T}-{load}",
            "kind": "branch-diagnostic",
            "m_H2S": next_load * failed["m_MDEA"],
        }
        values, _ = solve(model, reactions, water_mass, target, seed)
        rows.append(result_row(target, values, "baseline-branch-retry", amine_mass))
    # Retain the actual sweep row if an adjacent-seed retry reaches its declared state.
    for row in rows:
        if (
            row["status"] == "passed"
            and row["arm"] == "baseline-branch-retry"
            and (row["T_K"], row["m_H2S"]) == (failed["T_K"], failed["m_H2S"])
        ):
            rows.append({**sweep, "arm": "baseline-initial"})
            sweep.update(
                {**row, "case": failed["case"], "kind": "sweep", "arm": "baseline"}
            )
            break
    return rows


def metrics(rows):
    passed = [r for r in rows if r["status"] == "passed"]
    partial_errors = [
        r["partial_relative_error_pct"]
        for r in passed
        if "partial_relative_error_pct" in r
    ]
    return dict(
        rows=len(rows),
        passed=len(passed),
        missed=sum(r["status"] == "missed" for r in rows),
        unavailable=sum(r["status"] == "unavailable" for r in rows),
        partial_pressure_targets=sum(r["p_H2S_exp_Pa"] is not None for r in rows),
        partial_pressure_ARD_pct=fmean(map(abs, partial_errors))
        if partial_errors
        else None,
        total_pressure_ARD_pct=fmean(abs(r["total_relative_error_pct"]) for r in passed)
        if passed
        else None,
        partial_pressure_ARD_lower_bound_pct=(
            sum(r["partial_ARD_lower_bound_pct"] for r in passed) / len(rows)
            if passed
            else None
        ),
    )


def breakdown(rows, *keys):
    def group(row):
        return tuple(row[key] for key in keys)

    return [
        {**dict(zip(keys, values, strict=True)), **metrics(list(members))}
        for values, members in groupby(sorted(rows, key=group), group)
    ]


def monotonicity(rows, fixed, varying):
    def group(row):
        return row["series"], row[fixed]

    deltas, misses = [], []
    unavailable = 0
    for _, members in groupby(sorted(rows, key=group), group):
        ordered = sorted(members, key=lambda r: r[varying])
        for a, b in zip(ordered, ordered[1:]):
            if a["status"] == b["status"] == "passed":
                delta = b["p_H2S_pred_Pa"] - a["p_H2S_pred_Pa"]
                deltas.append(delta)
                if delta <= 0:
                    misses.append([a["case"], b["case"], delta])
            else:
                unavailable += 1
    return dict(
        passed=len(deltas) - len(misses),
        missed=len(misses),
        unavailable=unavailable,
        violations=misses,
        smallest_pressure_increase_Pa=min(deltas, default=None),
    )


def main():
    inputs = json.loads((HERE / "sources_and_parameters.json").read_text())
    engine = inputs["engine"]
    if verify() != engine["wheel_sha256"] or engine_commit() != engine["commit"]:
        raise ValueError("Stage 0 requires Engine 38fba6d4 and its recorded wheel hash")
    probe = read_probe()
    sweep = sweep_rows(probe)
    baseline = calculate(inputs, probe + sweep, "baseline")
    branch_rows = []
    for row in baseline:
        if row["case"] == "Kamps 2001-sweep-373.15-1.4" and row["status"] != "passed":
            state = next(s for s in sweep if s["case"] == row["case"])
            branch_rows = diagnose_vapor_branch(inputs, state, row)
    experimental = [r for r in baseline if r["kind"] == "experiment"]
    grid = [r for r in baseline if r["kind"] == "sweep"]
    overall = metrics(experimental)
    loading = monotonicity(grid, "T_K", "loading_mol_per_mol")
    temperature = monotonicity(grid, "loading_mol_per_mol", "T_K")
    clean = all(r["status"] == "passed" for r in baseline)
    increasing = all(
        check["missed"] == 0 and check["unavailable"] == 0
        for check in (loading, temperature)
    )
    partial_ard = overall["partial_pressure_ARD_pct"]
    bound = overall["partial_pressure_ARD_lower_bound_pct"]
    total_ard = overall["total_pressure_ARD_pct"]
    if not clean or not increasing or (bound is not None and bound > ARD_LIMIT):
        verdict = "No-Go"
    elif overall["partial_pressure_targets"] == len(experimental):
        verdict = "Go" if partial_ard <= ARD_LIMIT else "No-Go"
    else:
        verdict = "Undecided: partial-pressure observations unavailable"

    all_rows = baseline + branch_rows
    diagnostics = {}
    arms = ["equivalent-molality-K"]
    if any(
        ard is not None and ard > ARD_LIMIT for ard in (partial_ard, bound, total_ard)
    ):
        arms += ["water-HS-kij-zero", "HS-Born-diameter-half", "HS-segment-count-1"]
    baseline_by_case = {r["case"]: r for r in experimental}
    for arm in arms:
        trial = calculate(inputs, probe, arm)
        all_rows.extend(trial)
        matched = [
            (r, baseline_by_case[r["case"]])
            for r in trial
            if r["status"] == baseline_by_case[r["case"]]["status"] == "passed"
        ]
        diagnostics[arm] = {
            **metrics(trial),
            "matched_rows": len(matched),
            "median_liquid_sulfur_as_HS_pct": 100
            * median(r["acid_as_HS_fraction"] for r, _ in matched)
            if matched
            else None,
            "max_abs_partial_pressure_shift_pct": max(
                (
                    100 * abs(r["p_H2S_pred_Pa"] / b["p_H2S_pred_Pa"] - 1)
                    for r, b in matched
                ),
                default=None,
            ),
        }

    fields = list(dict.fromkeys(key for row in all_rows for key in row))
    with (HERE / "results.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)
    refined_rows = [
        r
        for r in branch_rows
        if r["arm"] == "baseline-branch-seed" and r["loading_mol_per_mol"] == 1.4
    ]
    summary = dict(
        engine=engine,
        ard_limit_pct=ARD_LIMIT,
        verdict=verdict,
        comparison_pressure_note="Both Table 3 datasets provide total pressure. Lower bound uses p_H2S,exp <= p_total,exp.",
        convergence={
            status: sum(r["status"] == status for r in baseline)
            for status in ("passed", "missed", "unavailable")
        },
        experiment=overall,
        by_source=breakdown(experimental, "series"),
        by_temperature=breakdown(experimental, "isotherm_K"),
        by_source_and_temperature=breakdown(experimental, "series", "isotherm_K"),
        monotonicity=dict(
            loading=loading,
            temperature=temperature,
            vapor_branch_probe_temperature=monotonicity(
                refined_rows, "loading_mol_per_mol", "T_K"
            ),
        ),
        diagnostics=diagnostics,
    )
    document = json.dumps(summary, indent=2, allow_nan=False) + "\n"
    (HERE / "summary.json").write_text(document)
    print(
        json.dumps(
            dict(
                verdict=verdict, convergence=summary["convergence"], experiment=overall
            )
        )
    )


if __name__ == "__main__":
    main()

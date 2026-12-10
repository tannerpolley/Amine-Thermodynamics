"""Check isothermal and caloric responses of the two #482 reciprocal-temperature slopes."""

import argparse
from copy import deepcopy
from hashlib import sha256
from importlib import import_module
from itertools import product
from math import fsum, ulp
from pathlib import Path

import numpy as np
from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R

from analyses.amines import fit, wheel
from analyses.amines.model import with_parameter_values
from analyses.amines.properties import first_actions, observable

PROTOTYPES = "analyses.amines.results.prototype"
study = import_module(f"{PROTOTYPES}.epcsaft-salting-out-co2-ion.study")
stripper = import_module(f"{PROTOTYPES}.mea-stripper-gates.evaluate")
INPUTS = stripper.HERE / "column-inputs/PAS-prime"
WHEEL = "9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08"
POINT = "51209d174d2b823d25ce7a81e9161a2106c1e979a1c988089a280de58638cedd"
TARGETS = ((study.CARB, study.WATER), (study.CO2, study.MEAH))
SLOPES = (-225.0, 225.0)
PIVOT = 313.15
TOLERANCES = {"2a": 1e-11, "2b": 1e-7, "2c.1": 1e-9, "2c.2_H": 1e-9, "2c.2_Cp": 1e-6}
PHASE_STEP_K = 1e-3
LIQUID_STEP_K = 1e-2


def slope_point(point, pair, slope):
    mapping = deepcopy(point["parameters"])
    identity = study.pair_id(pair)
    node = next(block for block in mapping["pairs"]
                if {block["component_id_a"], block["component_id_b"]} == set(pair))
    intercept, = [item for item in node["coefficients"] if item["identity"] == identity]
    slope_id = identity + "/reciprocal_temperature_slope"
    node["coefficients"].append(dict(
        intercept, identity=slope_id, family="k_ij_reciprocal_temperature_slope",
        provenance=dict(source_id="prototype-482", locator="https://github.com/tannerpolley/Amine-Thermodynamics/issues/482"),
        source_sha256=f"sha256:{POINT}", value=dict(magnitude=slope, unit="kelvin"),
        reference_temperature=dict(magnitude=PIVOT, unit="kelvin"),
    ))
    return dict(point, parameters=mapping), intercept["value"]["magnitude"]


def compare(actual, expected, tolerance, *, scale=None):
    error = abs(actual - expected)
    scale = abs(expected) if scale is None else scale
    relative = error / scale if scale else (0.0 if error == 0 else None)
    return dict(actual=actual, expected=expected, abs_error=error, rel_error=relative,
                passed=relative is not None and relative <= tolerance)


def solve(spec, problem):
    result = study.eq.solve_equilibrium(spec.model, problem)
    if not result.requested_tolerance_met:
        raise ValueError(f"{problem.T} K: {result.message}, residual {result.convergence.residual}")
    return result


def read_properties(spec, problem, result, *names):
    return [value for value, _ in first_actions(
        spec.model, problem, result, [observable(name, 0) for name in names], [(0., 0., None)])[0]]


def liquid_state(spec, T, result):
    return spec.model.state(T, rho=result.molar_densities[0], x=result.phase_mole_fractions(0))


def isothermal(values):
    return {name: compare(actual, expected, TOLERANCES["2a"]) for name, actual, expected in values}


def ideal_enthalpy(record, T):
    if record["representation"] == "cp_polynomial":
        t0 = record["enthalpy_entropy_anchor_k"]
        return record["enthalpy_anchor_j_per_mol"] + fsum(
            a * (T-t0)**i / i for i, a in enumerate(record["coefficients"], 1))
    if record["representation"] == "shomate":
        a, b, c, d, e, f, _, h = record["coefficients"]
        t = T / 1000
        return record["formation_enthalpy_j_per_mol"] + 1000 * (
            a*t + b*t**2/2 + c*t**3/3 + d*t**4/4 - e/t + f - h)
    raise ValueError(f"Unsupported ideal-gas anchor {record['representation']}")


def reference_contractions(result):
    return {row.reaction_index: row.terminal_contraction for row in result.neutral_reference_diagnostics}


def contraction_slopes(low, high, step, n_reactions):
    lower, upper = map(reference_contractions, (low, high))
    return np.asarray([(upper[i]-lower[i])/(2*step) for i in range(n_reactions)])


def assemble_enthalpy(ids, records, reactions, T, result, h_res, reference_slopes):
    """Complete the ideal enthalpies from the reaction contractions and neutral anchors."""
    known = [i for i, name in enumerate(ids) if name in records]
    unknown = [i for i, name in enumerate(ids) if name not in records]
    h = np.zeros(len(ids))
    h[known] = [ideal_enthalpy(records[ids[i]], T) for i in known]
    nu = np.asarray([[row["stoichiometry"][name] for name in ids] for row in reactions])
    log_k_slopes = [(-law["b"] / T**2 + law["c"] / T + law["d"]
                     - 2 * law["e"] / T**3 + 2 * law["f"] * T)
                    for law in (row["correlation"] for row in reactions)]
    heat = R * T**2 * (np.asarray(log_k_slopes) + reference_slopes) + R * T * nu.sum(axis=1)
    h[unknown], _, rank, _ = np.linalg.lstsq(nu[:, unknown], heat - nu @ h, rcond=None)
    if rank != len(reactions):
        raise ValueError("The retained reaction laws cannot complete the ionic enthalpies")
    return float(result.amounts[0] * (np.dot(result.phase_mole_fractions(0), h) + h_res))


def check_pair(point, pair, slope):
    active_point, intercept = slope_point(point, pair, slope)
    active = study.ROUTE.bind(active_point)
    identity = study.pair_id(pair)
    records = fit.read(INPUTS / "ideal-gas-thermochemistry.json")["components"]
    reactions = fit.read(INPUTS / "engine-reactions.json")["reactions"]
    out = dict(pair=pair, slope_K=slope, states=[])
    for T in (313.15, 353.15, 373.15, 393.15):
        row = dict(T_K=T)
        out["states"].append(row)
        effective = intercept + slope * (1/T - 1/PIVOT)
        static = study.ROUTE.bind(dict(point, parameters=with_parameter_values(
            point["parameters"], {identity: effective})))
        problem = stripper.bubble(active, T, .25, .30)
        center = solve(active, problem)
        x, rho = center.phase_mole_fractions(0), center.molar_densities[0]
        a = liquid_state(active, T, center)
        b = static.model.state(T, rho=rho, x=x)
        dt = PHASE_STEP_K
        plus, minus = (active.model.state(T+d, rho=rho, x=x).residual_helmholtz for d in (dt, -dt))
        h_fd = -R*T*T*(plus-minus)/(2*dt) + R*T*(a.compressibility_factor-1)
        row.update(effective_kij=effective, bubble_residual=center.convergence.residual,
                   **{"2b": compare(a.residual_enthalpy, h_fd, TOLERANCES["2b"])})
        if T != 373.15:
            row["2a_state"] = isothermal([("pressure_Pa", a.pressure, b.pressure), *(
                (name, av, bv) for name, av, bv in zip(
                    active.parameters.component_ids, a.log_fugacity_coefficient, b.log_fugacity_coefficient, strict=True))])
        if T not in (313.15, 373.15):
            continue
        retained = solve(static, problem)
        nl, nl_static = center.amounts[0], retained.amounts[0]
        row["2a_bubble"] = isothermal([
            ("bubble_Pa", center.pressure, retained.pressure),
            ("pCO2_Pa", center.pressure * center.phase_mole_fractions(1)[0],
             retained.pressure * retained.phase_mole_fractions(1)[0]),
            ("N_liquid_mol", nl, nl_static), ("rho_liquid_mol_m3", rho, retained.molar_densities[0]),
            *((name, nl * xi, nl_static * xj) for name, xi, xj in zip(
                active.parameters.component_ids, x, retained.phase_mole_fractions(0), strict=True)),
        ])
        enthalpy, = read_properties(active, problem, center, "SystemEnthalpy")
        enthalpy_static, = read_properties(static, problem, retained, "SystemEnthalpy")
        row["system_enthalpy_J_per_mol_MEA"] = enthalpy
        row["static_system_enthalpy_J_per_mol_MEA"] = enthalpy_static
        row["system_enthalpy_ulp_J_per_mol_MEA"] = ulp(enthalpy)
        P = 1.05 * center.pressure
        dt = LIQUID_STEP_K
        liquid = [study.low.make_liquid_problem(problem, P, center) for _ in range(3)]
        for lp, offset in zip(liquid, (-dt, 0., dt), strict=True):
            lp.T = T + offset
        low, mid, high = (solve(active, lp) for lp in liquid)
        h_low, = read_properties(active, liquid[0], low, "SystemEnthalpy")
        h_high, = read_properties(active, liquid[2], high, "SystemEnthalpy")
        cp, = read_properties(active, liquid[1], mid, "EquilibriumIsobaricHeatCapacity")
        feed_basis = fsum(problem.feed.values.values()) / problem.feed.values[study.MEA]
        row.update(fixed_P_Pa=P, N_feed_per_mol_MEA=feed_basis, Cp_J_mol_feed_K=cp,
                   fixed_P_residuals=[item.convergence.residual for item in (low, mid, high)])
        row["2c.2_Cp"] = compare(feed_basis*cp, (h_high-h_low)/(2*dt), TOLERANCES["2c.2_Cp"])
        ref_slopes = contraction_slopes(low, high, dt, len(reactions))
        independent = assemble_enthalpy(active.parameters.component_ids, records, reactions, T, center,
                                        a.residual_enthalpy, ref_slopes)
        row["2c.2_H"] = compare(enthalpy, independent, TOLERANCES["2c.2_H"])
        static_low, static_high = (solve(static, liquid[i]) for i in (0, 2))
        static_slopes = contraction_slopes(static_low, static_high, dt, len(reactions))
        independent_static = assemble_enthalpy(
            active.parameters.component_ids, records, reactions, T, center, b.residual_enthalpy, static_slopes)
        residual_delta = nl * (a.residual_enthalpy - b.residual_enthalpy)
        reference_delta = independent - independent_static - residual_delta
        total_delta = residual_delta + reference_delta
        row["reaction_reference_diagnostic"] = dict(
            contraction_slope_delta_per_K=(ref_slopes-static_slopes).tolist(),
            residual_enthalpy_delta_J_per_mol_MEA=residual_delta,
            reference_enthalpy_delta_J_per_mol_MEA=reference_delta,
            total_enthalpy_delta_J_per_mol_MEA=total_delta,
        )
        row["2c.1"] = compare(enthalpy - enthalpy_static, total_delta, TOLERANCES["2c.1"],
                              scale=max(abs(enthalpy), abs(enthalpy_static)))
    return out


def checks(result):
    for row in result["states"]:
        for name, comparison in row.items():
            if name.startswith("2a"):
                yield from ((name, item) for item in comparison.values())
            elif name in TOLERANCES:
                yield name, comparison


def verified_point():
    if wheel.verify() != WHEEL:
        raise ValueError("These verification checks require the a8a8c44f Engine wheel")
    path = study.HERE / "S2-B-point.json.gz"
    if sha256(path.read_bytes()).hexdigest() != POINT:
        raise ValueError("The retained S2-B endpoint differs from the accepted input")
    return fit.read(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    point = verified_point()
    results = [check_pair(point, pair, slope) for pair, slope in product(TARGETS, SLOPES)]
    fit.save(args.output, dict(
        wheel=dict(version="0.2.2", commit=wheel.engine_commit(), sha256=WHEEL),
        endpoint_sha256=POINT, endpoint_fingerprint=fit.fingerprint(point),
        inputs_sha256={name: sha256((INPUTS / name).read_bytes()).hexdigest()
                       for name in ("engine-reactions.json", "ideal-gas-thermochemistry.json")},
        probe_conditions=dict(pivot_K=PIVOT, unloaded_MEA_mass_fraction=.30, CO2_loading_mol_per_mol_MEA=.25,
                              analytical_MEA_mol=1., phase_step_K=PHASE_STEP_K, liquid_step_K=LIQUID_STEP_K),
        tolerances=TOLERANCES, cases=results,
    ))
    if any(not item["passed"] for result in results for _, item in checks(result)):
        raise SystemExit(f"Reciprocal-temperature slope verification missed a tolerance. Evidence: {args.output}")


if __name__ == "__main__":
    main()

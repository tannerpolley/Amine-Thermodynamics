"""Low-hanging zero-parameter evaluation suite on the four frozen Paper 1 models.

Evaluates the frozen reported endpoints (MEA, DEA, MDEA, AMP) on the locked
epcsaft==0.1.2 (38fba6d4) wheel with zero new fitting:
  Block 1: Pocket FPE / dissertation referee checks on already-curated data
           (Hilliard 2008 MEA/H2O volatility, Hartono 2013 y_AMP, Wong 2016
            free CO2(aq) + N2O-analogy physical CO2 Henry's constant, and
            Lee & Lee 1998 MEAH+Cl- aqueous vapor pressure).
  Block 2: Four-amine engineering screening comparison (30 wt% MEA/DEA/AMP,
           30 & 50 wt% MDEA): cyclic capacity, dH_abs, Cp_eq, volatility,
           and minimum thermodynamic reboiler duty decomposition.
  Block 3: Zero-parameter binary amine blend smoke test (MEA+MDEA, DEA+MDEA,
           AMP+MDEA, MEA+AMP, DEA+AMP) + Austgen et al. (1991) Tables III & IV.
"""

from __future__ import annotations

import copy
import csv
import json
import math
import os
import sys
import time
import warnings
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[5]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# Keep compute footprint lean and deterministic.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("AGENT_HEAVY_CORES", "3")

import epcsaft
import numpy as np
from epcsaft import equilibrium as eq, regression as reg
from scipy.optimize import brentq

from analyses.amines import amp, dea, fit, mdea, mea, salt
from analyses.amines.model import target_identity, with_parameter_values
from analyses.amines.wheel import ROOT, engine_commit, verify

OUT_DIR = Path(__file__).resolve().parent
R_GAS = epcsaft.GAS_CONSTANT_J_PER_MOL_K
M_CO2 = 0.0440095  # kg/mol (matches parameter record)
M_WATER = 0.01801528  # kg/mol (matches parameter record)
SHARED_SPECIES = {
    "water",
    "carbon-dioxide",
    "bicarbonate-anion",
    "carbonate-anion",
    "hydronium-cation",
    "hydroxide-anion",
}
AMINE_IDS = {
    "mea": "monoethanolamine",
    "dea": "diethanolamine",
    "mdea": "methyldiethanolamine",
    "amp": "aminomethylpropanol",
}
AMINE_MODS = {"mea": mea, "dea": dea, "mdea": mdea, "amp": amp}


# ---------------------------------------------------------------------------
# Helpers: statistics, CSV output, model loaders
# ---------------------------------------------------------------------------


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0].keys())
    for row in rows[1:]:
        for k in row:
            if k not in fieldnames:
                fieldnames.append(k)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def score_series(pairs: list[tuple[float, float]]) -> dict[str, Any]:
    """Compute AARD (%), signed relative bias (%), RMSE, MAE for (obs, pred) pairs."""
    if not pairs:
        return dict(n=0, aard_pct=None, signed_bias_pct=None, rmse=None, mae=None, max_abs_rel_pct=None)
    obs = np.asarray([p[0] for p in pairs], dtype=float)
    pred = np.asarray([p[1] for p in pairs], dtype=float)
    diff = pred - obs
    rel = 100.0 * (pred / obs - 1.0)
    return dict(
        n=len(pairs),
        aard_pct=float(np.mean(np.abs(rel))),
        signed_bias_pct=float(np.mean(rel)),
        rmse=float(np.sqrt(np.mean(diff**2))),
        mae=float(np.mean(np.abs(diff))),
        max_abs_rel_pct=float(np.max(np.abs(rel))),
    )


def load_reported_models() -> dict[str, dict[str, Any]]:
    models = {}
    for name, mod in AMINE_MODS.items():
        decl = mod.FIT_SETS["reported"]
        pt, sel = fit.retained_endpoint(decl)
        spec = fit.route_for(decl).bind(pt)
        masses = {
            c["component_id"]: float(c["fixed"]["molar_mass"]["value"]["magnitude"])
            for c in pt["parameters"]["components"]
        }
        # Grab a template reactive bubble problem with full aqueous reactions and neutral ref
        tmpl = next(
            p
            for p in spec.problems.values()
            if p.reactions and len(p.phases) == 2 and p.feed.values.get("carbon-dioxide", 0) > 0
        )
        # Widen reaction correlation temperature bounds slightly only for evaluation beyond 393.15 if needed
        # (we stay strictly within [293.15, 393.2] K, which is inside or at the record window).
        models[name] = dict(
            name=name,
            amine_id=AMINE_IDS[name],
            declaration=decl,
            point=pt,
            selection=sel,
            spec=spec,
            masses=masses,
            bubble_template=tmpl,
        )
    return models


def load_pas_prime_point(mea_entry: dict[str, Any]) -> dict[str, Any]:
    """Build #450 PAS' endpoint by applying retained PAS-prime coordinates (including coupled targets) to Fit A."""
    csv_path = ROOT / "analyses/amines/results/prototype/mea-loading-error/parameters.csv"
    updates: dict[str, float] = {}
    with csv_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["arm"] == "PAS-prime" and row["selected"] == "True":
                updates[row["parameter"]] = float(row["value"])
    if not updates:
        raise RuntimeError(f"Could not find selected PAS-prime parameters in {csv_path}")
    pt = copy.deepcopy(mea_entry["point"])
    coord_by_id = {c["identity"]: c for c in pt["coordinates"]}
    expanded: dict[str, float] = {}
    for param_id, value in updates.items():
        coord = coord_by_id.get(param_id)
        if coord is None:
            expanded[param_id] = value
        else:
            for family, target, factor in coord["targets"]:
                expanded[target_identity(pt["parameters"], family, target)] = value * float(factor)
    pt["parameters"] = with_parameter_values(pt["parameters"], expanded)
    return pt


def make_bubble_problem(
    template: eq.Problem,
    T_K: float,
    feed: dict[str, float],
    P_guess_Pa: float = 1e4,
    *,
    T_min: float = 293.15,
    T_max: float = 403.15,
) -> eq.Problem:
    pb = copy.copy(template)
    pb.T = float(T_K)
    pb.P = eq.Free(float(P_guess_Pa))
    pb.feed = eq.Amounts({k: float(v) for k, v in feed.items()})
    # Ensure reaction T bounds cover the evaluated temperature cleanly (e.g. 303.15 K Wong rows).
    rxns = []
    for r in template.reactions:
        rc = copy.copy(r)
        law = r.correlation
        rc.correlation = eq.ReactionLogPolynomial(
            a=law.a,
            b=law.b,
            c=law.c,
            d=law.d,
            e=law.e,
            f=law.f,
            reference_temperature=law.reference_temperature,
            temperature_min=min(law.temperature_min, T_min),
            temperature_max=max(law.temperature_max, T_max),
            standard_state_id=law.standard_state_id,
        )
        rxns.append(rc)
    pb.reactions = rxns
    return pb


def make_liquid_problem(bubble_problem: eq.Problem, P_Pa: float, bubble_res: eq.EquilibriumResult | None = None) -> eq.Problem:
    pl = copy.copy(bubble_problem)
    liq = copy.copy(bubble_problem.phases[0])
    liq.amount = eq.Free()
    if bubble_res is not None and bubble_res.requested_tolerance_met:
        liq.composition_guess = bubble_res.phase_mole_fractions(0)
        liq.packing_guess = bubble_res.packing_fractions[0]
    pl.phases = [liq]
    pl.P = float(P_Pa)
    return pl


def solve_with_fallback(
    model: epcsaft.Mixture,
    problem: eq.Problem,
    start: eq.EquilibriumResult | None = None,
    p_guesses: tuple[float, ...] = (1e4, 1e5, 1e3, 5e5),
) -> eq.EquilibriumResult:
    res = eq.solve_equilibrium(model, problem, start=start)
    if res.requested_tolerance_met:
        return res
    # Retry without warm start if warm start failed
    if start is not None:
        res2 = eq.solve_equilibrium(model, problem)
        if res2.requested_tolerance_met:
            return res2
    if isinstance(problem.P, eq.Free):
        for pg in p_guesses:
            pb = copy.copy(problem)
            pb.P = eq.Free(pg)
            r = eq.solve_equilibrium(model, pb)
            if r.requested_tolerance_met:
                return r
    return res


def max_abs_residual(res: eq.EquilibriumResult) -> float | None:
    if not res.residuals:
        return None
    return float(max(abs(x) for x in res.residuals))


# ---------------------------------------------------------------------------
# Block 1.1: Hilliard (2008) loaded MEA & H2O volatility
# ---------------------------------------------------------------------------


def run_block1_hilliard_volatility(mea_entry: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    csv_path = ROOT / "data/reference/MEA/observations/vapor_liquid_equilibrium/Hilliard_2008_VLE.csv"
    spec = mea_entry["spec"]
    cids = list(spec.parameters.component_ids)
    idx_co2 = cids.index("carbon-dioxide")
    idx_mea = cids.index("monoethanolamine")
    idx_h2o = cids.index("water")
    w_per_kg = 1.0 / mea_entry["masses"]["water"]

    rows_out: list[dict[str, Any]] = []
    passed = missed = unavailable = 0

    with csv_path.open(newline="", encoding="utf-8") as fh:
        src_rows = list(csv.DictReader(fh))

    for idx, r in enumerate(src_rows, start=1):
        T_C = float(r["temperature"])
        T_K = T_C + 273.15
        m_mea = float(r["source_molality_mol_per_kg_water"])
        w_nom = float(r["MEA_weight_fraction_nominal"])
        w_calc = float(r["MEA_weight_fraction_calculation"])
        alpha = float(r["CO2_loading"])
        p_co2_obs = float(r["CO2_pressure"])
        p_mea_obs = float(r["MEA_pressure"])
        p_h2o_obs = float(r["H2O_pressure"])
        p_tot_obs = float(r["total_pressure"])

        feed = {
            "water": w_per_kg,
            "monoethanolamine": m_mea,
            "carbon-dioxide": alpha * m_mea,
        }
        pb = make_bubble_problem(mea_entry["bubble_template"], T_K, feed, P_guess_Pa=max(1000.0, p_tot_obs * 1000.0))
        try:
            res = solve_with_fallback(spec.model, pb)
            ok = bool(res.success and res.requested_tolerance_met)
            if ok:
                passed += 1
                yv = res.phase_mole_fractions(1)
                P_kPa = res.pressure / 1000.0
                p_co2_pred = yv[idx_co2] * P_kPa
                p_mea_pred = yv[idx_mea] * P_kPa
                p_h2o_pred = yv[idx_h2o] * P_kPa
                status = "Available"
            else:
                missed += 1
                P_kPa = p_co2_pred = p_mea_pred = p_h2o_pred = None
                status = f"NotConverged:{res.message}"
            res_max = max_abs_residual(res)
        except Exception as exc:
            unavailable += 1
            ok = False
            P_kPa = p_co2_pred = p_mea_pred = p_h2o_pred = None
            res_max = None
            status = f"Exception:{type(exc).__name__}:{exc}"

        rows_out.append(
            dict(
                row_index=idx,
                source_solution=r["source_solution"],
                T_series_C=float(r["temperature_series_C"]),
                T_K=round(T_K, 4),
                w_MEA_nominal=w_nom,
                w_MEA_actual=round(w_calc, 6),
                molality_mol_kg_w=m_mea,
                alpha=alpha,
                p_MEA_obs_kPa=p_mea_obs,
                p_MEA_pred_kPa=p_mea_pred,
                p_MEA_rel_err_pct=(100.0 * (p_mea_pred / p_mea_obs - 1.0)) if p_mea_pred is not None else None,
                p_H2O_obs_kPa=p_h2o_obs,
                p_H2O_pred_kPa=p_h2o_pred,
                p_H2O_rel_err_pct=(100.0 * (p_h2o_pred / p_h2o_obs - 1.0)) if p_h2o_pred is not None else None,
                p_CO2_obs_kPa=p_co2_obs,
                p_CO2_pred_kPa=p_co2_pred,
                p_CO2_rel_err_pct=(100.0 * (p_co2_pred / p_co2_obs - 1.0)) if p_co2_pred is not None else None,
                P_tot_obs_kPa=p_tot_obs,
                P_tot_pred_kPa=P_kPa,
                P_tot_rel_err_pct=(100.0 * (P_kPa / p_tot_obs - 1.0)) if P_kPa is not None else None,
                status=status,
                max_residual=res_max,
            )
        )

    avail = [x for x in rows_out if x["status"] == "Available"]

    def subset_stats(subset: list[dict[str, Any]]) -> dict[str, Any]:
        return dict(
            n=len(subset),
            p_MEA=score_series([(x["p_MEA_obs_kPa"], x["p_MEA_pred_kPa"]) for x in subset]),
            p_H2O=score_series([(x["p_H2O_obs_kPa"], x["p_H2O_pred_kPa"]) for x in subset]),
            p_CO2=score_series([(x["p_CO2_obs_kPa"], x["p_CO2_pred_kPa"]) for x in subset]),
            P_tot=score_series([(x["P_tot_obs_kPa"], x["P_tot_pred_kPa"]) for x in subset]),
        )

    by_T = {
        f"{int(t)}C": subset_stats([x for x in avail if x["T_series_C"] == t])
        for t in sorted({x["T_series_C"] for x in avail})
    }
    by_w = {
        f"{int(round(w * 100))}wt": subset_stats([x for x in avail if x["w_MEA_nominal"] == w])
        for w in sorted({x["w_MEA_nominal"] for x in avail})
    }
    loading_bands = [
        ("low_alpha_lt_0.25", lambda a: a < 0.25),
        ("mid_alpha_0.25_to_0.40", lambda a: 0.25 <= a < 0.40),
        ("high_alpha_ge_0.40", lambda a: a >= 0.40),
    ]
    by_alpha = {
        label: subset_stats([x for x in avail if fn(x["alpha"])]) for label, fn in loading_bands
    }

    summary = dict(
        total=len(rows_out),
        passed=passed,
        missed=missed,
        unavailable=unavailable,
        overall=subset_stats(avail),
        by_temperature=by_T,
        by_concentration=by_w,
        by_loading=by_alpha,
    )
    return rows_out, summary


# ---------------------------------------------------------------------------
# Block 1.2: Hartono (2013) Table 3 AMP vapor-phase composition (y_AMP)
# ---------------------------------------------------------------------------


def run_block1_amp_volatility(amp_entry: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    csv_path = ROOT / "analyses/amp_transfer/inputs/hartono-2013-table-3.csv"
    spec = amp_entry["spec"]
    params = spec.parameters
    model = spec.model
    cids = list(params.component_ids)
    idx_amp = cids.index("aminomethylpropanol")

    with csv_path.open(newline="", encoding="utf-8") as fh:
        src_rows = list(csv.DictReader(fh))

    rows_out: list[dict[str, Any]] = []
    passed = missed = unavailable = 0
    rxn_passed = 0
    max_reactive_diff = 0.0

    # Build a reactive zero-CO2 template for cross-check (R1 + AMP-dissociation)
    zero_co2_rxns = [
        r for r in amp_entry["bubble_template"].reactions if "carbon-dioxide" not in r.stoichiometry and "carbamate-anion" not in r.stoichiometry and "bicarbonate-anion" not in r.stoichiometry and "carbonate-anion" not in r.stoichiometry
    ]
    nref_rxn = spec.spec["chemistry"]["neutral_references"]["aqueous"]

    for r in src_rows:
        row_id = int(r["row"])
        t_C = float(r["t_C"])
        T_K = t_C + 273.15
        P_obs_kPa = float(r["P_kPa"])
        x_amp = float(r["x_AMP"])
        y_amp_obs = float(r["y_AMP"])

        try:
            pred_y = reg.predict(model, amp.binary_bubble(params, r, "vapor_composition"))
            pred_p = reg.predict(model, amp.binary_bubble(params, r, "pressure"))
            ok_y = pred_y.status.name == "Available" and pred_y.requested_tolerance_met is not False
            ok_p = pred_p.status.name == "Available" and pred_p.requested_tolerance_met is not False
            if ok_y and ok_p:
                passed += 1
                y_pred = float(pred_y.value)
                p_pred_kPa = float(pred_p.value) / 1000.0
                status = "Available"
            else:
                missed += 1
                y_pred = float(pred_y.value) if ok_y else None
                p_pred_kPa = float(pred_p.value) / 1000.0 if ok_p else None
                status = f"NotConverged:y={pred_y.status.name},P={pred_p.status.name}"
        except Exception as exc:
            unavailable += 1
            y_pred = p_pred_kPa = None
            status = f"Exception:{type(exc).__name__}:{exc}"

        # Reactive zero-CO2 cross-check (water + AMP + AMPH+ + H3O+ + OH-)
        y_pred_rxn = None
        rxn_list = []
        for rx in zero_co2_rxns:
            law = rx.correlation
            rxn_list.append(
                dict(
                    name=rx.name,
                    stoichiometry=dict(rx.stoichiometry),
                    reference=dict(
                        source_basis=rx.reference.source_basis.name,
                        reference_pressure_pa=rx.reference.reference_pressure_pa,
                    ),
                    correlation=eq.ReactionLogPolynomial(
                        a=law.a,
                        b=law.b,
                        c=law.c,
                        d=law.d,
                        e=law.e,
                        f=law.f,
                        reference_temperature=law.reference_temperature,
                        temperature_min=min(law.temperature_min, 293.15),
                        temperature_max=max(law.temperature_max, 403.15),
                        standard_state_id=law.standard_state_id,
                    ),
                )
            )
        prob_rxn = eq.problem_from_mapping(
            dict(
                T=T_K,
                P=dict(free=True, guess=P_obs_kPa * 1000.0),
                feed=dict(basis="amounts", values={"aminomethylpropanol": x_amp, "water": 1.0 - x_amp}),
                phases=[
                    dict(
                        name="L",
                        kind="liquid",
                        support=[
                            "aminomethylpropanol",
                            "water",
                            "protonated-aminomethylpropanol",
                            "hydronium-cation",
                            "hydroxide-anion",
                        ],
                    ),
                    dict(
                        name="V",
                        kind="vapor",
                        support=["aminomethylpropanol", "water"],
                        amount=dict(status="pinned", value=0.0),
                    ),
                ],
                reactions=rxn_list,
                neutral_reference=nref_rxn,
                row_tolerance=1e-10,
            )
        )
        rr = eq.solve_equilibrium(model, prob_rxn)
        if rr.requested_tolerance_met:
            rxn_passed += 1
            y_pred_rxn = float(rr.phase_mole_fractions(1)[idx_amp])
            if y_pred is not None:
                max_reactive_diff = max(max_reactive_diff, abs(y_pred_rxn - y_pred))

        rows_out.append(
            dict(
                row=row_id,
                T_band_C=round(t_C / 20.0) * 20,
                t_C=t_C,
                T_K=round(T_K, 4),
                x_AMP=x_amp,
                y_AMP_obs=y_amp_obs,
                y_AMP_pred=y_pred,
                y_AMP_rel_err_pct=(100.0 * (y_pred / y_amp_obs - 1.0)) if y_pred is not None else None,
                y_AMP_pred_reactive=y_pred_rxn,
                P_obs_kPa=P_obs_kPa,
                P_pred_kPa=p_pred_kPa,
                P_rel_err_pct=(100.0 * (p_pred_kPa / P_obs_kPa - 1.0)) if p_pred_kPa is not None else None,
                status=status,
            )
        )

    avail = [x for x in rows_out if x["status"] == "Available"]
    by_T = {
        f"{int(t)}C": dict(
            n=len(sub := [x for x in avail if x["T_band_C"] == t]),
            y_AMP=score_series([(x["y_AMP_obs"], x["y_AMP_pred"]) for x in sub]),
            P=score_series([(x["P_obs_kPa"], x["P_pred_kPa"]) for x in sub]),
        )
        for t in sorted({x["T_band_C"] for x in avail})
    }
    summary = dict(
        role="fitted_binary_calibration_replay_with_reactive_consistency_check",
        total=len(rows_out),
        passed=passed,
        missed=missed,
        unavailable=unavailable,
        overall_y_AMP=score_series([(x["y_AMP_obs"], x["y_AMP_pred"]) for x in avail]),
        overall_P=score_series([(x["P_obs_kPa"], x["P_pred_kPa"]) for x in avail]),
        by_temperature=by_T,
        reactive_cross_check_passed=rxn_passed,
        max_abs_y_AMP_reactive_minus_neutral=max_reactive_diff,
    )
    return rows_out, summary


# ---------------------------------------------------------------------------
# Block 1.3: Wong (2016) free CO2(aq) & N2O-analogy unloaded physical CO2 Henry
# ---------------------------------------------------------------------------


def run_block1_physical_co2(
    mea_entry: dict[str, Any], pas_prime_pt: dict[str, Any]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    spec_a = mea_entry["spec"]
    spec_p = fit.route_for(mea_entry["declaration"]).bind(pas_prime_pt)
    models_pair = [("FitA", spec_a), ("PAS_prime", spec_p)]

    cids = list(spec_a.parameters.component_ids)
    idx_co2 = cids.index("carbon-dioxide")
    m_mea = mea_entry["masses"]["monoethanolamine"]
    m_h2o = mea_entry["masses"]["water"]

    rows_out: list[dict[str, Any]] = []

    # Part A: Wong (2016) loaded 30 wt% MEA free molecular CO2(aq)
    wong_path = ROOT / "data/reference/MEA/observations/liquid_speciation/Wong_2016_physical_CO2_solubility_30wt.csv"
    with wong_path.open(newline="", encoding="utf-8") as fh:
        wong_rows = list(csv.DictReader(fh))

    wong_counts = {label: dict(passed=0, missed=0, unavailable=0) for label, _ in models_pair}
    wong_by_model = {label: [] for label, _ in models_pair}

    for r in wong_rows:
        T_K = float(r["temperature_K"])
        w_mea = float(r["mea_mass_fraction"])
        P_Pa = float(r["pressure_Pa"])
        alpha = float(r["co2_loading_mol_per_mol_mea"])
        c_obs = float(r["free_co2_concentration_mol_L"])
        H_obs = float(r["henry_constant_kPa_L_per_mol"])

        n_mea = 1.0
        n_h2o = ((1.0 - w_mea) / w_mea) * (m_mea / m_h2o)
        feed = {"monoethanolamine": n_mea, "water": n_h2o, "carbon-dioxide": alpha * n_mea}

        for label, sp in models_pair:
            pb = make_bubble_problem(mea_entry["bubble_template"], T_K, feed, P_guess_Pa=max(1e4, P_Pa))
            pl = make_liquid_problem(pb, P_Pa)
            # Pure-CO2 vapor fugacity at (T_K, P_Pa) to convert Wong Table 3 apparent P_cell/c_CO2
            # onto a consistent fugacity basis f_CO2^V(T, P_obs)/c_CO2_obs [kPa L/mol == Pa m3/mol].
            st_v_co2 = sp.model.state(T_K, P=P_Pa, x={"carbon-dioxide": 1.0}, phase="vapor")
            phi_co2_v = math.exp(float(st_v_co2.log_fugacity_coefficient[idx_co2]))
            H_obs_fug = float((P_Pa * phi_co2_v / 1000.0) / c_obs)
            try:
                res_l = solve_with_fallback(sp.model, pl)
                if res_l.success and res_l.requested_tolerance_met:
                    wong_counts[label]["passed"] += 1
                    xl = res_l.phase_mole_fractions(0)
                    rho_l = res_l.molar_densities[0]  # mol/m3
                    c_pred = float(xl[idx_co2] * rho_l / 1000.0)  # mol/L
                    st_l = sp.model.state(T_K, rho=rho_l, x=xl)
                    phi_co2_l = math.exp(st_l.log_fugacity_coefficient[idx_co2])
                    # Model physical Henry constant in loaded liquid: f_CO2_L / c_CO2_free [kPa L/mol == Pa m3/mol]
                    f_co2_Pa = xl[idx_co2] * P_Pa * phi_co2_l
                    H_phys_model = float((f_co2_Pa / 1000.0) / c_pred) if c_pred > 0 else None
                    H_app_pred = float((P_Pa / 1000.0) / c_pred) if c_pred > 0 else None
                    status = "Available"
                else:
                    wong_counts[label]["missed"] += 1
                    c_pred = H_phys_model = H_app_pred = None
                    status = f"NotConverged:{res_l.message}"
            except Exception as exc:
                wong_counts[label]["unavailable"] += 1
                c_pred = H_phys_model = H_app_pred = None
                status = f"Exception:{type(exc).__name__}:{exc}"

            # Bubble p_CO2 diagnostic at (T_K, alpha)
            p_co2_bub_bar = None
            try:
                res_b = solve_with_fallback(sp.model, pb)
                if res_b.requested_tolerance_met:
                    yv = res_b.phase_mole_fractions(1)
                    p_co2_bub_bar = float(yv[idx_co2] * res_b.pressure / 1e5)
            except Exception:
                p_co2_bub_bar = None

            rec = dict(
                dataset="Wong2016_loaded_free_CO2",
                model=label,
                record_id=r["observation_id"],
                source_key=r["source_key"],
                T_K=T_K,
                w_MEA=w_mea,
                alpha=alpha,
                P_obs_bar=float(r["pressure_bar"]),
                phi_CO2_vapor_pure=phi_co2_v,
                p_CO2_bubble_pred_bar=p_co2_bub_bar,
                quantity="free_CO2_mol_L",
                observed=c_obs,
                predicted=c_pred,
                rel_err_pct=(100.0 * (c_pred / c_obs - 1.0)) if c_pred is not None else None,
                H_c_obs_app_Pa_m3_mol=H_obs,
                H_c_obs_fug_Pa_m3_mol=H_obs_fug,
                H_c_app_pred_Pa_m3_mol=H_app_pred,
                H_c_phys_model_Pa_m3_mol=H_phys_model,
                H_c_phys_rel_err_pct=(100.0 * (H_phys_model / H_obs_fug - 1.0)) if H_phys_model is not None else None,
                H_c_app_rel_err_pct=(100.0 * (H_phys_model / H_obs - 1.0)) if H_phys_model is not None else None,
                H_x_obs_Pa=None,
                H_x_pred_Pa=None,
                H_x_rel_err_pct=None,
                status=status,
                notes="0.517 mol/kg NaClO4 internal standard omitted from 9-species model; Wong Table 3 prints apparent P_cell/c_CO2",
            )
            rows_out.append(rec)
            wong_by_model[label].append(rec)

    # Part B: Unloaded CO2 physical Henry's constant from N2O analogy
    n2o_path = ROOT / "data/reference/MEA/physical_solubility/CO2_physical_from_N2O.csv"
    with n2o_path.open(newline="", encoding="utf-8") as fh:
        n2o_rows = list(csv.DictReader(fh))

    n2o_counts = {label: dict(passed=0, missed=0, unavailable=0) for label, _ in models_pair}
    n2o_by_model = {label: [] for label, _ in models_pair}
    P_ATM = 101_325.0

    for r in n2o_rows:
        T_K = float(r["temperature_K"])
        w_mea = float(r["mea_mass_fraction"])
        H_c_obs = float(r["H_CO2_physical_Pa_m3_per_mol"])
        H_x_obs = float(r["H_CO2_physical_mole_fraction_Pa"])
        H_x_prim = float(r["H_CO2_primary_mole_fraction_Pa"]) if r["H_CO2_primary_mole_fraction_Pa"].strip() else None

        n_mea = w_mea / m_mea
        n_h2o = (1.0 - w_mea) / m_h2o
        x_mea = n_mea / (n_mea + n_h2o)
        x_h2o = 1.0 - x_mea
        x_dict = {"monoethanolamine": x_mea, "water": x_h2o}

        for label, sp in models_pair:
            try:
                st = sp.model.state(T_K, P=P_ATM, x=x_dict, phase="liquid")
                ln_phi_co2_inf = float(st.log_fugacity_coefficient[idx_co2])
                H_x_pred = float(P_ATM * math.exp(ln_phi_co2_inf))
                H_c_pred = float(H_x_pred / st.molar_density)
                if math.isfinite(H_x_pred) and math.isfinite(H_c_pred):
                    n2o_counts[label]["passed"] += 1
                    status = "Available"
                else:
                    n2o_counts[label]["missed"] += 1
                    status = "NonFinite"
            except Exception as exc:
                n2o_counts[label]["unavailable"] += 1
                H_x_pred = H_c_pred = None
                status = f"Exception:{type(exc).__name__}:{exc}"

            rec = dict(
                dataset="N2O_analogy_unloaded_Henry",
                model=label,
                record_id=r["record_id"],
                source_key=r["source_key"],
                T_K=T_K,
                w_MEA=round(w_mea, 6),
                alpha=0.0,
                P_obs_bar=1.01325,
                phi_CO2_vapor_pure=None,
                p_CO2_bubble_pred_bar=None,
                quantity="H_CO2_physical_Pa_m3_per_mol",
                observed=H_c_obs,
                predicted=H_c_pred,
                rel_err_pct=(100.0 * (H_c_pred / H_c_obs - 1.0)) if H_c_pred is not None else None,
                H_c_obs_app_Pa_m3_mol=H_c_obs,
                H_c_obs_fug_Pa_m3_mol=H_c_obs,
                H_c_app_pred_Pa_m3_mol=H_c_pred,
                H_c_phys_model_Pa_m3_mol=H_c_pred,
                H_c_phys_rel_err_pct=(100.0 * (H_c_pred / H_c_obs - 1.0)) if H_c_pred is not None else None,
                H_c_app_rel_err_pct=(100.0 * (H_c_pred / H_c_obs - 1.0)) if H_c_pred is not None else None,
                H_x_obs_Pa=H_x_obs,
                H_x_pred_Pa=H_x_pred,
                H_x_rel_err_pct=(100.0 * (H_x_pred / H_x_obs - 1.0)) if H_x_pred is not None else None,
                H_x_primary_obs_Pa=H_x_prim,
                status=status,
                notes="Unloaded non-reacting infinite-dilution Henry constant at 101.325 kPa",
            )
            rows_out.append(rec)
            n2o_by_model[label].append(rec)

    summary = dict(wong_2016={}, n2o_unloaded={})
    for label, _ in models_pair:
        wa = [x for x in wong_by_model[label] if x["status"] == "Available"]
        summary["wong_2016"][label] = dict(
            total=len(wong_by_model[label]),
            **wong_counts[label],
            free_CO2_mol_L=score_series([(x["observed"], x["predicted"]) for x in wa]),
            H_c_phys_vs_fugacity_obs=score_series([(x["H_c_obs_fug_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in wa]),
            H_c_phys_vs_apparent_obs=score_series([(x["H_c_obs_app_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in wa]),
            by_temperature={
                f"{int(round(t - 273.15))}C": dict(
                    n=len(sub := [x for x in wa if x["T_K"] == t]),
                    free_CO2=score_series([(x["observed"], x["predicted"]) for x in sub]),
                    H_c_phys_vs_fug=score_series([(x["H_c_obs_fug_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in sub]),
                    H_c_phys_vs_app=score_series([(x["H_c_obs_app_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in sub]),
                )
                for t in sorted({x["T_K"] for x in wa})
            },
        )
        na = [x for x in n2o_by_model[label] if x["status"] == "Available"]
        summary["n2o_unloaded"][label] = dict(
            total=len(n2o_by_model[label]),
            **n2o_counts[label],
            H_c_all=score_series([(x["H_c_obs_fug_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in na]),
            H_x_all=score_series([(x["H_x_obs_Pa"], x["H_x_pred_Pa"]) for x in na]),
            H_x_hartono_primary=score_series(
                [(x["H_x_primary_obs_Pa"], x["H_x_pred_Pa"]) for x in na if x["H_x_primary_obs_Pa"] is not None]
            ),
            by_source={
                src: dict(
                    n=len(sub := [x for x in na if x["source_key"] == src]),
                    H_c=score_series([(x["H_c_obs_fug_Pa_m3_mol"], x["H_c_phys_model_Pa_m3_mol"]) for x in sub]),
                    H_x=score_series([(x["H_x_obs_Pa"], x["H_x_pred_Pa"]) for x in sub]),
                )
                for src in sorted({x["source_key"] for x in na})
            },
        )
    return rows_out, summary


# ---------------------------------------------------------------------------
# Block 1.4: Independent MEAH+Cl- aqueous vapor pressure (Lee & Lee 1998)
# ---------------------------------------------------------------------------


def build_meahcl_model(mea_pt: dict[str, Any]) -> epcsaft.Mixture:
    """Pair MEA endpoint's water + MEAH+ with Held (2014) Cl- (salt.py conventions) and k_{MEAH+,Cl-}=0."""
    m = copy.deepcopy(mea_pt["parameters"])
    template = next(c for c in m["components"] if c["component_id"] == "bicarbonate-anion")
    sigma, u, z, molar_mass = salt.IONS[salt.CL]
    cl = copy.deepcopy(template)
    cl.update(component_id=salt.CL, name=salt.CL, aliases=[salt.CL, "Cl-"])
    cl["fixed"]["charge_number"]["value"]["magnitude"] = z
    cl["fixed"]["molar_mass"]["value"]["magnitude"] = molar_mass
    vals = dict(
        segment_count=1.0,
        segment_diameter=sigma,
        dispersion_energy_over_k=u,
        packing_diameter=0.88 * sigma,
        debye_huckel_diameter=sigma,
        born_diameter=sigma,
        solvation_factor=1.0,
    )
    for node in cl["coefficients"]:
        node["identity"] = f"component/{salt.CL}/{node['family']}"
        node["value"] = {**node["value"], "magnitude": vals[node["family"]]}
        node["provenance"] = {**node["provenance"], **salt.HELD}
    m["components"].append(cl)
    keep = {"water", "protonated-monoethanolamine", salt.CL}
    m["components"] = [c for c in m["components"] if c["component_id"] in keep]
    m["pairs"] = [p for p in m["pairs"] if {p["component_id_a"], p["component_id_b"]} <= keep]
    m["correlations"] = [c for c in m["correlations"] if c["component_id"] in keep]
    m["reaction_correlations"] = []
    m["topology"]["sites"] = [s for s in m["topology"]["sites"] if s["component_id"] in keep]
    m["topology"]["edges"] = [
        e for e in m["topology"]["edges"] if {e["endpoint_a"]["component_id"], e["endpoint_b"]["component_id"]} <= keep
    ]
    m["topology"]["no_cross_association"] = [
        x
        for x in m["topology"].get("no_cross_association", [])
        if {x["component_id_a"], x["component_id_b"]} <= keep
    ]
    salt.set_pair(
        m,
        salt.CL,
        "water",
        salt.k_node(mea_pt["parameters"], "pair/chloride-anion/water/k_ij", salt.SALT_PAIRS[(salt.CL, "water")], salt.HELD),
    )
    salt.set_pair(
        m,
        salt.CL,
        "protonated-monoethanolamine",
        salt.k_node(
            mea_pt["parameters"],
            "pair/chloride-anion/protonated-monoethanolamine/k_ij",
            0.0,
            dict(source_id="zero-parameter-meahcl-check", locator="k_ij(MEAH+,Cl-)=0"),
        ),
    )
    return epcsaft.Mixture(epcsaft.Parameters.from_mapping(m))


def run_block1_meahcl(
    mea_entry: dict[str, Any], pas_prime_pt: dict[str, Any]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    csv_path = ROOT / "data/reference/MEA/observations/ionic_activity/lee_lee_1998_mea_hcl_vapor_pressure.csv"
    model_a = build_meahcl_model(mea_entry["point"])
    model_p = build_meahcl_model(pas_prime_pt)
    w_mol = 1.0 / mea_entry["masses"]["water"]

    with csv_path.open(newline="", encoding="utf-8") as fh:
        src_rows = list(csv.DictReader(fh))

    # Precompute pure-water model psat at each distinct T for a_w and dP
    psat_model: dict[float, float] = {}
    for T_K in sorted({float(r["temperature_K"]) for r in src_rows}):
        prob_w = eq.problem_from_mapping(
            dict(
                T=T_K,
                P=dict(free=True, guess=3500.0 * math.exp(0.05 * (T_K - 298.15))),
                feed=dict(basis="amounts", values={"water": w_mol}),
                phases=[
                    dict(name="L", kind="liquid", support=["water"], composition_guess={"water": 1.0}),
                    dict(name="V", kind="vapor", support=["water"], amount=dict(status="pinned", value=0.0), composition_guess={"water": 1.0}),
                ],
                row_tolerance=1e-10,
            )
        )
        rw = eq.solve_equilibrium(model_a, prob_w)
        psat_model[T_K] = rw.pressure / 1000.0 if rw.requested_tolerance_met else float("nan")

    psat_obs = {
        float(r["temperature_K"]): float(r["vapor_pressure_kPa"])
        for r in src_rows
        if r["row_role"] == "pure_water_reference"
    }

    rows_out: list[dict[str, Any]] = []
    passed = missed = unavailable = 0

    for r in src_rows:
        T_K = float(r["temperature_K"])
        m_salt = float(r["molality_mol_per_kg"])
        p_obs = float(r["vapor_pressure_kPa"])

        def eval_one(mdl: epcsaft.Mixture) -> tuple[float | None, str]:
            try:
                if m_salt == 0.0:
                    prob = eq.problem_from_mapping(
                        dict(
                            T=T_K,
                            P=dict(free=True, guess=p_obs * 1000.0),
                            feed=dict(basis="amounts", values={"water": w_mol}),
                            phases=[
                                dict(name="L", kind="liquid", support=["water"], composition_guess={"water": 1.0}),
                                dict(name="V", kind="vapor", support=["water"], amount=dict(status="pinned", value=0.0), composition_guess={"water": 1.0}),
                            ],
                            row_tolerance=1e-10,
                        )
                    )
                else:
                    tot = w_mol + 2.0 * m_salt
                    prob = eq.problem_from_mapping(
                        dict(
                            T=T_K,
                            P=dict(free=True, guess=p_obs * 1000.0),
                            feed=dict(
                                basis="amounts",
                                values={"water": w_mol, "protonated-monoethanolamine": m_salt, salt.CL: m_salt},
                            ),
                            phases=[
                                dict(
                                    name="L",
                                    kind="liquid",
                                    support=["water", "protonated-monoethanolamine", salt.CL],
                                    composition_guess={
                                        "water": w_mol / tot,
                                        "protonated-monoethanolamine": m_salt / tot,
                                        salt.CL: m_salt / tot,
                                    },
                                ),
                                dict(
                                    name="V",
                                    kind="vapor",
                                    support=["water"],
                                    amount=dict(status="pinned", value=0.0),
                                    composition_guess={"water": 1.0},
                                ),
                            ],
                            row_tolerance=1e-10,
                        )
                    )
                res = eq.solve_equilibrium(mdl, prob)
                if res.success and res.requested_tolerance_met:
                    return float(res.pressure / 1000.0), "Available"
                return None, f"NotConverged:{res.message}"
            except Exception as exc:
                return None, f"Exception:{type(exc).__name__}:{exc}"

        p_pred_a, status_a = eval_one(model_a)
        p_pred_p, _ = eval_one(model_p)
        if status_a == "Available":
            passed += 1
        elif status_a.startswith("NotConverged"):
            missed += 1
        else:
            unavailable += 1

        aw_obs = p_obs / psat_obs[T_K]
        aw_pred = (p_pred_a / psat_model[T_K]) if p_pred_a is not None else None
        rows_out.append(
            dict(
                record_id=r["record_id"],
                T_K=T_K,
                molality_mol_kg=m_salt,
                row_role=r["row_role"],
                lifecycle_status=r["lifecycle_status"],
                P_obs_kPa=p_obs,
                P_pred_FitA_kPa=p_pred_a,
                P_rel_err_FitA_pct=(100.0 * (p_pred_a / p_obs - 1.0)) if p_pred_a is not None else None,
                P_pred_PAS_prime_kPa=p_pred_p,
                P_rel_err_PAS_prime_pct=(100.0 * (p_pred_p / p_obs - 1.0)) if p_pred_p is not None else None,
                aw_obs=round(aw_obs, 6),
                aw_pred_FitA=round(aw_pred, 6) if aw_pred is not None else None,
                dP_obs_kPa=round(psat_obs[T_K] - p_obs, 5),
                dP_pred_FitA_kPa=round(psat_model[T_K] - p_pred_a, 5) if p_pred_a is not None else None,
                status=status_a,
            )
        )

    avail = [x for x in rows_out if x["status"] == "Available"]
    sol_avail = [x for x in avail if x["row_role"] == "solution"]
    bands = [
        ("pure_water", lambda x: x["row_role"] == "pure_water_reference"),
        ("dilute_m_lt_1", lambda x: x["row_role"] == "solution" and x["molality_mol_kg"] < 1.0),
        ("mid_m_1_to_5", lambda x: 1.0 <= x["molality_mol_kg"] < 5.0),
        ("conc_m_ge_5", lambda x: x["molality_mol_kg"] >= 5.0),
    ]
    summary = dict(
        total=len(rows_out),
        passed=passed,
        missed=missed,
        unavailable=unavailable,
        all_110_FitA=score_series([(x["P_obs_kPa"], x["P_pred_FitA_kPa"]) for x in avail]),
        solutions_105_FitA=score_series([(x["P_obs_kPa"], x["P_pred_FitA_kPa"]) for x in sol_avail]),
        solutions_105_aw_FitA=score_series([(x["aw_obs"], x["aw_pred_FitA"]) for x in sol_avail]),
        solutions_105_PAS_prime=score_series(
            [(x["P_obs_kPa"], x["P_pred_PAS_prime_kPa"]) for x in sol_avail if x["P_pred_PAS_prime_kPa"] is not None]
        ),
        by_molality_band={
            name: score_series([(x["P_obs_kPa"], x["P_pred_FitA_kPa"]) for x in avail if fn(x)])
            for name, fn in bands
        },
        by_temperature={
            f"{int(round(t - 273.15))}C": score_series(
                [(x["P_obs_kPa"], x["P_pred_FitA_kPa"]) for x in sol_avail if x["T_K"] == t]
            )
            for t in sorted({x["T_K"] for x in sol_avail})
        },
        cl_parameter_source="analyses/amines/salt.py (Held 2014 Table 2 strategy 2 & Table 3 on salt-anchored Born base: sigma=2.756 A, u/k=170 K, d_pack=0.88*sigma, d_DH=d_Born=sigma, k_ij(Cl-,H2O)=-0.25, k_ij(MEAH+,Cl-)=0)",
    )
    return rows_out, summary


# ---------------------------------------------------------------------------
# Block 2: Four-amine engineering screening comparison
# ---------------------------------------------------------------------------


def build_pure_species_model(pt: dict[str, Any], thermal: epcsaft.ThermochemistryRecord, component_id: str) -> epcsaft.Pure:
    cids = [c["component_id"] for c in pt["parameters"]["components"]]
    idx = cids.index(component_id)
    pure_thermal = epcsaft.ThermochemistryRecord(thermal.standard_pressure, [thermal.component_intervals[idx]])
    pure_params = epcsaft.Parameters.from_mapping(pt["parameters"], components=[component_id])
    return epcsaft.Pure(pure_params, thermochemistry=pure_thermal)


def build_amp_dH_model(amp_entry: dict[str, Any]) -> epcsaft.Mixture:
    """Attach a zero-enthalpy dummy interval to AMP solely for exact dH_abs (invariant to AMP's ideal gauge)."""
    spec = amp_entry["spec"]
    amp_idx = list(spec.parameters.component_ids).index("aminomethylpropanol")
    zero = epcsaft.IdealInterval(
        250.0,
        500.0,
        True,
        True,
        epcsaft.IdealCorrelation(epcsaft.IdealPolynomial([0.0], 298.15, 0.0, 0.0), spec.thermal.standard_pressure),
    )
    intervals = list(spec.thermal.component_intervals)
    intervals[amp_idx] = [zero]
    return epcsaft.Mixture(
        spec.parameters, thermochemistry=epcsaft.ThermochemistryRecord(spec.thermal.standard_pressure, intervals)
    )


def eval_caloric_point(
    entry: dict[str, Any],
    co2_pure: epcsaft.Pure,
    caloric_model: epcsaft.Mixture,
    has_amine_cp: bool,
    T_K: float,
    feed: dict[str, float],
    P_liq_Pa: float,
    bubble_res: eq.EquilibriumResult | None = None,
) -> dict[str, Any]:
    """Compute SystemEnthalpy, differential dH_abs [kJ/mol CO2], and Cp_eq [kJ/(kg K)]."""
    cids = list(entry["spec"].parameters.component_ids)
    co2_idx = cids.index("carbon-dioxide")
    pb = make_bubble_problem(entry["bubble_template"], T_K, feed)
    pl = make_liquid_problem(pb, P_liq_Pa, bubble_res)
    res_l = solve_with_fallback(caloric_model, pl)
    if not (res_l.success and res_l.requested_tolerance_met):
        return dict(ok=False, dH_abs_kJ_mol=None, Cp_eq_kJ_kg_K=None, H_sys_J=None, message=res_l.message)

    comp = eq.compile_problem(caloric_model, pl)
    d_co2 = [0.0] * len(cids)
    d_co2[co2_idx] = 1.0
    obs = [
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.SystemEnthalpy, 0),
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.EquilibriumIsobaricHeatCapacity, 0),
    ]
    batch = eq.solved_state_first_actions(comp, res_l, obs, [eq.SolvedStateActionDirection(0.0, 0.0, d_co2, [])])[0]
    h_item, cp_item = batch.results[0], batch.results[1]
    if h_item.status.name != "Available":
        return dict(ok=False, dH_abs_kJ_mol=None, Cp_eq_kJ_kg_K=None, H_sys_J=None, message=h_item.diagnostic_message)

    h_co2_vap = co2_pure.state(T_K, P=P_liq_Pa, phase="vapor", derived_properties=True).total_enthalpy
    dH_abs_kJ_mol = float((h_item.action - h_co2_vap) / 1000.0)
    H_sys_J = float(h_item.value)

    cp_kJ_kg_K = None
    if has_amine_cp and cp_item.status.name == "Available":
        n_app = sum(feed.values())
        m_tot_kg = sum(n * entry["masses"][cid] for cid, n in feed.items())
        cp_kJ_kg_K = float(cp_item.value * n_app / m_tot_kg / 1000.0)
    return dict(ok=True, dH_abs_kJ_mol=dH_abs_kJ_mol, Cp_eq_kJ_kg_K=cp_kJ_kg_K, H_sys_J=H_sys_J, message=None)


def run_block2_engineering_screening(models: dict[str, dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    # Shared pure CO2 and pure H2O models for vapor reference enthalpy and dH_vap(H2O, 120 C)
    mea_entry = models["mea"]
    co2_pure = build_pure_species_model(mea_entry["point"], mea_entry["spec"].thermal, "carbon-dioxide")
    h2o_pure = build_pure_species_model(mea_entry["point"], mea_entry["spec"].thermal, "water")

    # Compute exact model dH_vap of pure water at 120 °C (393.15 K)
    T_ABS = 313.15  # 40 °C
    T_MID = 353.15  # 80 °C (mean cross-exchanger T)
    T_STRIP = 393.15  # 120 °C
    P_CO2_RICH_PA = 5_000.0  # 5 kPa at 40 °C
    P_CO2_LEAN_PA = 10_000.0  # 10 kPa at 120 °C
    DT_APPROACH = 10.0  # K

    sat_h2o = eq.solve_equilibrium(h2o_pure, h2o_pure.saturation(T_STRIP))
    assert sat_h2o.requested_tolerance_met
    p_sat_h2o_120 = sat_h2o.pressure
    h_h2o_liq = h2o_pure.state(T_STRIP, P=p_sat_h2o_120, phase="liquid", derived_properties=True).total_enthalpy
    h_h2o_vap = h2o_pure.state(T_STRIP, P=p_sat_h2o_120, phase="vapor", derived_properties=True).total_enthalpy
    dH_vap_h2o_120_kJ_mol = float((h_h2o_vap - h_h2o_liq) / 1000.0)

    cases = [
        ("MEA_30wt", "mea", 0.30, [round(0.05 * k, 2) for k in range(1, 12)]),
        ("DEA_30wt", "dea", 0.30, [round(0.05 * k, 2) for k in range(1, 12)]),
        ("MDEA_30wt", "mdea", 0.30, [round(0.05 * k, 2) for k in range(1, 19)]),
        ("MDEA_50wt", "mdea", 0.50, [round(0.05 * k, 2) for k in range(1, 19)]),
        ("AMP_30wt", "amp", 0.30, [round(0.05 * k, 2) for k in range(1, 12)]),
    ]

    grid_rows: list[dict[str, Any]] = []
    case_summaries: dict[str, Any] = {}
    amp_caloric_model = build_amp_dH_model(models["amp"])

    for case_id, amine_key, w_amine, alphas in cases:
        entry = models[amine_key]
        spec = entry["spec"]
        amine_id = entry["amine_id"]
        cids = list(spec.parameters.component_ids)
        idx_co2 = cids.index("carbon-dioxide")
        idx_h2o = cids.index("water")
        idx_am = cids.index(amine_id)
        has_cp = amine_key != "amp"
        cal_model = spec.model if has_cp else amp_caloric_model

        n_am = 1.0
        n_w = ((1.0 - w_amine) / w_amine) * (entry["masses"][amine_id] / entry["masses"]["water"])
        m_unloaded_kg = n_am * entry["masses"][amine_id] + n_w * entry["masses"]["water"]

        passed = missed = unavailable = 0

        for T_K in (T_ABS, T_STRIP):
            prev_res = None
            for alpha in alphas:
                feed = {amine_id: n_am, "water": n_w, "carbon-dioxide": alpha * n_am}
                p_guess = prev_res.pressure if (prev_res is not None and prev_res.requested_tolerance_met) else (1e4 if T_K == T_ABS else 2e5)
                pb = make_bubble_problem(entry["bubble_template"], T_K, feed, P_guess_Pa=p_guess)
                try:
                    res = solve_with_fallback(spec.model, pb, start=prev_res)
                    if res.success and res.requested_tolerance_met:
                        passed += 1
                        prev_res = res
                        P_Pa = float(res.pressure)
                        yv = res.phase_mole_fractions(1)
                        xl = res.phase_mole_fractions(0)
                        p_co2_kPa = float(yv[idx_co2] * P_Pa / 1000.0)
                        p_h2o_kPa = float(yv[idx_h2o] * P_Pa / 1000.0)
                        p_am_kPa = float(yv[idx_am] * P_Pa / 1000.0)
                        y_co2 = float(yv[idx_co2])
                        y_h2o = float(yv[idx_h2o])
                        y_am = float(yv[idx_am])
                        ratio_h2o_co2 = float(y_h2o / y_co2) if y_co2 > 0 else None
                        # Mass density of liquid phase
                        M_avg_liq = sum(xl[i] * entry["masses"][cids[i]] for i in range(len(cids)))
                        rho_L_kg_m3 = float(res.molar_densities[0] * M_avg_liq)

                        P_liq = max(1e5, 1.05 * P_Pa)
                        cal = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_K, feed, P_liq, res)
                        dH_abs = cal["dH_abs_kJ_mol"]
                        cp_eq = cal["Cp_eq_kJ_kg_K"]
                        status = "Available"
                    else:
                        missed += 1
                        P_Pa = p_co2_kPa = p_h2o_kPa = p_am_kPa = y_co2 = y_h2o = y_am = ratio_h2o_co2 = rho_L_kg_m3 = dH_abs = cp_eq = None
                        status = f"NotConverged:{res.message}"
                except Exception as exc:
                    unavailable += 1
                    P_Pa = p_co2_kPa = p_h2o_kPa = p_am_kPa = y_co2 = y_h2o = y_am = ratio_h2o_co2 = rho_L_kg_m3 = dH_abs = cp_eq = None
                    status = f"Exception:{type(exc).__name__}:{exc}"

                grid_rows.append(
                    dict(
                        case=case_id,
                        amine=amine_key.upper(),
                        w_amine=w_amine,
                        T_C=round(T_K - 273.15, 2),
                        T_K=T_K,
                        alpha=alpha,
                        P_tot_kPa=(P_Pa / 1000.0) if P_Pa is not None else None,
                        p_CO2_kPa=p_co2_kPa,
                        p_H2O_kPa=p_h2o_kPa,
                        p_amine_kPa=p_am_kPa,
                        y_CO2=y_co2,
                        y_H2O=y_h2o,
                        y_amine=y_am,
                        y_H2O_over_y_CO2=ratio_h2o_co2,
                        rho_L_kg_m3=rho_L_kg_m3,
                        dH_abs_kJ_mol=dH_abs,
                        Cp_eq_kJ_kg_K=cp_eq,
                        Cp_status="Available" if cp_eq is not None else ("Unavailable:no_AMP_ideal_gas_Cp_record" if not has_cp else status),
                        status=status,
                    )
                )

        # Solve exact swing endpoints (rich: p_CO2=5 kPa @ 40 C; lean: p_CO2=10 kPa @ 120 C)
        def p_co2_at(T_K: float, alpha_val: float) -> tuple[float, eq.EquilibriumResult]:
            feed = {amine_id: n_am, "water": n_w, "carbon-dioxide": alpha_val * n_am}
            pb = make_bubble_problem(entry["bubble_template"], T_K, feed, P_guess_Pa=1e4 if T_K < 350 else 2e5)
            r = solve_with_fallback(spec.model, pb)
            if not r.requested_tolerance_met:
                raise RuntimeError(f"Swing solve failed for {case_id} at T={T_K}, alpha={alpha_val}: {r.message}")
            yv = r.phase_mole_fractions(1)
            return float(yv[idx_co2] * r.pressure), r

        def find_alpha(T_K: float, target_p_Pa: float) -> tuple[float, eq.EquilibriumResult]:
            # Scan a coarse bracket to isolate [lo, hi] safely
            scan = [1e-4, 5e-4, 0.002, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.98]
            lo_a, hi_a = None, None
            prev_a, prev_f = None, None
            for a in scan:
                p_val, _ = p_co2_at(T_K, a)
                f = math.log(p_val / target_p_Pa)
                if prev_f is not None and prev_f <= 0.0 <= f:
                    lo_a, hi_a = prev_a, a
                    break
                prev_a, prev_f = a, f
            if lo_a is None or hi_a is None:
                raise RuntimeError(f"Could not bracket target p_CO2={target_p_Pa} Pa for {case_id} at T={T_K}")
            alpha_root = brentq(lambda a: math.log(p_co2_at(T_K, a)[0] / target_p_Pa), lo_a, hi_a, xtol=1e-8)
            _, res_root = p_co2_at(T_K, alpha_root)
            return float(alpha_root), res_root

        alpha_rich, res_rich_40 = find_alpha(T_ABS, P_CO2_RICH_PA)
        alpha_lean, res_lean_120 = find_alpha(T_STRIP, P_CO2_LEAN_PA)
        delta_alpha = alpha_rich - alpha_lean
        delta_C_mol_kg_unloaded = delta_alpha / m_unloaded_kg  # mol CO2 / kg unloaded solvent
        alpha_mid = 0.5 * (alpha_rich + alpha_lean)

        # Evaluate stripper rich-top state (T_STRIP, alpha_rich) and lean-bottom state (T_STRIP, alpha_lean)
        p_co2_rich_120, res_rich_120 = p_co2_at(T_STRIP, alpha_rich)
        yv_rich_120 = res_rich_120.phase_mole_fractions(1)
        yv_lean_120 = res_lean_120.phase_mole_fractions(1)
        y_ratio_rich_120 = float(yv_rich_120[idx_h2o] / yv_rich_120[idx_co2])
        y_ratio_lean_120 = float(yv_lean_120[idx_h2o] / yv_lean_120[idx_co2])
        y_am_rich_120 = float(yv_rich_120[idx_am])
        y_am_lean_120 = float(yv_lean_120[idx_am])

        # Exact integrated desorption heat Q_des across [alpha_lean, alpha_rich] at T_STRIP
        # Evaluate both rich and lean liquid states at common pressure P_common = max(1 bar, 1.05 * P_rich_120)
        P_common_120 = max(1e5, 1.05 * res_rich_120.pressure)
        feed_rich = {amine_id: n_am, "water": n_w, "carbon-dioxide": alpha_rich * n_am}
        feed_lean = {amine_id: n_am, "water": n_w, "carbon-dioxide": alpha_lean * n_am}
        feed_mid = {amine_id: n_am, "water": n_w, "carbon-dioxide": alpha_mid * n_am}

        cal_rich_120 = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_STRIP, feed_rich, P_common_120, res_rich_120)
        cal_lean_120 = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_STRIP, feed_lean, P_common_120, res_lean_120)
        h_co2_vap_120 = co2_pure.state(T_STRIP, P=P_common_120, phase="vapor", derived_properties=True).total_enthalpy
        # Desorption enthalpy = (H_lean + delta_alpha * h_co2_vap - H_rich) / delta_alpha  [positive, endothermic]
        dH_des_int_kJ_mol = float(
            (cal_lean_120["H_sys_J"] + delta_alpha * h_co2_vap_120 - cal_rich_120["H_sys_J"]) / (delta_alpha * 1000.0)
        )

        # Also evaluate differential dH_abs at midpoint loading at 40 °C and 120 °C, and Cp_eq at 80 °C (cross-exchanger mean T)
        _, res_mid_40 = p_co2_at(T_ABS, alpha_mid)
        _, res_mid_80 = p_co2_at(T_MID, alpha_mid)
        _, res_mid_120 = p_co2_at(T_STRIP, alpha_mid)
        cal_mid_40 = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_ABS, feed_mid, max(1e5, 1.05 * res_mid_40.pressure), res_mid_40)
        cal_mid_80 = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_MID, feed_mid, max(1e5, 1.05 * res_mid_80.pressure), res_mid_80)
        cal_mid_120 = eval_caloric_point(entry, co2_pure, cal_model, has_cp, T_STRIP, feed_mid, max(1e5, 1.05 * res_mid_120.pressure), res_mid_120)

        # Minimum thermodynamic reboiler duty decomposition [GJ / t CO2] = [kJ / mol CO2] / (M_CO2 * 1000)
        # Note: 1 kJ/mol / (0.0440095 kg/mol) = 22.7224 kJ/kg = 0.0227224 GJ/t; wait:
        # 1 t = 1000 kg; 1 GJ = 1e6 kJ => (kJ/mol) / (M_CO2 kg/mol) = kJ/kg = MJ/t = 1e-3 GJ/t!
        # Let's double check: 80 kJ/mol / 0.0440095 kg/mol = 1817.8 kJ/kg = 1.8178 MJ/kg = 1.8178 GJ/t CO2!
        # Formula: Q [GJ/t CO2] = (energy_kJ_per_mol_CO2) / (M_CO2 * 1000.0)
        Q_des_GJ_t = float(dH_des_int_kJ_mol / (M_CO2 * 1000.0))

        # Sensible heat: Cp_eq [kJ/(kg K)] * dT_approach [K] * (m_loaded_kg / delta_alpha) / (M_CO2 * 1000)
        m_loaded_mid_kg = m_unloaded_kg + alpha_mid * M_CO2
        cp_mid_80 = cal_mid_80["Cp_eq_kJ_kg_K"]
        if cp_mid_80 is not None:
            Q_sens_GJ_t = float(cp_mid_80 * DT_APPROACH * (m_loaded_mid_kg / delta_alpha) / (M_CO2 * 1000.0))
        else:
            Q_sens_GJ_t = None

        # Vaporization / stripping steam duty at stripper rich-top (T_STRIP = 120 °C, alpha_rich)
        Q_vap_rich_120_GJ_t = float(y_ratio_rich_120 * dH_vap_h2o_120_kJ_mol / (M_CO2 * 1000.0))
        # Also evaluate at stripper top T = 110 °C (T_STRIP - DT_APPROACH) for reference
        _, res_rich_110 = p_co2_at(T_STRIP - DT_APPROACH, alpha_rich)
        yv_rich_110 = res_rich_110.phase_mole_fractions(1)
        y_ratio_rich_110 = float(yv_rich_110[idx_h2o] / yv_rich_110[idx_co2])
        sat_h2o_110 = eq.solve_equilibrium(h2o_pure, h2o_pure.saturation(T_STRIP - DT_APPROACH))
        dH_vap_h2o_110_kJ_mol = float(
            (
                h2o_pure.state(T_STRIP - DT_APPROACH, P=sat_h2o_110.pressure, phase="vapor", derived_properties=True).total_enthalpy
                - h2o_pure.state(T_STRIP - DT_APPROACH, P=sat_h2o_110.pressure, phase="liquid", derived_properties=True).total_enthalpy
            )
            / 1000.0
        )
        Q_vap_rich_110_GJ_t = float(y_ratio_rich_110 * dH_vap_h2o_110_kJ_mol / (M_CO2 * 1000.0))

        Q_tot_GJ_t = (Q_des_GJ_t + Q_sens_GJ_t + Q_vap_rich_120_GJ_t) if Q_sens_GJ_t is not None else None

        case_summaries[case_id] = dict(
            amine=amine_key.upper(),
            w_amine=w_amine,
            grid_total=len(alphas) * 2,
            grid_passed=passed,
            grid_missed=missed,
            grid_unavailable=unavailable,
            alpha_rich_40C_5kPa=round(alpha_rich, 5),
            alpha_lean_120C_10kPa=round(alpha_lean, 5),
            delta_alpha_mol_mol=round(delta_alpha, 5),
            delta_C_mol_kg_unloaded=round(delta_C_mol_kg_unloaded, 5),
            dH_abs_mid_40C_kJ_mol=round(cal_mid_40["dH_abs_kJ_mol"], 3),
            dH_abs_mid_120C_kJ_mol=round(cal_mid_120["dH_abs_kJ_mol"], 3),
            dH_des_integrated_120C_kJ_mol=round(dH_des_int_kJ_mol, 3),
            Cp_eq_mid_40C_kJ_kg_K=round(cal_mid_40["Cp_eq_kJ_kg_K"], 4) if cal_mid_40["Cp_eq_kJ_kg_K"] is not None else None,
            Cp_eq_mid_80C_kJ_kg_K=round(cp_mid_80, 4) if cp_mid_80 is not None else None,
            Cp_eq_mid_120C_kJ_kg_K=round(cal_mid_120["Cp_eq_kJ_kg_K"], 4) if cal_mid_120["Cp_eq_kJ_kg_K"] is not None else None,
            P_rich_120C_kPa=round(res_rich_120.pressure / 1000.0, 2),
            p_CO2_rich_120C_kPa=round(p_co2_rich_120 / 1000.0, 2),
            y_H2O_over_y_CO2_rich_120C=round(y_ratio_rich_120, 4),
            y_H2O_over_y_CO2_lean_120C=round(y_ratio_lean_120, 3),
            y_amine_rich_120C=y_am_rich_120,
            y_amine_lean_120C=y_am_lean_120,
            Q_des_GJ_t=round(Q_des_GJ_t, 4),
            Q_sens_GJ_t=round(Q_sens_GJ_t, 4) if Q_sens_GJ_t is not None else None,
            Q_vap_rich_120C_GJ_t=round(Q_vap_rich_120_GJ_t, 4),
            Q_vap_rich_110C_GJ_t=round(Q_vap_rich_110_GJ_t, 4),
            Q_tot_120C_GJ_t=round(Q_tot_GJ_t, 4) if Q_tot_GJ_t is not None else None,
            Cp_note="Available" if has_cp else "Unavailable: frozen AMP model carries no ideal-gas Cp record for AMP",
        )

    summary = dict(
        swing_definition=dict(
            T_abs_K=T_ABS,
            p_CO2_rich_kPa=P_CO2_RICH_PA / 1000.0,
            T_strip_K=T_STRIP,
            p_CO2_lean_kPa=P_CO2_LEAN_PA / 1000.0,
            dT_approach_K=DT_APPROACH,
            dH_vap_H2O_120C_kJ_mol=round(dH_vap_h2o_120_kJ_mol, 4),
            P_sat_H2O_120C_kPa=round(p_sat_h2o_120 / 1000.0, 3),
        ),
        cases=case_summaries,
    )
    return grid_rows, summary


# ---------------------------------------------------------------------------
# Block 3: Zero-parameter binary amine blends + Austgen et al. (1991) check
# ---------------------------------------------------------------------------


def _rename_carbamate(pt: dict[str, Any], new_id: str, rxn_prefix: str) -> dict[str, Any]:
    p = copy.deepcopy(pt)
    old = "carbamate-anion"

    def subst(s: str) -> str:
        return new_id if s == old else s

    for c in p["parameters"]["components"]:
        if c["component_id"] == old:
            c["component_id"] = new_id
            c["name"] = new_id
            c["aliases"] = [new_id]
            for node in c["coefficients"]:
                node["identity"] = node["identity"].replace(f"component/{old}/", f"component/{new_id}/")
    for pair in p["parameters"]["pairs"]:
        pair["component_id_a"] = subst(pair["component_id_a"])
        pair["component_id_b"] = subst(pair["component_id_b"])
        a, b = sorted((pair["component_id_a"], pair["component_id_b"]))
        pair["component_id_a"], pair["component_id_b"] = a, b
        for node in pair["coefficients"]:
            node["identity"] = f"pair/{a}/{b}/{node['family']}"
            if "temperature_law" in node:
                for t in node["temperature_law"]["terms"]:
                    t["coefficient"]["identity"] = f"pair/{a}/{b}/{node['family']}/a{t['power']}"
    for s in p["parameters"]["topology"]["sites"]:
        s["component_id"] = subst(s["component_id"])
    for e in p["parameters"]["topology"]["edges"]:
        e["endpoint_a"]["component_id"] = subst(e["endpoint_a"]["component_id"])
        e["endpoint_b"]["component_id"] = subst(e["endpoint_b"]["component_id"])
    for x in p["parameters"]["topology"].get("no_cross_association", []):
        x["component_id_a"] = subst(x["component_id_a"])
        x["component_id_b"] = subst(x["component_id_b"])
    for r in p["reactions"]["aqueous"]:
        r["stoichiometry"] = {subst(k): v for k, v in r["stoichiometry"].items() if v != 0.0}
        if r["name"] not in ("R1", "R2", "R3"):
            r["name"] = f"{rxn_prefix}-{r['name']}"
    return p


def assemble_blend(
    models: dict[str, dict[str, Any]], n1: str, n2: str, *, cross_assoc: bool = True
) -> dict[str, Any]:
    """Assemble a shared-base zero-parameter two-amine epcsaft model."""
    p1 = _rename_carbamate(models[n1]["point"], f"{n1}-carbamate-anion", n1)
    p2 = _rename_carbamate(models[n2]["point"], f"{n2}-carbamate-anion", n2)
    m = copy.deepcopy(p1["parameters"])
    existing_c = {c["component_id"] for c in m["components"]}
    for c in p2["parameters"]["components"]:
        if c["component_id"] not in existing_c:
            m["components"].append(copy.deepcopy(c))
            existing_c.add(c["component_id"])

    pair_keys = {tuple(sorted((p["component_id_a"], p["component_id_b"]))) for p in m["pairs"]}
    for p in p2["parameters"]["pairs"]:
        key = tuple(sorted((p["component_id_a"], p["component_id_b"])))
        if key not in pair_keys:
            m["pairs"].append(copy.deepcopy(p))
            pair_keys.add(key)

    charges = {c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"] for c in m["components"]}
    mol_ion = {
        c["component_id"]: (
            charges[c["component_id"]] != 0
            and next(x["value"]["magnitude"] for x in c["coefficients"] if x["family"] == "segment_count") > 1.0
        )
        for c in m["components"]
    }
    cids = [c["component_id"] for c in m["components"]]
    k_template_src = models["mea"]["point"]["parameters"]
    for i, a in enumerate(cids):
        for b in cids[i + 1 :]:
            key = tuple(sorted((a, b)))
            if key in pair_keys:
                continue
            if charges[a] * charges[b] > 0 and not (mol_ion[a] and mol_ion[b]):
                continue
            salt.set_pair(
                m,
                a,
                b,
                salt.k_node(
                    k_template_src,
                    f"pair/{key[0]}/{key[1]}/k_ij",
                    0.0,
                    dict(source_id="blend-zero-param", locator="k_ij=0"),
                ),
            )
            pair_keys.add(key)

    site_keys = {(s["component_id"], s["site_id"]) for s in m["topology"]["sites"]}
    for s in p2["parameters"]["topology"]["sites"]:
        if (s["component_id"], s["site_id"]) not in site_keys:
            m["topology"]["sites"].append(copy.deepcopy(s))
            site_keys.add((s["component_id"], s["site_id"]))

    def edge_key(e: dict[str, Any]) -> tuple[tuple[str, str], tuple[str, str]]:
        ea = (e["endpoint_a"]["component_id"], e["endpoint_a"]["site_id"])
        eb = (e["endpoint_b"]["component_id"], e["endpoint_b"]["site_id"])
        return tuple(sorted((ea, eb)))

    edge_keys = {edge_key(e) for e in m["topology"]["edges"]}
    for e in p2["parameters"]["topology"]["edges"]:
        ek = edge_key(e)
        if ek not in edge_keys:
            m["topology"]["edges"].append(copy.deepcopy(e))
            edge_keys.add(ek)

    self_assoc_ids: dict[str, tuple[str, str]] = {}
    for e in m["topology"]["edges"]:
        ca, cb = e["endpoint_a"]["component_id"], e["endpoint_b"]["component_id"]
        if ca == cb and e["source"].get("kind") == "explicit":
            self_assoc_ids[ca] = (e["energy_over_k"]["identity"], e["volume"]["identity"])

    nca_keys = {
        tuple(sorted((x["component_id_a"], x["component_id_b"])))
        for x in m["topology"].get("no_cross_association", [])
    }
    for x in p2["parameters"]["topology"].get("no_cross_association", []):
        k = tuple(sorted((x["component_id_a"], x["component_id_b"])))
        if k not in nca_keys:
            m["topology"]["no_cross_association"].append(copy.deepcopy(x))
            nca_keys.add(k)

    ws_template = copy.deepcopy(
        next(
            e
            for e in models["mea"]["point"]["parameters"]["topology"]["edges"]
            if e["source"].get("rule_id") == "wolbach-sandler"
        )
    )
    assoc_1 = {s["component_id"] for s in p1["parameters"]["topology"]["sites"]} - SHARED_SPECIES
    assoc_2 = {s["component_id"] for s in p2["parameters"]["topology"]["sites"]} - SHARED_SPECIES
    for a in sorted(assoc_1):
        for b in sorted(assoc_2):
            k = tuple(sorted((a, b)))
            if k in nca_keys:
                continue
            if (not cross_assoc) or (charges[a] * charges[b] > 0):
                m["topology"]["no_cross_association"].append(
                    dict(
                        component_id_a=k[0],
                        component_id_b=k[1],
                        provenance=dict(source_id="blend-zero-param", locator="no-cross-assoc"),
                    )
                )
                nca_keys.add(k)
            else:
                for sa, sb in (("a", "b"), ("b", "a")):
                    e = copy.deepcopy(ws_template)
                    e["endpoint_a"] = {"component_id": a, "site_id": sa}
                    e["endpoint_b"] = {"component_id": b, "site_id": sb}
                    e["source"]["inputs"] = {
                        "energy_over_k": [self_assoc_ids[a][0], self_assoc_ids[b][0]],
                        "volume": [self_assoc_ids[a][1], self_assoc_ids[b][1]],
                    }
                    ek = edge_key(e)
                    if ek not in edge_keys:
                        m["topology"]["edges"].append(e)
                        edge_keys.add(ek)

    m["reaction_correlations"] = []
    rxns = [copy.deepcopy(r) for r in p1["reactions"]["aqueous"]]
    for r in p2["reactions"]["aqueous"]:
        if r["name"] not in ("R1", "R2", "R3"):
            rxns.append(copy.deepcopy(r))
    for r in rxns:
        r["correlation"].update(temperature_min=293.15, temperature_max=403.15)

    params = epcsaft.Parameters.from_mapping(m)
    model = epcsaft.Mixture(params)
    masses = {c["component_id"]: float(c["fixed"]["molar_mass"]["value"]["magnitude"]) for c in m["components"]}

    ratios: dict[str, float] = {}
    net_charge = 0.0
    cations = []
    for c in m["components"]:
        cid = c["component_id"]
        if cid == "water":
            continue
        z = charges[cid]
        if z > 0 and cid != "hydronium-cation":
            cations.append(cid)
        else:
            ratios[cid] = 0.125
            net_charge += z * 0.125
    for cat in cations:
        ratios[cat] = -net_charge / len(cations)
    neutral_ref = dict(
        solvent="water", solute_molality_ratios=ratios, standard_molality_mol_per_kg=1.0, species_reference={}
    )
    return dict(
        pair=f"{n1.upper()}+{n2.upper()}",
        n1=n1,
        n2=n2,
        a1=AMINE_IDS[n1],
        a2=AMINE_IDS[n2],
        params=params,
        model=model,
        reactions=rxns,
        neutral_ref=neutral_ref,
        masses=masses,
        mapping=m,
    )


def make_blend_bubble(blend: dict[str, Any], T_K: float, feed: dict[str, float], P_guess_Pa: float = 1e4) -> eq.Problem:
    rxn_objs = [dict(r, correlation=eq.ReactionLogPolynomial(**r["correlation"])) for r in blend["reactions"]]
    return eq.problem_from_mapping(
        dict(
            T=float(T_K),
            P=dict(free=True, guess=float(P_guess_Pa)),
            feed=dict(basis="amounts", values={k: float(v) for k, v in feed.items()}),
            phases=[
                dict(name="L", kind="liquid", support=list(blend["params"].component_ids)),
                dict(
                    name="V",
                    kind="vapor",
                    support=["carbon-dioxide", "water", blend["a1"], blend["a2"]],
                    amount=dict(status="pinned", value=0.0),
                ),
            ],
            reactions=rxn_objs,
            neutral_reference=blend["neutral_ref"],
            row_tolerance=1e-10,
        )
    )


def tpd_spot_check(blend: dict[str, Any], bubble_prob: eq.Problem, bubble_res: eq.EquilibriumResult) -> dict[str, Any]:
    """Run native eq.stability_test on liquid parent at P = max(1 bar, 1.05 * P_bubble)."""
    P_liq = max(1e5, 1.05 * bubble_res.pressure)
    pl = make_liquid_problem(bubble_prob, P_liq, bubble_res)
    res_l = solve_with_fallback(blend["model"], pl)
    if not (res_l.success and res_l.requested_tolerance_met):
        return dict(
            tpd_status=f"ParentNotConverged:{res_l.message}",
            tpd_completed=False,
            min_tpd_over_rt=None,
            dense_descents=None,
            gas_descents=None,
            unresolved_trials=None,
        )
    support = list(blend["params"].component_ids)
    neutral = ["carbon-dioxide", "water", blend["a1"], blend["a2"]]
    trials = copy.copy(pl)
    trials.phases = [
        eq.Phase("trial-0", kind="liquid", support=support),
        eq.Phase("trial-1", kind="vapor", support=neutral),
    ]
    options = eq.StabilityOptions()
    options.trials = trials._native(blend["model"]).phases
    native = eq.stability_test(eq.compile_problem(blend["model"], pl), res_l, options)
    dense = gas = unres = 0
    min_tpd = float("inf")
    for t in native.trials:
        q = t.quantities
        if "tpd_over_rt" in q and math.isfinite(q["tpd_over_rt"]):
            min_tpd = min(min_tpd, float(q["tpd_over_rt"]))
        if t.resolved_descent:
            eta = math.exp(t.split_coordinates[-1]) if (t.split_coordinates and math.isfinite(t.split_coordinates[-1])) else float("nan")
            if math.isfinite(eta) and eta >= 0.1:
                dense += 1
            else:
                gas += 1
        if t.evidence in ("unresolved", "indeterminate", "negative_plane_without_positive_donor"):
            unres += 1
    return dict(
        tpd_status="Completed" if native.completed else f"Incomplete:{native.message}",
        tpd_completed=bool(native.completed),
        min_tpd_over_rt=None if not math.isfinite(min_tpd) else round(min_tpd, 6),
        dense_descents=dense,
        gas_descents=gas,
        unresolved_trials=unres,
    )


def run_block3_blend_smoke(models: dict[str, dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pairs = [("mea", "mdea"), ("dea", "mdea"), ("amp", "mdea"), ("mea", "amp"), ("dea", "amp")]
    temps = (313.15, 353.15, 393.15)  # 40, 80, 120 °C
    alphas = [round(0.05 * k, 2) for k in range(1, 12)]  # 0.05..0.55
    tpd_spot_alphas = {0.10, 0.30, 0.50}
    tpd_spot_temps = {313.15, 393.15}

    rows_out: list[dict[str, Any]] = []
    pair_summaries: dict[str, Any] = {}

    for n1, n2 in pairs:
        blend = assemble_blend(models, n1, n2, cross_assoc=True)
        a1, a2 = blend["a1"], blend["a2"]
        cids = list(blend["params"].component_ids)
        idx_co2 = cids.index("carbon-dioxide")
        idx_h2o = cids.index("water")

        # 15 wt% amine1 + 15 wt% amine2 + 70 wt% water
        n_a1 = 0.15 / blend["masses"][a1]
        n_a2 = 0.15 / blend["masses"][a2]
        n_w = 0.70 / blend["masses"]["water"]
        n_am_tot = n_a1 + n_a2

        passed = missed = unavailable = 0
        monotone_all = True
        monotone_by_T: dict[str, bool] = {}
        tpd_checked = tpd_dense = tpd_gas = tpd_unres = 0

        for T_K in temps:
            prev_res = None
            p_co2_seq: list[float] = []
            for alpha in alphas:
                feed = {a1: n_a1, a2: n_a2, "water": n_w, "carbon-dioxide": alpha * n_am_tot}
                p_guess = prev_res.pressure if (prev_res is not None and prev_res.requested_tolerance_met) else (1e4 if T_K < 350 else 1e5)
                pb = make_blend_bubble(blend, T_K, feed, P_guess_Pa=p_guess)
                tpd_info = dict(
                    tpd_status=None,
                    tpd_completed=None,
                    min_tpd_over_rt=None,
                    dense_descents=None,
                    gas_descents=None,
                    unresolved_trials=None,
                )
                try:
                    res = solve_with_fallback(blend["model"], pb, start=prev_res)
                    if res.success and res.requested_tolerance_met:
                        passed += 1
                        prev_res = res
                        yv = res.phase_mole_fractions(1)
                        P_kPa = float(res.pressure / 1000.0)
                        p_co2_kPa = float(yv[idx_co2] * P_kPa)
                        p_h2o_kPa = float(yv[idx_h2o] * P_kPa)
                        p_co2_seq.append(p_co2_kPa)
                        status = "Available"
                        res_max = max_abs_residual(res)
                        if T_K in tpd_spot_temps and alpha in tpd_spot_alphas:
                            tpd_info = tpd_spot_check(blend, pb, res)
                            tpd_checked += 1
                            tpd_dense += tpd_info["dense_descents"] or 0
                            tpd_gas += tpd_info["gas_descents"] or 0
                            tpd_unres += tpd_info["unresolved_trials"] or 0
                    else:
                        missed += 1
                        P_kPa = p_co2_kPa = p_h2o_kPa = None
                        res_max = max_abs_residual(res)
                        status = f"NotConverged:{res.message}"
                except Exception as exc:
                    unavailable += 1
                    P_kPa = p_co2_kPa = p_h2o_kPa = res_max = None
                    status = f"Exception:{type(exc).__name__}:{exc}"

                rows_out.append(
                    dict(
                        blend=blend["pair"],
                        n_species=len(cids),
                        n_reactions=len(blend["reactions"]),
                        w_amine1=0.15,
                        w_amine2=0.15,
                        T_C=round(T_K - 273.15, 2),
                        T_K=T_K,
                        alpha=alpha,
                        P_tot_kPa=P_kPa,
                        p_CO2_kPa=p_co2_kPa,
                        p_H2O_kPa=p_h2o_kPa,
                        status=status,
                        max_residual=res_max,
                        **tpd_info,
                    )
                )
            iso_mono = len(p_co2_seq) == len(alphas) and all(
                p_co2_seq[i] < p_co2_seq[i + 1] for i in range(len(p_co2_seq) - 1)
            )
            monotone_by_T[f"{int(round(T_K - 273.15))}C"] = iso_mono
            monotone_all = monotone_all and iso_mono

        pair_summaries[blend["pair"]] = dict(
            n_species=len(cids),
            n_reactions=len(blend["reactions"]),
            total=len(temps) * len(alphas),
            passed=passed,
            missed=missed,
            unavailable=unavailable,
            strictly_monotone_all_T=monotone_all,
            monotone_by_T=monotone_by_T,
            tpd_spot_checks=tpd_checked,
            tpd_dense_descents_total=tpd_dense,
            tpd_gas_descents_total=tpd_gas,
            tpd_unresolved_trials_total=tpd_unres,
        )

    return rows_out, pair_summaries


# Austgen, Rochelle & Chen (1991), Ind. Eng. Chem. Res. 30(3), 543-555, p. 545
# Verified directly against Zotero PDF attachment UNTA6KIT (SHA-256 8c0a6a57e5bf9e28b1f9da8022d54290506fe04b4286b6494ef8a44fd924f8db).
# Table III: 2.0 kmol/m3 MDEA, 2.0 kmol/m3 MEA aqueous solution (CO2-free basis)
AUSTGEN_1991_TABLE_III = [
    # (T_C, P_CO2_kPa, alpha_sample1, alpha_sample2)
    (40.0, 0.0506, 0.156, 0.157),
    (40.0, 0.122, 0.199, 0.198),
    (40.0, 0.323, 0.243, 0.245),
    (40.0, 0.724, 0.289, 0.286),
    (40.0, 2.48, 0.358, 0.354),
    (40.0, 8.99, 0.446, 0.449),
    (40.0, 51.7, 0.601, 0.594),
    (40.0, 93.1, 0.649, 0.649),
    (40.0, 203.7, 0.710, 0.726),
    (40.0, 312.9, 0.781, 0.777),
    (80.0, 0.304, 0.0756, 0.0759),
    (80.0, 1.65, 0.151, 0.152),
    (80.0, 9.54, 0.257, 0.256),
    (80.0, 111.8, 0.439, 0.440),
    (80.0, 168.5, 0.486, 0.482),
    (80.0, 258.2, 0.524, 0.526),
]

# Table IV: 2.0 kmol/m3 MDEA, 2.0 kmol/m3 DEA aqueous solution (CO2-free basis)
AUSTGEN_1991_TABLE_IV = [
    (40.0, 0.136, 0.0748, 0.0750),
    (40.0, 0.276, 0.107, 0.107),
    (40.0, 0.769, 0.171, 0.171),
    (40.0, 2.24, 0.257, 0.256),
    (40.0, 5.92, 0.341, 0.340),
    (40.0, 24.2, 0.492, 0.486),
    (40.0, 93.2, 0.655, 0.650),
    (40.0, 205.2, 0.741, 0.745),
    (40.0, 203.4, 0.746, 0.753),
    (40.0, 309.3, 0.802, 0.793),
    (80.0, 0.455, 0.0240, 0.0242),
    (80.0, 1.42, 0.0471, 0.0469),
    (80.0, 9.06, 0.132, 0.130),
    (80.0, 120.0, 0.373, 0.379),
    (80.0, 178.4, 0.440, 0.432),
    (80.0, 259.1, 0.495, 0.494),
]


def solve_water_moles_for_molarity(
    blend: dict[str, Any], c1_mol_L: float, c2_mol_L: float, T_prep_K: float = 298.15
) -> tuple[float, float, float, float]:
    """Solve for n_water (mol per L solution) giving exact molarities (c1, c2) at T_prep_K, 1 atm."""
    a1, a2 = blend["a1"], blend["a2"]
    m_a1, m_a2, m_w = blend["masses"][a1], blend["masses"][a2], blend["masses"]["water"]

    def residual(n_w: float) -> float:
        n_tot = c1_mol_L + c2_mol_L + n_w
        x = {a1: c1_mol_L / n_tot, a2: c2_mol_L / n_tot, "water": n_w / n_tot}
        st = blend["model"].state(T_prep_K, P=101_325.0, x=x, phase="liquid")
        # Molarity of a1 in mol/L = x_a1 * rho_mol_m3 / 1000
        c1_calc = x[a1] * st.molar_density / 1000.0
        return c1_calc - c1_mol_L

    n_w_root = brentq(residual, 20.0, 55.0, xtol=1e-10)
    m_tot = c1_mol_L * m_a1 + c2_mol_L * m_a2 + n_w_root * m_w
    w1 = c1_mol_L * m_a1 / m_tot
    w2 = c2_mol_L * m_a2 / m_tot
    rho_kg_m3 = m_tot * 1000.0  # kg per 1 L * 1000 = kg/m3
    return float(n_w_root), float(w1), float(w2), float(rho_kg_m3)


def run_block3_austgen(models: dict[str, dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    datasets = [
        ("Table_III_MEA_MDEA", "mea", "mdea", AUSTGEN_1991_TABLE_III),
        ("Table_IV_DEA_MDEA", "dea", "mdea", AUSTGEN_1991_TABLE_IV),
    ]
    rows_out: list[dict[str, Any]] = []
    summaries: dict[str, Any] = {}

    for label, n1, n2, table in datasets:
        blend_ws = assemble_blend(models, n1, n2, cross_assoc=True)
        blend_noca = assemble_blend(models, n1, n2, cross_assoc=False)
        n_w, w1, w2, rho_25 = solve_water_moles_for_molarity(blend_ws, 2.0, 2.0, T_prep_K=298.15)
        n_w_noca, _, _, _ = solve_water_moles_for_molarity(blend_noca, 2.0, 2.0, T_prep_K=298.15)

        a1, a2 = blend_ws["a1"], blend_ws["a2"]
        idx_co2 = list(blend_ws["params"].component_ids).index("carbon-dioxide")

        passed_ws = missed_ws = unavail_ws = 0
        passed_noca = 0
        sub_rows: list[dict[str, Any]] = []

        for idx, (t_C, p_co2_obs, s1, s2) in enumerate(table, start=1):
            T_K = t_C + 273.15
            alpha_mean = 0.5 * (s1 + s2)
            feed_ws = {a1: 2.0, a2: 2.0, "water": n_w, "carbon-dioxide": alpha_mean * 4.0}
            feed_noca = {a1: 2.0, a2: 2.0, "water": n_w_noca, "carbon-dioxide": alpha_mean * 4.0}

            p_pred_ws = p_pred_noca = None
            P_tot_ws = None
            status_ws = ""
            try:
                pb_ws = make_blend_bubble(blend_ws, T_K, feed_ws, P_guess_Pa=max(5000.0, p_co2_obs * 1000.0 + 1e4))
                r_ws = solve_with_fallback(blend_ws["model"], pb_ws)
                if r_ws.success and r_ws.requested_tolerance_met:
                    passed_ws += 1
                    yv = r_ws.phase_mole_fractions(1)
                    P_tot_ws = float(r_ws.pressure / 1000.0)
                    p_pred_ws = float(yv[idx_co2] * P_tot_ws)
                    status_ws = "Available"
                else:
                    missed_ws += 1
                    status_ws = f"NotConverged:{r_ws.message}"
            except Exception as exc:
                unavail_ws += 1
                status_ws = f"Exception:{type(exc).__name__}:{exc}"

            try:
                pb_no = make_blend_bubble(blend_noca, T_K, feed_noca, P_guess_Pa=max(5000.0, p_co2_obs * 1000.0 + 1e4))
                r_no = solve_with_fallback(blend_noca["model"], pb_no)
                if r_no.success and r_no.requested_tolerance_met:
                    passed_noca += 1
                    p_pred_noca = float(r_no.phase_mole_fractions(1)[idx_co2] * r_no.pressure / 1000.0)
            except Exception:
                p_pred_noca = None

            rec = dict(
                source="Austgen1991_IECR_30_545",
                table=label,
                blend=blend_ws["pair"],
                row_index=idx,
                T_C=t_C,
                T_K=T_K,
                c_amine1_mol_L=2.0,
                c_amine2_mol_L=2.0,
                w_amine1_25C=round(w1, 5),
                w_amine2_25C=round(w2, 5),
                alpha_sample1=s1,
                alpha_sample2=s2,
                alpha_mean=round(alpha_mean, 5),
                p_CO2_obs_kPa=p_co2_obs,
                p_CO2_pred_WS_kPa=p_pred_ws,
                rel_err_WS_pct=(100.0 * (p_pred_ws / p_co2_obs - 1.0)) if p_pred_ws is not None else None,
                p_CO2_pred_noCA_kPa=p_pred_noca,
                rel_err_noCA_pct=(100.0 * (p_pred_noca / p_co2_obs - 1.0)) if p_pred_noca is not None else None,
                P_tot_pred_WS_kPa=P_tot_ws,
                status=status_ws,
            )
            rows_out.append(rec)
            sub_rows.append(rec)

        avail_ws = [x for x in sub_rows if x["status"] == "Available"]
        avail_noca = [x for x in sub_rows if x["p_CO2_pred_noCA_kPa"] is not None]
        summaries[label] = dict(
            blend=blend_ws["pair"],
            conversion_25C=dict(
                n_water_mol_per_L=round(n_w, 4),
                w_amine1=round(w1, 5),
                w_amine2=round(w2, 5),
                w_total_amine=round(w1 + w2, 5),
                unloaded_rho_25C_kg_m3=round(rho_25, 2),
            ),
            total=len(sub_rows),
            passed_WS=passed_ws,
            missed_WS=missed_ws,
            unavailable_WS=unavail_ws,
            overall_WS=score_series([(x["p_CO2_obs_kPa"], x["p_CO2_pred_WS_kPa"]) for x in avail_ws]),
            overall_noCA=score_series([(x["p_CO2_obs_kPa"], x["p_CO2_pred_noCA_kPa"]) for x in avail_noca]),
            by_temperature_WS={
                f"{int(t)}C": score_series(
                    [(x["p_CO2_obs_kPa"], x["p_CO2_pred_WS_kPa"]) for x in avail_ws if x["T_C"] == t]
                )
                for t in sorted({x["T_C"] for x in avail_ws})
            },
        )

    return rows_out, summaries


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------


def main() -> None:
    warnings.filterwarnings("ignore", category=epcsaft.DomainWarning)
    t0 = time.monotonic()
    wheel_sha = verify()
    commit = engine_commit()

    print(f"Running low-hanging zero-parameter checks on epcsaft=={epcsaft.__version__} ({commit[:8]})")
    models = load_reported_models()
    pas_prime_pt = load_pas_prime_point(models["mea"])

    t1 = time.monotonic()
    v_mea_rows, v_mea_sum = run_block1_hilliard_volatility(models["mea"])
    write_csv(OUT_DIR / "volatility_mea.csv", v_mea_rows)
    print(f"[1.1] Hilliard MEA/H2O volatility: {v_mea_sum['passed']}/{v_mea_sum['total']} ok ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    v_amp_rows, v_amp_sum = run_block1_amp_volatility(models["amp"])
    write_csv(OUT_DIR / "volatility_amp.csv", v_amp_rows)
    print(f"[1.2] Hartono y_AMP volatility:    {v_amp_sum['passed']}/{v_amp_sum['total']} ok ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    phys_rows, phys_sum = run_block1_physical_co2(models["mea"], pas_prime_pt)
    write_csv(OUT_DIR / "physical_co2.csv", phys_rows)
    print(f"[1.3] Physical CO2 (Wong + N2O):   {len(phys_rows)} rows written ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    cl_rows, cl_sum = run_block1_meahcl(models["mea"], pas_prime_pt)
    write_csv(OUT_DIR / "meahcl_vp.csv", cl_rows)
    print(f"[1.4] Lee & Lee MEAH+Cl- VP:       {cl_sum['passed']}/{cl_sum['total']} ok ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    eng_rows, eng_sum = run_block2_engineering_screening(models)
    write_csv(OUT_DIR / "engineering_screening.csv", eng_rows)
    print(f"[2]   Engineering screening grid:  {len(eng_rows)} rows written ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    smoke_rows, smoke_sum = run_block3_blend_smoke(models)
    write_csv(OUT_DIR / "blend_smoke_grid.csv", smoke_rows)
    print(f"[3.1] Binary blend smoke + TPD:    {len(smoke_rows)} rows written ({time.monotonic() - t1:.1f}s)")

    t1 = time.monotonic()
    austgen_rows, austgen_sum = run_block3_austgen(models)
    write_csv(OUT_DIR / "blend_austgen_check.csv", austgen_rows)
    print(f"[3.2] Austgen 1991 blend VLE:      {len(austgen_rows)} rows written ({time.monotonic() - t1:.1f}s)")

    summary = dict(
        engine=dict(version=epcsaft.__version__, commit=commit, wheel_sha256=wheel_sha),
        endpoints={
            name: dict(
                selected=entry["selection"]["selected"],
                endpoint_fingerprint=entry["selection"]["endpoint_fingerprint"],
            )
            for name, entry in models.items()
        },
        elapsed_seconds=round(time.monotonic() - t0, 2),
        block1=dict(
            hilliard_volatility=v_mea_sum,
            hartono_y_amp=v_amp_sum,
            physical_co2=phys_sum,
            meahcl_vp=cl_sum,
        ),
        block2_engineering_screening=eng_sum,
        block3_blends=dict(
            smoke_grid=smoke_sum,
            austgen_1991=austgen_sum,
        ),
    )
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Done in {summary['elapsed_seconds']} s -> {OUT_DIR}")


if __name__ == "__main__":
    main()

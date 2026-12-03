"""Stage 1 single-gas MDEA calibration and held-out H2S pressure predictions."""

import csv
import importlib.util
import json
import os
from collections import Counter, defaultdict
from functools import lru_cache
from math import log
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
BASE = HERE.with_name("sour-gas-stage0b")
spec = importlib.util.spec_from_file_location("stage0b", BASE / "run.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
s = base.s
eq = s.eq


@lru_cache
def declaration():
    inputs, doc, reactions, mw, ma = base.base()
    # Kuranov's nominal 413 K isotherm extends to 413.16 K. Preserve every
    # coefficient and the two Fit A reactions; extrapolate only the new H2S law.
    sulfide = next(r for r in reactions if r.name == "H2S-first-dissociation")
    sulfide.correlation.temperature_max = 413.16
    record = json.loads((BASE / "parameters_and_calibration.json").read_text())
    salt = record["salt"]["fits"]["m=1.6686,Born=1"]
    binary = record["binary"]["fits"][record["binary"]["selected"]]["coefficients"]
    base.component_value(doc, s.HS, "segment_count", salt["segments"])
    base.salt.set_pair(
        doc,
        s.HS,
        s.W,
        base.salt.law_node(
            f"pair/{s.HS}/{s.W}/k_ij", *salt["coefficients"], base.TREF, base.SOURCE
        ),
    )
    return inputs, doc, reactions, mw, ma, binary


@lru_cache(maxsize=64)
def model_at(k, T):
    _, doc, _, _, _, binary = declaration()
    base.pair(doc, s.W, s.H2S, base.law(T, "linear", binary))
    base.pair(doc, s.HS, s.MDEAH, k)
    return base.mixture(doc)


@lru_cache
def jou_stock(c, T):
    _, doc, _, mw, ma, _ = declaration()
    model = base.mixture(doc, [s.W, s.MDEA])

    def density(m):
        amounts = {s.W: 1 / mw, s.MDEA: m}
        x = [amounts[j] / sum(amounts.values()) for j in model.component_ids]
        return model.state(T, P=101325.0, x=x, phase="liquid").molar_density

    def concentration(m):
        return (m / (1 / mw + m)) * density(m) / 1000

    m = brentq(lambda m: concentration(m) - c, 0.01, 20)
    return m, (1 + ma * m) * density(m) / (1 / mw + m)


def measurements(stock_T=298.15):
    states = []
    with (HERE / "mdea_h2s_single_gas_data.csv").open() as file:
        for r in csv.DictReader(file):
            jou = r["role"] == "held_out_prediction"
            c = float(r["c_MDEA_mol_L"]) if jou else None
            m = jou_stock(c, stock_T)[0] if jou else float(r["m_MDEA_mol_kg_water"])
            h = (
                m * float(r["loading_mol_per_mol"])
                if jou
                else float(r["m_H2S_mol_kg_water"])
            )
            T = float(r["temperature"]) + (273.15 if jou else 0)
            P = float(r["pressure"]) * (1e3 if jou else 1e5)
            states.append(
                dict(
                    case=r["case"],
                    series=r["source"],
                    role=r["role"],
                    stock=c or m,
                    stock_unit="mol/L" if jou else "mol/kg water",
                    m_MDEA=m,
                    m_H2S=h,
                    T_K=T,
                    isotherm_K=round(T),
                    kind="experiment",
                    p_total_exp_Pa=None if jou else P,
                    p_H2S_exp_Pa=P if jou else None,
                    source_note=r["source_note"],
                )
            )
    return states


def isotherms(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["series"], row["stock"], row["isotherm_K"]].append(row)
    return [sorted(group, key=lambda r: r["m_H2S"]) for group in groups.values()]


def evaluate_group(task):
    k, rows = task
    _, _, rx, mw, ma, _ = declaration()
    evaluated, start = [], None
    for state in rows:
        model = model_at(k, state["T_K"])
        values, seed = s.solve(model, rx, mw, state, start)
        if seed:
            start = seed
        row = s.result_row(state, values, "", ma)
        target = "p_H2S" if state.get("p_H2S_exp_Pa") else "p_total"
        pred, obs = row.get(target + "_pred_Pa"), state.get(target + "_exp_Pa")
        if pred and obs:
            row.update(
                log_residual=log(pred / obs), relative_error_pct=100 * (pred / obs - 1)
            )
        evaluated.append(row)
    return evaluated


def stability(row, k):
    """Search for a second liquid at the S1 bubble pressure with the native TPD optimizer."""
    from analyses.amines.phase import assemblage_phase, trials, no_descent
    import warnings

    model = model_at(k, row["T_K"])
    _, _, reactions, mw, _, _ = declaration()
    state, seed = s.solve(model, reactions, mw, row, None)
    report = dict(
        case=row["case"],
        temperature_K=row["T_K"],
        m_MDEA=row["m_MDEA"],
        loading=row["m_H2S"] / row["m_MDEA"],
        bubble_status=state["status"],
    )
    if seed is None:
        return {**report, "status": "unavailable", "message": state["solver_attempts"]}
    pressure, x, _ = seed
    reference = eq.NeutralReference(
        solvent=s.W,
        standard_molality_mol_per_kg=1.0,
        solute_molality_ratios={a: 0.125 for a in s.SPECIES if a != s.W},
    )
    parent = eq.Problem(
        T=row["T_K"],
        P=pressure,
        feed=eq.Amounts({s.W: 1 / mw, s.MDEA: row["m_MDEA"], s.H2S: row["m_H2S"]}),
        phases=[eq.Phase("L", kind="liquid", support=s.SPECIES, composition_guess=x)],
        reactions=reactions,
        neutral_reference=reference,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", base.DomainWarning)
        solved = eq.solve_equilibrium(model, parent)
        report.update(
            pressure_Pa=pressure,
            parent_status=solved.message,
            parent_max_scaled_residual=max(
                map(abs, solved.classified_residuals), default=None
            ),
        )
        if not solved.requested_tolerance_met:
            return {**report, "status": "unavailable"}
        options = eq.StabilityOptions()
        template = parent._native(model).phases[0]
        options.trials = [assemblage_phase(template, "L2", "Liquid", template.support)]
        options.plane_value_errors = True
        trial_report = eq.stability_test(
            eq.compile_problem(model, parent), solved, options
        )
    records = trials(trial_report)
    status = (
        "passed"
        if no_descent(trial_report.completed, records)
        else ("missed" if any(t["descent"] for t in records) else "unavailable")
    )
    return {
        **report,
        "status": status,
        "completed": trial_report.completed,
        "message": trial_report.message,
        "trials": records,
    }


def counts(rows):
    tally = Counter(r["status"] for r in rows)
    return {key: tally[key] for key in ("passed", "missed", "unavailable")}


def metric(rows):
    errors = [r["relative_error_pct"] for r in rows if "relative_error_pct" in r]
    return {
        **counts(rows),
        "n_observations": len(rows),
        "n_pressures": len(errors),
        "ARD_pct": float(np.mean(np.abs(errors))) if errors else None,
        "signed_bias_pct": float(np.mean(errors)) if errors else None,
    }


def grouped(rows, keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return [
        {**dict(zip(keys, values)), **metric(group)}
        for values, group in sorted(groups.items())
    ]


def write_json(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def fit(cal_rows, evaluate):
    from scipy.optimize import minimize
    from scipy.stats import chi2

    @lru_cache(maxsize=None)
    def residuals(k):
        rows = evaluate(k, cal_rows)
        failed = [r["case"] for r in rows if r["status"] != "passed"]
        if failed:
            raise ValueError(
                f"All-row calibration objective unavailable at k={k}: {failed}"
            )
        return np.array([r["log_residual"] for r in rows])

    # evaluate() preserves isotherm and internal loading order on every call.
    ordered = sum(isotherms(cal_rows), [])
    n_source = Counter(r["series"] for r in ordered)
    weights = np.array(
        [len(ordered) / (len(n_source) * n_source[r["series"]]) for r in ordered]
    )

    def jacobian(k):
        # Absolute perturbation also resolves the derivative when a step crosses
        # k=0. A relative perturbation there can be smaller than working precision.
        left, right = max(-1.0, k - 1e-4), min(1.0, k + 1e-4)
        return (residuals(right) - residuals(left)) / (right - left)

    def optimize(start, w):
        def objective(a):
            k = float(a[0])
            e = residuals(k)
            return np.mean(w * e**2), np.array([2 * np.mean(w * e * jacobian(k))])

        result = minimize(
            objective, [start], method="L-BFGS-B", jac=True, bounds=[(-1.0, 1.0)]
        )
        k = float(result.x[0])
        e = residuals(k)
        return dict(
            start=start,
            k=k,
            weighted_mean_square=float(np.mean(w * e**2)),
            optimizer_message=result.message,
            optimizer_success=result.success,
            total_pressure_ARD_pct=float(100 * np.mean(abs(np.expm1(e)))),
        )

    starts = [optimize(k, 1.0) for k in [-0.2, 0.0, 0.5, 0.8]]
    best = min(starts, key=lambda r: r["weighted_mean_square"])
    k = best["k"]
    alternate = optimize(k, weights)
    profile = []
    for test in np.linspace(-1.0, 1.0, 21):
        e = residuals(float(test))
        profile.append(
            dict(
                k=float(test),
                row_MSE=float(np.mean(e**2)),
                source_balanced_MSE=float(np.mean(weights * e**2)),
            )
        )
    J = jacobian(k)
    e = residuals(k)
    se = float(np.sqrt((e @ e) / (len(e) - 1) / (J @ J)))
    # Conditional one-sided likelihood-ratio profile for a bound-active fit.
    # Estimate a common Gaussian log-pressure variance at each tested k.
    cutoff = float(chi2.ppf(0.90, 1))

    def profile_difference(test):
        r = residuals(test)
        return len(e) * np.log((r @ r) / (e @ e)) - cutoff

    lower = brentq(profile_difference, -1.0, k, xtol=1e-5)
    return dict(
        parameter="k_MDEAH+_HS-",
        bounds=[-1, 1],
        k=k,
        conditional_SE=se,
        upper_bound_active=(k == 1.0),
        profile_95pct_lower=lower,
        profile_basis="One-sided 95% conditional Gaussian profile. n log(SSE(k)/SSE(best)) = 2.7055.",
        objective_derivative_at_fit=float(2 * np.mean(e * J)),
        SE_basis="Local linearized residual Jacobian; independent equal-variance log-pressure errors, all other coefficients fixed.",
        objective="Mean squared ln(P_total_pred/P_total_observed), equal weight per calibration row",
        source_counts=dict(n_source),
        multistart=starts,
        profile=profile,
        equal_source_weight_fit=alternate,
    )


def loading_band(alpha):
    if alpha < 0.2:
        return "0 <= alpha < 0.2"
    if alpha < 0.8:
        return "0.2 <= alpha < 0.8"
    if alpha <= 1.4:
        return "0.8 <= alpha <= 1.4"
    return "alpha > 1.4"


def monotonic(grid, fixed, variable):
    groups = defaultdict(list)
    for row in grid:
        groups[(row["series"], row[fixed])].append(row)
    pairs = []
    for group in groups.values():
        ordered = sorted(group, key=lambda r: r[variable])
        for a, b in zip(ordered, ordered[1:]):
            pair = dict(first=a["case"], second=b["case"], status="unavailable")
            if a["status"] == b["status"] == "passed":
                delta = b["p_H2S_pred_Pa"] - a["p_H2S_pred_Pa"]
                pair.update(status="passed" if delta > 0 else "missed", step_Pa=delta)
            pairs.append(pair)
    return {**counts(pairs), "comparisons": pairs}


def main():
    from multiprocessing import get_context
    from hashlib import sha256

    inputs, _, _, _, _, _ = declaration()
    states = measurements()
    calibration_rows = [r for r in states if r["role"] == "calibration"]
    held_out = [r for r in states if r["role"] == "held_out_prediction"]
    grid = s.sweep_rows(s.read_probe())
    for r in grid:
        r.update(stock=r["m_MDEA"], stock_unit="mol/kg water", role="sweep")
    workers = min(3, max(1, int(os.environ.get("AGENT_HEAVY_CORES", "3"))))
    with get_context("fork").Pool(workers) as pool:

        def evaluate(k, rows):
            return sum(pool.map(evaluate_group, [(k, g) for g in isotherms(rows)]), [])

        calibration = fit(calibration_rows, evaluate)
        k = calibration["k"]
        calibration.update(
            engine=inputs["engine"],
            frozen=inputs["frozen_fit"],
            base_record_sha256=sha256(
                (BASE / "parameters_and_calibration.json").read_bytes()
            ).hexdigest(),
            jou_stock_basis=[
                dict(
                    c_mol_L=c,
                    T_K=t,
                    m_mol_kg_water=jou_stock(c, t)[0],
                    rho_kg_m3=jou_stock(c, t)[1],
                )
                for c in (1.0, 2.0, 4.28)
                for t in (298.15, 295.0)
            ],
        )
        write_json("calibration.json", calibration)
        print(f"calibration k={k:.6f}", flush=True)
        results, summary = [], {}
        for arm, parameter in [("B3", 0.0), ("S1", k)]:
            rows = evaluate(parameter, calibration_rows + held_out)
            for r in rows:
                r.update(arm=arm, loading_band=loading_band(r["loading_mol_per_mol"]))
            results.extend(rows)
            summary[arm] = {
                "by_role": grouped(rows, ["role"]),
                "by_source": grouped(rows, ["series"]),
                "by_stock": grouped(rows, ["series", "stock", "stock_unit"]),
                "by_temperature": grouped(rows, ["series", "isotherm_K"]),
                "by_stock_temperature": grouped(
                    rows, ["series", "stock", "stock_unit", "isotherm_K"]
                ),
                "by_loading": grouped(rows, ["series", "loading_band"]),
                "jou_phase_flag": grouped(
                    [r for r in rows if r["series"] == "jou-1982"], ["source_note"]
                ),
            }
        sweep = evaluate(k, grid)
        for r in sweep:
            r["arm"] = "S1"
        results.extend(sweep)
        summary["sweep"] = counts(sweep)
        summary["loading_increases"] = monotonic(sweep, "T_K", "loading_mol_per_mol")
        # Analytical m_H2S/m_MDEA may differ by an ulp between stocks.
        summary["temperature_increases"] = monotonic(
            sweep, "loading_mol_per_mol", "T_K"
        )
        checks = [
            r
            for r in grid
            if r["isotherm_K"] in (313, 353, 393)
            and round(r["m_H2S"] / r["m_MDEA"], 1) in (0.2, 0.8, 1.4)
        ]
        tpd = pool.starmap(stability, [(r, k) for r in checks])
        summary["native_dense_phase_TPD"] = {**counts(tpd), "checks": tpd}
        # Kuranov p. 1964 describes Jou's three stocks on a 295 K volume basis.
        alternate = [
            r for r in measurements(295.0) if r["role"] == "held_out_prediction"
        ]
        alt = evaluate(k, alternate)
        for r in alt:
            r.update(arm="S1", kind="stock_T_295K")
        results.extend(alt)
        summary["jou_sensitivity_295K"] = {
            "aggregate": metric(alt),
            "by_stock": grouped(alt, ["stock", "stock_unit"]),
        }
    write_json("summary.json", summary)
    keys = dict.fromkeys(k for row in results for k in row)
    with (HERE / "results.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()

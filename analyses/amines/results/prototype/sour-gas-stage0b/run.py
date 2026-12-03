"""Calibrate non-amine bases on independent targets, then replay the Stage 0 probe."""

import csv
import importlib.util
import json
import warnings
from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
STAGE0 = HERE.with_name("sour-gas-stage0")
sys.path.insert(0, str(HERE.parents[4]))
from analyses.amines import salt  # noqa: E402
from epcsaft import Mixture, Parameters, DomainWarning, equilibrium as eq  # noqa: E402
from epcsaft.parameters import document_mapping  # noqa: E402

spec = importlib.util.spec_from_file_location("stage0", STAGE0 / "run.py")
s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)
W, H2S, HS, MDEAH, NA = s.W, s.H2S, s.HS, s.MDEAH, salt.NA
SOURCE = dict(source_id="stage0b", locator="Stage 0b parameters_and_calibration.json")
TREF = 353.15
SALT_RECORD = salt.FIT_SETS["sodium-salts"]["retained"] / "summary.json.gz"


def table(name):
    with (HERE / name).open(newline="") as file:
        return list(csv.DictReader(file))


def dump(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def pair(doc, a, b, value):
    identity = f"pair/{min(a, b)}/{max(a, b)}/k_ij"
    salt.set_pair(doc, a, b, salt.k_node(doc, identity, value, SOURCE))


def base():
    inputs = json.loads((STAGE0 / "sources_and_parameters.json").read_text())
    if (s.verify(), s.engine_commit()) != (
        inputs["engine"]["wheel_sha256"],
        inputs["engine"]["commit"],
    ):
        raise ValueError("Stage 0b requires the Stage 0 wheel")
    model, reactions, mw, ma = s.model_and_reactions(inputs)
    doc = document_mapping(model.parameters)
    doc["sources"].append(
        dict(
            source_id="stage0b", citation="Issue 453 Stage 0b", use_basis="Calibration"
        )
    )
    return inputs, doc, reactions, mw, ma


def component_value(doc, name, field, value):
    comp = next(c for c in doc["components"] if c["component_id"] == name)
    node = next(c for c in comp["coefficients"] if c["family"] == field)
    node["value"]["magnitude"] = value
    node["provenance"] = SOURCE


def mixture(doc, components=None):
    return Mixture(Parameters.from_mapping(doc, components=components))


def law(T, kind, coeff):
    if kind == "constant":
        return coeff[0]
    if kind == "linear":
        return coeff[0] + coeff[1] * (T - TREF)
    return coeff[0] + coeff[1] * (1 / T - 1 / TREF)


def fit_binary(doc, mw):
    rows = table("h2o_h2s_binary_data.csv")
    observations = np.array([float(r["target"]) for r in rows])
    is_vle = np.array([r["role"] == "measurement" for r in rows])
    weights = np.where(is_vle, 1 / sqrt(sum(is_vle)), 1 / sqrt(sum(~is_vle)))

    @lru_cache(maxsize=256)
    def model(k):
        modified = deepcopy(doc)
        pair(modified, W, H2S, k)
        return mixture(modified, [W, H2S])

    def predictions(kind, coeff, failures=None):
        out = []
        for row in rows:
            T = float(row["T_K"])
            binary = model(law(T, kind, coeff))
            if row["role"] == "correlation":
                ref = binary.reference(
                    T, float(row["p_water_sat_Pa"]), solvent_fractions=[1.0, 0.0]
                )
                (h,) = ref.henry_constants(solutes=[H2S])
                out.append(h.henry_constant_px * mw)
            else:
                m = float(row["m_H2S_mol_per_kg_water"])
                feed = {W: 1 / mw, H2S: m}
                problem = eq.Problem(
                    T=T,
                    P=eq.Free(float(row["target"])),
                    feed=eq.Amounts(feed),
                    phases=[
                        eq.Phase("L", kind="liquid", support=[W, H2S]),
                        eq.Phase(
                            "V",
                            kind="vapor",
                            support=[W, H2S],
                            amount=eq.Pinned(0.0),
                            composition_guess={H2S: 0.98, W: 0.02},
                        ),
                    ],
                )
                result = eq.solve_equilibrium(binary, problem)
                if not result.success or not result.requested_tolerance_met:
                    if failures is None:
                        raise RuntimeError((row, result.message))
                    failures.append(
                        dict(
                            locator=row["locator"],
                            message=result.message,
                            pressure=result.pressure,
                        )
                    )
                    out.append(np.nan)
                    continue
                out.append(result.pressure)
        return np.array(out)

    def score(pred):
        ard = abs(pred / observations - 1) * 100
        return dict(
            VLE_AARD_pct=ard[is_vle].mean(),
            Henry_AARD_pct=ard[~is_vle].mean(),
            predictions=pred.tolist(),
            Henry_signed_errors_pct=((pred / observations - 1)[~is_vle] * 100).tolist(),
        )

    failures = []
    initial = predictions("constant", [0.0], failures)
    # Follow the last admitted zero-k binary vapor root to distinguish branch loss
    # from a poor start on the three rich rows. This experiment never enters the fit.
    branch = []
    pressure, y = 3.8e6, {W: 0.005, H2S: 0.995}
    for m in [
        0.9204,
        0.95,
        1.0,
        1.025,
        1.05,
        1.075,
        1.1,
        1.15,
        1.2,
        1.2337,
        1.5318,
        1.7194,
    ]:
        T = 313.15 if m < 1.5 else 313.16
        x = {W: 1 / (1 + mw * m), H2S: mw * m / (1 + mw * m)}
        problem = eq.Problem(
            T=T,
            P=eq.Free(pressure),
            feed=eq.Amounts({W: 1 / mw, H2S: m}),
            phases=[
                eq.Phase("L", kind="liquid", support=[W, H2S], composition_guess=x),
                eq.Phase(
                    "V",
                    kind="vapor",
                    support=[W, H2S],
                    amount=eq.Pinned(0.0),
                    composition_guess=y,
                ),
            ],
        )
        result = eq.solve_equilibrium(model(0.0), problem)
        branch.append(
            dict(T_K=T, m=m, pressure_Pa=result.pressure, message=result.message)
        )
        if result.success and result.requested_tolerance_met:
            pressure = result.pressure
            y = dict(zip([W, H2S], result.phase_mole_fractions(1), strict=True))
    fits = {
        "Stage 0": dict(
            branch_diagnostic=branch,
            predictions=[float(v) if np.isfinite(v) else None for v in initial],
            failures=failures,
            VLE_available=int(np.isfinite(initial[is_vle]).sum()),
            Henry_AARD_pct=float(
                np.mean(abs(initial[~is_vle] / observations[~is_vle] - 1)) * 100
            ),
        )
    }
    for kind, start in [
        ("constant", [-0.04]),
        ("linear", [-0.04, 0.0001]),
        ("reciprocal", [-0.04, -13.0]),
    ]:

        def residual(coeff):
            return weights * np.log(predictions(kind, coeff) / observations)

        fit = least_squares(residual, start, x_scale="jac", diff_step=1e-4, ftol=1e-9)
        pred = predictions(kind, fit.x)
        cov = (
            np.linalg.inv(fit.jac.T @ fit.jac)
            * sum(fit.fun**2)
            / (len(rows) - len(start))
        )
        fits[kind] = dict(
            coefficients=fit.x.tolist(),
            objective=sum(fit.fun**2),
            conditional_SE=np.sqrt(np.diag(cov)).tolist(),
            **score(pred),
        )
    return fits


def reactive_binary_check(doc, reactions, mw, fit, salt_law):
    """Test the neutral finite-concentration approximation after independent salt calibration."""
    doc = deepcopy(doc)
    species = (W, H2S, s.H, s.OH, HS)
    salt.set_pair(
        doc, HS, W, salt.law_node(f"pair/{HS}/{W}/k_ij", *salt_law, TREF, SOURCE)
    )
    reference = eq.NeutralReference(
        solvent=W,
        standard_molality_mol_per_kg=1.0,
        solute_molality_ratios={H2S: 0.25, s.H: 0.25, s.OH: 0.125, HS: 0.125},
    )
    out = []
    for row, neutral_p in zip(
        table("h2o_h2s_binary_data.csv"), fit["predictions"], strict=True
    ):
        if row["role"] != "measurement":
            continue
        T, m = float(row["T_K"]), float(row["m_H2S_mol_per_kg_water"])
        pair(doc, W, H2S, law(T, "linear", fit["coefficients"]))
        model = mixture(doc, species)
        extent = sqrt(1e-7 * m)
        seed = {
            W: 1 / mw - extent,
            H2S: m - extent,
            s.H: extent,
            s.OH: 1e-11,
            HS: extent,
        }
        problem = eq.Problem(
            T=T,
            P=eq.Free(neutral_p),
            feed=eq.Amounts({W: 1 / mw, H2S: m}),
            phases=[
                eq.Phase(
                    "L",
                    kind="liquid",
                    support=species,
                    composition_guess={
                        k: v / sum(seed.values()) for k, v in seed.items()
                    },
                ),
                eq.Phase(
                    "V",
                    kind="vapor",
                    support=[W, H2S],
                    amount=eq.Pinned(0.0),
                    composition_guess={W: 0.02, H2S: 0.98},
                ),
            ],
            reactions=[
                r for r in reactions if r.name in ("R1", "H2S-first-dissociation")
            ],
            neutral_reference=reference,
        )
        result = eq.solve_equilibrium(model, problem)
        out.append(
            dict(
                locator=row["locator"],
                pressure_Pa=result.pressure,
                status=result.message,
                relative_change_pct=(result.pressure / neutral_p - 1) * 100
                if result.pressure
                else None,
            )
        )
    return out


def salt_doc(doc):
    retained = salt.read(SALT_RECORD)["document"]
    doc = deepcopy(doc)
    doc["components"].extend(
        c for c in retained["components"] if c["component_id"] == NA
    )
    doc["pairs"].extend(
        p
        for p in retained["pairs"]
        if {p["component_id_a"], p["component_id_b"]} in ({NA, W}, {NA, s.OH})
    )
    existing = {source["source_id"] for source in doc["sources"]}
    doc["sources"].extend(
        src for src in retained["sources"] if src["source_id"] not in existing
    )
    pair(doc, NA, HS, 0.0)
    return doc


def fit_salt(doc, mw, segments, born_ratio, rows, start=(0.0, 0.0)):
    doc = deepcopy(doc)
    component_value(doc, HS, "segment_count", segments)
    component_value(doc, HS, "born_diameter", 3.0349 * born_ratio)
    order = [W, NA, HS, s.OH]
    # Normalize to one kg of initial water. Every hydrolyzed formula unit consumes one water.
    states = []
    for row in rows:
        m, T = float(row["m_Na2S_initial"]), float(row["T_K"])
        nwater = 1 / mw - m
        x = np.array([nwater, 2 * m, m, m]) / (nwater + 4 * m)
        states.append((T, x))
    target = np.log([float(r["water_activity_target"]) for r in rows])
    weights = np.array(
        [1 / sqrt(sum(p["figure"] == r["figure"] for p in rows)) for r in rows]
    )

    def predicted(coeff):
        trial = deepcopy(doc)
        identity = f"pair/{HS}/{W}/k_ij"
        salt.set_pair(
            trial, HS, W, salt.law_node(identity, coeff[0], coeff[1], TREF, SOURCE)
        )
        model = mixture(trial, order)
        values = []
        for T, x in states:
            p = 101325.0
            ref = model.state(T, P=p, x=[1.0, 0.0, 0.0, 0.0], phase="liquid")
            state = model.state(T, P=p, x=x, phase="liquid")
            values.append(
                log(x[0])
                + state.log_fugacity_coefficient[0]
                - ref.log_fugacity_coefficient[0]
            )
        return np.array(values)

    def residual(coeff):
        return weights * (predicted(coeff) / target - 1)

    fit = least_squares(residual, start, x_scale=[0.3, 0.003], diff_step=1e-4)
    values = predicted(fit.x)
    return dict(
        segments=segments,
        born_over_sigma=born_ratio,
        coefficients=fit.x.tolist(),
        osmotic_AARD_pct=float(np.mean(abs(values / target - 1)) * 100),
        objective=sum(fit.fun**2),
        predicted_water_activity=np.exp(values).tolist(),
        series_AARD_pct={
            f: float(
                np.mean(
                    [
                        abs(v / t - 1) * 100
                        for v, t, r in zip(values, target, rows)
                        if r["figure"] == f
                    ]
                )
            )
            for f in ["8", "9"]
        },
    )


def calculate(
    doc,
    reactions,
    mw,
    ma,
    states,
    arm,
    binary=None,
    segments=None,
    hs_law=None,
    born_ratio=1.0,
    cross=0.0,
):
    doc = deepcopy(doc)
    if segments is not None:
        component_value(doc, HS, "segment_count", segments)
        component_value(doc, HS, "born_diameter", 3.0349 * born_ratio)
    if hs_law is not None:
        salt.set_pair(
            doc, HS, W, salt.law_node(f"pair/{HS}/{W}/k_ij", *hs_law, TREF, SOURCE)
        )
    if cross:
        pair(doc, HS, MDEAH, cross)

    @lru_cache(maxsize=32)
    def model(T):
        if binary is not None:
            pair(doc, W, H2S, law(T, *binary))
        return mixture(doc)

    rows, starts = [], {}
    for state in sorted(
        states, key=lambda r: (r["kind"], r["series"], r["isotherm_K"], r["m_H2S"])
    ):
        key = (state["kind"], state["series"], state["isotherm_K"])
        values, seed = s.solve(
            model(state["T_K"]), reactions, mw, state, starts.get(key)
        )
        if seed:
            starts[key] = seed
        row = s.result_row(state, values, arm, ma)
        if state["kind"] == "experiment" and "p_total_pred_Pa" in row:
            obs = row["p_total_exp_Pa"]
            row["total_relative_error_pct"] = 100 * (row["p_total_pred_Pa"] / obs - 1)
            row["partial_ARD_lower_bound_pct"] = 100 * max(
                0.0, row["p_H2S_pred_Pa"] / obs - 1
            )
        rows.append(row)
    return rows


def main():
    inputs, doc, reactions, mw, ma = base()
    # Salt freezing and low-pressure Henry references include states outside the
    # inherited candidate domain. The reactive solves retain their own warnings.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DomainWarning)
        binary = fit_binary(doc, mw)
        saltdoc = salt_doc(doc)
        surrogates = table("wangler_surrogate.csv")
        salt_fits = {
            f"m={seg:g},Born={born:g}": fit_salt(saltdoc, mw, seg, born, surrogates)
            for seg in [1.0, 1.6686]
            for born in [0.5, 0.75, 1.0, 1.25]
        }
    shape = (
        "linear"  # two coefficients; lower combined VLE/Henry residual than reciprocal
    )
    pair_binary = (shape, binary[shape]["coefficients"])
    calibration = dict(
        engine=inputs["engine"],
        frozen=inputs["frozen_fit"],
        reference_temperature_K=TREF,
        binary=dict(
            fits=binary,
            selected=shape,
            row_order="h2o_h2s_binary_data.csv",
            objectives="Equal weight for the mean squared log residual of each property",
            conditional_SE_basis="Local least-squares curvature and residual scale. The five Henry targets share one correlation.",
        ),
        salt=dict(
            target_class="Wangler DH-only model lines, digitized; secondary surrogate",
            row_order="wangler_surrogate.csv",
            sodium_source=str(SALT_RECORD.relative_to(s.ROOT)),
            sodium_record_sha256=sha256(SALT_RECORD.read_bytes()).hexdigest(),
            reference_pressure_Pa=101325.0,
            fits=salt_fits,
        ),
    )
    calibration["salt"]["start_sensitivity"] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DomainWarning)
        for seg in (1.0, 1.6686):
            calibration["salt"]["start_sensitivity"][f"{seg:g}"] = [
                {
                    "start": list(start),
                    **fit_salt(saltdoc, mw, seg, 1.0, surrogates, start),
                }
                for start in [(-0.7, 0.0), (0.7, 0.0), (-0.038, -0.0036)]
            ]
    probe = s.read_probe()
    grid = s.sweep_rows(probe)
    rows = []
    metrics = {}

    def run(arm, states, **kw):
        part = calculate(doc, reactions, mw, ma, states, arm, **kw)
        rows.extend(part)
        if states is probe:
            metrics[arm] = dict(
                overall=s.metrics(part), by_source=s.breakdown(part, "series")
            )
            print(arm, metrics[arm]["overall"]["total_pressure_ARD_pct"], flush=True)
        return part

    run("Stage 0", probe)
    run("B1", probe, binary=pair_binary)
    run("B2", probe, binary=pair_binary, segments=1.0, hs_law=[0.0, 0.0])
    declarations = {}
    for seg in [1.0, 1.6686]:
        arm = f"B3 m={seg:g}"
        fit = salt_fits[f"m={seg:g},Born=1"]
        declarations[arm] = dict(
            binary=pair_binary, segments=seg, hs_law=fit["coefficients"]
        )
        run(arm, probe, **declarations[arm])
    # Select on the independent salt objective; retain the other branch's grid as
    # well if its measured ternary pressure ARD happens to be smaller.
    best = min(
        declarations,
        key=lambda a: salt_fits[f"m={declarations[a]['segments']:g},Born=1"][
            "objective"
        ],
    )
    calibration["binary"]["reactive_binary_check"] = reactive_binary_check(
        doc, reactions, mw, binary[shape], declarations[best]["hs_law"]
    )
    dump("parameters_and_calibration.json", calibration)
    best_probe = min(
        declarations, key=lambda a: metrics[a]["overall"]["total_pressure_ARD_pct"]
    )
    sweeps = {}
    for arm in dict.fromkeys([best, best_probe]):
        part = run(arm, grid, **declarations[arm])
        sweeps[arm] = dict(
            status={
                name: sum(r["status"] == name for r in part)
                for name in ["passed", "missed", "unavailable"]
            },
            loading=s.monotonicity(part, "T_K", "loading_mol_per_mol"),
            temperature=s.monotonicity(part, "loading_mol_per_mol", "T_K"),
        )
    diagnostic = {}
    if metrics[best]["overall"]["total_pressure_ARD_pct"] > s.ARD_LIMIT:
        bicarbonate = next(
            c["value"]["magnitude"]
            for p in s.read(s.ROOT / inputs["frozen_fit"]["path"])["endpoint"][
                "parameters"
            ]["pairs"]
            if {p["component_id_a"], p["component_id_b"]} == {MDEAH, s.HCO3}
            for c in p["coefficients"]
            if c["family"] == "k_ij"
        )
        for k in [bicarbonate, -0.5, 0.5, -1.0, 1.0]:
            arm = f"Diagnostic cross {k:.5g}"
            diagnostic[arm] = dict(k_MDEAH_HS=k)
            run(arm, probe, **declarations[best], cross=k)
        for ratio in [0.5, 0.75, 1.25]:
            arm = f"Diagnostic Born {ratio:g}"
            diagnostic[arm] = dict(
                Born_over_sigma=ratio, water_HS_law="held at tied-diameter salt fit"
            )
            run(arm, probe, **declarations[best], born_ratio=ratio)
            name = f"Diagnostic Born {ratio:g} reanchored"
            fit = salt_fits[f"m={declarations[best]['segments']:g},Born={ratio:g}"]
            diagnostic[name] = dict(
                Born_over_sigma=ratio,
                water_HS_law="recalibrated on surrogate at this diameter",
            )
            kw = {
                **declarations[best],
                "hs_law": fit["coefficients"],
                "born_ratio": ratio,
            }
            run(name, probe, **kw)
    with (HERE / "results.csv").open("w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    total = metrics[best]["overall"]
    checks = sweeps[best]
    if (
        total["partial_pressure_ARD_lower_bound_pct"] > s.ARD_LIMIT
        or total["total_pressure_ARD_pct"] > s.ARD_LIMIT
    ):
        verdict = "No-Go"
    elif any(
        checks[axis][k]
        for axis in ["temperature", "loading"]
        for k in ["missed", "unavailable"]
    ) or total["passed"] != len(probe):
        verdict = "Sweep or probe incomplete / monotonicity gate missed"
    else:
        verdict = "Go on total pressure; partial-pressure ARD unresolved"
    dump(
        "summary.json",
        dict(
            verdict=verdict,
            verdict_observable="total bubble pressure",
            H2S_partial_pressure_gate=(
                "No-Go from lower bound"
                if total["partial_pressure_ARD_lower_bound_pct"] > s.ARD_LIMIT
                else "Undecided: experimental partial pressures unavailable"
            ),
            gate_pct=s.ARD_LIMIT,
            salt_selected=best,
            lowest_probe_ARD_B3=best_probe,
            arms=metrics,
            sweeps=sweeps,
            diagnostic_declarations=diagnostic,
            zero_amine_refits=True,
            k_H2S_MDEA=0.0,
            prediction_k_MDEAH_HS=0.0,
        ),
    )


if __name__ == "__main__":
    main()

"""Issue 453, Stage 2. Fixed-model bubble pressures at measured liquid loadings."""

import csv
import importlib.util
import json
import os
import warnings
from collections import Counter, defaultdict
from copy import deepcopy
from functools import cache
from math import log
from pathlib import Path
from statistics import fmean

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")

from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
STAGE1 = HERE.with_name("sour-gas-stage1")
spec = importlib.util.spec_from_file_location("stage1", STAGE1 / "run.py")
stage1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(stage1)
base, s, eq = stage1.base, stage1.s, stage1.eq

from analyses.amines.phase import dilute_vapor_connection  # noqa: E402
from analyses.amines.mdea import (  # noqa: E402
    CO2,
    CO3,
    H,
    HCO3,
    MDEA,
    MDEAH,
    NEUTRAL_REFERENCE,
    OH,
    W,
)

H2S, HS, CH4 = s.H2S, s.HS, "methane"
SOUR_ARMS = ("B3", "S1")
CH4_ARMS = ("CH4-Wangler", "CH4-Anchored-k0", "CH4-Anchored-WanglerCO2CH4")


def table(file):
    with (HERE / file).open() as handle:
        return list(csv.DictReader(handle))


def save(file, rows):
    with (HERE / file).open("w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=dict.fromkeys(k for r in rows for k in r),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


@cache
def frozen():
    inputs, sulfide, reactions, mw, ma, binary = stage1.declaration()
    endpoint = s.read(s.ROOT / inputs["frozen_fit"]["path"])["endpoint"]
    aqueous = [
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
    ]
    k_s1 = json.loads((STAGE1 / "calibration.json").read_text())["k"]
    return (
        endpoint["parameters"],
        aqueous,
        reactions[-1],
        sulfide,
        binary,
        k_s1,
        mw,
        ma,
        inputs,
    )


def stage_pair(doc, a, b, value, locator):
    a, b = sorted((a, b))
    base.salt.set_pair(
        doc,
        a,
        b,
        base.salt.k_node(
            doc, f"pair/{a}/{b}/k_ij", value, dict(source_id="stage2", locator=locator)
        ),
    )


def wangler_water(T):
    coeff = frozen()[-1]["wangler_transcription"]["pairs"]["H2O,CH4"]
    return sum(c * (T - 298.15) ** i for i, c in enumerate(coeff))


@cache
def model_at(arm, T, anchor=None, binary_only=False):
    original, aqueous, dissociation, sulfide, binary, k_s1, _, _, inputs = frozen()
    doc = deepcopy(original)
    doc["sources"].append(
        dict(
            source_id="stage2",
            citation="Issue 453 Stage 2",
            use_basis="Fixed transfers and Addicks binary anchor",
        )
    )
    ratios = dict(NEUTRAL_REFERENCE.solute_molality_ratios)
    if arm in SOUR_ARMS:
        added = {H2S, HS}
        doc["sources"].extend(
            p
            for p in sulfide["sources"]
            if p["source_id"] not in {q["source_id"] for q in doc["sources"]}
        )
        doc["components"].extend(
            c for c in sulfide["components"] if c["component_id"] in added
        )
        doc["pairs"].extend(
            p
            for p in sulfide["pairs"]
            if added.intersection((p["component_id_a"], p["component_id_b"]))
        )
        for species in (CO2, HCO3, CO3):
            stage_pair(doc, species, H2S, 0, "Zero new cross-acid-gas interaction")
        stage_pair(doc, CO2, HS, 0, "Zero new cross-acid-gas interaction")
        base.pair(doc, W, H2S, base.law(T, "linear", binary))
        stage_pair(
            doc,
            MDEAH,
            HS,
            k_s1 if arm == "S1" else 0,
            "Stage 1 calibration or strict B3 zero",
        )
        reactions = [*aqueous, dissociation]
        # Split the existing bicarbonate dilution ratio between monovalent anions.
        ratios[HCO3] = ratios[HS] = ratios[HCO3] / 2
        ratios[H2S] = ratios[CO2]
        gas = H2S
    else:
        gas = CH4
        props = inputs["wangler_transcription"]["components"]["CH4"]
        co2 = next(c for c in doc["components"] if c["component_id"] == CO2)
        doc["components"].append(
            s.new_component(
                co2,
                CH4,
                "CH4",
                props,
                props,
                0.016043,
                dict(
                    source_id="stage2",
                    locator="Wangler Table 4; Gross packet v3; Fit A CO2 dielectric coefficients",
                ),
            )
        )
        for c in original["components"]:
            stage_pair(
                doc, c["component_id"], CH4, 0, "Zero uncalibrated methane interaction"
            )
        water_k = wangler_water(T) if arm == "CH4-Wangler" else anchor
        stage_pair(
            doc,
            W,
            CH4,
            water_k,
            "Wangler Table 6"
            if arm == "CH4-Wangler"
            else "Addicks Table 3 calibration",
        )
        if arm != "CH4-Anchored-k0":
            stage_pair(
                doc, CO2, CH4, 0.0732 + 2.43e-4 * (T - 298.15), "Wangler Table 6"
            )
        ratios[CH4] = ratios[CO2]
        reactions = aqueous
    if binary_only:
        return base.mixture(doc, [W, CH4])
    ref = eq.NeutralReference(
        solvent=W, standard_molality_mol_per_kg=1.0, solute_molality_ratios=ratios
    )
    return base.mixture(doc), reactions, ref, gas


def bin_predictions(k, rows):
    """At fixed T,P a two-phase binary flash uniquely fixes the tie-line endpoints."""
    model = model_at("CH4-Anchored-k0", 298.15, k, True)
    out = []
    for row in rows:
        x = float(row["x_CH4_exp"])
        P = float(row["P_bar"]) * 1e5
        problem = eq.Problem(
            T=298.15,
            P=P,
            feed=eq.Amounts({W: 0.9, CH4: 0.1}),
            phases=[
                eq.Phase(
                    "L",
                    kind="liquid",
                    support=[W, CH4],
                    composition_guess={W: 1 - x, CH4: x},
                ),
                eq.Phase(
                    "V",
                    kind="vapor",
                    support=[W, CH4],
                    composition_guess={W: 0.001, CH4: 0.999},
                ),
            ],
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", base.DomainWarning)
            res = eq.solve_equilibrium(model, problem)
        if not res.success or not res.requested_tolerance_met:
            raise RuntimeError(
                f"Binary flash at {P} Pa: {res.message}, {res.classified_residuals}"
            )
        pred = dict(zip(model.component_ids, res.phase_mole_fractions(0), strict=True))[
            CH4
        ]
        out.append(
            dict(
                P_bar=float(row["P_bar"]),
                x_obs=x,
                x_pred=pred,
                relative_error_pct=100 * (pred / x - 1),
                status="passed",
            )
        )
    return out


def calibrate():
    rows = table("h2o_ch4_binary_data.csv")
    initial = wangler_water(298.15)

    def residuals(values):
        return [
            log(r["x_pred"] / r["x_obs"])
            for r in bin_predictions(float(values[0]), rows)
        ]

    fit = least_squares(residuals, [initial])
    k = float(fit.x[0])
    cases = {
        "Wangler": bin_predictions(initial, rows),
        "anchored": bin_predictions(k, rows),
    }
    return dict(
        k_anchor=k,
        k_Wangler_298K=initial,
        objective="Equal weight squared ln(x_pred/x_exp), at measured T and P",
        cases=cases,
        solubility_ARD_pct={
            label: fmean(abs(r["relative_error_pct"]) for r in group)
            for label, group in cases.items()
        },
    )


def state(row, gas):
    _, _, _, _, _, _, mw, ma, _ = frozen()
    w = float(row["w_MDEA"])
    amine = w / ((1 - w) * ma)
    acid = amine * float(row["alpha_CO2_mol_mol"])
    other = amine * float(
        row["alpha_H2S_mol_mol" if gas == H2S else "alpha_CH4_mol_mol"]
    )
    feed = {W: 1 / mw, MDEA: amine, CO2: acid, gas: other}
    if gas == CH4:
        p = float(row["P_bar"]) * 1e5
        pc, pg = (p * float(row[f"y_{g}_dry"]) for g in ("CO2", "CH4"))
    else:
        scale = {"kPa": 1e3, "MPa": 1e6}[row["pressure_unit"]]
        pc, pg = (scale * float(row[k]) for k in ("p_CO2", "p_H2S"))
    return feed, pc, pg


def stoichiometric(feed, gas, T, pc, pg):
    acid = feed[CO2] + (feed[gas] if gas == H2S else 0)
    reacted = 0.97 * min(feed[MDEA], acid)
    carbonate = reacted * feed[CO2] / acid
    x = {
        **feed,
        W: feed[W] - carbonate,
        MDEA: feed[MDEA] - reacted,
        CO2: feed[CO2] - carbonate,
        HCO3: carbonate,
        MDEAH: reacted,
        CO3: 1e-3 * carbonate,
        H: 1e-9,
        OH: 1e-7,
    }
    if gas == H2S:
        x[HS] = reacted * feed[gas] / acid
        x[gas] -= x[HS]
    y = {
        W: 0.8 * 10 ** (8.07131 - 1730.63 / (233.426 + T - 273.15)) * 133.322,
        MDEA: 1.0,
        CO2: pc,
        gas: pg,
    }
    return (
        sum(y.values()),
        {j: v / sum(x.values()) for j, v in x.items()},
        {j: v / sum(y.values()) for j, v in y.items()},
    )


def bubble(model, reactions, ref, gas, T, feed, seed):
    P, x, y = seed
    neutrals = [W, MDEA, CO2, gas]
    problem = eq.Problem(
        T=T,
        P=eq.Free(P),
        feed=eq.Amounts(feed),
        phases=[
            eq.Phase(
                "L", kind="liquid", support=model.component_ids, composition_guess=x
            ),
            eq.Phase(
                "V",
                kind="vapor",
                support=neutrals,
                amount=eq.Pinned(0.0),
                composition_guess=y,
            ),
        ],
        reactions=reactions,
        neutral_reference=ref,
    )
    with warnings.catch_warnings(record=True) as emitted:
        warnings.simplefilter("always", base.DomainWarning)
        res = eq.solve_equilibrium(model, problem)
    messages = sorted({part for w in emitted for part in str(w.message).split("; ")})
    residuals = list(res.classified_residuals)
    maxres = max(map(abs, residuals), default=None)
    out = dict(
        solver_message=res.message,
        max_scaled_residual=maxres,
        requested_tolerance_met=res.requested_tolerance_met,
        domain_warnings=" | ".join(messages),
        status="unavailable",
    )
    if res.pressure is None:
        return out, None
    p = res.pressure
    x, y = [
        dict(zip(model.component_ids, res.phase_mole_fractions(i), strict=True))
        for i in (0, 1)
    ]
    n, vapor = res.amounts
    gas_label = "H2S" if gas == H2S else "CH4"
    out.update(
        status="passed" if res.success and res.requested_tolerance_met else "missed",
        P_pred_Pa=p,
        p_CO2_wet_Pa=y[CO2] * p,
        y_CO2=y[CO2],
        y_water=y[W],
        y_MDEA=y[MDEA],
        rho_L_mol_m3=res.molar_densities[0],
        rho_V_mol_m3=res.molar_densities[1],
        n_V_mol=vapor,
        amine_balance_mol=n * (x[MDEA] + x[MDEAH]) - feed[MDEA],
        co2_balance_mol=n * (x[CO2] + x[HCO3] + x[CO3]) - feed[CO2],
        gas_balance_mol=n * (x[gas] + x.get(HS, 0)) - feed[gas],
        charge_balance_mol=n
        * (x[H] + x[MDEAH] - x[OH] - x[HCO3] - 2 * x[CO3] - x.get(HS, 0)),
        **{f"p_{gas_label}_wet_Pa": p * y[gas], f"y_{gas_label}": y[gas]},
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", base.DomainWarning)
        trace, connected = dilute_vapor_connection(
            model, T, [y[j] for j in model.component_ids], res.molar_densities[1]
        )
    out.update(
        vapor_connected_to_dilute=connected,
        minimum_vapor_dP_drho=min(trace["dP_drho"]),
        predicted_above_10_MPa=p > 1e7,
    )
    if not connected:
        out["status"] = "missed"
    if gas == CH4:
        for j, label in ((gas, "CH4"), (CO2, "CO2")):
            out[f"p_{label}_dry_Pa"] = p * y[j] / (y[gas] + y[CO2])
    return out, (p, x, {j: y[j] for j in neutrals}) if out[
        "status"
    ] == "passed" else None


def evaluate(arm, rows, anchor):
    records = []
    for row in rows:
        T = float(row["T_K"])
        model, reactions, ref, gas = model_at(arm, T, anchor)
        feed, pc, pg = state(row, gas)
        seed = stoichiometric(feed, gas, T, pc, pg)
        out, point = bubble(model, reactions, ref, gas, T, feed, seed)
        if point is None:
            # Follow the same acid-gas ratio from a lower-loading vapor root. The
            # nine Jou 1997 refusals otherwise include uninformative cold-start stalls.
            reduced = {**feed, CO2: 0.8 * feed[CO2], gas: 0.8 * feed[gas]}
            witness, warm = bubble(
                model,
                reactions,
                ref,
                gas,
                T,
                reduced,
                stoichiometric(reduced, gas, T, pc, pg),
            )
            attempts = {"direct": out, "loading_factor_0.8": witness}
            if warm:
                retry, point = bubble(model, reactions, ref, gas, T, feed, warm)
                attempts["target_from_0.8"] = retry
                if point or out["status"] == "unavailable":
                    out = retry
            out = {
                **out,
                "continuation_diagnostics": json.dumps(attempts, allow_nan=False),
            }
        label = "H2S" if gas == H2S else "CH4"
        record = {**row, "arm": arm, **out, "p_CO2_obs_Pa": pc, f"p_{label}_obs_Pa": pg}
        for name, obs in (("CO2", pc), (label, pg)):
            for basis in ("wet",) if gas == H2S else ("wet", "dry"):
                pred = out.get(f"p_{name}_{basis}_Pa")
                if pred is not None:
                    record[f"error_{name}_{basis}_pct"] = 100 * (pred / obs - 1)
        records.append(record)
    return records


def metrics(rows):
    counts = Counter(r["status"] for r in rows)
    passed = [r for r in rows if r["status"] == "passed"]
    fields = [k for k in (passed[0] if passed else {}) if k.startswith("error_")]
    return dict(
        n=len(rows),
        **{state: counts[state] for state in ("passed", "missed", "unavailable")},
        pressure_error_pct={
            key.removeprefix("error_").removesuffix("_pct"): {
                "ARD": fmean(abs(r[key]) for r in passed),
                "bias": fmean(r[key] for r in passed),
            }
            for key in fields
        },
    )


def source_identity(row):
    return row["source"], row["table"], row.get("panel", ""), row["row"]


def summarize(rows, sour):
    groups = defaultdict(list)
    arms = SOUR_ARMS if sour else CH4_ARMS
    passed = [
        {
            source_identity(r)
            for r in rows
            if r["arm"] == arm and r["status"] == "passed"
        }
        for arm in arms
    ]
    common = set.intersection(*passed)
    for r in rows:
        source, temp, arm = r["source"], r["T_K"], r["arm"]
        keys = ["all", f"{source} / {temp} K"]
        if sour:
            keys.append(source)
            if source_identity(r) in common:
                keys.extend(
                    ["all / shared passed rows", f"{source} / shared passed rows"]
                )
            if source == "Jou 1997":
                no_phase = not r["phase_boundary"]
                in_domain = r["above_10_MPa"] == "0"
                if no_phase:
                    keys.append("Jou 1997 / exclude phase boundary")
                if in_domain:
                    keys.append("Jou 1997 / P <= 10 MPa")
                if not r["suspect_duplicate"]:
                    keys.append("Jou 1997 / exclude both suspect rows")
                for drop in (5, 13):
                    if int(r["row"]) != drop:
                        keys.append(f"Jou 1997 / exclude row {drop}")
                        if no_phase and in_domain:
                            keys.append(f"Jou 1997 / clean dropping row {drop}")
                if no_phase and in_domain and not r["suspect_duplicate"]:
                    keys.extend(
                        [
                            "Jou 1997 / clean dropping both",
                            f"Jou 1997 / clean dropping both / {temp} K",
                        ]
                    )
        else:
            w = f"w={float(r['w_MDEA']):.2f}"
            keys.extend([w, f"{w} / {temp} K", f"{w} / {r['P_bar']} bar"])
            keys.append("P > 10 MPa" if r["above_10_MPa"] == "1" else "P <= 10 MPa")
            if w == "w=0.30" and (r["table"], r["row"]) != ("5", "1"):
                keys.append("w=0.30 / Fig 17 range")
        for key in keys:
            groups[arm, key].append(r)
    return {
        arm: {key: metrics(group) for (a, key), group in groups.items() if a == arm}
        for arm in arms
    }


def main():
    calibration = calibrate()
    summary = dict(
        issue=453,
        wheel_sha256=s.verify(),
        engine_commit=s.engine_commit(),
        fit_A_sha256=frozen()[-1]["frozen_fit"]["sha256"],
        k_MDEAH_HS={"B3": 0, "S1": frozen()[5]},
        binary_CH4=calibration,
        mixed_parameters_fitted=0,
        signed_bias="100 mean(p_pred/p_obs - 1) on passed rows",
        benchmarks_pct={
            "Cleeton Fig 16, Dicko": {"CO2": 57.18, "H2S": 79.32},
            "Wangler Figs 17-18, w=0.30,0.50": {"CO2": [14.39, 56.10]},
            "Cleeton Fig 14, w=0.30,0.50": {
                "CO2": [32.90, 48.63],
                "CH4": [62.4, 79.72],
            },
        },
    )
    for gas, arms in (("h2s", SOUR_ARMS), ("ch4", CH4_ARMS)):
        rows = table(f"mdea_co2_{gas}_mixed_data.csv")
        results = [
            r for arm in arms for r in evaluate(arm, rows, calibration["k_anchor"])
        ]
        save(f"results_co2_{gas}.csv", results)
        summary[f"CO2_{gas.upper()}"] = summarize(results, gas == "h2s")
    (HERE / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()

"""Frozen pressure replay, finite fluid stability and cyclic duty."""

import math
import json
import runpy
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256

import numpy as np

from study import (
    CALIBRATION,
    CO2,
    DATA,
    HERE,
    HOT,
    MDEA,
    PREVIOUS,
    PZ,
    SUITE,
    WORKERS,
    accepted,
    base_model,
    cohort,
    dump,
    load,
    model,
    pressure,
    read,
    save,
    wheel,
)

FRACTIONS = {MDEA: 0.45, PZ: 0.05}
DERKS_GROUPS = [(4.0, 0.6, 20, 27.2), (2.8, 0.7, 36, 16.2), (0.5, 1.5, 28, 19.6)]


def score(rows):
    measured = [r for r in rows if r["observed_kPa"] is not None]
    evaluated = [r for r in measured if accepted(r)]
    unscored = [r for r in rows if r["observed_kPa"] is None]
    ratio = np.array([r["predicted_kPa"] / r["observed_kPa"] for r in evaluated])
    return dict(
        rows=len(rows),
        measured=len(measured),
        scored=len(evaluated),
        unreported=len(unscored),
        unreported_predicted=sum(accepted(r) for r in unscored),
        AARD_percent=float(100 * np.mean(abs(ratio - 1))) if evaluated else None,
        bias_percent=float(100 * np.mean(ratio - 1)) if evaluated else None,
        mean_log_ratio=float(np.mean(np.log(ratio))) if evaluated else None,
        max_abs_row_residual=max(
            (r["max_row_residual"] for r in rows if accepted(r)), default=None
        ),
    )


def role(arm, campaign):
    if campaign in CALIBRATION.get(arm, ()) or arm == "#461" and campaign == "Kamps":
        return "fit"
    return "zero-fit prediction" if arm == "M0" else "holdout prediction"


def evaluate_arm(job):
    name, changes, run_duty = job
    out = []
    candidate = model(changes)
    for campaign in DATA:
        out.extend(
            dict(
                pressure(candidate, r),
                arm=name,
                role="unreported prediction"
                if r["observed_kPa"] is None
                else role(name, campaign),
            )
            for r in cohort(campaign)
        )
    print(f"{name}: pressure replay complete", flush=True)
    high = runpy.run_path(str(HOT / "study.py"))
    hot_model = high["widen_model"](candidate)
    stock, moles = SUITE["feed_wt"](hot_model, FRACTIONS)
    SUITE["TPD"].clear()
    grid = []
    for t in (313.15, 353.15, 393.15, 403.15):
        for alpha in (0.05, 0.15, 0.35, 0.50):
            solved = SUITE["solve"](
                hot_model,
                t,
                dict(stock, **{CO2: alpha * moles}),
                1e4 if t < 360 else 2e5,
            )
            SUITE["stability"](hot_model, solved, arm=name, alpha=alpha)
            grid.append(dict(arm=name, alpha=alpha, **solved[0]))
    tpd = list(SUITE["TPD"])
    print(f"{name}: {len(tpd)} fluid searches complete", flush=True)
    duty, states, caloric, endpoint_tpd = [], [], [], []
    if run_duty:
        # The latent heat is a pure-water property of the same locked declaration.
        water = {
            float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
            for r in read(HOT / "water_closure.csv")
        }
        duty, states, caloric = high["screen"](hot_model, FRACTIONS, name, water)
        endpoint_tpd = list(high["SUITE"]["TPD"])
        assert len(endpoint_tpd) == 7
        print(f"{name}: cyclic duty complete", flush=True)
    return out, grid, tpd, duty, states, caloric, endpoint_tpd


def trial_summary(rows):
    return dict(
        parents=len(rows),
        completed=sum(r["completed"] for r in rows),
        trials=sum(len(r.get("trials", ())) for r in rows),
        dense_parents=sum(r.get("dense_descents", 0) > 0 for r in rows),
        dense_descents=sum(r.get("dense_descents", 0) for r in rows),
        gas_descents=sum(r.get("gas_descents", 0) for r in rows),
        unresolved_trials=sum(r.get("unresolved_trials", 0) for r in rows),
    )


def benchmark(scores):
    rows = [
        dict(
            model=arm,
            cohort=group,
            value_percent=s["AARD_percent"],
            metric="AARD",
            n=s["scored"],
            role=s["role"],
            source="This study",
        )
        for arm, groups in scores.items()
        for group, s in groups.items()
    ]
    rows.extend(
        [
            dict(
                model="Kamps Pitzer",
                cohort="Kamps",
                value_percent=35.0,
                metric="reported approximate deviation",
                n=10,
                role="ternary transfer prediction",
                source="Kamps 2003, Fig. 4 and p. 2667",
            ),
            dict(
                model="Derks electrolyte EOS",
                cohort="Kamps",
                value_percent=6.5,
                metric="AAD",
                n=10,
                role="fit",
                source="Derks 2010, Table 14",
            ),
            *[
                dict(
                    model="Derks electrolyte EOS",
                    cohort=f"Derks {a:g}/{b:g}",
                    value_percent=pct,
                    metric="AAD",
                    n=n,
                    role="holdout prediction",
                    source="Derks 2010, Table 16",
                )
                for a, b, n, pct in DERKS_GROUPS
            ],
            dict(
                model="Derks electrolyte EOS",
                cohort="Derks",
                value_percent=sum(n * pct for _, _, n, pct in DERKS_GROUPS) / 84,
                metric="AAD pooled from rounded group values",
                n=84,
                role="holdout prediction",
                source="Derived from Derks 2010, Table 16",
            ),
            dict(
                model="Derks electrolyte EOS",
                cohort="Bishnoi 313 K",
                value_percent=31.1,
                metric="AAD",
                n=8,
                role="fit",
                source="Derks 2010, Table 14",
            ),
            dict(
                model="Derks electrolyte EOS",
                cohort="Bishnoi 343 K",
                value_percent=27.7,
                metric="AAD",
                n=3,
                role="fit subset (3 of 5)",
                source="Derks 2010, Table 14",
            ),
            dict(
                model="Bishnoi e-NRTL",
                cohort="Bishnoi",
                value_percent=None,
                metric="cohort AARD unavailable",
                n=13,
                role=(
                    "pressure fit with high-loading NMR dicarbamate ratio constraint; "
                    "other NMR ratios compared after calibration"
                ),
                source="Bishnoi and Rochelle 2002, pp. 607 and 609",
            ),
            dict(
                model="Frailie e-NRTL",
                cohort="Kamps, Bishnoi, Derks",
                value_percent=None,
                metric="cohort AARD unavailable",
                n=None,
                role="comparison outside listed blend regression datasets",
                source="Frailie 2014, §3.6.4, Tables 3-11 and 3-12",
            ),
        ]
    )
    return rows


def temperature_diagnostic():
    rows = load("M2.json")["replay_rows"]
    groups = {
        t: score([r for r in rows if r["campaign"] == "Bishnoi" and r["T_K"] == t])
        for t in (313.0, 343.0)
    }
    contrast = groups[343.0]["mean_log_ratio"] - groups[313.0]["mean_log_ratio"]
    # The same-stock temperature contrast must exceed the reported pressure
    # uncertainty before spending a slope coordinate on it.
    threshold = math.log1p(
        float(read(PREVIOUS / DATA["Bishnoi"])[0]["relative_pressure_uncertainty"])
    )
    return dict(
        groups=groups,
        contrast_log_ratio=contrast,
        threshold_log_ratio=threshold,
        test_slope=abs(contrast) > threshold,
    )


def main():
    digest = wheel.verify()
    prior = json.loads((PREVIOUS / "blend_parameters.json").read_text())["MDEA+PZ"]
    fits = {a: load(a + ".json") for a in ("M1", "M2")}
    temperature = temperature_diagnostic()
    if temperature["test_slope"]:
        fits["M3"] = load("M3.json")
    # Select the duty fit by its calibration objective before opening Derks.
    best = min((a for a in fits if a != "M1"), key=lambda a: fits[a]["cost"])
    parameters = {"M0": {}, "#461": {"MDEAH-PZCOO": prior["best_k"]}}
    parameters.update(
        {a: dict(zip(f["keys"], f["x"], strict=True)) for a, f in fits.items()}
    )
    jobs = [(a, values, a in ("M0", best)) for a, values in parameters.items()]
    with ProcessPoolExecutor(WORKERS) as pool:
        results = list(pool.map(evaluate_arm, jobs))
    predictions, grid, tpd, duty, states, caloric, endpoint_tpd = [
        sum(block, []) for block in zip(*results, strict=True)
    ]
    save("pressure_predictions.csv", predictions)
    save("stability_states.csv", grid)
    dump("stability_trials.json.gz", tpd)
    save(
        "stability.csv",
        [
            {k: v for k, v in r.items() if k != "trials"}
            | {"trial_count": len(r.get("trials", ()))}
            for r in tpd
        ],
    )
    save("stripper_duty.csv", duty)
    save("stripper_states.csv", states)
    save("stripper_caloric.csv", caloric)
    dump("stripper_tpd.json.gz", endpoint_tpd)
    scores, calibration_replay = {}, {}
    for arm in parameters:
        selected = {
            c: [r for r in predictions if r["arm"] == arm and r["campaign"] == c]
            for c in DATA
        }
        assert [len(selected[c]) for c in DATA] == [10, 13, 100]
        assert all(r["role"] != "fit" for r in selected["Derks"])
        scores[arm] = {
            c: dict(score(rows), role=role(arm, c)) for c, rows in selected.items()
        }
        if arm in fits:
            fitted = fits[arm]["replay_rows"]
            fresh = [r for c in CALIBRATION[arm] for r in selected[c]]
            assert [(r["campaign"], r["csv_line"]) for r in fitted] == [
                (r["campaign"], r["csv_line"]) for r in fresh
            ]
            delta = max(
                abs(
                    math.log(new["predicted_kPa"] / old["predicted_kPa"])
                    * old["weight"]
                )
                for old, new in zip(fitted, fresh, strict=True)
            )
            assert delta < 1e-9, (arm, delta)
            calibration_replay[arm] = dict(
                rows=len(fresh), max_weighted_log_delta=delta
            )
        for a, b, n, _ in DERKS_GROUPS:
            subset = [
                r
                for r in selected["Derks"]
                if (r["source_mdea"], r["source_pz"]) == (a, b)
            ]
            group = dict(score(subset), role=role(arm, "Derks"))
            assert group["measured"] == n
            scores[arm][f"Derks {a:g}/{b:g}"] = group
        for t in (313.0, 343.0):
            subset = [r for r in selected["Bishnoi"] if r["T_K"] == t]
            scores[arm][f"Bishnoi {t:g} K"] = dict(
                score(subset), role=role(arm, "Bishnoi")
            )
    save("benchmark.csv", benchmark(scores))
    base = base_model()
    dump(
        "summary.json",
        dict(
            engine=dict(commit=wheel.engine_commit(), wheel_sha256=digest),
            fixed_model_sha256={
                k: sha256(json.dumps(base[k], sort_keys=True).encode()).hexdigest()
                for k in ("mapping", "reactions", "neutral_ref")
            },
            input_sha256={
                str(p.relative_to(HERE.parents[4])): SUITE["source_receipt"](p)
                for p in (
                    [PREVIOUS / name for name in DATA.values()]
                    + [
                        PREVIOUS / "blend_parameters.json",
                        PREVIOUS / "run.py",
                        HOT / "study.py",
                        HOT / "ideal-gas-cp.json",
                        HOT / "water_closure.csv",
                        HOT / "stripper_duty.csv",
                        HERE.parent / "pz-stage0/a12_inputs.zip",
                        HERE.parent / "amp-stripper-extension/ideal-gas-cp.json",
                        HERE.parents[2] / "results/move/mdea/reported/fit/A.json.gz",
                        HERE.parents[2]
                        / "results/move/mdea/reported/fit/selection.json",
                    ]
                )
            },
            parameters=parameters,
            temperature_diagnostic=temperature,
            calibration_replay=calibration_replay,
            scores=scores,
            best_calibration_arm=best,
            tpd={
                a: trial_summary([r for r in tpd if r["arm"] == a]) for a in parameters
            },
            stripper_tpd=trial_summary(endpoint_tpd),
            stripper_duty=duty,
            directions=load("directions.json"),
            fits={
                a: [
                    {
                        k: v
                        for k, v in load(f"{a}_start{i}.json").items()
                        if k != "replay_rows"
                    }
                    for i in range(2)
                ]
                for a in fits
            },
        ),
    )


if __name__ == "__main__":
    main()

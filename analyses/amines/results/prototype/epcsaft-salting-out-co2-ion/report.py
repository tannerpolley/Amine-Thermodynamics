"""Summarize retained observations and make the exploratory figures."""

import argparse
from collections import Counter
from hashlib import sha256

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from assess import ARMS, SALT
from study import (HERE, LOADING, N2O, PAIRS, PROTOTYPES, WONG, engine_commit, fit, low,
                   pair_id, point_for, read_csv, selected_start, verify)

COLORS = {"P0": "#555555", "PAS-prime": "#0072B2", "S1": "#D55E00", "S2": "#008869"}
LABELS = {"P0": "Fit A", "PAS-prime": "PAS′", "S1": "Physical-only", "S2": "PAS′-SO"}
MARKERS = dict(zip(ARMS, ("x", "^", "s", "D"), strict=True))
WINDOWS = ("Hilliard", "Jou", "absorber", "stripper", "Dugas", "All VLE")
FIGURES = HERE / "figures"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False, "axes.labelsize": 9,
    "axes.titlesize": 11, "axes.titleweight": "bold", "font.size": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "pdf.fonttype": 42,
})


def scores(rows, obs="observed", pred="predicted"):
    coverage = dict(Counter(r["status"] for r in rows))
    valid = [r for r in rows if r["status"] == "Available" and r.get(pred) not in (None, "")]
    return dict(**low.score_series([(float(r[obs]), float(r[pred])) for r in valid]), coverage=coverage,
                total=len(rows), max_residual=max(
                    (abs(float(r["residual"])) for r in valid if r.get("residual") not in (None, "")),
                    default=None))


def slopes(rows):
    by_temperature = {}
    for t in sorted({float(r["T_K"]) for r in rows}):
        seq = sorted((r for r in rows if float(r["T_K"]) == t and r.get("predicted_Hc")),
                     key=lambda r: float(r["alpha"]))
        result = {}
        for field in ["predicted_Hc", "observed_Hc"]:
            if len(seq) < 2 or field not in seq[0]:
                continue
            a = np.asarray([float(r["alpha"]) for r in seq])
            h = np.asarray([float(r[field]) for r in seq])
            result[field] = dict(first_alpha=a[0], last_alpha=a[-1], first_Hc=h[0], last_Hc=h[-1],
                                 secant=float((h[-1]-h[0])/(a[-1]-a[0])),
                                 least_squares_slope=float(np.polyfit(a, h, 1)[0]))
        by_temperature[t] = result
    return by_temperature


def mea_phase(arm):
    phase = fit.read(HERE / f"{arm}-tpd.json.gz")
    assert phase["fingerprint"] == fit.fingerprint(point_for(arm))
    rows = phase["rows"]
    reports = [r["search"] for r in rows if r["search"]]
    witnesses = [w for r in reports for w in r.get("witnesses", ())]
    return dict(n=len(rows), completed=sum(s.get("completed", False) for s in reports),
                available=sum(s.get("available", False) for s in reports),
                descent_states=sum(bool(r.get("witnesses")) for r in reports),
                liquid_witnesses=sum(w["density_side"] == "dense" or w["packing"] >= .1
                                     for w in witnesses),
                minimum_raw_tpd=min((s["raw_minimum"] for s in reports
                                     if s.get("raw_minimum") is not None), default=None),
                max_tpd_resolution=max((s["uncertainty"] for s in reports
                                        if s.get("uncertainty") is not None), default=None),
                statuses=dict(Counter(s["status"] for s in reports)))


def blend_phase(rows):
    reports = [r["screen"] for r in rows]
    attempts = [t for s in reports for t in s.get("trials", ())]
    descents = [t for t in attempts if t["resolved_descent"]]
    return dict(n=len(rows), completed=sum(s["completed"] for s in reports),
                unresolved_trials=sum(t["evidence"] in ("unresolved", "indeterminate",
                                                        "negative_plane_without_positive_donor")
                                      for t in attempts),
                descent_states=sum(any(t["resolved_descent"] for t in s.get("trials", ())) for s in reports),
                dense_trials=sum(t["packing"] is not None and t["packing"] >= .1 for t in descents),
                minimum_resolved_tpd=min((t["quantities"]["tpd_over_rt"] for t in descents), default=None),
                minimum_raw_tpd=min((t["quantities"]["tpd_over_rt"] for t in attempts
                                     if "tpd_over_rt" in t["quantities"]), default=None))


def control_replay(physical, pressure, salts):
    prior_pressure = read_csv(PROTOTYPES / "mea-stripper-readiness/pressure-rows.csv")
    prior_physical = read_csv(PROTOTYPES / "low-hanging-checks/physical_co2.csv")
    prior_salt = read_csv(PROTOTYPES / "low-hanging-checks/meahcl_vp.csv")
    comparisons = {}
    for arm, tag in (("P0", "FitA"), ("PAS-prime", "PAS_prime")):
        p = {r["identity"]: float(r["predicted"]) for r in prior_pressure
             if r["arm"] == arm and r["status"] == "Available" and
             r["quantity"] == "CO2 partial pressure" and r["loading_rule"] == "canonical"}
        h = {r["record_id"]: float(r["H_c_phys_model_Pa_m3_mol"]) for r in prior_physical if r["model"] == tag}
        s = {r["record_id"]: float(r[f"P_pred_{tag}_kPa"]) for r in prior_salt}
        data = {
            "pressure": ([r for r in pressure[arm] if r["cohort"] == "All VLE" and r["status"] == "Available"],
                         p, "predicted", 369),
            "physical_Hc": (physical[arm], h, "predicted_Hc", 52),
            "salt": (salts[arm], s, "predicted", 110),
        }
        comparisons[arm] = {}
        for key, (rows, prior, predicted, count) in data.items():
            assert len(rows) == len(prior) == count, (arm, key, len(rows), len(prior))
            delta = max(abs(float(r[predicted])/prior[r["identity"]]-1) for r in rows)
            assert delta < 1e-8, (arm, key, delta)
            comparisons[arm][key] = dict(n=count, max_relative_difference=delta)
    return comparisons


def summary(physical, fixed, pressure, salt, blend, dea, display_exit):
    starts = {arm: fit.read(HERE / f"S2-{arm}-fit.json") for arm in ("A", "B")}
    selected = selected_start()
    blend_fits = fit.read(HERE / "blend-fit.json.gz")["fits"]
    joint_co2 = [starts[selected]["coordinates"][pair_id(pair)] for pair in PAIRS]
    assert all(r["physical"] == joint_co2 for r in blend_fits if "S2" in r["arm"])
    checks = {}
    common = set.intersection(*[{r["identity"] for r in pressure[arm]
                                 if r["cohort"] == "All VLE" and r["status"] == "Available"} for arm in ARMS])
    for arm in ARMS:
        wong = [r for r in physical[arm] if r["dataset"] == "Wong"]
        n2o = [r for r in physical[arm] if r["dataset"] == "N2O"]
        checks[arm] = dict(
            Wong_Hc=scores(wong, "observed_Hc", "predicted_Hc"),
            Wong_molecular_CO2=scores(wong, "observed_c", "predicted_c"),
            Wong_slopes=slopes(wong), fixed_P_Hc=slopes(fixed[arm]),
            N2O_Hc=scores(n2o, "observed_Hc", "predicted_Hc"),
            N2O_Hx=scores(n2o, "observed_Hx", "predicted_Hx"),
            MEAHCl=scores([r for r in salt[arm] if float(r["molality"]) > 0]),
            VLE={c: scores([r for r in pressure[arm] if r["cohort"] == c]) for c in WINDOWS},
            common_All_VLE=scores([r for r in pressure[arm] if r["cohort"] == "All VLE"
                                   and r["identity"] in common]),
            Dugas_rich=[r for r in pressure[arm] if r["cohort"] == "Dugas" and float(r["alpha"]) == .496],
        )
    blend_tpd = fit.read(HERE / "blend-tpd.json.gz")["rows"]
    blend_stats = {}
    for arm in dict.fromkeys(r["arm"] for r in blend):
        bs = [r for r in blend if r["arm"] == arm]
        tr = [r for r in blend_tpd if r["arm"] == arm]
        blend_stats[arm] = dict(
            scores=scores(bs), holdout=scores([r for r in bs if r["role"] == "held out"]),
            phase=blend_phase(tr), rich_top=blend_phase([r for r in tr if r["location"] == "110 °C #461 rich top"]),
        )
    dea_stats = {}
    for arm in dict.fromkeys(r["arm"] for r in dea):
        dr = [r for r in dea if r["arm"] == arm]
        dea_stats[arm] = {c: scores([r for r in dr if r["cohort"] == c])
                          for c in dict.fromkeys(r["cohort"] for r in dr)}
        dea_stats[arm]["hot screened"] = scores([r for r in dr if r["cohort"].startswith("hot")])
        dea_stats[arm]["hot all printed"] = scores([r for r in dr if r["source"] == "KM"
                                                   and float(r["T_K"]) >= 423.15])
    source_paths = [
        WONG, N2O, SALT, LOADING / "objective-residuals.csv", LOADING / "pressure.csv",
        LOADING / "pressure-scales.csv", LOADING / "parameters.csv",
        *(PROTOTYPES / "low-hanging-checks" / name for name in
          ("blend_austgen_check.csv", "physical_co2.csv", "meahcl_vp.csv")),
        PROTOTYPES / "dea-stripper-extension/KennardMeisen1984_TablesIII-V.csv",
        PROTOTYPES / "mea-stripper-readiness/pressure-rows.csv",
    ]
    fit.save(HERE / "summary.json", dict(
        engine_commit=engine_commit(), wheel=verify(), display_check_exit=display_exit,
        MEA=checks, MEA_phase={k: mea_phase(k) for k in ("S1", "S2")},
        control_replay=control_replay(physical, pressure, salt),
        S1_fit=fit.read(HERE / "S1-fit.json"),
        S2_starts={k: {f: v for f, v in r.items() if f != "residuals"} for k, r in starts.items()},
        S2_selected=selected,
        blend=blend_stats, DEA=dea_stats,
        source_sha256={str(p.relative_to(low.ROOT)): sha256(p.read_bytes()).hexdigest() for p in source_paths},
    ))
    return checks, blend_stats


def points(ax, rows, x, y, arm, *, size=3.7, factor=1., label=None):
    available = [r for r in rows if r.get(x) and r.get(y) and r["status"] == "Available"]
    ax.plot([float(r[x]) for r in available], [float(r[y])*factor for r in available],
            marker=MARKERS.get(arm, "o"), linestyle="none", color=COLORS.get(arm, "#111111"),
            markerfacecolor="none", markersize=size, markeredgewidth=.95, label=label)


def finish(fig, basename):
    FIGURES.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"{basename}.{ext}", dpi=240, bbox_inches="tight", pad_inches=.14)
    plt.close(fig)


def figure_one(physical, pressure, salt, checks):
    fig, ax = plt.subplots(2, 3, figsize=(11.4, 5.75), layout="constrained")
    for i, temp in enumerate((303.15, 313.15, 323.15)):
        h = ax[0, i]
        for arm in ARMS:
            cohort = [r for r in physical[arm] if r["dataset"] == "Wong" and float(r["T_K"]) == temp]
            points(h, cohort, "alpha", "predicted_Hc", arm, label=LABELS[arm])
        points(h, cohort, "alpha", "observed_Hc", "observed", size=5., label="Measured")
        h.set(title=f"{temp-273.15:.0f} °C · Wong Raman", xlabel="Loading (mol CO₂/mol MEA)",
              ylim=(0, 5800))
        if i == 0:
            h.set_ylabel(r"Physical $H_c$ (Pa m³/mol)")
        else:
            h.set_yticklabels([])
        h.grid(axis="y", alpha=.22)
    handles, names = ax[0, 0].get_legend_handles_labels()
    fig.legend(handles, names, loc="outside upper center", ncol=5, frameon=False,
               columnspacing=1.2)
    for i, temp in enumerate((313.15, 333.15)):
        q = ax[1, i]
        for arm in ARMS:
            cohort = [r for r in pressure[arm] if r["cohort"] == "Dugas" and float(r["T_K"]) == temp]
            points(q, cohort, "alpha", "predicted", arm, factor=.001)
        points(q, cohort, "alpha", "observed", "observed", size=5., factor=.001)
        q.set(title=f"{temp-273.15:.0f} °C · Dugas zero flux", xlabel="Loading (mol CO₂/mol MEA)",
              yscale="log")
        if i == 0:
            q.set_ylabel(r"Equilibrium CO₂ pressure $p^*$ (kPa)")
        q.grid(axis="y", alpha=.22)
    q = ax[1, 2]
    # Filled category markers separate S1 and Fit A where the salt predictions coincide.
    for i, arm in enumerate(ARMS):
        val = checks[arm]["MEAHCl"]["aard_pct"]
        q.plot(i, val, color=COLORS[arm], marker=MARKERS[arm], linestyle="none", markersize=7)
        q.text(i, val+.45, f"{val:.1f}%", ha="center", va="bottom", color=COLORS[arm])
    q.set(title="Lee & Lee · MEAH⁺Cl⁻", ylabel="Vapor-pressure AARD (%)",
          xticks=range(len(ARMS)), xticklabels=[LABELS[k] for k in ARMS], xlim=(-.5, 3.5),
          ylim=(0, max(12, 2+max(checks[k]["MEAHCl"]["aard_pct"] for k in ARMS))))
    q.tick_params(axis="x", labelrotation=15)
    q.grid(axis="y", alpha=.22)
    finish(fig, "fig1_salting_out_wong_and_dugas")


def figure_two(blend, checks, stats):
    fig, (ax, parity) = plt.subplots(1, 2, figsize=(10.6, 4.2), layout="constrained")
    for arm, dy in zip(("P0", "PAS-prime", "S2"), (-.20, 0, .20), strict=True):
        scores = [checks[arm]["VLE"][c]["aard_pct"] for c in WINDOWS[:-1]]
        scores.append(checks[arm]["common_All_VLE"]["aard_pct"])
        ax.plot(scores, np.arange(len(WINDOWS))+dy,
                color=COLORS[arm], marker=MARKERS[arm], ls="none", label=LABELS[arm])
    common_n = checks["P0"]["common_All_VLE"]["n"]
    ax.set(yticks=range(len(WINDOWS)), yticklabels=[w.title() for w in WINDOWS[:-1]] +
           [f"All VLE · {common_n} common"],
           title="MEA pressure by comparison window", xlabel="Pressure AARD (%)")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.22)
    ax.legend(loc="lower left", frameon=False)
    plotted = {"one pair", "three pairs + S2", "DEA+MDEA"}
    span = [float(r[k])/1000 for r in blend if r["arm"] in plotted and r["status"] == "Available"
            for k in ("observed", "predicted")]
    limits = (min(span)/1.35, max(span)*1.35)
    parity.plot(limits, limits, color="#666666", linewidth=.8, linestyle="--", label="Parity")
    for arm, style in (("one pair", "P0"), ("three pairs + S2", "S2"), ("DEA+MDEA", "PAS-prime")):
        rows = [r for r in blend if r["arm"] == arm and r["status"] == "Available"]
        name = {"one pair": "MEA+MDEA · one pair", "three pairs + S2": "MEA+MDEA · three pairs + PAS′-SO CO₂",
                "DEA+MDEA": "DEA+MDEA · benchmark"}[arm]
        parity.plot([float(r["observed"])/1000 for r in rows], [float(r["predicted"])/1000 for r in rows],
                    marker=MARKERS[style], linestyle="none", color=COLORS[style], markersize=4.,
                    markerfacecolor="none", label=f"{name} ({stats[arm]['scores']['aard_pct']:.1f}%)")
    parity.set(xscale="log", yscale="log", xlim=limits, ylim=limits,
               xlabel="Austgen CO₂ pressure (kPa)", ylabel="Calculated CO₂ pressure (kPa)",
               title="Austgen blend pressure parity")
    parity.grid(alpha=.18)
    parity.legend(loc="upper left", frameon=False, fontsize=7.4)
    finish(fig, "fig2_mea_tradeoff_and_blends")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--display-exit", required=True, type=int)
    args = cli.parse_args()
    physical, fixed, pressure, salt = (
        {arm: read_csv(HERE / f"{arm}-{suffix}.csv") for arm in ARMS}
        for suffix in ("physical", "fixed-pressure-Henry", "pressure", "salt")
    )
    blend, dea = (read_csv(HERE / f"{name}.csv") for name in ("blend", "dea"))
    metrics, stats = summary(physical, fixed, pressure, salt, blend, dea, args.display_exit)
    figure_one(physical, pressure, salt, metrics)
    figure_two(blend, metrics, stats)

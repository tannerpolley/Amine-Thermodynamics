"""Summarize and render retained predictions, without solving the model."""
import argparse
from collections import Counter
from hashlib import sha256
import re
from statistics import mean

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from analyses.amines.fit import read, save
from analyses.amines.model import ROOT
from curate import csv_save
from diagnostics import ISOTHERMS
from study import HERE, REFERENCE, SELECTION, verify

ARMS = ("D0", "D1", "D2")
COLORS = {"D0": "#0072B2", "D1": "#D55E00", "D2": "#009E73"}
MODELS = {"D0": "Fit A", "D1": "D1", "D2": "D2"}
PATTERNS = {"D0": "-", "D1": "--", "D2": "-."}
FIGURES = HERE / "figures"
BENCHMARKS = [
    dict(label="Buenrostro-González et al. (1998)", value=18.5, metric="AARD", rows=174,
         basis="Ternary pooled fit, Table VII, p. 263", url="https://rmf.smf.mx/ojs/index.php/rmf/article/view/2764"),
    dict(label="Barreau et al. (2006)", value=22.32, metric="relative RMSD", rows=220,
         basis="Ternary pooled fit, Eq. 47 and Table 8, p. 356", url="https://doi.org/10.2516/ogst:2006038a"),
    dict(label="Abu-Arabi & Al-Muhtaseb, 2 N, 393 K", value=12.7, metric="AARD",
         basis="Refitted Kent–Eisenberg, Table 6, p. 268", url="https://doi.org/10.1068/htwu271"),
    dict(label="Abu-Arabi & Al-Muhtaseb, 2 N, 413 K", value=10.1, metric="AARD",
         basis="Refitted Kent–Eisenberg, Table 6, p. 268", url="https://doi.org/10.1068/htwu271"),
]


def covered(row):
    return row["status"] == "Available" and row.get("value") is not None and row.get("requested_tolerance_met") is not False


COHORTS = {
    "Pooled Lawson II, Lal and Lee": lambda r: r["group"] in ("Lawson", "Lawson-394K", "Lal", "Lee"),
    "Pooled Lawson II, Lal and Lee ≥50 Pa": lambda r: r["group"] in ("Lawson", "Lawson-394K", "Lal", "Lee")
                                                    and r["observed"] >= 50,
    "Lawson fit": lambda r: r["group"] == "Lawson",
    "Original hot calibration 366–380 K": lambda r: (r["group"] == "Lawson"
                                                       or r["group"] == "Lal" and r["observed"] >= 50)
                                                       and 366 <= r["T_K"] <= 381,
    "Lawson 366–380 K": lambda r: r["group"] == "Lawson" and 366 <= r["T_K"] <= 381,
    "Lawson 394 K holdout": lambda r: r["group"] == "Lawson-394K",
    "Lal ≥50 Pa": lambda r: r["group"] == "Lal" and r["observed"] >= 50,
    "Lal <50 Pa, 373 K": lambda r: r["group"] == "Lal" and r["observed"] < 50 and r["T_K"] > 350,
    "Lal <50 Pa, 313 K": lambda r: r["group"] == "Lal" and r["observed"] < 50 and r["T_K"] < 350,
    "Seo–Hong 353 K": lambda r: r["group"] == "SeoHong" and r["T_K"] > 350,
    "Lee 373 K": lambda r: r["group"] == "Lee" and abs(r["T_K"]-373.15) < .05,
    "KM 100–140 °C, admitted": lambda r: r["group"] == "KM" and r["T_K"] <= 413.15
                                           and r["row"]["DEA_wt_percent"] in ("20", "30") and not r["data_flag"],
    "KM 100–140 °C, 10 wt%": lambda r: r["group"] == "KM" and r["T_K"] <= 413.15
                                          and r["row"]["DEA_wt_percent"] == "10",
    "KM 150–205 °C, screened": lambda r: r["group"] == "KM" and r["T_K"] > 413.15 and not r["data_flag"],
    "KM 100–205 °C, printed": lambda r: r["group"] == "KM",
    "KM 20 wt%, 393 K": lambda r: r["group"] == "KM" and abs(r["T_K"]-393.15) < .05
                                  and r["row"]["DEA_wt_percent"] == "20" and not r["data_flag"],
    "KM 20 wt%, 413 K": lambda r: r["group"] == "KM" and abs(r["T_K"]-413.15) < .05
                                  and r["row"]["DEA_wt_percent"] == "20" and not r["data_flag"],
    "Arcis 322.5 K": lambda r: r["group"] == "Arcis" and r["T_K"] == 322.5,
    "Arcis 372.9 K": lambda r: r["group"] == "Arcis" and r["T_K"] == 372.9,
    "Arcis 372.9 K, admitted": lambda r: r["group"] == "Arcis" and r["T_K"] == 372.9 and r["loading"] <= .25,
    "Arcis 372.9 K, held out": lambda r: r["group"] == "Arcis" and r["T_K"] == 372.9 and r["loading"] > .25,
    "NMR carbamate": lambda r: r["group"] == "Bottinger-DEACOO",
    "NMR DEA + DEAH⁺": lambda r: r["group"] == "Bottinger-DEA_plus_DEAH",
    "NMR bicarbonate + carbonate": lambda r: r["group"] == "Bottinger-HCO3",
    "Carson heat": lambda r: r["group"] == "Carson",
    "Horstmann excess heat": lambda r: r["group"] == "Horstmann",
    "Weiland density": lambda r: r["group"] == "Weiland",
    "Arcis density": lambda r: r["group"] == "Arcis-density",
    "Maham heat capacity": lambda r: r["group"] == "Maham",
}


def deviation(rows):
    available = [r for r in rows if covered(r)]
    abs_errors = [abs(r["value"]-r["observed"]) for r in available]
    fractions = [r["value"]/r["observed"]-1 for r in available if r["observed"] != 0]
    return dict(count=len(rows), available=len(available), relative_count=len(fractions),
                AARD_pct=100*mean(map(abs, fractions)) if fractions else None,
                bias_pct=100*mean(fractions) if fractions else None,
                RMSD_pct=100*mean(x*x for x in fractions)**.5 if fractions else None,
                MAE=mean(abs_errors) if abs_errors else None,
                statuses=dict(Counter(r["status"] for r in rows)))


def numerical_summary(rows, best, display_exit):
    phases, checks, starts = {}, {}, {}
    for arm, items in rows.items():
        phase = read(HERE / f"{arm}-phase.json.gz")["rows"]
        search = [r["screen"]["search"] for r in phase]
        residuals = []
        for s in search:
            match = re.search(r"residual ([\deE.+-]+) against", s["message"])
            if match:
                residuals.append(float(match.group(1)))
        phases[arm] = dict(
            states=len(phase), bubble_passed=sum(r["bubble_tolerance"] for r in phase),
            screens_available=sum(s["available"] for s in search),
            completed=sum(bool(s.get("completed")) for s in search), descents=sum(r["descent"] for r in phase),
            no_descent=sum(bool(s.get("no_descent_in_trial_set")) for s in search),
            max_bubble_repeat_relative_difference=max(abs(s["pressure_Pa"]/r["P_Pa"]-1)
                                                      for r,s in zip(phase,search,strict=True)
                                                      if s.get("pressure_Pa") and "P_Pa" in r),
            maximum_bubble_residual=max(r["bubble_residual"] for r in phase),
            maximum_parent_residual=max(residuals, default=None),
            minimum_raw_tpd=min(s["raw_minimum"] for s in search if s.get("raw_minimum") is not None),
            bubble_pressure_Pa=[min(r["P_Pa"] for r in phase if "P_Pa" in r),
                                max(r["P_Pa"] for r in phase if "P_Pa" in r)],
        )
        checks[arm] = dict(statuses=dict(Counter(r["status"] for r in items)),
                           groups={group: deviation([r for r in items if r["group"] == group])
                                   for group in sorted({r["group"] for r in items})},
                           cohorts={name: deviation([r for r in items if pick(r)]) for name,pick in COHORTS.items()},
                           source_isotherms={f"{g} {t:g} K": deviation([r for r in items if r["group"] == g and r["T_K"] == t])
                                             for g,t in sorted({(r["group"], r["T_K"]) for r in items})})
        if arm != "D0":
            starts[arm] = read(HERE / f"{arm}-selection.json")
            endpoints = [read(HERE / f"{arm}-{label}.json.gz") for label in ("A", "B")]
            starts[arm]["max_scaled_endpoint_difference"] = max(
                abs(a-b) for a,b in zip(*(r["report"]["optimizer"] for r in endpoints), strict=True))
            starts[arm]["active_bounds"] = endpoints[0]["diagnostics"]["active_bounds"]
    files = sorted(REFERENCE.glob("*.csv")) + sorted(p for p in HERE.glob("*.csv") if p.name != "observations.csv")
    hashes = {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files}
    save(HERE / "summary.json", dict(wheel=verify(), engine_commit="38fba6d496b64f932c3235359f86fc4ffa7393cf",
                                    Fit_A=SELECTION["endpoint_fingerprint"], standalone=best,
                                    checks=checks, starts=starts, phase=phases, benchmarks=BENCHMARKS,
                                    source_csv_sha256=hashes, paper_displays_exit=display_exit))
    return checks


def retain_csv(rows):
    flat = []
    for arm, items in rows.items():
        for row in items:
            flat.append(dict(arm=arm, identity=row["identity"], source=row["group"], T_K=row["T_K"],
                             loading=row.get("loading"), unit=row["unit"], role=row["role"], status=row["status"],
                             tolerance=row.get("requested_tolerance_met"), observed=row.get("observed"),
                             predicted=row.get("value"), source_flag=row.get("data_flag"),
                             message=row.get("message")))
    csv_save(HERE / "observations.csv", flat)


def finish(figure, basename):
    FIGURES.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        figure.savefig(FIGURES / f"{basename}.{ext}", dpi=240)
    plt.close(figure)


def isotherms(rows, best):
    fig, axes = plt.subplots(4, 2, figsize=(11, 11.5), layout="constrained")
    titles = ("Lawson–Garst · 25 wt%", "Lal · 2 mol/L", "Seo–Hong · 30 wt%", "Lee · 2 mol/L",
              "Kennard–Meisen · 10 wt%", "Kennard–Meisen · 20 wt%", "Kennard–Meisen · 30 wt%")
    hues = ["#0072B2", "#D55E00", "#009E73", "#704B9E"]
    symbols = ["o", "s", "^", "D"]
    curves = {arm: read(HERE / f"{arm}-curves.json.gz")["rows"] for arm in ("D0", best)}
    for ax, (series, temps), title in zip(axes.flat, ISOTHERMS, titles):
        ax.set_title(title, loc="left", fontweight="bold")
        for j,t in enumerate(temps):
            measured = [r for r in rows["D0"] if abs(r["T_K"]-t) < .025 and (
                r["group"] == series or series == "Lawson" and r["group"] == "Lawson-394K"
                or r["group"] == "KM" and series == f'KM {r["row"]["DEA_wt_percent"]}%')]
            ax.scatter([r["loading"] for r in measured], [r["observed"]/1000 for r in measured],
                       facecolors="white", edgecolors=hues[j], marker=symbols[j], s=26,
                       linewidths=1.0, zorder=4, label=f"{t:.0f} K")
            flagged = [r for r in measured if r.get("data_flag")]
            if flagged:
                ax.scatter([r["loading"] for r in flagged], [r["observed"]/1000 for r in flagged],
                           color="#333333", marker="x", s=20, zorder=5)
            for arm in ("D0", best):
                model = [r for r in curves[arm] if r["series"] == series and abs(r["T_K"]-t) < .025]
                ax.plot([r["loading"] for r in model], [r.get("pCO2_Pa", np.nan)/1000 for r in model],
                        color=hues[j], linestyle="-" if arm == "D0" else "--", linewidth=1.4)
        ax.set_yscale("log")
        if series == "Lal":
            ax.set_xscale("log")
            ax.set_xlim(.004, .43)
        elif series == "SeoHong":
            ax.set_xlim(.36, .77)
        else:
            ax.set_xlim(0, 1.46)
        ax.set_ylabel(r"CO$_2$ partial pressure (kPa)")
        ax.legend(loc="best", ncols=2, fontsize=8)
    panel = axes.flat[-1]
    panel.axis("off")
    panel.legend(handles=[
        Line2D([], [], color="black", label="Fit A"),
        Line2D([], [], color="black", linestyle="--", label=f"Standalone {best}"),
        Line2D([], [], color="black", marker="o", markerfacecolor="white", linestyle="none", label="Source value"),
        Line2D([], [], color="black", marker="x", linestyle="none", label="Printed pressure-subtraction flag"),
    ], loc="center", frameon=False, fontsize=11)
    fig.supxlabel(r"Analytical CO$_2$ loading (mol CO$_2$/mol DEA)")
    finish(fig, "fig1_dea_isotherms_absorber_stripper")


def tradeoffs(checks):
    fig = plt.figure(figsize=(12, 11), layout="constrained")
    grid = fig.add_gridspec(3, 2, width_ratios=[1.2, 1], height_ratios=[1, 1, .58])
    axes = np.array([[fig.add_subplot(grid[i,j]) for j in range(2)] for i in range(2)])
    bench = fig.add_subplot(grid[2,:])
    pressure = ["Lawson 366–380 K", "Lawson 394 K holdout", "Lal ≥50 Pa", "Lal <50 Pa, 373 K",
                "Seo–Hong 353 K", "Lee 373 K", "KM 100–140 °C, admitted", "KM 100–140 °C, 10 wt%",
                "KM 150–205 °C, screened"]
    properties = ["NMR carbamate", "NMR DEA + DEAH⁺", "NMR bicarbonate + carbonate", "Carson heat",
                  "Arcis 322.5 K", "Arcis 372.9 K", "Horstmann excess heat", "Weiland density",
                  "Maham heat capacity"]
    for ax, cohorts, title, field in (
        (axes[0,0], pressure, r"CO$_2$ pressure across sources", "AARD_pct"),
        (axes[1,0], pressure, r"Signed CO$_2$ pressure bias", "bias_pct"),
        (axes[0,1], properties, "Speciation and thermal properties", "AARD_pct"),
        (axes[1,1], properties, "Signed property bias", "bias_pct"),
    ):
        for j,arm in enumerate(ARMS):
            entries = [checks[arm]["cohorts"][k] for k in cohorts]
            ax.scatter([r[field] for r in entries], np.arange(len(cohorts))+(j-1)*.2,
                       marker=("o", "s", "^")[j], color=COLORS[arm], label=MODELS[arm], s=33)
        ax.set_yticks(range(len(cohorts)), cohorts)
        ax.invert_yaxis()
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlabel("Average absolute relative deviation (%)" if field == "AARD_pct" else "Mean relative bias (%)")
        ax.set_xscale("symlog", linthresh=2 if cohorts is properties else 10)
        if field == "bias_pct":
            ax.axvline(0, color="#747474", lw=.8)
        else:
            ax.set_xlim(left=0)
    axes[0,0].set_xlim(0, 235)
    axes[1,0].set_xlim(-45, 235)
    axes[0,1].set_xlim(0, 75)
    axes[0,0].legend(loc="lower left", ncols=3, fontsize=8)
    axes[1,1].set_xlim(-14, 75)
    names = ["Buenrostro-González\ne-NRTL · pooled AARD", "Barreau e-NRTL\nPooled relative RMSD",
             "Refit K–E · 2 N\n393 K AARD", "Refit K–E · 2 N\n413 K AARD"]
    for j,(name,row) in enumerate(zip(names,BENCHMARKS,strict=True)):
        bench.barh(j, row["value"], color="#6B7280", hatch="///" if row["metric"] == "relative RMSD" else "")
        bench.text(row["value"]+.45, j, f'{row["value"]:g}', va="center")
    bench.set_yticks(range(len(names)), names)
    bench.invert_yaxis()
    bench.set_xlim(0, 26)
    bench.set_xlabel("Published pressure deviation (%)")
    bench.set_title("Literature cohorts", loc="left", fontweight="bold")
    finish(fig, "fig2_dea_tradeoff_and_benchmarks")


def calorimetry(rows, best):
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharey=True, layout="constrained")
    for ax, (w,t) in zip(axes.flat, ((.15,322.5), (.30,322.5), (.15,372.9), (.30,372.9)), strict=True):
        for arm in ("D0", best):
            cohort = sorted((r for r in rows[arm] if r["group"] == "Arcis" and r["T_K"] == t
                             and float(r["row"]["DEA_mass_fraction"]) == w
                             and float(r["row"]["P_kPa"]) <= 550), key=lambda r:r["loading"])
            if arm == "D0":
                ax.errorbar([r["loading"] for r in cohort], [-r["observed"]/1000 for r in cohort],
                            yerr=[float(r["row"]["expanded_uncertainty_kJ_mol_CO2"]) for r in cohort],
                            ls="none", fmt="o", color="black", ecolor="#9CA3AF", markersize=3, label="Arcis")
            ax.scatter([r["loading"] for r in cohort if covered(r)], [-r["value"]/1000 for r in cohort if covered(r)],
                       color=COLORS[arm], marker="x" if arm == "D0" else "+", s=22, label=MODELS[arm])
        ax.set_title(f"{w*100:.0f} wt% DEA · {t:.1f} K", loc="left", fontweight="bold")
    axes[0,0].legend(ncols=3, fontsize=8)
    fig.supxlabel(r"Analytical CO$_2$ loading (mol CO$_2$/mol DEA)")
    fig.supylabel(r"Integral heat released (kJ/mol CO$_2$)")
    fig.suptitle("Arcis calorimetry at 0.54–0.55 MPa\n"
                 r"Models use CO$_2$ added. Arcis added vs. absorbed basis is unresolved.")
    finish(fig, "fig3_dea_hot_calorimetry")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("best", choices=("D1", "D2"))
    parser.add_argument("--display-exit", type=int, required=True)
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .22, "pdf.fonttype": 42})
    data = {arm: read(HERE / f"{arm}-observations.json.gz")["rows"] +
                 read(HERE / f"{arm}-neutral-vle.json.gz")["rows"] for arm in ARMS}
    assert all(len(rows) == 850 and len({r["identity"] for r in rows}) == 850 for rows in data.values())
    assert len({tuple(sorted(r["identity"] for r in rows)) for rows in data.values()}) == 1
    retain_csv(data)
    stats = numerical_summary(data, args.best, args.display_exit)
    isotherms(data, args.best)
    tradeoffs(stats)
    calorimetry(data, args.best)

"""Render the two prototype comparisons from retained CSVs."""
# ruff: noqa: E402

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullFormatter, StrMethodFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = ("#0072B2", "#D55E00", "#009E73")
ARMS = ("zero", "transfer", "fit")
ARM_LABELS = ("Zero cross interaction", "Transferred cross interaction", "Fit one cross interaction")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelcolor": "#26343d", "xtick.color": "#26343d", "ytick.color": "#26343d",
                     "axes.titleweight": "bold", "pdf.fonttype": 42, "savefig.facecolor": "white"})


def rows(name):
    with (HERE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    fig.savefig(HERE / "figures" / f"{name}.png", dpi=240)
    fig.savefig(HERE / "figures" / f"{name}.pdf")
    plt.close(fig)


def parity():
    data = rows("blend_predictions.csv")
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.6))
    fig.subplots_adjust(hspace=.43, wspace=.31, top=.85, bottom=.115, left=.10, right=.97)
    specs = [
        ("MEA+MDEA", "Austgen 1991", "MEA (P0) + MDEA", "Austgen Table III · CO₂ partial pressure"),
        ("DEA+MDEA", "Austgen 1991", "DEA + MDEA", "Austgen Table IV · CO₂ partial pressure"),
        ("MDEA+PZ", "Kamps 2003", "MDEA + PZ", "Kamps Table 4 · Total pressure"),
        ("MDEA+PZ", "Derks 2006 thesis", "MDEA + PZ · independent comparison",
         "Derks Tables 8.6–8.10 · CO₂ partial pressure"),
    ]
    for ax, (blend, source, title, subtitle) in zip(axes.flat, specs, strict=True):
        subset = [r for r in data if r["blend"] == blend and r["source"] == source and r["observed_kPa"]]
        good = [r for r in subset if r["status"] == "available"]
        values = [float(r[key]) for r in good for key in ("observed_kPa", "predicted_kPa")]
        if values:
            lo, hi = min(values) / 1.25, max(values) * 1.25
            ax.plot([lo, hi], [lo, hi], color=".56", lw=1, ls="--", zorder=1)
            ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo / 1.25, hi * 1.25))
            if source == "Kamps 2003":
                for axis in (ax.xaxis, ax.yaxis):
                    axis.set_major_locator(FixedLocator([200, 500, 1000, 2000, 5000]))
                    axis.set_major_formatter(StrMethodFormatter("{x:.0f}"))
                    axis.set_minor_formatter(NullFormatter())
        for arm, color, marker, size in zip(ARMS, COLORS, ("o", "s", "^"), (30, 48, 33), strict=True):
            arm_rows = [r for r in good if r["arm"] == arm]
            ax.scatter([float(r["observed_kPa"]) for r in arm_rows],
                       [float(r["predicted_kPa"]) for r in arm_rows],
                       marker=marker, edgecolors=color, facecolors="none", s=size, lw=1.15, zorder=3)
        ax.set_title(title, loc="left", fontsize=11.5, pad=19)
        ax.text(0, 1.016, subtitle, transform=ax.transAxes, color="#465965", fontsize=9)
        ax.set(xlabel="Measured pressure (kPa)", ylabel="Calculated pressure (kPa)")
        ax.grid(True, alpha=.17, zorder=0)
        failed = len(subset) - len(good)
        if failed:
            ax.text(.99, .03, f"{failed} arm evaluations unavailable", transform=ax.transAxes,
                    ha="right", color="#465965", fontsize=8)
    fig.suptitle("Cross-ion transfer across aqueous amine blends", x=.10, y=.972, ha="left", fontsize=17, weight="bold")
    handles = [Line2D([], [], marker=m, color=c, markerfacecolor="none", ls="", label=label, markersize=7)
               for m, c, label in zip(("o", "s", "^"), COLORS, ARM_LABELS, strict=True)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.087, .94), ncol=3, frameon=False)
    fig.text(.10, .028, "Fits use the displayed Austgen or Kamps campaign. Derks pressures are excluded from fitting.",
             fontsize=9, color="#465965")
    save(fig, "fig1_blend_cross_ion_fix")


def stripper():
    data = [r for r in rows("stripper_screen.csv") if float(r["T_strip_K"]) < 400]
    cases = list(dict.fromkeys(r["case"] for r in data))
    lookup = {(r["case"], float(r["T_strip_K"])): r for r in data}
    x = np.arange(len(cases))
    fig, (cap, duty) = plt.subplots(2, 1, sharex=True, figsize=(11.7, 7.4),
                                    gridspec_kw={"height_ratios": [1, 1.25]})
    fig.subplots_adjust(top=.84, bottom=.18, hspace=.25, left=.085, right=.98)
    for temperature, offset, hatch in ((383.15, -.18, "///"), (393.15, .18, "")):
        selected = [lookup[case, temperature] for case in cases]
        cap.bar(x + offset, [float(r["capacity_mol_per_kg_unloaded"] or 0) for r in selected],
                width=.32, color="#548394", edgecolor="#284653", lw=.55, hatch=hatch)
        bottom = np.zeros(len(cases))
        for key, color in zip(("Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t"), COLORS, strict=True):
            v = np.array([float(r[key] or 0) for r in selected])
            duty.bar(x + offset, v, bottom=bottom, width=.32, color=color, edgecolor="#284653", lw=.4, hatch=hatch)
            bottom += v
        for xi, top, r in zip(x + offset, bottom, selected, strict=True):
            if r["stripper_status"] != "available":
                duty.plot(xi, top + .10, marker="x", color="#26343d", ms=6, mew=1.3)
            if not r["capacity_mol_per_kg_unloaded"]:
                cap.plot(xi, .10, marker="x", color="#26343d", ms=6, mew=1.3)
        if temperature == 383.15:
            i = cases.index("MEA+MDEA")
            duty.plot(x[i] + offset, bottom[i] + .10, marker="$†$", color="#26343d", ms=10)
    cap.set_ylabel("Cyclic capacity\n(mol CO₂/kg unloaded solvent)")
    duty.set_ylabel("Screening duty\n(GJ/t CO₂)")
    cap.set_ylim(0, 2.55)
    duty.set_ylim(0, 3.27)
    duty.set_xticks(x, ["MEA P0\n30%", "MEA PAS′\n30%", "DEA\n30%", "MDEA\n50%", "AMP\n30%",
                        "MEA + MDEA\n15% / 35%", "DEA + MDEA\n15% / 35%", "MDEA + PZ\n45% / 5%"])
    for ax in (cap, duty):
        ax.set_axisbelow(True)
        ax.grid(True, axis="y", alpha=.22)
    fig.suptitle("Absorber–stripper equilibrium screening", x=.085, y=.967, ha="left", fontsize=17, weight="bold")
    handles = [
        Patch(facecolor="white", edgecolor="#26343d", hatch="///", label="110 °C"),
        Patch(facecolor="white", edgecolor="#26343d", label="120 °C"),
        *[Patch(facecolor=c, label=label)
          for c, label in zip(COLORS, ("Desorption", "Steam vaporization", "Sensible"), strict=True)],
        Line2D([], [], marker="x", ls="", color="#26343d", label="Incomplete duty"),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.073, .925), ncol=6, frameon=False,
               columnspacing=1.45)
    fig.text(.085, .051, "40 °C absorber at 5 kPa CO₂ · stripper lean end at 10 kPa CO₂ · 10 K sensible approach",
             fontsize=9, color="#465965")
    fig.text(.085, .023, "† MEA + MDEA rich-top liquid has a resolved dense-phase TPD descent at 110 °C.",
             fontsize=9, color="#465965")
    save(fig, "fig2_full_amine_stripper_screening")


if __name__ == "__main__":
    parity()
    stripper()

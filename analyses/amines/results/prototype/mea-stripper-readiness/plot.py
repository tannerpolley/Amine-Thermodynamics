"""Render readiness figures from retained CSV values."""

import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Patch
import numpy as np

OUT = Path(__file__).resolve().parent
FIGURES = OUT / "figures"
ARMS = ("P0", "PAS", "PAS-prime")
LABELS = ("P0", "PAS", "PAS′")
COLORS = ("#333333", "#0072B2", "#D55E00")
STYLES = (":", "--", "-")
HATCHES = ("", "//", "..")
MARKERS = ("o", "s", "D")
NOMINAL = (313.15, 333.15, 353.15, 373.15, 393.15)
LOADING = r"CO$_2$ loading, $\alpha$ (mol CO$_2$/mol MEA)"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "mathtext.fontset": "dejavusans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.labelcolor": "#262626",
        "axes.titlecolor": "#262626",
        "grid.color": "#d9dde1",
        "grid.linewidth": 0.6,
        "pdf.fonttype": 42,
    }
)


def read(name):
    with (OUT / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / f"{name}.png", dpi=240, facecolor="white")
    fig.savefig(FIGURES / f"{name}.pdf", facecolor="white")
    plt.close(fig)


def primary(rows):
    return [
        r
        for r in rows
        if r["loading_rule"] == "canonical" and r["quantity"] == "CO2 partial pressure"
    ]


def isotherms(rows, curves):
    source_styles = {
        "Hilliard2008": ("Hilliard", "o", True),
        "Jou1995": ("Jou", "s", True),
        "Aronu2011": ("Aronu", "^", False),
        "Idris2014": ("Idris", "v", False),
        "Wagner2013": ("Wagner", "D", False),
        "Dugas2011": ("Dugas", "P", False),
        "Mamun2005": ("Ma’mun", "<", False),
        "Tong2012": ("Tong", ">", False),
        "Xu2011": ("Xu", "X", False),
    }
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.2), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.085, right=0.98, bottom=0.12, top=0.89, wspace=0.12, hspace=0.28
    )
    for ax, T in zip(axes.flat, NOMINAL):
        ax.set_title(f"{T - 273.15:.0f} °C  |  {T:.2f} K", loc="left", fontsize=11)
        for arm, color, ls in zip(ARMS, COLORS, STYLES, strict=True):
            run = [r for r in curves if r["arm"] == arm and float(r["T_K"]) == T]
            ax.plot(
                [float(r["loading"]) for r in run],
                [
                    math.log10(float(r["predicted"]) / 1000)
                    if (r["status"] == "Available" and float(r["predicted"]) > 0)
                    else np.nan
                    for r in run
                ],
                color=color,
                ls=ls,
                lw=1.5 if arm == "PAS" else 1.8,
                zorder=3 if arm == "PAS" else 2,
            )
        for source, (_, marker, filled) in source_styles.items():
            observed = [
                q
                for q in rows
                if q["arm"] == "P0"
                and q["source"] == source
                and abs(float(q["MEA_mass_fraction"]) - 0.30) <= 0.015
                and abs(float(q["T_K"]) - T) <= 2.0
            ]
            ax.scatter(
                [float(q["loading"]) for q in observed],
                [math.log10(float(q["observed"]) / 1000) for q in observed],
                marker=marker,
                s=22,
                facecolor="#222" if filled else "white",
                edgecolor="#222",
                linewidth=0.8,
                zorder=4,
            )
        ax.grid(axis="y")
        ax.set_xlim(-0.012, 1.22)
        ax.set_xticks(np.arange(0, 1.21, 0.2))
        ax.tick_params(labelbottom=True)
    fig.suptitle(
        "CO₂ equilibrium pressure at nominal 30 wt% MEA",
        x=0.085,
        ha="left",
        fontweight="bold",
        fontsize=16,
    )
    fig.supxlabel(LOADING, x=0.405, y=0.048)
    fig.supylabel(r"$\log_{10}[p_{\mathrm{CO_2}}/\mathrm{kPa}]$", x=0.018)
    key = axes.flat[-1]
    key.set_axis_off()
    model_handles = [
        Line2D([], [], color=color, ls=ls, lw=1.8, label=label)
        for color, ls, label in zip(COLORS, STYLES, LABELS, strict=True)
    ]
    data_handles = [
        Line2D(
            [],
            [],
            marker=marker,
            ls="none",
            color="#222",
            mfc="#222" if filled else "white",
            label=name,
        )
        for name, marker, filled in source_styles.values()
    ]
    models = key.legend(
        handles=model_handles,
        loc="upper left",
        title="Fixed parameter vectors",
        ncol=3,
        frameon=False,
        borderaxespad=0,
        columnspacing=1.2,
    )
    key.add_artist(models)
    key.legend(
        handles=data_handles,
        loc="upper left",
        bbox_to_anchor=(0, 0.70),
        ncol=3,
        title="Measurements by source",
        frameon=False,
        borderaxespad=0,
        columnspacing=0.8,
        handletextpad=0.35,
    )
    key.text(
        0,
        0.12,
        "Filled symbols show Hilliard and Jou.",
        transform=key.transAxes,
        fontsize=9,
    )
    key.text(
        0,
        0.04,
        "Observations within ±2 K and ±1.5 wt% of nominal.",
        transform=key.transAxes,
        fontsize=8.5,
    )
    save(fig, "fig1_isotherms_absorber_stripper")


def grouped_bars(ax, records, categories, labels, metric):
    y = np.arange(len(categories))
    width = 0.23
    for i, (arm, label, color, hatch) in enumerate(
        zip(ARMS, LABELS, COLORS, HATCHES, strict=True)
    ):
        values = [
            float(records[arm, category][metric])
            if records[arm, category][metric]
            else np.nan
            for category in categories
        ]
        ax.barh(
            y + (i - 1) * width,
            values,
            width,
            label=label,
            color=color,
            edgecolor="white",
            linewidth=0.4,
            hatch=hatch,
        )
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.axvline(0, color="#444", lw=0.6)
    ax.grid(axis="x")


def tradeoff(pressure, prop):
    fig = plt.figure(figsize=(12, 8.5), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=(0.10, 1, 1))
    key = fig.add_subplot(grid[0, :])
    key.set_axis_off()
    axes = np.array([[fig.add_subplot(grid[i, j]) for j in range(2)] for i in (1, 2)])
    fig.suptitle(
        "Where the broader MEA fits gain and lose accuracy",
        fontweight="bold",
        fontsize=16,
    )
    groups = {
        (r["arm"], r["band"]): r
        for r in pressure
        if r["dimension"]
        in ("Overall", "Temperature (K)", "Loading", "Temperature summary")
    }
    categories = [
        "All loaded MEA CO2 partial pressure",
        "≤313.15",
        "333.15",
        "353.15",
        "373.15",
        "393.15",
        "Other temperatures",
    ]
    temp_names = [
        "All VLE",
        "≤313.15 K",
        "333.15 K",
        "353.15 K",
        "373.15 K",
        "393.15 K",
        "Other $T$",
    ]
    counts = [groups["P0", category]["matched"] for category in categories]
    names = [f"{label}   ({n})" for label, n in zip(temp_names, counts, strict=True)]
    for ax, title, metric, xlabel in (
        (axes[0, 0], "(a) CO₂ pressure by temperature", "AARD_percent", "AARD (%)"),
        (
            axes[0, 1],
            "(b) CO₂ pressure by temperature",
            "bias_percent",
            "Signed mean relative error (%)",
        ),
    ):
        grouped_bars(ax, groups, categories, names, metric)
        ax.set_title(title, loc="left")
        ax.set_xlabel(xlabel)
    handles = [
        (
            Patch(facecolor=color, hatch=hatch, edgecolor="white"),
            Line2D([], [], marker=marker, color=color, ls="none"),
        )
        for color, hatch, marker in zip(COLORS, HATCHES, MARKERS, strict=True)
    ]
    key.legend(
        handles,
        LABELS,
        loc="center",
        ncol=3,
        frameon=False,
        handler_map={tuple: HandlerTuple(ndivide=None)},
        handlelength=3,
    )
    loading = ["Lean", "Mid", "Rich absorber", "Over-rich"]
    grouped_bars(
        axes[1, 0],
        groups,
        loading,
        [
            f"{label}   ({groups['P0', key]['matched']})"
            for key, label in zip(
                loading,
                (
                    "Lean  <0.25",
                    "Mid  0.25–<0.35",
                    "Rich  0.35–0.50",
                    "Over-rich  >0.50",
                ),
                strict=True,
            )
        ],
        "AARD_percent",
    )
    axes[1, 0].set_title("(c) CO₂ pressure by loading", loc="left")
    axes[1, 0].set_xlabel("AARD (%)")
    property_groups = {(r["arm"], r["dimension"], r["band"]): r for r in prop}
    properties = [
        ("Property", "NMR speciation", "Böttinger/Jakobsen NMR"),
        ("Property", "Titration-derived speciation", "Matin titration"),
        ("Property", "Absorption enthalpy", "Absorption enthalpy"),
        (
            "Source and temperature (K)",
            "Absorption enthalpy | Vinjarapu2024 | 393.15",
            "393 K heat · Vinjarapu",
        ),
        (
            "Source and temperature (K)",
            "Absorption enthalpy | Kim2014 | 393.15",
            "393 K heat · Kim 2014",
        ),
        ("Property", "Liquid Cp", "Liquid $C_p$"),
        ("Property", "Liquid density", "Liquid density"),
    ]
    ax = axes[1, 1]
    y = np.arange(len(properties))
    for i, (arm, color, marker) in enumerate(zip(ARMS, COLORS, MARKERS, strict=True)):
        values = [
            float(property_groups[arm, dimension, key]["AARD_percent"])
            for dimension, key, _ in properties
        ]
        ax.scatter(
            values, y + (i - 1) * 0.20, color=color, marker=marker, s=25, zorder=3
        )
    ax.set_yticks(
        y,
        [
            f"{label}   ({property_groups['P0', dimension, key]['matched']})"
            for dimension, key, label in properties
        ],
    )
    ax.invert_yaxis()
    ax.set_title("(d) Companion properties", loc="left")
    ax.set_xlabel("AARD (%)")
    ax.set_xscale("log")
    ax.grid(axis="x", which="both")
    fig.supxlabel(
        "Counts in parentheses give the common scored rows. AARD is the mean absolute relative deviation.",
        fontsize=9,
    )
    save(fig, "fig2_tradeoff_by_temperature_and_property")


def residuals(rows):
    fig, axes = plt.subplots(3, 2, figsize=(11, 8.5), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.095, right=0.97, bottom=0.15, top=0.89, wspace=0.11, hspace=0.27
    )
    bands = {
        "313.15": ("313.15 K nominal", "#0072B2", "o"),
        "333.15": ("333.15 K", "#009E73", "s"),
        "353.15": ("353.15 K", "#874D80", "D"),
        "373.15": ("373.15 K", "#D55E00", "^"),
        "393.15": ("393.15 K", "#806224", "v"),
        "Other": ("Other T, incl. 298 K", "#5E6670", "x"),
    }
    blocks = (
        ("Nominal absorber temperatures", ("313.15", "333.15"), (0.35, 0.50)),
        ("Intermediate and off-band temperatures", ("353.15", "Other"), None),
        ("Stripper temperatures", ("373.15", "393.15"), (0.15, 0.45)),
    )
    calculated = []
    for row in rows:
        if row["status"] != "Available" or float(row["predicted"]) <= 0:
            continue
        nominal = row["temperature_band"]
        if abs(float(row["T_K"]) - 313.15) <= 2:
            nominal = "313.15"
        calculated.append(dict(row, plot_band=nominal if nominal in bands else "Other"))
    for i, (title, keys, window) in enumerate(blocks):
        for j, (arm, label) in enumerate(
            zip(("P0", "PAS-prime"), ("P0", "PAS′"), strict=True)
        ):
            ax = axes[i, j]
            ax.set_title(f"{label}  |  {title}", loc="left", fontsize=10)
            ax.axhline(0, color="#222", lw=0.8)
            ax.grid(axis="y")
            if window:
                ax.axvspan(*window, color="#dce5ee", zorder=0)
            for band in keys:
                _, color, marker = bands[band]
                points = [
                    r for r in calculated if r["arm"] == arm and r["plot_band"] == band
                ]
                ax.scatter(
                    [float(r["loading"]) for r in points],
                    [
                        math.log(float(r["predicted"]) / float(r["observed"]))
                        for r in points
                    ],
                    s=18,
                    color=color,
                    marker=marker,
                    alpha=0.8,
                    linewidth=0.6,
                )
    handles = [
        Line2D([], [], color=color, marker=marker, ls="none", ms=5, label=label)
        for label, color, marker in bands.values()
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.048),
        ncol=6,
        frameon=False,
        columnspacing=1.4,
        handletextpad=0.3,
        fontsize=9,
    )
    fig.text(
        0.5,
        0.025,
        "Shading marks the rich absorber (α = 0.35–0.50, 313–333 K nominal) and stripper (α = 0.15–0.45, 373–393 K nominal) spans.",
        ha="center",
        fontsize=9,
    )
    fig.suptitle(
        "CO₂ pressure residuals across MEA loading",
        x=0.095,
        ha="left",
        fontweight="bold",
        fontsize=16,
    )
    fig.supxlabel(LOADING, y=0.096)
    fig.supylabel(r"$\ln(p_{\mathrm{calc}}/p_{\mathrm{obs}})$", x=0.027)
    save(fig, "fig3_residuals_vs_loading")


if __name__ == "__main__":
    pressure = primary(read("pressure-rows.csv"))
    isotherms(pressure, read("isotherm-rows.csv"))
    tradeoff(read("pressure-summary.csv"), read("property-summary.csv"))
    residuals(pressure)

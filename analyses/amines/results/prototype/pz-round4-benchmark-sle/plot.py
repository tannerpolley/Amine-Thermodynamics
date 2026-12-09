"""Draw the pressure and loaded-liquidus comparison from retained ledgers."""

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402

from run import HERE, fosbol, rows_at, stage0  # noqa: E402

STYLES = {
    "a12-liquid-only": ("A12", "#666666", "--", "s"),
    "round4": ("Round 4", "#0072B2", "-", "o"),
    "anchor": ("Zero-descent anchor", "#B74C00", "-.", "D"),
}
CAMPAIGNS = [
    ("Ermatchkov 2006", "P_CO2", "Ermatchkov · CO₂ partial"),
    ("Derks 2005", "P_CO2", "Derks · CO₂ partial"),
    ("Xu & Rochelle 2011", "P_tot", "Xu & Rochelle · total"),
    ("Xu & Rochelle 2011", "P_CO2", "Xu & Rochelle · CO₂ partial¹"),
    ("Kamps 2003", "P_tot", "Kamps · total²"),
    ("Hartono 2021", "P_CO2", "Hartono · CO₂ partial"),
    ("Hartono 2021", "P_tot", "Hartono · total"),
    ("Hilliard 2008 D.2", "P_PZ", "Hilliard D.2 · PZ partial"),
]
LOADING = "alpha_mol_CO2_per_mol_alkalinity"
MOLALITY = "mPZ_mol_per_kg_water"


def draw_pressure(ax, cases):
    for offset, (model, (_, color, _, marker)) in zip(
        (-0.23, -0.07, 0.09), STYLES.items(), strict=True
    ):
        for y, (source, quantity, _) in enumerate(CAMPAIGNS):
            score = cases[model]["campaigns"][source][quantity]
            ax.plot(score["aard_pct"], y + offset, marker=marker, color=color, ms=5)
            if score["solver_unavailable"]:
                ax.annotate(
                    f"{score['scored']}/{score['rows'] - score['source_excluded']}",
                    (score["aard_pct"], y + offset),
                    xytext=(5, -3),
                    textcoords="offset points",
                    fontsize=7,
                    color=color,
                )
    for y, (source, quantity, _) in enumerate(CAMPAIGNS):
        yi = cases["round4"]["campaigns"][source][quantity]["yi_2024"]
        if yi and yi["aard_pct"] is not None:
            ax.plot(yi["aard_pct"], y + 0.25, marker="x", color="#6D3C81", ms=6)
        if y % 2 == 0:
            ax.axhspan(y - 0.48, y + 0.48, color="#f2f4f6", zorder=-1)
    ax.set_yticks(range(len(CAMPAIGNS)), [label for _, _, label in CAMPAIGNS])
    ax.set_ylim(len(CAMPAIGNS) - 0.5, -0.5)
    ax.set_xlim(left=0)
    ax.set_xlabel("Mean absolute relative pressure error (%)")
    ax.set_title("(a)  Single-amine VLE", loc="left", fontweight="bold")
    ax.grid(axis="x", alpha=0.22)
    ax.tick_params(axis="y", length=0)


def draw_loaded(ax, m, comparison, observations):
    # Display the declared hexahydrate through the sampled lean boundary.
    for model, (_, color, dash, _) in STYLES.items():
        series = [
            r
            for r in comparison[model]
            if int(r[MOLALITY]) == m
            and r["solid"] == fosbol.HEX
            and float(r[LOADING]) <= 0.34
        ]
        ax.plot(
            [float(r[LOADING]) for r in series],
            [float(r["T_K"]) - 273.15 if r["T_K"] else math.nan for r in series],
            color=color,
            linestyle=dash,
            linewidth=1.75,
        )
    for branch, marker, face in (
        ("lean_hexahydrate", "o", "black"),
        ("rich_liquid_limit", "^", "white"),
    ):
        points = [
            r for r in observations if int(r[MOLALITY]) == m and r["branch"] == branch
        ]
        ax.plot(
            [float(r[LOADING]) for r in points],
            [float(r["T_C"]) for r in points],
            color="black",
            marker=marker,
            markerfacecolor=face,
            markersize=4.8,
            linestyle="none",
        )
    ax.set_title(
        f"({'b' if m == 8 else 'c'})  {m} mol PZ/kg water",
        loc="left",
        fontweight="bold",
    )
    ax.set_xlim(-0.01, 0.48)
    ax.set_ylim(-3, 47)
    ax.set_ylabel("Temperature (°C)")
    ax.xaxis.set_major_locator(MultipleLocator(0.10))
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.grid(alpha=0.2)


def plot(output, data):
    pressure = stage0.read(data / "packet_pz_round4.json")["pressure"]
    comparison = {
        model: rows_at(data / f"freeman_curves_{model}.csv") for model in STYLES
    }
    observations = rows_at(data / "freeman_points_round4.csv")
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.axisbelow": True,
            "savefig.facecolor": "white",
        }
    )
    fig = plt.figure(figsize=(11.2, 6.5))
    grid = fig.add_gridspec(
        2,
        2,
        width_ratios=(1.10, 1),
        left=0.205,
        right=0.975,
        top=0.93,
        bottom=0.235,
        wspace=0.34,
        hspace=0.34,
    )
    draw_pressure(fig.add_subplot(grid[:, 0]), pressure)
    top = fig.add_subplot(grid[0, 1])
    bottom = fig.add_subplot(grid[1, 1], sharex=top)
    draw_loaded(top, 8, comparison, observations)
    draw_loaded(bottom, 10, comparison, observations)
    top.tick_params(labelbottom=False)
    bottom.set_xlabel("CO₂ loading (mol/mol alkalinity)")
    model_keys = [
        Line2D(
            [],
            [],
            color=color,
            linestyle=dash,
            marker=marker,
            markersize=4.5,
            label=label,
        )
        for label, color, dash, marker in STYLES.values()
    ]
    source_keys = [
        Line2D(
            [],
            [],
            color="#6D3C81",
            marker="x",
            ls="none",
            label="Yi Table 3 (correlation)",
        ),
        Line2D(
            [],
            [],
            color="black",
            marker="o",
            ls="none",
            ms=4.8,
            label="Freeman lean transition",
        ),
        Line2D(
            [],
            [],
            color="black",
            marker="^",
            markerfacecolor="white",
            ls="none",
            ms=4.8,
            label="Freeman rich liquid limit",
        ),
    ]
    fig.legend(
        model_keys + source_keys,
        [key.get_label() for key in model_keys + source_keys],
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.080),
        frameon=False,
    )
    fig.text(
        0.5,
        0.047,
        "¹ Derived CO₂ partial pressure.   ² Precipitate row excluded. Round 4 and anchor inherit Kamps-stock stability cuts.",
        ha="center",
        fontsize=8.5,
        color="#333333",
    )
    fig.text(
        0.5,
        0.022,
        "A12 and anchor use the A12 solid laws. The rich-side monohydrate law is undeclared.",
        ha="center",
        fontsize=8.5,
        color="#333333",
    )
    fig.savefig(output, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    plot(args.output, args.data)

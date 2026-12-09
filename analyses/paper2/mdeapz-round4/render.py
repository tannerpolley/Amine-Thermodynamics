"""Render the closeout figure from retained pressure, TPD and duty values."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter, ScalarFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
ARMS = {"M0": ("#0072B2", "o"), "M1": ("#D55E00", "^"),
        "M2": ("#009E73", "s"), "M2-reduced": ("#AD6393", "x")}


def parity(ax, rows, packet, name):
    groups = [r for r in rows if r["campaign"] == name and r["observed_kPa"]]
    points = [r for r in groups if r["status"] == "available"]
    values = [float(r[k]) for r in points for k in ("observed_kPa", "predicted_kPa")]
    lo, hi = min(values) / 1.3, max(values) * 1.3
    ax.plot([lo, hi], [lo, hi], ":", color="#48535D", lw=1.3)
    for arm, (color, marker) in ARMS.items():
        group = [r for r in points if r["arm"] == arm]
        score = packet["vle_metrics"][arm][name]
        ax.scatter([float(r["observed_kPa"]) for r in group],
                   [float(r["predicted_kPa"]) for r in group],
                   color=color, marker=marker, s=15, alpha=0.72, linewidths=0.7,
                   label=f'{arm}   {score["AARD_percent"]:.1f}%')
    n = packet["cohort_sizes"][name]["measured"]
    label = {"Kamps": "total pressure", "Bishnoi": "CO₂ partial pressure",
             "Derks": "held-out CO₂ partial pressure"}[name]
    ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
           xlabel="Measured pressure (kPa)", ylabel="Calculated pressure (kPa)",
           title=f"{name} · {n} rows\n{label}")
    if name == "Kamps":
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_ticks([200, 500, 1000, 2000, 5000])
            axis.set_major_formatter(ScalarFormatter())
            axis.set_minor_formatter(NullFormatter())
    ax.legend(loc="upper left", fontsize=8, title="Round 4 arm · AARD", title_fontsize=8)
    if len(points) != len(groups):
        ax.text(0.98, 0.04, f"{len(groups) - len(points)} unavailable",
                transform=ax.transAxes, ha="right", color="#6F273F", fontsize=8)


def stability(ax, rows, arm, factor, norm):
    group = [r for r in rows if r["arm"] == arm and float(r["pressure_factor"]) == factor]
    available = [r for r in group if r["available"] == "True"]
    clear = [r for r in available if r["n_descents"] == "0"]
    dense = [r for r in group if int(r["dense_descents"])]
    gas = [r for r in group if int(r["gas_descents"])]
    missing = [r for r in group if r["available"] != "True"]

    def xy(block):
        return [[float(r["alpha"]) for r in block], [float(r["T_K"]) - 273.15 for r in block]]

    ax.scatter(*xy(clear), facecolors="none", edgecolors="#778896", s=13, linewidths=.7)
    ax.scatter(*xy(gas), color="#235AA2", s=25, marker="^", zorder=3)
    layer = ax.scatter(*xy(dense), c=[-float(r["min_dense_over_RT"]) for r in dense],
                       cmap="magma_r", norm=norm, s=30, marker="s", zorder=4)
    ax.scatter(*xy(missing), facecolors="none", color="#A32B62", s=46, linewidths=.85, marker="D", zorder=5)
    ax.set(xlim=(.02, .83), ylim=(34, 136), yticks=[40, 65.7, 91.4, 117.1, 130],
           xticks=[.05, .2, .4, .6, .8], title=f"{arm} · {factor:g}× bubble pressure",
           xlabel="CO₂ loading (mol/mol amine)", ylabel="Temperature (°C)")
    ax.set_yticks([40, 65.7, 91.4, 117.1, 130], ["40", "65.7", "91.4", "117.1", "130"])
    return layer


def duty_plot(ax, packet):
    columns = [("Q_des_GJ_t", "#0072B2", "Desorption"),
               ("Q_sens_GJ_t", "#D55E00", "Sensible"),
               ("Q_vap_GJ_t", "#009E73", "Water vaporization")]
    for arm, shift in (("M0", -.17), ("M2", .17)):
        current = [r for r in packet["stripper_duties"] if r["case"] == arm]
        old = [r for r in packet["a12_issue_466"]["stripper_duties"] if r["case"] == arm]
        x = np.arange(3) + shift
        level = np.zeros(3)
        for key, color, label in columns:
            heights = [r.get(key, 0) for r in current]
            ax.bar(x, heights, bottom=level, width=.31, color=color,
                   hatch="//" if arm == "M0" else None, edgecolor="white",
                   label=label if arm == "M2" else None)
            level += heights
        ax.plot(x, [r["Q_total_GJ_t"] for r in old], linestyle="none",
                marker="D", mec="#293844", mfc="white", ms=5, zorder=5,
                label="A12 total" if arm == "M2" else None)
        for coord, height, row in zip(x, level, current, strict=True):
            ax.text(coord, .055, arm, ha="center", color="white", fontweight="bold", fontsize=8)
            if row["stripper_status"] != "available":
                ax.text(coord, height + .05, "partial", ha="center", fontsize=8)
    ax.set(xticks=range(3), xticklabels=["110", "120", "130"], xlabel="Stripper temperature (°C)",
           ylabel="Screening duty (GJ/t CO₂)", title="45/5 blend · cyclic duty")
    ax.set_ylim(bottom=0, top=1.12 * ax.get_ylim()[1])
    ax.legend(loc="upper right", fontsize=8, framealpha=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    packet = json.loads((HERE / "packet_mdeapz_round4.json").read_text())
    with (HERE / "pressure_predictions.csv").open(newline="") as stream:
        pressure = list(csv.DictReader(stream))
    with gzip.open(HERE / "tpd_parents.csv.gz", "rt", newline="") as stream:
        grid = [r for r in csv.DictReader(stream) if r["cohort"] == "grid"]
    depth = [-float(r["min_dense_over_RT"]) for r in grid if r["min_dense_over_RT"]]
    norm = Normalize(0, max(depth, default=1.0))

    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "font.size": 10})
    fig = plt.figure(figsize=(14, 11), layout="constrained")
    layout = fig.add_gridspec(4, 3, height_ratios=(1.26, 1, 1, .16))
    fig.suptitle("MDEA + PZ on the Stage 1 round-4 foundation", fontsize=17, fontweight="bold")
    for i, name in enumerate(("Kamps", "Bishnoi", "Derks")):
        parity(fig.add_subplot(layout[0, i]), pressure, packet, name)
    maps = []
    for i, arm in enumerate(("M0", "M2"), start=1):
        for j, factor in enumerate((1.05, 3.0)):
            ax = fig.add_subplot(layout[i, j])
            layer = stability(ax, grid, arm, factor, norm)
            maps.append(ax)
    if depth:
        fig.colorbar(layer, ax=maps, shrink=.84, label="Dense descent depth (−TPD/RT)")
    duty_plot(fig.add_subplot(layout[1:3, 2]), packet)
    legend = fig.add_subplot(layout[3, :2])
    legend.axis("off")
    legend.legend(handles=[
        Line2D([], [], c="#778896", marker="o", mfc="none", ls="none", label="No resolved descent"),
        Line2D([], [], c="#235AA2", marker="^", ls="none", label="Low-density descent"),
        Line2D([], [], c="#A32B62", marker="D", mfc="none", ls="none", label="Incomplete or unresolved"),
    ], loc="center", ncol=3, frameon=False, fontsize=9)
    fig.savefig(args.output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()

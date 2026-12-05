"""Render the retained pressure, phase stability and duty evidence."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
COLORS = {
    "M0": "#6c7884",
    "#461": "#ad6336",
    "M1": "#5d60a9",
    "M2": "#007e78",
    "M3": "#a23d64",
    "Derks electrolyte EOS": "#252b31",
}
MARKERS = {"M0": "x", "#461": "+", "M1": "^", "M2": "o", "M3": "D"}
LABELS = dict(
    MDEA="MDEA",
    MDEAH="MDEAH⁺",
    PZ="PZ",
    HPZCOO="HPZCOO",
    PZCOO="PZCOO⁻",
    PZDC="PZ(COO)₂²⁻",
    PZH="PZH⁺",
    PZH2="PZH₂²⁺",
    HCO3="HCO₃⁻",
)
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "axes.titleweight": "bold",
    }
)


def read(name):
    with (HERE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"{name}.{ext}", dpi=240)
    plt.close(fig)


def sensitivity(ax, summary):
    rows = read("sensitivity.csv")
    lookup = {(r["arm"], r["pair"]): r for r in rows}
    ranked = summary["directions"]["M2"]["order"]
    controls = [r["pair"] for r in rows if r["arm"] == "M2" and r["pair"] not in ranked]
    order = ranked + controls
    for arm, offset in (("M1", -0.17), ("M2", 0.17)):
        coordinates = [
            (i + offset, float(lookup[arm, pair]["rms_dlnp"]))
            for i, pair in enumerate(order)
            if lookup[arm, pair]["rms_dlnp"]
        ]
        y, x = zip(*coordinates, strict=True)
        ax.barh(y, x, height=0.31, color=COLORS[arm], label=arm + " screen")
    labels = [f"{i + 1}. " if p in ranked else "" for i, p in enumerate(order)]
    ax.set_yticks(
        range(len(order)),
        [
            prefix + "–".join(LABELS[k] for k in p.split("-"))
            for prefix, p in zip(labels, order, strict=True)
        ],
    )
    ax.set_xscale("log")
    ax.invert_yaxis()
    for i, p in enumerate(order):
        if lookup["M2", p]["status"] == "excluded by Engine":
            ax.text(
                0.01,
                i,
                "excluded by Engine",
                va="center",
                fontsize=7,
                transform=ax.get_yaxis_transform(),
                color="#555555",
            )
    ax.axhline(len(ranked) - 0.5, color=".8", linewidth=0.8)
    ax.set(
        xlabel=r"RMS sensitivity $|\partial\ln p/\partial k_{ij}|$",
        title="Pressure sensitivity in joint-fit QR order",
    )
    ax.legend(loc="lower right", frameon=False)


def parity(ax, title, campaign, rows, arms):
    available = [
        r
        for r in rows
        if r["campaign"] == campaign
        and r["observed_kPa"]
        and r["status"] == "available"
        and r["predicted_kPa"]
    ]
    all_values = [
        float(r[k]) for r in available for k in ("observed_kPa", "predicted_kPa")
    ]
    lo, hi = min(all_values) / 1.25, max(all_values) * 1.25
    ax.plot([lo, hi], [lo, hi], color=".42", linewidth=0.8, zorder=0)
    for a in arms:
        part = [r for r in available if r["arm"] == a]
        ax.scatter(
            [float(r["observed_kPa"]) for r in part],
            [float(r["predicted_kPa"]) for r in part],
            s=16,
            marker=MARKERS[a],
            facecolors="none" if a in ("M1", "M2", "M3") else COLORS[a],
            edgecolors=COLORS[a] if a in ("M1", "M2", "M3") else None,
            linewidths=0.75,
            alpha=0.8,
            label=a,
        )
    ax.set(
        xscale="log",
        yscale="log",
        xlim=(lo, hi),
        ylim=(lo, hi),
        xlabel="Measured pressure (kPa)",
        ylabel="Calculated pressure (kPa)",
        title=title,
    )
    if campaign == "Kamps":
        ticks = [200, 500, 1000, 2000, 5000]
        tick_labels = [f"{value:,}" for value in ticks]
        ax.set_xticks(ticks, tick_labels)
        ax.set_yticks(ticks, tick_labels)
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(which="major", color=".9", linewidth=0.65)
    ax.set_box_aspect(0.82)


def first(summary):
    arms = list(summary["parameters"])
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 8.3), layout="constrained")
    sensitivity(axes[0, 0], summary)
    rows = read("pressure_predictions.csv")
    for ax, (campaign, title) in zip(
        axes.flat[1:],
        (
            ("Kamps", "Kamps · 10 total pressures"),
            ("Bishnoi", "Bishnoi · 13 CO₂ partial pressures"),
            ("Derks", "Derks holdout · 84 CO₂ partial pressures"),
        ),
        strict=True,
    ):
        parity(ax, title, campaign, rows, arms)
    axes[0, 1].legend(loc="upper left", ncols=2, frameon=False, fontsize=8)
    save(fig, "fig1_mdeapz_sensitivity_and_parity")


def benchmark(ax, arms):
    rows = read("benchmark.csv")
    groups = [
        "Kamps",
        "Bishnoi",
        "Derks",
        "Derks 4/0.6",
        "Derks 2.8/0.7",
        "Derks 0.5/1.5",
    ]
    labels = [
        "Kamps\n10",
        "Bishnoi\n13",
        "Derks pooled\n84",
        "Derks 4.0/0.6\n20",
        "Derks 2.8/0.7\n36",
        "Derks 0.5/1.5\n28",
    ]
    positions = np.arange(len(groups))
    plotted = arms + ["Derks electrolyte EOS"]
    width = 0.80 / len(plotted)
    for i, arm in enumerate(plotted):
        x = positions + width * (i - (len(plotted) - 1) / 2)
        for g, t in enumerate(groups):
            match = [r for r in rows if r["model"] == arm and r["cohort"] == t]
            if match:
                (row,) = match
                fill = COLORS[arm]
                ax.bar(
                    x[g],
                    float(row["value_percent"]),
                    width * 0.92,
                    edgecolor=fill,
                    color="white" if row["role"] == "fit" else fill,
                    hatch="////" if row["role"] == "fit" else None,
                    linewidth=0.8,
                    zorder=3,
                )
    (pitzer,) = [r for r in rows if r["model"] == "Kamps Pitzer"]
    ax.scatter(
        positions[0],
        float(pitzer["value_percent"]),
        marker="D",
        color="#76502b",
        s=20,
        zorder=4,
    )
    handles = [
        Patch(facecolor=COLORS[a], label=a if a in arms else "Derks e-EOS")
        for a in plotted
    ]
    handles.extend(
        [
            Patch(edgecolor=".25", facecolor="white", hatch="////", label="Fit"),
            plt.Line2D(
                [],
                [],
                marker="D",
                linestyle="none",
                color="#76502b",
                label="Kamps Pitzer (reported ≈35%)",
            ),
        ]
    )
    ax.legend(handles=handles, ncols=4, frameon=False, loc="upper left")
    ax.set_xticks(positions, labels)
    ax.set(
        ylabel="Pressure deviation (%)",
        title="Pressure error by campaign and Derks composition (mol/L MDEA/PZ)",
    )
    ax.margins(y=0.29)
    ax.grid(axis="y", color=".9", linewidth=0.7)


def stability(ax, arms):
    rows = read("stability.csv")
    lookup = {(r["arm"], float(r["T_K"]), float(r["alpha"])): r for r in rows}
    temps = (313.15, 353.15, 393.15, 403.15)
    loadings = (0.05, 0.15, 0.35, 0.50)

    def status(row):
        if int(row["dense_descents"] or 0) + int(row["gas_descents"] or 0):
            return 2
        return (
            0
            if row["completed"] == "True" and int(row["unresolved_trials"]) == 0
            else 1
        )

    grid = np.array(
        [
            [status(lookup[a, t, alpha]) for t in temps for alpha in loadings]
            for a in arms
        ]
    )
    colors = ["#cde6df", "#dedee4", "#df8c66"]
    ax.pcolormesh(
        np.arange(grid.shape[1] + 1) - 0.5,
        np.arange(grid.shape[0] + 1) - 0.5,
        grid,
        cmap=ListedColormap(colors),
        norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3),
        edgecolors="white",
        linewidth=0.25,
    )
    ax.invert_yaxis()
    y, x = np.where(grid != 0)
    for j, i in zip(y, x, strict=True):
        r = lookup[arms[j], temps[i // 4], loadings[i % 4]]
        label = f"{float(r['min_tpd_over_RT']):.3f}" if grid[j, i] == 2 else "?"
        ax.text(i, j, label, ha="center", va="center", fontsize=5.8)
    for x in (3.5, 7.5, 11.5):
        ax.axvline(x, color="white", linewidth=2)
    ax.set_xticks([1.5, 5.5, 9.5, 13.5], ["40", "80", "120", "130"])
    ax.set_yticks(range(len(arms)), arms)
    ax.set(
        xlabel="Temperature (°C) · α within each group 0.05 / 0.15 / 0.35 / 0.50",
        title="Compressed-fluid stability · minimum TPD/RT at descents",
    )
    ax.legend(
        handles=[
            Patch(facecolor=c, label=label)
            for c, label in zip(
                colors, ("No descent found", "Unresolved", "Descent"), strict=True
            )
        ],
        frameon=False,
        ncols=3,
        loc="upper left",
        bbox_to_anchor=(0, -0.19),
        fontsize=7.5,
    )


def duty(ax, summary):
    rows = read("stripper_duty.csv")
    arms = ("M0", summary["best_calibration_arm"])
    total = [float(r["Q_total_GJ_t"]) for r in rows if r["Q_total_GJ_t"]]
    for j, arm in enumerate(arms):
        part = [r for r in rows if r["case"] == arm]
        for i, row in enumerate(part):
            x = i + 0.32 * (j - 0.5)
            values = [
                float(row[k]) if row.get(k) else 0.0
                for k in ("Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
            ]
            for k, (value, color) in enumerate(
                zip(values, ("#277d7d", "#7dafad", "#bed5d5"), strict=True)
            ):
                ax.bar(
                    x,
                    value,
                    0.28,
                    bottom=sum(values[:k]),
                    color=color,
                    hatch="///" if j == 0 else None,
                    edgecolor="white",
                )
            swing = row.get("capacity_mol_per_kg_unloaded")
            if swing:
                ax.text(
                    x,
                    sum(values) + 0.06,
                    f"{float(swing):.2f}",
                    ha="center",
                    fontsize=7,
                )
    anchor = [
        r
        for r in read("../epcsaft-high-t-caloric-reaction-unlock/stripper_duty.csv")
        if r["case"] == "MDEA+PZ"
    ]
    ax.scatter(
        range(3),
        [float(r["Q_total_GJ_t"]) for r in anchor],
        marker="_",
        s=105,
        color="#51372f",
        zorder=4,
    )
    ax.set_xticks(range(3), ["110", "120", "130"])
    ax.set(
        xlabel="Stripper temperature (°C)",
        ylabel="Cyclic duty (GJ/t CO₂)",
        ylim=(0, max(total) * 1.47),
        title="45 wt% MDEA + 5 wt% PZ · duty and swing",
    )
    ax.text(
        0.02,
        0.97,
        f"Hatched {arms[0]} · solid {arms[1]} · marks #464\nLabels give swing (mol/kg unloaded)",
        transform=ax.transAxes,
        va="top",
        fontsize=7.2,
    )
    ax.legend(
        handles=[
            Patch(facecolor=c, label=label)
            for c, label in zip(
                ("#277d7d", "#7dafad", "#bed5d5"),
                ("Desorption", "Steam", "Sensible"),
                strict=True,
            )
        ],
        frameon=False,
        ncols=3,
        fontsize=7.2,
        loc="upper left",
        bbox_to_anchor=(0, 0.84),
    )


def second(summary):
    fig = plt.figure(figsize=(12, 7.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.03, 1.0], width_ratios=[1.34, 1])
    arms = list(summary["parameters"])
    benchmark(fig.add_subplot(grid[0, :]), arms)
    stability(fig.add_subplot(grid[1, 0]), arms)
    duty(fig.add_subplot(grid[1, 1]), summary)
    save(fig, "fig2_mdeapz_benchmark_and_duty")


if __name__ == "__main__":
    summary = json.loads((HERE / "summary.json").read_text())
    first(summary)
    second(summary)

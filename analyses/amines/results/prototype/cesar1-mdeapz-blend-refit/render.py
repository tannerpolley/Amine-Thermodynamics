"""Render retained CESAR1 response and independent comparisons."""

import csv
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
SRC = OUT.parent / "cesar1-epcsaft-vs-enrtl"
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)


def read(d, name):
    with (d / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def finish(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)


plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)
summary = json.loads((OUT / "summary.json").read_text())
arms = list(summary)
colors = ["#81868c", "#5268a0", "#db752a", "#08786b"]
styles = [":", "--", "-.", "-"]
labels = {
    "A": "AMP",
    "P": "PZ",
    "AH": "AMPH⁺",
    "PH": "PZH⁺",
    "AC": "AMPCOO⁻",
    "PC": "PZCOO⁻",
    "PDC": "PZ(COO)₂²⁻",
    "HPC": "HPZCOO",
}
fig, axs = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
ax = axs.flat[0]
s = sorted(
    (r for r in read(OUT, "sensitivity") if r["max_decades_full"]),
    key=lambda r: float(r["max_decades_full"]),
)
ax.barh(
    ["–".join(labels[t] for t in r["parameter"].split("-")) for r in s],
    [float(r["max_decades_full"]) for r in s],
    color="#46778a",
)
ax.set(
    xlabel="Largest |log₁₀(p / p₀)| across 43 points", title="One pair at k = −1 or +1"
)
for ax, tc in zip(axs.flat[1:], (40, 60, 80, 100, 120)):
    for arm, c, ls in zip(arms, colors, styles):
        rr = [
            r
            for r in read(SRC if arm in ("C0", "C2") else OUT, arm + "_grid")
            if float(r["T_C"]) == tc
        ]
        ax.plot(
            [float(r["alpha"]) for r in rr],
            [float(r["pCO2_kPa"]) for r in rr],
            ls,
            color=c,
        )
    for src, m, t, p in [
        ("hartono2021", "o", "T_K", "value"),
        ("bruder2011", "x", "T_C", "pCO2_kPa"),
        ("morlando2025_vle_heat", "^", "T_K", "pressure_difference_kPa"),
    ]:
        rr = [
            r
            for r in read(SRC, src)
            if round(float(r[t]) - (273.15 if t == "T_K" else 0)) == tc
            and (src != "hartono2021" or r["table"] == "5")
            and (src != "morlando2025_vle_heat" or r["table"] == "4")
            and r[p] not in ("∗", "-", "")
        ]
        ax.scatter(
            [float(r["alpha"]) for r in rr],
            [float(r[p]) for r in rr],
            s=17,
            marker=m,
            color="#282828" if m == "x" else "none",
            edgecolors="#282828",
            linewidths=0.85,
        )
    ax.set(
        xlim=(0, 0.85),
        ylim=(0.0003, 5000),
        yscale="log",
        title=f"{tc} °C",
        xlabel="Loading (mol CO₂/mol amines)",
        ylabel="CO₂ partial pressure (kPa)",
    )
    ax.grid(axis="y", alpha=0.18)
fig.legend(
    handles=[
        Line2D([], [], ls=ls, color=c, label=a)
        for a, ls, c in zip(arms, styles, colors)
    ]
    + [
        Line2D([], [], ls="", marker=m, mfc="none", color="black", label=l)
        for l, m in [
            ("Hartono", "o"),
            ("Brúder", "x"),
            ("Morlando proxy (ΔP = loaded − unloaded total P)", "^"),
        ]
    ],
    loc="outside upper center",
    ncol=7,
)
finish(fig, "fig1_cesar1_sensitivity_and_isotherms")

fig, axs = plt.subplots(2, 4, figsize=(13, 6.2), layout="constrained")
panels = [
    ("Hartono_CO2", "Hartono partial P\n43 · C3/C4 fit"),
    ("Bruder_CO2", "Brúder partial P\n49 · C3/C4 holdout"),
    ("Tong_P", "Tong total P\n99 · C3/C4 holdout"),
    ("Morlando_P_supported", "Morlando total P\n236 C3/C4 holdout · 274 e-NRTL fit"),
    ("Hartono_all_P", "Hartono total P\n276 · outside objective"),
    ("Hartono_CESAR_heat", "Hartono heat\n44 · outside objective"),
    ("Morlando_heat", "Morlando heat\n128 C3/C4 holdout · 129 e-NRTL fit"),
    ("sle", "Fosbøl solid onset\n24 · affinity fitted"),
]
en = read(SRC, "enrtl")
for ax, (k, title) in zip(axs.flat, panels):
    ax.set_title(title, fontsize=10)
    r = [
        (
            a,
            (
                summary[a]["SLE_first_solid_MAE_K"]
                if k == "sle"
                else summary[a]["aard_percent"][k]
            ),
            c,
        )
        for a, c in zip(arms, colors)
    ]
    r += [
        (
            e["model"].split()[0]
            + (" fit" if e["role"] == "regressed" else " prediction"),
            float(e["AARD_percent"]),
            "#70716d",
        )
        for e in en
        if e["dataset"] == k
    ]
    for i, (lab, v, c) in enumerate(r):
        ax.barh(i, v, color=c, height=0.53)
        ax.text(
            v + max(x[1] for x in r) * 0.015, i, f"{v:.1f}", va="center", fontsize=8
        )
    ax.set_yticks(range(len(r)), [x[0] for x in r])
    ax.invert_yaxis()
    ax.set_xlim(0, max(x[1] for x in r) * 1.24)
    ax.set_xlabel("MAE (K)" if k == "sle" else "AARD (%)")
fig.supxlabel(
    "Gray bars show published e-NRTL results. Hartono’s Brúder and Tong selections are unspecified. Yi’s predicted heat score is approximate.",
    fontsize=9,
)
finish(fig, "fig2_cesar1_tweak_vs_enrtl")

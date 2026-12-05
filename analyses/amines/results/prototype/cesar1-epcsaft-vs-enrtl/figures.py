"""Render retained predictions and observations."""

import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from fit_blend import read
from model import HERE

colors = ["#255276", "#c7621e", "#108271"]
styles = ["-", "--", ":"]
arms = ["C0", "C1", "C2"]
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "pdf.fonttype": 42,
    }
)


def finish(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "figures" / f"{name}.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)


def arr(r, key):
    return np.array([float(i[key]) for i in r])


def armlegend():
    return [
        Line2D([], [], color=c, ls=ls, label=a)
        for a, c, ls in zip(arms, colors, styles)
    ]


def isotherms():
    fig, axes = plt.subplots(
        2, 3, figsize=(9, 5.6), sharex=True, sharey=True, layout="constrained"
    )
    for ax, tc in zip(axes.flat, [40, 60, 80, 100, 120, 130]):
        for arm, c, ls in zip(arms, colors, styles):
            rows = [r for r in read(arm + "_grid.csv") if float(r["T_C"]) == tc]
            ax.plot(arr(rows, "alpha"), arr(rows, "pCO2_kPa"), ls, color=c, lw=1.9)
        for source, marker in [("hartono2021", "o"), ("bruder2011", "x")]:
            rows = [
                r
                for r in read(source + ".csv")
                if (
                    int(r["T_K"]) == tc + 273 and r["table"] == "5"
                    if source == "hartono2021"
                    else int(r["T_C"]) == tc
                )
            ]
            ax.scatter(
                arr(rows, "alpha"),
                arr(rows, "value" if source == "hartono2021" else "pCO2_kPa"),
                s=16,
                marker=marker,
                color="#292929",
                linewidth=0.8,
            )
        mor = [
            r
            for r in read("morlando2025_vle_heat.csv")
            if r["table"] == "4"
            and float(r["T_K"]) == tc + 273.15
            and r["pressure_difference_kPa"] not in ("∗", "-")
        ]
        ax.scatter(
            arr(mor, "alpha"),
            arr(mor, "pressure_difference_kPa"),
            s=17,
            facecolor="none",
            edgecolor="#575657",
            marker="^",
            linewidth=0.8,
        )
        ax.set(title=f"{tc} °C", yscale="log", xlim=(0, 0.85), ylim=(0.0004, 4000))
        ax.grid(axis="y", alpha=0.2)
    fig.supxlabel("CO₂ loading (mol per mol AMP + PZ)", fontsize=10)
    fig.supylabel("CO₂ partial pressure (kPa)", fontsize=10)
    fig.legend(
        handles=armlegend()
        + [
            Line2D([], [], color="k", ls="", marker=m, label=s, ms=4)
            for s, m in [("Hartono", "o"), ("Brúder", "x"), ("Morlando (ΔP)", "^")]
        ],
        loc="outside upper center",
        ncol=6,
    )
    finish(fig, "fig1_cesar1_isotherms_epcsaft_vs_data")


def benchmark():
    fig, axs = plt.subplots(1, 4, figsize=(11.8, 4.0), layout="constrained")
    s = json.loads((HERE / "summary.json").read_text())
    for ax, (key, title) in zip(
        axs,
        [
            ("Hartono_CO2", "CO₂ partial pressure\n43 CESAR1 measurements"),
            ("Hartono_all_P", "Total pressure\n276 multiblend measurements"),
            ("Hartono_CESAR_heat", "Heat of absorption\n44 CESAR1 points · Yi count unstated"),
            ("Morlando_heat", "Heat of absorption\n128 printed / 129 reported"),
        ],
    ):
        ax.set_title(title, fontsize=10)
        rows = [
            (
                arm,
                s[arm]["aard_percent"][key],
                color,
                "mixed" if arm == "C2" and key == "Hartono_CO2" else "pred.",
            )
            for arm, color in zip(arms, colors)
        ]
        for r in read("enrtl.csv"):
            if r["dataset"] == key:
                rows.append(
                    (
                        r["model"],
                        float(r["AARD_percent"]),
                        "#5d546e",
                        "fit" if r["role"] == "regressed" else "pred.",
                    )
                )
        for i, (lab, v, c, role) in enumerate(rows):
            ax.scatter(
                v,
                i,
                c=c,
                s=43,
                marker="D" if role == "fit" else "s" if role == "mixed" else "o",
            )
            ax.annotate(
                f"{v:.1f}",
                (v, i),
                xytext=(5, 0),
                textcoords="offset points",
                va="center",
                fontsize=8,
            )
        ax.set_yticks(range(len(rows)), [r[0] for r in rows])
        ax.set_ylim(5.6, -0.65)
        ax.set_xlim(0, max(r[1] for r in rows) * 1.24)
        ax.grid(axis="x", alpha=0.18)
        ax.set_xlabel("AARD (%)")
    fig.legend(
        handles=[
            Line2D([], [], ls="", marker=m, color="0.35", label=t)
            for m, t in [
                ("o", "Predicted"),
                ("D", "Regressed"),
                ("s", "30 fitted + 13 held out"),
            ]
        ],
        loc="outside lower center",
        ncol=3,
    )
    finish(fig, "fig2_cesar1_vs_enrtl_benchmark")


def liquidus():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.5, 3.9), layout="constrained")
    for arm, c, ls in zip(arms, colors, styles):
        r = read(arm + "_sle.csv")
        un = [i for i in r if i["table"]]
        gr = [i for i in r if i["alpha"]]
        ax.scatter(
            arr(un, "t_C"),
            arr(un, "T_first_K") - 273.15,
            s=18,
            facecolor="none",
            edgecolor=c,
            marker=["o", "s", "^"][arms.index(arm)],
        )
        bx.plot(
            arr(gr, "alpha"),
            arr(gr, "T_first_K") - 273.15,
            color=c,
            ls=ls,
            lw=2,
            label=arm + " · PZ hexahydrate",
        )
    ice = [
        r
        for r in read("C0_solid_branches.csv")
        if int(r["state"]) > 24 and r["solid"] == "ice"
    ]
    bx.plot(
        arr(ice, "alpha"),
        [max(json.loads(r["T_roots_K"])) - 273.15 for r in ice],
        color="#595960",
        ls="-.",
        lw=1.4,
        label="C0 · ice saturation",
    )
    ax.plot([-18, 33], [-18, 33], color=".5", ls=":", lw=1)
    ax.set(
        xlabel="Observed onset (°C)",
        ylabel="Predicted first-solid onset (°C)",
        title="Unloaded blends · Fosbøl Table 3",
    )
    bx.set(
        xlabel="CO₂ loading (mol per mol AMP + PZ)",
        ylabel="Saturation temperature (°C)",
        title="CESAR1 · 1 bar",
    )
    bx.axhline(0, color=".7", lw=0.8)
    for a in (ax, bx):
        a.grid(alpha=0.18)
    bx.legend(frameon=False)
    finish(fig, "fig3_cesar1_sle_boundary")


if __name__ == "__main__":
    isotherms()
    benchmark()
    liquidus()

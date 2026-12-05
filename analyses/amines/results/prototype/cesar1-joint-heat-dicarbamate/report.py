"""Score complete cohorts and plot the retained observations and predictions."""

import csv
import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from replay import OUT, study
import score

SRC, PREV = study.SRC, OUT.parent / "cesar1-mdeapz-blend-refit"
arms = ["C0", "C2", "C3", "C4", "C4-heat", "C5-dicarb"]
colors = ["#737783", "#907548", "#6e6ea8", "#396786", "#138070", "#cc5336"]
styles = [":", "--", "-.", "--", "-", "-."]
figdir = OUT / "figures"
figdir.mkdir(exist_ok=True)


def rows(arm, tag):
    folder = SRC if arm in arms[:2] else PREV if arm in arms[2:4] else OUT
    with (folder / f"{arm}_{tag}.csv").open() as f:
        return list(csv.DictReader(f))


def aard(data, pred, obs):
    return float(np.mean([abs(float(r[pred]) / float(r[obs]) - 1) * 100 for r in data]))


stats = json.loads((PREV / "summary.json").read_text())
for arm in arms[4:]:
    stats[arm] = score.score(arm)
    r = stats[arm]
    roots = rows(arm, "root_checks")
    r["roots"] = dict(
        count=len(roots), max_abs=max(abs(float(i["residual"])) for i in roots)
    )
    ext = rows(arm, "morlando_extended")
    assert len(ext) == 44 and all(i["status"] == "available" for i in ext)
    r["aard_percent"]["Morlando_140_150_all"] = aard(ext, "P_total_kPa", "P_kPa")
    r["counts"]["Morlando_140_150_all"] = len(ext)
    r["duty"] = rows(arm, "duty")
    assert len(r["duty"]) == 3 and all(
        i["stripper_status"] == "available" for i in r["duty"]
    )
    spots = r["stability"]
    assert len(spots) == 12 and all(
        i["completed"] == "True" and i["trials"] == 13 for i in spots
    )
for arm in arms[:4]:
    path = OUT / f"{arm}_morlando_extended.csv"
    if arm == "C2":
        path = OUT.parent / "epcsaft-high-t-caloric-reaction-unlock/morlando_replay.csv"
    with path.open() as f:
        ext = list(csv.DictReader(f))
    assert len(ext) == 44 and all(i["status"] == "available" for i in ext)
    stats[arm]["aard_percent"]["Morlando_140_150_all"] = aard(
        ext, "P_total_kPa", "P_kPa"
    )
for arm in arms:
    for prop, n in (("P_kPa", 197), ("heat", 41)):
        data = [i for i in rows(arm, "other_blends") if i["property"] == prop]
        assert len(data) == n
        stats[arm]["aard_percent"]["Hartono_other_" + prop] = aard(
            data, "predicted", "value"
        )
study.dump("summary.json", stats)
with (SRC / "enrtl.csv").open() as f:
    published = list(csv.DictReader(f))
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)


def finish(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(figdir / f"{name}.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)


fig, axs = plt.subplots(2, 3, figsize=(13, 7.3), layout="constrained")
panels = [
    ("Hartono_CO2", "Hartono partial pressure · 43"),
    ("Bruder_CO2", "Brúder partial pressure · 49"),
    ("Morlando_P_supported", "Morlando total pressure · 236"),
    ("Hartono_CESAR_heat", "Hartono absorption heat · 44"),
    ("Morlando_heat", "Morlando absorption heat · 128"),
    ("SLE", "Fosbøl unloaded SLE · 24"),
]
for ax, (key, title) in zip(axs.flat, panels):
    data = [
        stats[a]["SLE_first_solid_MAE_K"]
        if key == "SLE"
        else stats[a]["aard_percent"][key]
        for a in arms
    ]
    for j, (a, v, c) in enumerate(zip(arms, data, colors)):
        fitted = (
            key == "SLE"
            and j >= 1
            or key == "Hartono_CO2"
            and j >= 2
            or key == "Hartono_CESAR_heat"
            and j >= 4
        )
        ax.scatter(
            j,
            v,
            s=53,
            marker="s" if key == "Hartono_CO2" and j == 1 else "o",
            facecolor=c if fitted or key == "Hartono_CO2" and j == 1 else "white",
            edgecolor=c,
            zorder=3,
        )
    labels = arms.copy()
    matches = [r for r in published if r["dataset"] == key]
    for j, r in enumerate(matches, start=6):
        ax.scatter(
            j,
            float(r["AARD_percent"]),
            marker="D",
            facecolor="black" if r["role"] == "regressed" else "white",
            edgecolor="black",
            s=35,
        )
        labels.append(r["model"].split()[0] + "\n" + (r["points"] or "n?"))
    ax.set_xticks(range(len(labels)), labels, rotation=32, ha="right", fontsize=8)
    ax.set(
        title=title, ylabel="MAE (K)" if key == "SLE" else "AARD (%)", ylim=(0, None)
    )
    ax.grid(axis="y", alpha=0.18)
fig.suptitle(
    "Pressure, heat and first-solid temperature across calibration choices", fontsize=15
)
fig.supxlabel(
    "Filled = fitted   •   Open = outside fit   •   Square = partial calibration   •   Diamonds = published e-NRTL (count below author)",
    fontsize=10,
)
finish(fig, "fig1_cesar1_heat_pressure_pareto")

fig, axs = plt.subplots(2, 6, figsize=(18, 7.6), layout="constrained")
active = [0, 3, 4, 5]
for col, temp in enumerate((40, 60, 80, 100, 120)):
    ax = axs[0, col]
    for j in active:
        arm = arms[j]
        data = [r for r in rows(arm, "grid") if int(r["T_C"]) == temp]
        ax.plot(
            [float(r["alpha"]) for r in data],
            [float(r["pCO2_kPa"]) for r in data],
            styles[j],
            color=colors[j],
            lw=1.6,
        )
    for tag, t, v, marker in (
        ("loaded", "T_K", "value", "o"),
        ("bruder2011", "T_C", "pCO2_kPa", "x"),
        ("morlando", "T_K", "pressure_difference_kPa", "^"),
    ):
        data = [
            r
            for r in rows("C4", tag)
            if round(float(r[t]) - (273.15 if t == "T_K" else 0)) == temp
            and (tag != "loaded" or r["table"] == "5")
            and (tag != "morlando" or r["table"] == "4")
            and r[v] not in ("", "-", "∗")
            and float(r[v]) > 0
        ]
        ax.plot(
            [float(r["alpha"]) for r in data],
            [float(r[v]) for r in data],
            marker,
            ms=4,
            color=".2",
            mfc="none",
            ls="none",
        )
    ax.set(yscale="log", title=f"{temp} °C", xlabel="CO₂ loading")
axs[0, 0].set_ylabel("CO₂ partial pressure (kPa)")
for ax, (tag, temp) in zip(
    axs[1],
    [
        ("loaded", 40),
        ("loaded", 60),
        ("loaded", 80),
        ("morlando", 40),
        ("morlando", 80),
    ],
):
    for j in active:
        arm = arms[j]
        h, p = (
            ("value", "predicted")
            if tag == "loaded"
            else ("minus_dH_kJ_mol_CO2", "pred_heat")
        )
        data = [
            r
            for r in rows(arm, tag)
            if round(float(r["T_K"]) - 273.15) == temp
            and (
                r.get("property") == "minus_dH_kJ_mol_CO2"
                if tag == "loaded"
                else float(r["w_AMP"]) == 0.266 and r[h] not in ("", "-")
            )
        ]
        data.sort(key=lambda i: float(i["alpha"]))
        alpha = [float(r["alpha"]) for r in data]
        ax.plot(alpha, [float(r[p]) for r in data], styles[j], color=colors[j], lw=1.6)
        if j == 0:
            ax.plot(
                alpha, [float(r[h]) for r in data], "o", ms=4, mfc="none", color=".22"
            )
    ax.set(
        title=("Hartono" if tag == "loaded" else "Morlando")
        + " · "
        + str(temp)
        + " °C",
        xlabel="CO₂ loading",
        ylim=(0, None),
    )
axs[1, 0].set_ylabel("−ΔH (kJ/mol CO₂)")
for ax, phase in zip(axs[:, 5], ("PZ·6H2O", "ice")):
    for j in active:
        data = rows(arms[j], "solid_branches")
        alpha, temperatures = [], []
        for state in range(25, 39):
            candidates = [
                (float(r["alpha"]), r["solid"], t)
                for r in data
                if int(r["state"]) == state
                for t in json.loads(r["T_roots_K"])
            ]
            a, first, t = max(candidates, key=lambda point: point[2])
            alpha.append(a)
            temperatures.append(t - 273.15 if first == phase else np.nan)
        ax.plot(
            alpha, temperatures, styles[j], color=colors[j], lw=1.6, marker=".", ms=4
        )
    ax.set(
        title=("Hexahydrate" if phase != "ice" else "Ice") + " first onset",
        xlabel="CO₂ loading",
        ylabel="Temperature (°C)",
    )
fig.legend(
    title="CESAR1 pressure, differential absorption heat and first solid on cooling",
    title_fontsize=16,
    frameon=False,
    handles=[
        Line2D([], [], ls=styles[j], color=colors[j], label=arms[j]) for j in active
    ],
    loc="outside upper center",
    ncol=4,
)
fig.supxlabel(
    "Loading in mol CO₂/mol total amine. Pressure observations: ○ Hartono, × Brúder, △ Morlando ΔP proxy. Heat panels show the CESAR1 composition.",
    fontsize=10,
)
finish(fig, "fig2_cesar1_isotherms_and_heats")

"""Render the flagship manuscript from retained records. Run with python -m analyses.paper2.displays.flagship."""

import json
from unittest.mock import patch

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import LogLocator

from analyses.paper2.displays import generate_displays as paper

ROOT = paper.ROOT
BASE = "analyses/amines/results/"
OUT = ROOT / BASE / "flagship/displays"
NAMES = """mea-pressure-residuals mea-heat-and-salting-out uq-profiles dea-calorics-and-highT
phase-ablations-and-calorics pz-vle-and-four-solids cesar1-transfer-and-sle
mdeapz-transfer-and-sle nonpz-blends-and-tpd-map stripper-duties""".split()
COLORS = [
    paper.BLUE,
    paper.VERMILION,
    paper.PLUM,
    "#007756",
    paper.CHARCOAL,
    paper.AMBER,
    "#9d3765",
    "#488fa8",
    "#766016",
]
ARMS = ["P0", "PAS-prime", "PAS-prime-SO"]
LABELS = ["P0", "PAS′", "PAS′-SO"]
LOAD = "Loading (mol CO₂/mol amine)"
HEAT = "Heat released (kJ/mol CO₂)"
SALTING = "prototype/epcsaft-salting-out-co2-ion/"
REPLAY = "analyses/paper2/mea-salting-out-slopes/results/PAS-prime-SO/replay-PAS-prime-SO.json.gz"


def points(ax, rows, x, y, i, label, scale=1):
    pairs = [
        (float(r[x]) / scale, float(r[y]) / scale)
        for r in rows
        if r.get(y) not in (None, "")
    ]
    xs, ys = zip(*pairs, strict=True)
    ax.plot(
        xs,
        ys,
        ls="none",
        marker="os^DvP<X>"[i],
        ms=4,
        mfc="none",
        color=COLORS[i],
        label=label,
    )


def legend(ax, n=2, **kwargs):
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=n,
        fontsize=7,
        columnspacing=0.9,
        handletextpad=0.3,
        **kwargs,
    )


def parity(ax, unit):
    limits = [
        min(ax.get_xlim()[0], ax.get_ylim()[0]),
        max(ax.get_xlim()[1], ax.get_ylim()[1]),
    ]
    ax.set(xlim=limits, ylim=limits)
    ax.axline((1, 1), (2, 2), color=".45", lw=0.8, zorder=0)
    ax.set(xlabel=f"Observed {unit}", ylabel=f"Calculated {unit}")


def pressure(read):
    fig = plt.figure(figsize=(8.6, 5.7), layout="constrained")
    grid = fig.add_gridspec(2, 6)
    models = [read(SALTING + a + "-pressure.csv") for a in ARMS[:2]] + [
        read(REPLAY)["pressure_rows"]
    ]
    scored = [r for r in models[-1] if r["cohort"] == "All VLE" and r["predicted"]]
    labs = sorted({r["source"] for r in scored})
    # Nominal stock bands include small deviations in measured mass fractions.
    for i, (low, high, band) in enumerate(
        [(0.145, 0.185, "15–18"), (0.29, 0.32, "≈30"), (0.395, 0.455, "40–45")]
    ):
        ax = fig.add_subplot(grid[0, 2 * i : 2 * i + 2])
        rows = [r for r in scored if low <= float(r["wt"]) <= high]
        for lab in sorted({r["source"] for r in rows}):
            k = labs.index(lab)
            points(
                ax,
                [r for r in rows if r["source"] == lab],
                "observed",
                "predicted",
                k,
                lab,
                1000,
            )
        ax.set(xscale="log", yscale="log", title=f"PAS′-SO  ·  {band} wt% MEA")
        parity(ax, "pCO₂ (kPa)")
        legend(ax, 3 if i == 1 else 2)
    for i, cohort in enumerate(["absorber", "stripper"]):
        ax = fig.add_subplot(grid[1, 3 * i : 3 * i + 3])
        ax.axhline(0, color=".5", lw=0.8)
        for k, model in enumerate(models):
            rows = [
                dict(r, error=np.log(float(r["predicted"]) / float(r["observed"])))
                for r in model
                if r["cohort"] == cohort and r["predicted"]
            ]
            points(ax, rows, "alpha", "error", k, LABELS[k])
        ax.set(
            title=["Rich absorber", "Stripper"][i],
            xlabel=LOAD,
            ylabel="ln(p calculated / p observed)",
        )
        legend(ax, 3)
    return fig


def heat(read):
    fig, axes = plt.subplots(2, 3, figsize=(8.8, 6), layout="constrained")
    ledger = read("flagship/evidence/mea-caloric-ledger.csv")
    so = read(REPLAY)
    for ax, lab in zip(
        axes.flat, dict.fromkeys(r["source"] for r in ledger), strict=False
    ):
        rows = [r for r in ledger if r["source"] == lab]
        for i, t in enumerate(sorted({r["T_K"] for r in rows})):
            points(
                ax,
                [r for r in rows if r["T_K"] == t],
                "observed",
                ARMS[-1],
                i,
                f"{float(t):g} K",
            )
        parity(ax, "(kJ/mol CO₂)")
        ax.set_title(lab + "  ·  " + rows[0]["basis"])
        legend(ax, 3)
    for ax, key, title in zip(
        axes[1, 1:],
        ["physical_rows", "fixed_pressure_Henry_rows"],
        ["Wong cell path", "Fixed pressure"],
        strict=True,
    ):
        rows = [r for r in so[key] if r["dataset"] != "N2O"]
        for i, t in enumerate(sorted({r["T_K"] for r in rows})):
            group = sorted([r for r in rows if r["T_K"] == t], key=lambda r: r["alpha"])
            if key == "physical_rows":
                points(ax, group, "alpha", "observed_Hc", i, None)
                points(ax, group, "alpha", "predicted_Hc", i, f"{t:g} K")
                ax.lines[-1].set_mfc(COLORS[i])
            else:
                title = f"Fixed {group[0]['P_Pa'] / 1e6:g} MPa"
                ax.plot(
                    [r["alpha"] for r in group],
                    [r["predicted_Hc"] for r in group],
                    ["-", "--", ":"][i],
                    marker="os^"[i],
                    ms=4,
                    color=COLORS[i],
                    label=f"{t:g} K",
                )
        ax.set(title=title, xlabel=LOAD, ylabel="Hc (Pa m³/mol)")
        legend(ax, 3)
    fig.suptitle(
        "PAS′-SO  ·  Absorption heat and physical CO₂ solubility     |     Wong observations open, model filled",
        fontsize=10,
    )
    return fig


def profiles(read):
    coords = read("flagship/uq/coordinate_summary.json.gz")
    fits = read("flagship/uq/profiles.json.gz")
    fig = plt.figure(figsize=(8.8, 5.8), layout="constrained")
    grid = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.5])
    bootstrap = []
    labels = []
    for k, (owner, title, series) in enumerate(
        [
            ("mea", "MEA P0", {2: "carbamate pair", 10: "HCO₃⁻ pair"}),
            ("amp", "AMP", {5: "carbamate σ", 7: "hydrolysis ΔH"}),
            ("SO", "PAS′-SO", {2: "carbamate pair", 13: "CO₂–carbamate"}),
            ("pz", "PZ Round 4", {2: "PZH⁺–water"}),
        ]
    ):
        ax = fig.add_subplot(grid[k // 2, k % 2])
        for i, (index, label) in enumerate(series.items()):
            c = coords[owner][index]
            lo, hi = c["bounds"]
            pts = [p for p in fits[owner][c["identity"]]["points"] if p["ok"]]
            points(
                ax,
                [dict(p, offset=abs(p["distance"]) / (hi - lo)) for p in pts],
                "offset",
                "twice_delta",
                i,
                label,
            )
        ax.set(
            title=title,
            xlabel="Distance / bound span",
            ylabel="2ΔC",
            yscale="symlog" if owner == "pz" else "linear",
        )
        legend(ax, 1)
        if owner == "pz":
            continue
        bootstrap.append(
            (
                owner,
                title,
                [
                    *series.items(),
                    (0, "carbamate–water" if owner != "amp" else "–water (neutral)"),
                ],
            )
        )
    ranges = fig.add_subplot(grid[:, 2])
    bootstrap.append(
        (
            "dea",
            "DEA †",
            [(0, "DEAH⁺–water"), (1, "carbamate–water"), (3, "hydrolysis ΔH")],
        )
    )
    for k, (owner, title, series) in enumerate(bootstrap):
        for index, label in series:
            c = coords[owner][index]
            lo, hi = c["bounds"]
            boot = c["bootstrap"]
            a, b, m = (np.array([*boot["central68"], boot["median"]]) - lo) / (hi - lo)
            y = len(labels)
            labels.append(title + ("" if label.startswith("–") else "  ") + label)
            ranges.plot([a, b], [y, y], color=COLORS[k], lw=3)
            ranges.plot(m, y, "o", color=COLORS[k], ms=5)
            ranges.plot((c["estimate"] - lo) / (hi - lo), y, "|", color="black", ms=11)
    ranges.set(
        yticks=range(len(labels)),
        yticklabels=labels,
        xlabel="Fraction of allowed interval",
        title="Campaign bootstrap  ·  central 68%",
    )
    ranges.invert_yaxis()
    ranges.tick_params(axis="y", labelsize=7)
    ranges.set_xlabel("Fraction of allowed interval\n● median    | archived estimate")
    fig.supxlabel(
        "† DEA singleton pressure strata retain fixed weights. PZ rises are branch-conditional upper bounds, with no PZ bootstrap.",
        fontsize=8,
    )
    return fig


def dea(read):
    prefix = "flagship/evidence/dea-"
    curves, obs, summary, arc, km = [
        read(prefix + s)
        for s in [
            "carson-curves.csv",
            "carson-observations.csv",
            "carson-summary.json",
            "459-arcis.csv",
            "459-kennard-meisen.csv",
        ]
    ]
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(8, 5.9), layout="constrained")
    handles = []
    for i, w in enumerate(sorted({r["weight_fraction"] for r in curves})):
        seq = [r for r in curves if r["weight_fraction"] == w]
        a.plot(
            [float(r["loading"]) for r in seq],
            [float(r["predicted"]) for r in seq],
            ["-", "--", "-."][i],
            color=["#173354", "#167e79", "#d18a29"][i],
        )
        points(
            a,
            [r for r in obs if r["weight_fraction"] == w],
            "loading",
            "observed",
            i,
            f"{100 * float(w):g} wt%",
        )
        curve, markers = a.lines[-2:]
        markers.set_color(curve.get_color())
        handles.append(
            plt.Line2D(
                [],
                [],
                color=curve.get_color(),
                ls=curve.get_linestyle(),
                marker=markers.get_marker(),
                mfc="none",
                ms=4,
                label=markers.get_label(),
            )
        )
    a.set(
        title=f"Carson  ·  {summary['T_K']} K  ·  {summary['aggregate']['aard']:.2f}% AARD",
        xlabel=LOAD,
        ylabel=HEAT,
    )
    legend(a, 3, handles=handles)
    for i, t in enumerate(sorted({r["T_K"] for r in arc})):
        points(
            b, [r for r in arc if r["T_K"] == t], "observed", "predicted", i, t + " K"
        )
    parity(b, "(kJ/mol CO₂)")
    b.set_title("Arcis  ·  model per mole added")
    legend(b)
    remaining = km
    for i, (field, label) in enumerate(
        [
            ("admitted", "Admitted"),
            ("screened_hot", "Hot screen"),
            ("cool_dilute", "Cool dilute"),
            ("subtraction_flag", "Subtraction only"),
        ]
    ):
        points(
            c,
            [r for r in remaining if r[field] == "True"],
            "observed",
            "predicted",
            i,
            label,
            1e6,
        )
        remaining = [r for r in remaining if r[field] != "True"]
    c.set(title="Kennard–Meisen", xscale="log", yscale="log")
    legend(c, 2)
    rows = [
        r
        for r in read("prototype/dea-stripper-extension/D0-observations.json.gz")[
            "rows"
        ]
        if r["group"] == "Lawson-394K"
    ]
    points(d, rows, "observed", "value", 0, None, 1e6)
    d.set_title(f"Lawson–Garst  ·  {rows[0]['T_K']:.2f} K")
    for ax in [c, d]:
        parity(ax, "pCO₂ (MPa)")
    return fig


def phase(read):
    cells = read("flagship/temperature/cross.json.gz")["cells"]
    counts = {}
    totals = {}
    for model in ["mea", "dea", "mdea"]:
        stage = "grid" if model == "mea" else "declared"
        outcomes = read(f"move/{model}/reported/phase/{stage}-completion.json.gz")[
            "outcomes"
        ]
        if set(outcomes) != {"no descent in the finite search"}:
            raise ValueError(f"Review changed phase outcomes for {model}: {outcomes}")
        counts[model.upper()] = outcomes.get("two liquids", 0)
        totals[model.upper()] = sum(outcomes.values())
    counts["AMP"] = cells["linear-reported"]["counts"].get("two liquids", 0)
    totals["AMP"] = sum(cells["linear-reported"]["counts"].values())
    folder = "move/dea/without-lawson/phase/"
    n = len(read(folder + "declared.json.gz")["classifications"])
    total = n + sum(read(folder + "declared-completion.json.gz")["outcomes"].values())
    counts["DEA-ablated"] = n
    totals["DEA-ablated"] = total
    for law in ("linear", "reciprocal"):
        label = f"AMP-ablated · {law}"
        outcomes = cells[f"{law}-without-hot-pressures"]["counts"]
        counts[label] = outcomes.get("two liquids", 0)
        totals[label] = sum(outcomes.values())
    fig = plt.figure(figsize=(9, 6.3), layout="constrained")
    grid = fig.add_gridspec(2, 3)
    a = fig.add_subplot(grid[0, :])
    a.barh(list(counts), list(counts.values()), color=paper.BLUE)
    for i, (label, v) in enumerate(counts.items()):
        a.annotate(
            f"{v:,}/{totals[label]:,}",
            (v, i),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
        )
    a.set(
        xlim=(0, max(counts.values()) * 1.2),
        title="Two-liquid states / finite searches",
        xlabel="Count in finite search",
    )
    a.invert_yaxis()
    models = read("flagship/temperature/calorics.json.gz")["models"]
    for col, (term, key, title, unit) in enumerate(
        [
            (
                "total",
                "absorption",
                r"Reactive Δ$H_{\mathrm{abs}}$ · first slope",
                "kJ/mol CO₂",
            ),
            ("slope", "cp_eq", r"Δ$c_{p,eq}$ · first slope", "J/(mol feed K)"),
            ("curvature", "cp_eq", r"Δ$c_{p,eq}$ · curvature", "J/(mol feed K)"),
        ]
    ):
        ax = fig.add_subplot(grid[1, col])
        for i, (model, record) in enumerate(models.items()):
            rows = record["rows"]
            ax.plot(
                [r["T_K"] for r in rows],
                [
                    r["toggles"]["all"][term][key]
                    / (1000 if key == "absorption" else 1)
                    for r in rows
                ],
                ls="none",
                marker="os^Dv"[i],
                mfc="none",
                color=COLORS[i],
                label=model.upper().replace("MEA-SO", "PAS′-SO"),
            )
        ax.set(title=title, xlabel="Temperature (K)", ylabel=unit)
        legend(ax, 3)
    fig.supxlabel(
        "DEA-ablated omits Lawson. AMP-ablated omits hot pressures. Caloric terms compare full and frozen water interactions.",
        fontsize=8,
    )
    return fig


def pz(data):
    # Keep the established solid panels and their figure-level legend together.
    fig = paper.build_fig2(None, data)
    fig.set_size_inches(9.4, 8.3)
    for letter, ax in zip("efg", fig.axes, strict=True):
        box = ax.get_position()
        ax.set_position([box.x0, box.y0 * 0.61, box.width, box.height * 0.61])
        ax.set_title(f"({letter})" + ax.get_title(loc="left")[3:], loc="left")
    for annotation in fig.axes[0].texts:
        if annotation.get_text().startswith("P1 "):
            annotation.set_position((-5, 8))
    fig.legends[0].set_bbox_to_anchor((0.5, -0.045), transform=fig.transFigure)
    for i, (lab, quantities) in enumerate(
        [
            ("Ermatchkov 2006", ["P_CO2"]),
            ("Derks 2005", ["P_CO2"]),
            ("Xu & Rochelle 2011", ["P_tot"]),
            ("Hartono 2021", ["P_CO2", "P_tot"]),
        ]
    ):
        ax = fig.add_axes([0.09 + 0.231 * i, 0.65, 0.163, 0.24])
        for j, qty in enumerate(quantities):
            rows = [
                r
                for r in data["pz_vle_round4"]
                if r["dataset"] == lab
                and r["quantity"] == qty
                and r["status"] == "scored"
            ]
            points(
                ax,
                rows,
                "observed_Pa",
                "predicted_Pa",
                i + j,
                "pCO₂" if qty == "P_CO2" else "Total P",
                1000,
            )
        scale = "linear" if quantities == ["P_tot"] else "log"
        ax.set(xscale=scale, yscale=scale, title=f"({chr(97 + i)})  {lab}")
        parity(ax, "(kPa)")
        ax.set_aspect("equal", adjustable="box")
        ax.set_ylabel("Calculated (kPa)" if i == 0 else "")
        if len(quantities) > 1:
            ax.legend(loc="upper left", fontsize=7)
            ax.set_xlabel("Pressure (kPa)")
        else:
            ax.set_xlabel(ax.lines[0].get_label() + " (kPa)")
        if scale == "linear":
            ax.locator_params(nbins=3)
        else:
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(LogLocator(numticks=5))
    fig.suptitle(
        "Round 4 held-out VLE  ·  observed pressure on horizontal axes",
        y=0.97,
        fontsize=10,
    )
    return fig


def cesar1(data):
    packet = data["cesar1_packet"]
    prior = packet["comparisons"]["A12"]["C4-heat"]
    # The frozen builder reads its third series from the C5 slot for both
    # diamonds and connectors. Supply the matched C4 arm only in this view.
    view = {**packet, "comparisons": {"A12": {"C5-dicarb": prior}}}
    fig = paper.build_fig3(None, {**data, "cesar1_packet": view})
    for annotation in fig.axes[2].texts:
        if annotation.get_text().startswith("Candidate"):
            annotation.set_x(0.74)
    return fig


def duties(data):
    selected, extra = paper.collect_unified_duties(data)
    rows = selected + extra
    fig = plt.figure(figsize=(8.4, 6), layout="constrained")
    grid = fig.add_gridspec(len(rows), 2, width_ratios=[1.4, 1])
    ax = fig.add_subplot(grid[:, 0])
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    temps = sorted(rows[0]["duties"])
    for i, (key, label) in enumerate(
        [
            ("Q_des", "Desorption"),
            ("Q_sens", "Sensible"),
            ("Q_vap", "Water vaporization"),
        ]
    ):
        values = np.array([r["duties"][temps[1]][key] for r in rows])
        ax.barh(
            y,
            values,
            left=left,
            color=COLORS[i],
            hatch=["", "///", "..."][i],
            edgecolor="white",
            height=0.72,
            label=label,
        )
        left += values
    ax.set(
        yticks=y,
        yticklabels=[
            r["label"].replace(" Fit A", "-reported")
            + (" †" if r["conditional"] else "")
            for r in rows
        ],
        ylim=(len(rows) - 0.5, -0.5),
        title=f"Equilibrium duty at {temps[1]} °C",
        xlabel="Duty (GJ/t CO₂)",
    )
    ax.axhline(len(selected) - 0.5, color=".35", lw=0.8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, fontsize=7)
    trend = fig.add_subplot(grid[:, 1])
    for i, r in enumerate(rows):
        q = [r["duties"][t]["Q_tot"] for t in temps]
        color = paper.VERMILION if r["conditional"] else paper.BLUE
        trend.plot(q, i + np.array([0.24, 0, -0.24]), color=color, lw=1.3)
        for x, j, marker in zip(q, [0.24, 0, -0.24], ["o", "s", "^"], strict=True):
            trend.plot(
                x,
                i + j,
                marker=marker,
                mfc="white" if j < 0 else color,
                color=color,
                ms=5,
            )
        ax.annotate(
            f"{q[1]:.2f}",
            (q[1], i),
            xytext=(3, 0),
            textcoords="offset points",
            va="center",
            fontsize=8,
        )
    ax.set_xlim(0, max(left) * 1.17)
    trend.set(
        ylim=ax.get_ylim(),
        yticks=y,
        yticklabels=[],
        title="Total duty by stripper temperature",
        xlabel="Duty (GJ/t CO₂)",
    )
    trend.axhline(len(selected) - 0.5, color=".35", lw=0.8)
    trend.set_xlabel(
        f"Duty (GJ/t CO₂)\n● {temps[0]} °C     ■ {temps[1]} °C     △ {temps[2]} °C extrapolated"
    )
    row = next(
        r
        for r in data["nonpz_tpd_grid"]
        if r["blend"] == "MEA+MDEA"
        and r["arm"] == "three_pair_fit"
        and r["cohort"] == "duty"
        and int(r["n_descents"])
    )
    fig.supxlabel(
        f"† Conditional rich parent at {float(row['T_K']) - 273.15:g} °C, TPD {float(row['min_descent_over_RT']):.6f} RT.   Below the rule are the two comparison arms.",
        fontsize=8,
    )
    return fig


def generate(out=OUT):
    inventory = json.loads((ROOT / "analyses/authority.json").read_text())["studies"]
    inputs = inventory["flagship-displays"]["current"]["inputs"]
    if any(inputs[key] != path for key, path in paper.INPUT_PATHS.items()):
        raise ValueError("Flagship inputs disagree with the verified Paper 2 packet")
    hashes, packet, _ = paper.verify_inputs()
    data = {"paper2_packet": packet}
    for key, path in paper.INPUT_PATHS.items():
        if path.endswith((".csv", ".csv.gz")):
            data[key] = paper.read_csv(path)
        elif path.endswith((".json", ".json.gz")):
            data[key] = paper.read_json(path)

    def read(name):
        path = inputs[name]
        hashes[path] = paper.sha256_file(ROOT / path)
        return (paper.read_csv if path.endswith(".csv") else paper.read_json)(path)

    figures = out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    outputs = {}
    paper.apply_pub_style()
    # Intercept only the legacy dual-format writer, before it closes the figure.
    with patch.object(paper, "save_fig", lambda fig, *args: fig):
        for i, name in enumerate(NAMES, 1):
            if i <= 5:
                fig = [pressure, heat, profiles, dea, phase][i - 1](read)
            elif i == 6:
                fig = pz(data)
            elif i == 7:
                fig = cesar1(data)
            elif i == 10:
                fig = duties(data)
            else:
                fig = (paper.build_fig4 if i == 8 else paper.build_fig5)(None, data)
            if i in (1, 2, 3, 4, 5, 10):
                for letter, ax in zip("abcdef", fig.axes, strict=False):
                    ax.set_title(f"({letter})  {ax.get_title()}")
            if i in (6, 7, 8):
                labels = {
                    "A12 liquid-only": "Prior PZ (liquid-only)",
                    "Prior A12 C5-dicarb": "Prior PZ C4-heat",
                    "M0 prior A12 (zero-fit)": "M0 prior PZ (zero-fit)",
                }
                key = fig.axes[1].get_legend() if i == 8 else fig.legends[0]
                for text in key.get_texts():
                    text.set_text(labels.get(text.get_text(), text.get_text()))
            if i == 9:
                for annotation in fig.axes[2].texts:
                    if annotation.get_text().startswith("Duty rich parent"):
                        annotation.set_x(annotation.get_position()[0] - 0.6)
                summary = fig.texts[-1]
                summary.set_text(summary.get_text().replace(" | ", "\n", 1))
                summary.set_y(-0.085)
            # Keep the finite cell boundaries and color scales as vector paths.
            for ax in fig.axes:
                for layer in list(ax.images):
                    values = layer.get_array()
                    ny, nx = values.shape
                    left, right, bottom, top = layer.get_extent()
                    if layer.origin == "upper":
                        bottom, top = top, bottom
                    ax.pcolormesh(
                        np.linspace(left, right, nx + 1),
                        np.linspace(bottom, top, ny + 1),
                        values,
                        cmap=layer.cmap,
                        norm=layer.norm,
                        zorder=layer.get_zorder(),
                    )
                    layer.remove()
                for artist in ax.collections:
                    artist.set_rasterized(False)
            path = figures / f"fig{i:02}-{name}.pdf"
            fig.savefig(
                path,
                bbox_inches="tight",
                pad_inches=0.08,
                metadata={"CreationDate": None, "ModDate": None},
            )
            plt.close(fig)
            outputs[path.name] = paper.sha256_file(path)
    manifest = {"sources": hashes, "figures": outputs}
    (out / "manifest.json").write_text(
        json.dumps(manifest, sort_keys=True, indent=2) + "\n"
    )
    return manifest


if __name__ == "__main__":
    generate()

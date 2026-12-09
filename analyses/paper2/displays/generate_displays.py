"""Generate Paper 2 publication-ready figures and tables from retained packets.

Consumes only verified, Astra-approved retained JSON/CSV ledgers with zero EOS
recomputation and zero hard-coded scientific numbers.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import LogLocator, MultipleLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

# Okabe-Ito colorblind-safe palette (high-contrast series colors >= 3:1 vs white)
BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
PLUM = "#6D3C81"
AMBER = "#C68600"
SKY = "#2B8CBE"
CHARCOAL = "#222222"
SLATE = "#666666"
LIGHT_BG = "#F3F5F8"
TINT_CAL = "#EAF2F8"
TINT_WARN = "#FDF2E9"

# Authoritative input registry (repo-relative POSIX paths)
INPUT_PATHS: dict[str, str] = {
    "paper2_packet": "analyses/paper2/unified-packet/paper2_packet.json",
    "paper2_packet_sha256": "analyses/paper2/unified-packet/paper2_packet.json.sha256",
    "paper2_packet_csv": "analyses/paper2/unified-packet/paper2_packet.csv",
    "pz_duty_csv": "analyses/paper2/unified-packet/pz_round4_duty.csv",
    "pz_duty_json": "analyses/paper2/unified-packet/pz_round4_duty.json",
    "pz_packet": "analyses/paper2/pz-round4-benchmark-sle/packet_pz_round4.json",
    "pz_solid_laws": "analyses/paper2/pz-round4-benchmark-sle/round4_solid_laws.json",
    "pz_vle_round4": "analyses/paper2/pz-round4-benchmark-sle/vle_round4.csv",
    "pz_vle_a12": "analyses/paper2/pz-round4-benchmark-sle/vle_a12-liquid-only.csv",
    "pz_vle_anchor": "analyses/paper2/pz-round4-benchmark-sle/vle_anchor.csv",
    "pz_unloaded_sle": "analyses/paper2/pz-round4-benchmark-sle/unloaded_sle.csv",
    "pz_freeman_curves_r4": "analyses/paper2/pz-round4-benchmark-sle/freeman_curves_round4.csv",
    "pz_freeman_curves_a12": "analyses/paper2/pz-round4-benchmark-sle/freeman_curves_a12-liquid-only.csv",
    "pz_freeman_points_r4": "analyses/paper2/pz-round4-benchmark-sle/freeman_points_round4.csv",
    "freeman_fig1": "analyses/paper2/pz-heldout-benchmark/freeman_fig1.csv",
    "fosbol_sle": "analyses/amines/results/prototype/pz-fosbol-sle/fosbol_2011_sle.csv",
    "stage1_comparison": "analyses/pz/results/stage1-comparison.json",
    "stage1_se": "analyses/pz/results/stage1-conditional-se.csv",
    "cesar1_packet": "analyses/paper2/cesar1-round4/packet_cesar1_round4.json",
    "cesar1_c4_props": "analyses/paper2/cesar1-round4/C4-heat_properties.csv",
    "cesar1_c4_onsets": "analyses/paper2/cesar1-round4/C4-heat_onsets.csv",
    "cesar1_c0_onsets": "analyses/paper2/cesar1-round4/C0_onsets.csv",
    "cesar1_c4_duty": "analyses/paper2/cesar1-round4/C4-heat_duty.csv",
    "cesar1_c5_duty": "analyses/paper2/cesar1-round4/C5-dicarb_duty.csv",
    "mdeapz_packet": "analyses/paper2/mdeapz-round4/packet_mdeapz_round4.json",
    "mdeapz_vle": "analyses/paper2/mdeapz-round4/pressure_predictions.csv",
    "mdeapz_sle_grid": "analyses/paper2/mdeapz-round4/sle_grid.csv.gz",
    "mdeapz_sle_bounds": "analyses/paper2/mdeapz-round4/sle_boundaries.csv",
    "mdeapz_duty": "analyses/paper2/mdeapz-round4/stripper_duty.csv",
    "nonpz_packet": "analyses/paper2/nonpz-blends/packet_nonpz_blends.json",
    "nonpz_vle_metrics": "analyses/paper2/nonpz-blends/vle_metrics.csv",
    "nonpz_duty": "analyses/paper2/nonpz-blends/stripper_duties.csv",
    "nonpz_tpd_grid": "analyses/paper2/nonpz-blends/tpd_grid.csv.gz",
    "nonpz_tpd_descents": "analyses/paper2/nonpz-blends/tpd_descents.csv",
    "nonpz_ledger": "analyses/paper2/nonpz-blends/calculation_ledger.json.gz",
    "single_duty": "analyses/amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/stripper_duty.csv",
    "reaction_windows": "analyses/amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/reaction_windows.json",
    "literature_observations": "analyses/paper2/displays/literature_observations.json",
}

# Inputs verified against input_digests.json that intentionally sit outside paper2_packet.json["inputs"]
# (the signed packet itself, its sidecar/CSV companions, the Zotero literature receipt, and plotting-only ledgers).
DISPLAY_ONLY_INPUT_KEYS: frozenset[str] = frozenset(
    {
        "paper2_packet",
        "paper2_packet_sha256",
        "paper2_packet_csv",
        "literature_observations",
        "cesar1_c0_onsets",
        "pz_unloaded_sle",
        "pz_freeman_curves_r4",
        "pz_freeman_curves_a12",
        "pz_freeman_points_r4",
        "pz_vle_a12",
        "pz_vle_anchor",
    }
)

INPUT_DIGESTS_PATH = HERE / "input_digests.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(rel: str) -> Any:
    path = ROOT / rel
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(rel: str) -> list[dict[str, str]]:
    path = ROOT / rel
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def verify_inputs() -> tuple[dict[str, str], dict[str, Any], dict[str, int]]:
    """Hash every consumed input and verify against retained digests and the signed Paper 2 packet."""
    if not INPUT_DIGESTS_PATH.is_file():
        raise FileNotFoundError(f"Missing retained input digest receipt: {INPUT_DIGESTS_PATH.name}")
    digest_doc = json.loads(INPUT_DIGESTS_PATH.read_text(encoding="utf-8"))
    expected_digests: dict[str, str] = digest_doc.get("digests", {})
    consumed_paths = set(INPUT_PATHS.values())
    if set(expected_digests.keys()) != consumed_paths:
        missing = sorted(consumed_paths - set(expected_digests.keys()))
        extra = sorted(set(expected_digests.keys()) - consumed_paths)
        raise ValueError(f"input_digests.json coverage mismatch (missing={missing}, extra={extra})")

    hashes: dict[str, str] = {}
    for rel in sorted(consumed_paths):
        path = ROOT / rel
        if not path.is_file():
            raise FileNotFoundError(f"Missing required retained input: {rel}")
        actual = sha256_file(path)
        expected = expected_digests[rel]
        if actual != expected:
            raise ValueError(f"Retained input digest mismatch for {rel}: {actual} != {expected}")
        hashes[rel] = actual

    expected_pkt_hash = (ROOT / INPUT_PATHS["paper2_packet_sha256"]).read_text(encoding="utf-8").strip().split()[0]
    actual_pkt_hash = hashes[INPUT_PATHS["paper2_packet"]]
    if actual_pkt_hash != expected_pkt_hash:
        raise ValueError(f"paper2_packet.json SHA-256 mismatch: {actual_pkt_hash} != {expected_pkt_hash}")

    packet = read_json(INPUT_PATHS["paper2_packet"])
    signed_inputs: dict[str, str] = packet.get("inputs", {})
    display_only_paths = {INPUT_PATHS[k] for k in DISPLAY_ONLY_INPUT_KEYS}
    packet_backed_paths = consumed_paths - display_only_paths

    missing_from_packet = sorted(p for p in packet_backed_paths if p not in signed_inputs)
    if missing_from_packet:
        raise ValueError(f"Packet-backed inputs missing from paper2_packet.json['inputs']: {missing_from_packet}")
    unexpected_in_packet = sorted(p for p in display_only_paths if p in signed_inputs)
    if unexpected_in_packet:
        raise ValueError(f"Display-only inputs unexpectedly listed in paper2_packet.json['inputs']: {unexpected_in_packet}")

    for rel in sorted(packet_backed_paths):
        actual = hashes[rel]
        if signed_inputs[rel] != actual:
            raise ValueError(f"Signed packet hash mismatch for {rel}: {actual} != {signed_inputs[rel]}")

    verification_summary = {
        "total_inputs": len(consumed_paths),
        "display_digest_verified": len(hashes),
        "packet_input_map_verified": len(packet_backed_paths),
        "display_only_inputs": len(display_only_paths),
    }
    return hashes, packet, verification_summary


def get_morlando_precipitation_threshold(data: dict[str, Any]) -> float:
    """Return Morlando (2025) observed room-temperature CESAR1 precipitation loading."""
    obs = data["literature_observations"]["observations"]["morlando_2025_cesar1_rich_precipitation"]
    return float(obs["alpha_threshold_mol_co2_per_mol_total_amine"])


def get_pz_reaction_upper_bound(data: dict[str, Any]) -> tuple[int, int]:
    """Derive PZ organic reaction count and upper bound (K) from retained reaction windows."""
    rw = data["reaction_windows"]
    mdeapz_pz = {k: v for k, v in rw["MDEA+PZ"]["prior_K"].items() if k.startswith("pz-P")}
    cesar1_pz = {k: v for k, v in rw["CESAR1"]["donor_K"].items() if k.startswith("pz-P")}
    if not mdeapz_pz or mdeapz_pz != cesar1_pz:
        raise ValueError("Missing or inconsistent PZ reaction bounds in reaction_windows.json")
    uppers = {float(bounds[1]) for bounds in mdeapz_pz.values()}
    if len(uppers) != 1:
        raise ValueError(f"Non-uniform PZ reaction upper bounds: {sorted(uppers)}")
    upper_k = next(iter(uppers))

    # Cross-check against 403.15 K PZ duty extrapolation flag
    pzd = data["pz_duty_json"]
    top_duty = max(pzd["duty"], key=lambda r: float(r["T_strip_K"]))
    extrap_rxns = [x for x in str(top_duty.get("lean_original_reaction_extrapolation", "")).split("|") if x]
    if float(top_duty["T_strip_K"]) > upper_k and len(extrap_rxns) != len(mdeapz_pz):
        raise ValueError(
            f"PZ duty extrapolation reaction count mismatch: {len(extrap_rxns)} != {len(mdeapz_pz)}"
        )
    return len(mdeapz_pz), int(round(upper_k))


def apply_pub_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Arial"],
            "mathtext.fontset": "dejavusans",
            "font.size": 8.5,
            "axes.labelsize": 8.8,
            "axes.titlesize": 9.2,
            "axes.titleweight": "bold",
            "axes.titlepad": 6.0,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "legend.fontsize": 7.5,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "axes.axisbelow": True,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.75,
            "ytick.major.width": 0.75,
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
            "lines.linewidth": 1.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.facecolor": "white",
            "savefig.edgecolor": "white",
        }
    )


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> list[Path]:
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    fig.savefig(
        pdf_path,
        bbox_inches="tight",
        pad_inches=0.06,
        metadata={"CreationDate": None, "ModDate": None},
    )
    fig.savefig(
        png_path,
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.06,
        metadata={"Software": ""},
    )
    plt.close(fig)
    return [pdf_path, png_path]


# =============================================================================
# FIGURE 1: PZ Stage 1 Round 4 held-out VLE parity & campaign AARD comparison
# =============================================================================
def build_fig1(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    pz_pkt = data["pz_packet"]
    vle_r4 = data["pz_vle_round4"]
    s1_comp = data["stage1_comparison"]
    s1_by_arm = {r["arm"]: r for r in s1_comp["rows"]}

    fig = plt.figure(figsize=(8.6, 4.4))
    gs = fig.add_gridspec(1, 2, width_ratios=(1.02, 1.30), wspace=0.62)

    # Panel (a): Log-log pressure parity across held-out / exposed PZ campaigns (Round 4)
    ax_a = fig.add_subplot(gs[0, 0])
    parity_specs = [
        ("Ermatchkov 2006", "P_CO2", "Ermatchkov (P_CO2, held out)", BLUE, "o", "none"),
        ("Derks 2005", "P_CO2", "Derks (P_CO2, held out)", GREEN, "s", "none"),
        ("Hartono 2021", "P_CO2", "Hartono (P_CO2, held out)", VERMILION, "^", "none"),
        ("Hartono 2021", "P_tot", "Hartono (P_tot, held out)", VERMILION, "D", VERMILION),
        ("Xu & Rochelle 2011", "P_tot", "Xu & Rochelle (P_tot, hot)", PURPLE, "v", "none"),
        ("Kamps 2003", "P_tot", "Kamps (P_tot, stab. exp.)", SLATE, "x", SLATE),
    ]
    p_min, p_max = 1e-2, 4e4
    grid_p = np.logspace(np.log10(p_min), np.log10(p_max), 200)
    ax_a.fill_between(grid_p, grid_p * 0.75, grid_p * 1.25, color=LIGHT_BG, zorder=0, label="±25% band")
    ax_a.plot(grid_p, grid_p, color=CHARCOAL, lw=1.0, zorder=1)
    ax_a.plot(grid_p, grid_p * 2.0, color=SLATE, lw=0.75, ls=":", zorder=1)
    ax_a.plot(grid_p, grid_p * 0.5, color=SLATE, lw=0.75, ls=":", zorder=1)

    for ds, qty, label, color, marker, mfc in parity_specs:
        pts = [
            (float(r["observed_Pa"]) / 1e3, float(r["predicted_Pa"]) / 1e3)
            for r in vle_r4
            if r["dataset"] == ds and r["quantity"] == qty and r["status"] == "scored"
        ]
        xs, ys = zip(*pts, strict=True)
        is_x = marker == "x"
        ax_a.scatter(
            xs,
            ys,
            s=17 if not is_x else 19,
            marker=marker,
            color=color if is_x else None,
            facecolors=color if is_x else mfc,
            edgecolors=None if is_x else color,
            linewidths=0.85,
            alpha=0.82,
            zorder=3,
            label=label.replace("P_CO2", "$P_{\\mathrm{CO_2}}$").replace("P_tot", "$P_{\\mathrm{tot}}$"),
        )

    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(p_min, p_max)
    ax_a.set_ylim(p_min, p_max)
    ax_a.set_xlabel("Observed pressure (kPa)")
    ax_a.set_ylabel("Predicted pressure, Round 4 (kPa)")
    ax_a.set_title("(a)  PZ Round 4 pressure parity", loc="left")
    ax_a.grid(True, which="major", alpha=0.25)
    ax_a.xaxis.set_major_locator(LogLocator(base=10, numticks=7))
    ax_a.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
    ax_a.text(5e-2, 1.5e-1, "2×", fontsize=7.0, color=SLATE, rotation=42)
    ax_a.text(1.8e-1, 5.5e-2, "0.5×", fontsize=7.0, color=SLATE, rotation=42)
    leg_a = ax_a.legend(
        loc="upper left",
        fontsize=6.4,
        handletextpad=0.32,
        labelspacing=0.24,
        borderaxespad=0.35,
        frameon=True,
        facecolor="white",
        edgecolor="#DCE1E6",
        framealpha=0.92,
    )
    leg_a.get_frame().set_linewidth(0.6)

    # Panel (b): Campaign AARD comparison (Round 4 vs A12 vs Anchor vs Yi 2024)
    ax_b = fig.add_subplot(gs[0, 1])
    rows_b = [
        ("Hilliard D.5 · $P_{\\mathrm{CO_2}}$ [Cal.]", "cal", None, None),
        ("Ermatchkov · $P_{\\mathrm{CO_2}}$", "held", "Ermatchkov 2006", "P_CO2"),
        ("Derks · $P_{\\mathrm{CO_2}}$", "held", "Derks 2005", "P_CO2"),
        ("Xu & Rochelle · $P_{\\mathrm{tot}}$ (hot)", "held", "Xu & Rochelle 2011", "P_tot"),
        ("Xu & Rochelle · $P_{\\mathrm{CO_2}}$ (der.)", "held", "Xu & Rochelle 2011", "P_CO2"),
        ("Hartono · $P_{\\mathrm{CO_2}}$", "held", "Hartono 2021", "P_CO2"),
        ("Hartono · $P_{\\mathrm{tot}}$", "held", "Hartono 2021", "P_tot"),
        ("Kamps · $P_{\\mathrm{tot}}$ [Stab. exp.]", "exp", "Kamps 2003", "P_tot"),
        ("Hilliard D.2 · $P_{\\mathrm{PZ}}$ [Part. cal.]", "cal_part", "Hilliard 2008 D.2", "P_PZ"),
    ]
    model_styles = [
        ("round4", "Round 4 (selected)", BLUE, "o", BLUE, -0.18),
        ("a12-liquid-only", "A12 (liquid-only)", SLATE, "s", "white", 0.0),
        ("anchor", "Zero-descent anchor", VERMILION, "D", "white", 0.18),
    ]
    press = pz_pkt["pressure"]

    for y, (_label, role, ds, qty) in enumerate(rows_b):
        if role == "cal":
            ax_b.axhspan(y - 0.45, y + 0.45, color=TINT_CAL, zorder=-2)
        elif role == "exp":
            ax_b.axhspan(y - 0.45, y + 0.45, color=TINT_WARN, zorder=-2)
        elif y % 2 == 0:
            ax_b.axhspan(y - 0.45, y + 0.45, color=LIGHT_BG, zorder=-2)

        if ds is None:
            vals = {
                "round4": s1_by_arm["reported"]["Hilliard_D5_CO2_AARD_percent"],
                "a12-liquid-only": s1_by_arm["historical-a12/liquid-only"]["Hilliard_D5_CO2_AARD_percent"],
                "anchor": s1_by_arm["reported/anchor-extension-4"]["Hilliard_D5_CO2_AARD_percent"],
            }
            yi_val = None
        else:
            vals = {m: press[m]["campaigns"][ds][qty]["aard_pct"] for m, *_ in model_styles}
            yi_rec = press["round4"]["campaigns"][ds][qty].get("yi_2024")
            yi_val = yi_rec["aard_pct"] if yi_rec else None

        # Subtle dumbbell connector between A12 and Round 4
        ax_b.plot(
            [vals["a12-liquid-only"], vals["round4"]],
            [y, y - 0.18],
            color="#B8C4D0",
            lw=0.9,
            zorder=1,
        )
        for mkey, _mlab, col, mkr, mfc, dy in model_styles:
            ax_b.plot(
                vals[mkey],
                y + dy,
                marker=mkr,
                color=col,
                markerfacecolor=mfc,
                markersize=5.2 if mkey == "round4" else 4.6,
                markeredgewidth=1.0,
                linestyle="none",
                zorder=4 if mkey == "round4" else 3,
            )
        if yi_val is not None:
            ax_b.plot(
                yi_val,
                y + 0.30,
                marker="x",
                color=PLUM,
                markersize=5.5,
                markeredgewidth=1.3,
                linestyle="none",
                zorder=5,
            )
        elif ds == "Kamps 2003":
            ax_b.text(vals["anchor"] + 2.2, y + 0.26, "Yi: rejected", fontsize=6.6, color=PLUM, va="center")

    ax_b.axhline(0.5, color=BLUE, lw=0.7, ls="--", alpha=0.55)
    ax_b.axhline(6.5, color=SLATE, lw=0.7, ls=":", alpha=0.55)
    ax_b.set_yticks(range(len(rows_b)), [r[0] for r in rows_b])
    ax_b.set_ylim(len(rows_b) - 0.5, -0.55)
    ax_b.set_xlim(0, 86)
    ax_b.xaxis.set_major_locator(MultipleLocator(20))
    ax_b.set_xlabel("Pressure AARD (%)")
    ax_b.set_title("(b)  Calibration vs. held-out campaign AARD", loc="left")
    ax_b.grid(axis="x", alpha=0.25)
    ax_b.tick_params(axis="y", length=0)

    leg_handles = [
        Line2D([], [], color=col, marker=mkr, mfc=mfc, ls="none", ms=5.2, mew=1.0, label=lab)
        for _k, lab, col, mkr, mfc, _dy in model_styles
    ] + [
        Line2D([], [], color=PLUM, marker="x", ls="none", ms=5.5, mew=1.3, label="Yi (2024) eNRTL (fitted)"),
        Patch(facecolor=TINT_CAL, edgecolor="none", label="Calibration cohort"),
        Patch(facecolor=TINT_WARN, edgecolor="none", label="Kamps-stock cut exposure"),
    ]
    fig.legend(
        handles=leg_handles,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.54, -0.105),
        columnspacing=1.2,
        handletextpad=0.4,
    )
    return save_fig(fig, out_dir, "fig1_pz_heldout_vle")


# =============================================================================
# FIGURE 2: Unloaded 4-solid PZ-H2O phase diagram & loaded Freeman Fig. 1 SLE
# =============================================================================
def build_fig2(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    pz_pkt = data["pz_packet"]
    inv = pz_pkt["unloaded_sle"]["phase_invariants"]["round4"]
    crossings = inv["crossings"]
    peak = inv["hexahydrate_peak"]
    fos_rows = [r for r in data["fosbol_sle"] if r["table"] == "1"]
    pz_unloaded_rows = [r for r in data["pz_unloaded_sle"] if float(r["w_AMP"]) == 0.0]
    hill_rows = [r for r in pz_unloaded_rows if r["source"] == "Hilliard I.1"]
    freeman_obs = data["freeman_fig1"]
    f_r4 = data["pz_freeman_curves_r4"]
    f_a12 = data["pz_freeman_curves_a12"]
    loaded_scores = pz_pkt["loaded_sle"]
    p_sle_kpa = int(round(float(data["pz_solid_laws"]["pressure_Pa"]) / 1000.0))

    fig = plt.figure(figsize=(8.0, 4.45))
    gs = fig.add_gridspec(2, 2, width_ratios=(1.22, 1.0), wspace=0.30, hspace=0.22)

    # Panel (a): Unloaded PZ-H2O 4-solid phase diagram (strictly Round 4 liquidus records)
    ax_a = fig.add_subplot(gs[:, 0])
    solid_meta = [
        ("ice", "Ice (fixed law)", BLUE, "-"),
        ("PZ·6H2O", "PZ$\\cdot$6H$_2$O", GREEN, "-"),
        ("PZ·½H2O", "PZ$\\cdot\\frac{1}{2}$H$_2$O", VERMILION, "--"),
        ("PZ", "Anhydrous PZ", PLUM, "-."),
    ]
    e1 = (crossings["E1"]["w_PZ"] * 100.0, crossings["E1"]["T_K"] - 273.15)
    e2 = (crossings["E2"]["w_PZ"] * 100.0, crossings["E2"]["T_K"] - 273.15)
    p1 = (crossings["P1"]["w_PZ"] * 100.0, crossings["P1"]["T_K"] - 273.15)
    pk = (peak["w_PZ"] * 100.0, peak["T_K"] - 273.15)
    at20 = (inv["at_20C"]["w_PZ"] * 100.0, 20.0)

    branch_anchors = {
        "ice": ([], [e1]),
        "PZ·6H2O": ([e1, at20, pk], [e2]),
        "PZ·½H2O": ([e2], [p1]),
        "PZ": ([p1], []),
    }
    for s_key, s_lab, col, ls in solid_meta:
        sub = [
            (float(r["w_PZ"]) * 100.0, float(r["liquidus_K"]) - 273.15)
            for r in pz_unloaded_rows
            if r["phase_at_onset"] == s_key
        ]
        left_a, right_a = branch_anchors[s_key]
        dedup: dict[float, float] = {}
        for wx, ty in left_a + sub + right_a:
            dedup[round(wx, 6)] = ty
        pts = sorted(dedup.items(), key=lambda t: t[0])
        ax_a.plot([p[0] for p in pts], [p[1] for p in pts], color=col, ls=ls, lw=1.8, label=s_lab, zorder=3)

    # Observations: Fosbol Table 1 (filled circles) & Hilliard App. I.1 DSC (open diamonds)
    solid_color = {k: col for k, _, col, _ in solid_meta}
    for s_key, _s_lab, col, _ls in solid_meta:
        f_pts = [(float(r["w_PZ"]) * 100.0, float(r["t_C"])) for r in fos_rows if r["solid"] == s_key]
        if f_pts:
            ax_a.scatter(
                [p[0] for p in f_pts],
                [p[1] for p in f_pts],
                s=22,
                marker="o",
                facecolors=col,
                edgecolors="white",
                linewidths=0.45,
                zorder=5,
            )
    ax_a.scatter(
        [float(r["w_PZ"]) * 100.0 for r in hill_rows],
        [float(r["observed_K"]) - 273.15 for r in hill_rows],
        s=20,
        marker="D",
        facecolors="none",
        edgecolors=CHARCOAL,
        linewidths=0.75,
        alpha=0.82,
        zorder=4,
    )

    # Mark & annotate invariants E1, Peak, E2, P1
    inv_annots = [
        (e1, f"E1 ({e1[0]:.1f}%, {e1[1]:.1f} °C)", (10, -14), "left"),
        (pk, f"Peak ({pk[0]:.1f}%, {pk[1]:.1f} °C)", (-26, 36), "center"),
        (e2, f"E2 ({e2[0]:.1f}%, {e2[1]:.1f} °C)", (10, -16), "left"),
        (p1, f"P1 ({p1[0]:.1f}%, {p1[1]:.1f} °C)", (-10, 18), "right"),
    ]
    for (wx, ty), txt, offset, ha in inv_annots:
        ax_a.plot(wx, ty, marker="o", color=CHARCOAL, mfc="white", ms=4.5, mew=1.1, zorder=6)
        ax_a.annotate(
            txt,
            xy=(wx, ty),
            xytext=offset,
            textcoords="offset points",
            fontsize=6.9,
            color=CHARCOAL,
            ha=ha,
            arrowprops={"arrowstyle": "-", "color": SLATE, "lw": 0.65, "shrinkA": 0, "shrinkB": 3},
            zorder=7,
        )

    ax_a.set_xlim(-2, 95)
    ax_a.set_ylim(-14, 108)
    ax_a.xaxis.set_major_locator(MultipleLocator(20))
    ax_a.yaxis.set_major_locator(MultipleLocator(20))
    ax_a.set_xlabel("Piperazine mass fraction (wt%)")
    ax_a.set_ylabel("Liquidus temperature (°C)")
    ax_a.set_title("(a)  Unloaded PZ–H$_2$O phase diagram (Round 4)", loc="left")
    ax_a.grid(True, alpha=0.25)

    # Clean internal legend for panel (a)
    leg_a = [
        Line2D([], [], color=solid_color["ice"], ls="-", lw=1.8, label="Ice (fixed law)"),
        Line2D([], [], color=solid_color["PZ·6H2O"], ls="-", lw=1.8, label="PZ$\\cdot$6H$_2$O"),
        Line2D([], [], color=solid_color["PZ·½H2O"], ls="--", lw=1.8, label="PZ$\\cdot\\frac{1}{2}$H$_2$O"),
        Line2D([], [], color=solid_color["PZ"], ls="-.", lw=1.8, label="Anhydrous PZ"),
        Line2D([], [], color=CHARCOAL, marker="o", mfc=CHARCOAL, mec="white", ls="none", ms=5.0, label="Fosbøl T1 (cal./ice pred.)"),
        Line2D([], [], color=CHARCOAL, marker="D", mfc="none", ls="none", ms=4.5, mew=0.8, label="Hilliard I.1 DSC (held out)"),
    ]
    ax_a.legend(handles=leg_a, loc="upper left", fontsize=6.7, handlelength=1.8, labelspacing=0.25)

    # Panels (b) & (c): Loaded 8 m and 10 m PZ vs digitized Freeman (2010) Fig. 1
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1], sharex=ax_b)
    for ax, m_val, panel_tag in ((ax_b, 8, "b"), (ax_c, 10, "c")):
        for rows_c, col, ls, lbl in (
            (f_r4, BLUE, "-", "Round 4 (refitted solids)"),
            (f_a12, SLATE, "--", "A12 (liquid-only)"),
        ):
            sub = [
                (float(r["alpha_mol_CO2_per_mol_alkalinity"]), float(r["T_K"]) - 273.15)
                for r in rows_c
                if int(r["mPZ_mol_per_kg_water"]) == m_val and r["solid"] == "PZ·6H2O" and r["T_K"]
            ]
            ax.plot([p[0] for p in sub], [p[1] for p in sub], color=col, ls=ls, lw=1.7, label=lbl, zorder=3)

        lean = [
            (float(r["alpha_mol_CO2_per_mol_alkalinity"]), float(r["T_C"]))
            for r in freeman_obs
            if int(r["mPZ_mol_per_kg_water"]) == m_val and r["branch"] == "lean_hexahydrate"
        ]
        rich = [
            (float(r["alpha_mol_CO2_per_mol_alkalinity"]), float(r["T_C"]))
            for r in freeman_obs
            if int(r["mPZ_mol_per_kg_water"]) == m_val and r["branch"] == "rich_liquid_limit"
        ]
        ax.scatter(
            [p[0] for p in lean],
            [p[1] for p in lean],
            s=22,
            marker="o",
            facecolors=CHARCOAL,
            edgecolors="white",
            linewidths=0.4,
            zorder=5,
            label="Freeman lean (PZ$\\cdot$6H$_2$O)",
        )
        ax.scatter(
            [p[0] for p in rich],
            [p[1] for p in rich],
            s=26,
            marker="^",
            facecolors="white",
            edgecolors=VERMILION,
            linewidths=1.0,
            zorder=5,
            label="Freeman rich limit (undeclared)",
        )

        mae_a12 = loaded_scores["a12-liquid-only"]["lean"][str(m_val)]["mae_K"]
        mae_r4 = loaded_scores["round4"]["lean"][str(m_val)]["mae_K"]
        ax.text(
            0.03,
            0.09,
            f"Lean MAE: {mae_a12:.2f} → {mae_r4:.2f} K",
            transform=ax.transAxes,
            fontsize=7.0,
            color=BLUE,
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#D0D7DE", "alpha": 0.92},
        )
        if m_val == 10:
            ax.annotate(
                "Undeclared\nH$^+$PZCOO$^-$·H$_2$O",
                xy=(rich[0][0], rich[0][1]),
                xytext=(0.31, 33.5),
                fontsize=6.5,
                color=VERMILION,
                ha="center",
                arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.75, "shrinkB": 4},
            )

        ax.set_xlim(-0.015, 0.48)
        ax.set_ylim(-5, 48)
        ax.xaxis.set_major_locator(MultipleLocator(0.10))
        ax.yaxis.set_major_locator(MultipleLocator(10))
        ax.set_ylabel("Temperature (°C)")
        ax.set_title(f"({panel_tag})  Loaded {m_val} mol PZ/kg water ({p_sle_kpa} kPa)", loc="left")
        ax.grid(True, alpha=0.25)

    ax_b.tick_params(labelbottom=False)
    ax_c.set_xlabel("CO$_2$ loading (mol CO$_2$/mol alkalinity)")

    n_rich_limits = int(loaded_scores["round4"]["rich_limits"])
    leg_bc = [
        Line2D([], [], color=BLUE, ls="-", lw=1.7, label="Round 4 (monotonic descent)"),
        Line2D([], [], color=SLATE, ls="--", lw=1.7, label="A12 liquid-only"),
        Line2D([], [], color=CHARCOAL, marker="o", mfc=CHARCOAL, ls="none", ms=4.8, label="Freeman lean transition"),
        Line2D([], [], color=VERMILION, marker="^", mfc="white", ls="none", ms=5.2, mew=1.0, label=f"Freeman rich liquid limit ({n_rich_limits} pts)"),
    ]
    fig.legend(
        handles=leg_bc,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.50, -0.08),
        columnspacing=1.0,
        handletextpad=0.4,
    )
    return save_fig(fig, out_dir, "fig2_pz_solids_and_freeman_sle")


# =============================================================================
# FIGURE 3: CESAR1 VLE & calorimetry AARD + unloaded Fosbol T3 & loaded SLE
# =============================================================================
def build_fig3(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    c1 = data["cesar1_packet"]
    c4_props = c1["arms"]["C4-heat"]["properties"]
    c0_props = c1["arms"]["C0"]["properties"]
    a12_c5_props = c1["comparisons"]["A12"]["C5-dicarb"]["properties"]
    c4_onsets = data["cesar1_c4_onsets"]
    c0_onsets = data["cesar1_c0_onsets"]

    fig = plt.figure(figsize=(8.2, 4.95))
    gs = fig.add_gridspec(2, 2, width_ratios=(1.18, 1.0), wspace=0.34, hspace=0.46)

    # Panel (a): Calibration & held-out VLE + calorimetry AARD
    ax_a = fig.add_subplot(gs[:, 0])
    cohort_rows = [
        ("unloaded_P", "Hartono 2013 unloaded $P$ [Cal.]", True),
        ("Hartono_CO2", "Hartono 2021 $P_{\\mathrm{CO_2}}$ [Cal.]", True),
        ("Hartono_CESAR_heat", "Hartono 2021 $\\Delta H_{\\mathrm{abs}}$ [Cal.]", True),
        ("Hartono_CESAR_P", "Hartono 2021 $P_{\\mathrm{tot}}$ [Cal. camp.]", True),
        ("Morlando_P_supported", "Morlando $P_{\\mathrm{tot}}$ (in-range)", False),
        ("Morlando_heat", "Morlando $\\Delta H_{\\mathrm{abs}}$", False),
        ("Bruder_CO2", "Brúder $P_{\\mathrm{CO_2}}$", False),
        ("Tong_P", "Tong $P_{\\mathrm{tot}}$", False),
        ("Li_CO2_supported", "Li $P_{\\mathrm{CO_2}}$ (in-range)", False),
    ]
    arms_spec = [
        ("C4-heat", c4_props, "Round-4 C4-heat (selected)", BLUE, "o", BLUE, -0.18),
        ("C0", c0_props, "Round-4 C0 (zero-fit)", VERMILION, "s", "white", 0.0),
        ("A12 C5", a12_c5_props, "Prior A12 C5-dicarb", GREEN, "D", "white", 0.18),
    ]
    for y, (key, _lab, is_cal) in enumerate(cohort_rows):
        if is_cal:
            ax_a.axhspan(y - 0.45, y + 0.45, color=TINT_CAL, zorder=-2)
        elif y % 2 == 0:
            ax_a.axhspan(y - 0.45, y + 0.45, color=LIGHT_BG, zorder=-2)
        v_c4 = c4_props[key]["AARD_percent"]
        v_a12 = a12_c5_props[key]["AARD_percent"]
        ax_a.plot([v_a12, v_c4], [y + 0.18, y - 0.18], color="#B8C4D0", lw=0.85, zorder=1)
        for _akey, pdict, _alab, col, mkr, mfc, dy in arms_spec:
            val = pdict[key]["AARD_percent"]
            if val > 80:
                ax_a.annotate(
                    f"C0: {val:.0f}%",
                    xy=(79.0, y + dy),
                    xytext=(58.0, y + dy),
                    fontsize=6.6,
                    color=col,
                    va="center",
                    fontweight="bold",
                    arrowprops={"arrowstyle": "->", "color": col, "lw": 0.85},
                )
            else:
                ax_a.plot(
                    val,
                    y + dy,
                    marker=mkr,
                    color=col,
                    mfc=mfc,
                    ms=5.2 if _akey == "C4-heat" else 4.6,
                    mew=1.0,
                    ls="none",
                    zorder=4 if _akey == "C4-heat" else 3,
                )

    ax_a.axhline(3.5, color=BLUE, lw=0.75, ls="--", alpha=0.6)
    ax_a.set_yticks(range(len(cohort_rows)), [r[1] for r in cohort_rows])
    ax_a.set_ylim(len(cohort_rows) - 0.5, -0.55)
    ax_a.set_xlim(0, 80)
    ax_a.xaxis.set_major_locator(MultipleLocator(20))
    ax_a.set_xlabel("Mean absolute relative deviation, AARD (%)")
    ax_a.set_title("(a)  CESAR1 VLE & calorimetry benchmarks", loc="left")
    ax_a.grid(axis="x", alpha=0.25)
    ax_a.tick_params(axis="y", length=0)

    # Panel (b): Unloaded Fosbol Table 3 onset parity (24 rows, C4-heat)
    ax_b = fig.add_subplot(gs[0, 1])
    t3_rows = [r for r in c4_onsets if r["cohort"] == "Fosbol_T3"]
    for obs_solid, col, mkr, lbl in (
        ("ice", BLUE, "o", "Ice observed"),
        ("PZ·6H2O", GREEN, "s", "PZ$\\cdot$6H$_2$O observed"),
    ):
        sub = [
            (float(r["observed_K"]) - 273.15, float(r["T_first_K"]) - 273.15)
            for r in t3_rows
            if r["observed_solid"] == obs_solid
        ]
        if sub:
            ax_b.scatter(
                [p[0] for p in sub],
                [p[1] for p in sub],
                s=22,
                marker=mkr,
                facecolors=col,
                edgecolors="white",
                linewidths=0.45,
                label=lbl,
                zorder=4,
            )
    t_grid = np.linspace(-16, 44, 100)
    ax_b.fill_between(t_grid, t_grid - 2.0, t_grid + 2.0, color=LIGHT_BG, zorder=0)
    ax_b.plot(t_grid, t_grid, color=CHARCOAL, lw=0.9, zorder=1)
    ax_b.set_xlim(-16, 44)
    ax_b.set_ylim(-16, 44)
    ax_b.xaxis.set_major_locator(MultipleLocator(15))
    ax_b.yaxis.set_major_locator(MultipleLocator(15))
    ax_b.set_xlabel("Observed onset $T$ (°C)")
    ax_b.set_ylabel("Predicted onset $T$ (°C)")
    ax_b.set_title("(b)  Fosbøl T3 unloaded CESAR1 SLE", loc="left")
    ax_b.grid(True, alpha=0.25)
    sle_stats = c1["arms"]["C4-heat"]["unloaded_SLE_K"]
    ax_b.text(
        0.04,
        0.74,
        f"C4-heat (n={sle_stats['available']})\nMAE = {sle_stats['MAE']:.2f} K\nMatch = {sle_stats['solid_matches']}/{sle_stats['available']}",
        transform=ax_b.transAxes,
        fontsize=6.7,
        color=CHARCOAL,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#D0D7DE", "alpha": 0.92},
    )
    ax_b.legend(loc="lower right", fontsize=6.6, handletextpad=0.3, borderaxespad=0.3)

    # Panel (c): Loaded CESAR1 (26.6/12.8 wt%) hexahydrate boundary at 100 kPa
    ax_c = fig.add_subplot(gs[1, 1])
    for on_rows, col, ls, mkr, lbl in (
        (c4_onsets, BLUE, "-", "o", "C4-heat"),
        (c0_onsets, VERMILION, "--", "s", "C0 (zero-fit)"),
    ):
        pts = [
            (float(r["alpha"]), float(r["T_first_K"]) - 273.15)
            for r in on_rows
            if r["cohort"] == "loaded" and r["status"] == "available"
        ]
        ax_c.plot(
            [p[0] for p in pts],
            [p[1] for p in pts],
            color=col,
            ls=ls,
            lw=1.6,
            marker=mkr,
            ms=4.0,
            mfc="white" if col == VERMILION else col,
            label=lbl,
            zorder=4,
        )
    c4_loaded_rows = [r for r in c4_onsets if r["cohort"] == "loaded"]
    floor_c = round(min(float(r["search_lo_K"]) for r in c4_loaded_rows) - 273.15)
    alpha_undersat_min = min(
        float(x["alpha"])
        for x in c1["arms"]["C4-heat"]["loaded_SLE"]["all_onsets"]
        if x["status"] != "available"
    )
    morlando_alpha_min = get_morlando_precipitation_threshold(data)
    n_basis_solids = len(c1["solids_log_K_a_b_c"])
    floor_lbl = f"{floor_c:d}".replace("-", "−")
    ax_c.axhline(float(floor_c), color=SLATE, ls=":", lw=0.9)
    ax_c.text(
        0.01,
        floor_c + 1.5,
        f"Floor ({floor_lbl} °C): undersat. $\\alpha \\geq {alpha_undersat_min:.2f}$",
        fontsize=6.2,
        color=SLATE,
    )
    ax_c.axvspan(morlando_alpha_min, 0.96, color=TINT_WARN, alpha=0.95, zorder=0)
    ax_c.axvline(morlando_alpha_min, color=VERMILION, ls="--", lw=0.85, alpha=0.8)
    ax_c.text(
        0.78,
        24.5,
        f"Observed precipitation\n(Morlando $\\alpha > {morlando_alpha_min:.2f}$,\nsampling prevented)",
        fontsize=5.5,
        color=VERMILION,
        ha="center",
        va="center",
        zorder=5,
    )
    ax_c.text(
        0.785,
        7.0,
        f"Candidate H$^+$PZCOO$^-$·H$_2$O\nomitted from {n_basis_solids}-solid basis",
        fontsize=4.9,
        color=CHARCOAL,
        ha="center",
        va="center",
        bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#D5C4B4", "alpha": 0.94},
        zorder=5,
    )
    ax_c.set_xlim(-0.02, 0.96)
    ax_c.set_ylim(-12, 35)
    ax_c.xaxis.set_major_locator(MultipleLocator(0.2))
    ax_c.yaxis.set_major_locator(MultipleLocator(10))
    ax_c.set_xlabel("CO$_2$ loading (mol CO$_2$/mol total amine)")
    ax_c.set_ylabel("PZ$\\cdot$6H$_2$O onset (°C)")
    ax_c.set_title("(c)  Loaded CESAR1 hexahydrate boundary", loc="left")
    ax_c.grid(True, alpha=0.25)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.35, 0.99), fontsize=6.6, ncol=1, handlelength=1.7)

    leg_fig = [
        Line2D([], [], color=col, marker=mkr, mfc=mfc, ls="none", ms=5.2, mew=1.0, label=lab)
        for _k, _d, lab, col, mkr, mfc, _dy in arms_spec
    ] + [Patch(facecolor=TINT_CAL, edgecolor="none", label="Calibration cohort")]
    fig.legend(
        handles=leg_fig,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.50, -0.075),
        columnspacing=1.1,
        handletextpad=0.4,
    )
    return save_fig(fig, out_dir, "fig3_cesar1_vle_heat_sle")


# =============================================================================
# FIGURE 4: MDEA+PZ held-out transfer parity/AARD + 45/5 & 35/15 SLE SI maps
# =============================================================================
def build_fig4(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    mp = data["mdeapz_packet"]
    vle_rows = data["mdeapz_vle"]
    sle_grid = data["mdeapz_sle_grid"]
    sle_bounds = data["mdeapz_sle_bounds"]

    fig = plt.figure(figsize=(8.0, 5.85))
    gs = fig.add_gridspec(2, 2, height_ratios=(1.05, 1.0), wspace=0.30, hspace=0.38)

    # Panel (a): Strictly held-out Derks (84 rows) & Kamps/Bishnoi parity (M0 vs M2)
    ax_a = fig.add_subplot(gs[0, 0])
    p_min, p_max = 3e-2, 1.2e4
    gp = np.logspace(np.log10(p_min), np.log10(p_max), 200)
    ax_a.fill_between(gp, gp * 0.75, gp * 1.25, color=LIGHT_BG, zorder=0)
    ax_a.plot(gp, gp, color=CHARCOAL, lw=0.95, zorder=1)
    ax_a.plot(gp, gp * 2.0, color=SLATE, lw=0.7, ls=":", zorder=1)
    ax_a.plot(gp, gp * 0.5, color=SLATE, lw=0.7, ls=":", zorder=1)

    n_derks = int(mp["vle_metrics"]["M0"]["Derks"]["scored"])
    n_kamps = int(mp["vle_metrics"]["M0"]["Kamps"]["scored"])
    n_bishnoi = int(mp["vle_metrics"]["M0"]["Bishnoi"]["scored"])
    parity_series = [
        ("M0", "Derks", f"M0 Derks (held out, {n_derks})", BLUE, "o", BLUE, 20),
        ("M2", "Derks", f"M2 Derks (held out, {n_derks})", VERMILION, "^", "none", 22),
        ("M0", "Kamps", f"M0 Kamps ($P_{{\\mathrm{{tot}}}}$, {n_kamps})", GREEN, "s", GREEN, 22),
        ("M2", "Kamps", f"M2 Kamps (fitted, {n_kamps})", GREEN, "s", "none", 24),
        ("M0", "Bishnoi", f"M0 Bishnoi ({n_bishnoi})", PLUM, "D", PLUM, 18),
        ("M2", "Bishnoi", f"M2 Bishnoi (fitted, {n_bishnoi})", PLUM, "D", "none", 20),
    ]
    for arm, camp, lbl, col, mkr, mfc, sz in parity_series:
        pts = [
            (float(r["observed_kPa"]), float(r["predicted_kPa"]))
            for r in vle_rows
            if r["arm"] == arm and r["campaign"] == camp and r["observed_kPa"] and r["predicted_kPa"]
        ]
        ax_a.scatter(
            [p[0] for p in pts],
            [p[1] for p in pts],
            s=sz,
            marker=mkr,
            facecolors=mfc,
            edgecolors=col,
            linewidths=0.85,
            alpha=0.82,
            label=lbl,
            zorder=4 if arm == "M0" and camp == "Derks" else 3,
        )
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(p_min, p_max)
    ax_a.set_ylim(p_min, p_max)
    ax_a.set_xlabel("Observed pressure (kPa)")
    ax_a.set_ylabel("Predicted pressure (kPa)")
    ax_a.set_title("(a)  MDEA+PZ VLE parity (M0 vs. M2)", loc="left")
    ax_a.grid(True, which="major", alpha=0.25)
    ax_a.legend(loc="upper left", fontsize=6.2, handletextpad=0.3, labelspacing=0.2, borderaxespad=0.25)

    # Panel (b): Campaign AARD comparison (Round-4 M0 vs M2 vs A12 M0)
    ax_b = fig.add_subplot(gs[0, 1])
    camps = [
        ("Derks", f"Derks $P_{{\\mathrm{{CO_2}}}}$\n(held out, {n_derks})", False),
        ("Kamps", f"Kamps $P_{{\\mathrm{{tot}}}}$\n(M2 fit, {n_kamps})", True),
        ("Bishnoi", f"Bishnoi $P_{{\\mathrm{{CO_2}}}}$\n(M2 fit, {n_bishnoi})", True),
    ]
    r4_m0 = mp["vle_metrics"]["M0"]
    r4_m2 = mp["vle_metrics"]["M2"]
    a12_m0 = mp["a12_issue_466"]["vle_metrics"]["M0"]
    y_pos = np.arange(len(camps))
    arm_dots = [
        (r4_m0, "M0 Round 4 (selected, zero-fit)", BLUE, "o", BLUE, -0.20),
        (r4_m2, "M2 Round 4 (Kamps+Bishnoi fit)", VERMILION, "^", "white", 0.0),
        (a12_m0, "M0 prior A12 (zero-fit)", SLATE, "s", "white", 0.20),
    ]
    ax_b.axhspan(-0.44, 0.44, color=TINT_CAL, zorder=-2)
    for y, (ckey, _clab, _is_fit) in enumerate(camps):
        ax_b.plot(
            [a12_m0[ckey]["AARD_percent"], r4_m0[ckey]["AARD_percent"]],
            [y + 0.20, y - 0.20],
            color="#B8C4D0",
            lw=1.0,
            zorder=1,
        )
        for mdict, _mlab, col, mkr, mfc, dy in arm_dots:
            val = mdict[ckey]["AARD_percent"]
            ax_b.plot(val, y + dy, marker=mkr, color=col, mfc=mfc, ms=5.6, mew=1.05, ls="none", zorder=4)
            ax_b.text(val + 1.8, y + dy, f"{val:.1f}%", fontsize=6.7, color=col, va="center")
    ax_b.set_yticks(y_pos, [c[1] for c in camps])
    ax_b.set_ylim(len(camps) + 0.75, -0.55)
    ax_b.set_xlim(0, 98)
    ax_b.xaxis.set_major_locator(MultipleLocator(20))
    ax_b.set_xlabel("Pressure AARD (%)")
    ax_b.set_title("(b)  Held-out Derks transfer vs. fitted M2", loc="left")
    ax_b.grid(axis="x", alpha=0.25)
    ax_b.tick_params(axis="y", length=0)
    leg_b = [
        Line2D([], [], color=col, marker=mkr, mfc=mfc, ls="none", ms=5.2, mew=1.0, label=lab)
        for _d, lab, col, mkr, mfc, _dy in arm_dots
    ]
    ax_b.legend(
        handles=leg_b,
        loc="lower center",
        bbox_to_anchor=(0.50, 0.01),
        fontsize=6.5,
        handletextpad=0.35,
        labelspacing=0.24,
        frameon=True,
        facecolor="white",
        edgecolor="#DCE1E6",
    )

    # Panels (c) & (d): M0 crystallization saturation index log10(Q/K) maps for 45/5 and 35/15 wt%
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1], sharey=ax_c)
    alphas = sorted({float(r["alpha"]) for r in sle_grid if r["arm"] == "M0"})
    temps_c = sorted({float(r["T_K"]) - 273.15 for r in sle_grid if r["arm"] == "M0"})
    norm = mcolors.TwoSlopeNorm(vmin=-4.0, vcenter=0.0, vmax=3.0)
    cmap = plt.get_cmap("RdBu_r")

    mp_margins = {(m["arm"], m["stock"], m["loading"]): m for m in mp["solids"]["margins"]}
    last_mesh = None
    for ax, stock, tag in ((ax_c, "45/5", "c"), (ax_d, "35/15", "d")):
        mat = np.full((len(temps_c), len(alphas)), np.nan)
        t_idx = {round(t, 2): i for i, t in enumerate(temps_c)}
        a_idx = {round(a, 4): j for j, a in enumerate(alphas)}
        for r in sle_grid:
            if r["arm"] == "M0" and r["stock"] == stock:
                i = t_idx[round(float(r["T_K"]) - 273.15, 2)]
                j = a_idx[round(float(r["alpha"]), 4)]
                mat[i, j] = float(r["SI_PZ·6H2O_decades"])
        A, T = np.meshgrid(alphas, temps_c)
        last_mesh = ax.pcolormesh(A, T, mat, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
        # Overlay exact PZ·6H2O saturation boundary (SI = 0) from sle_boundaries.csv
        b_pts = []
        for r in sle_bounds:
            if r["arm"] == "M0" and r["stock"] == stock and r["solid"] == "PZ·6H2O" and r["status"] == "crosses":
                c_list = json.loads(r["crossings"])
                if c_list:
                    b_pts.append((float(r["alpha"]), max(c["T_K"] for c in c_list) - 273.15))
        b_pts.sort()
        if b_pts:
            ax.plot(
                [p[0] for p in b_pts],
                [p[1] for p in b_pts],
                color=CHARCOAL,
                lw=1.8,
                ls="-",
                label="PZ$\\cdot$6H$_2$O boundary (SI = 0)",
                zorder=5,
            )
            t_unl = float(mp_margins[("M0", stock, "unloaded")]["highest_crossing"]["T_K"]) - 273.15
            t_lod = float(mp_margins[("M0", stock, "loaded")]["highest_crossing"]["T_K"]) - 273.15
            ax.text(
                0.97,
                0.96,
                f"Max crossing:\n{t_unl:.1f} °C (α=0)\n{t_lod:.1f} °C (loaded)",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=6.5,
                color=CHARCOAL,
                bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#CCCCCC", "alpha": 0.93},
            )
        ax.axhline(40.0, color="white", ls="--", lw=1.0, alpha=0.92, zorder=4)
        ax.text(
            0.79,
            37.0,
            "40 °C absorber",
            fontsize=6.5,
            color="white",
            fontweight="bold",
            ha="right",
            va="top",
            zorder=5,
        )
        if stock == "45/5":
            si_40_m0 = next(
                float(r["SI_PZ·6H2O_decades"])
                for r in sle_grid
                if r["arm"] == "M0"
                and r["stock"] == "45/5"
                and abs(float(r["T_K"]) - 313.15) < 0.01
                and abs(float(r["alpha"]) - 0.25) < 0.001
            )
            si_40_lbl = f"SI = {si_40_m0:.2f}".replace("-", "−")
            ax.plot(0.25, 40.0, marker="o", color=CHARCOAL, mfc="white", ms=4.8, mew=1.05, zorder=6)
            ax.annotate(
                si_40_lbl,
                xy=(0.25, 40.0),
                xytext=(0.22, 53.0),
                fontsize=6.5,
                color=CHARCOAL,
                ha="center",
                arrowprops={"arrowstyle": "->", "color": "white", "lw": 0.8},
                bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#CCCCCC", "alpha": 0.92},
            )
        ax.set_xlim(-0.025, 0.825)
        ax.set_ylim(-12.5, 65.0)
        ax.xaxis.set_major_locator(MultipleLocator(0.2))
        ax.yaxis.set_major_locator(MultipleLocator(15))
        ax.set_xlabel("CO$_2$ loading (mol CO$_2$/mol total amine)")
        ax.set_title(f"({tag})  {stock} wt% MDEA+PZ (M0) PZ$\\cdot$6H$_2$O SI", loc="left")

    ax_c.set_ylabel("Temperature (°C)")
    ax_d.tick_params(labelleft=False)
    cbar = fig.colorbar(last_mesh, ax=[ax_c, ax_d], pad=0.025, fraction=0.032, aspect=22)
    cbar.set_label("$\\log_{10}(Q/K)$ (decades; >0 supersaturated)", fontsize=7.6)
    cbar.set_ticks([-4, -2, 0, 1, 2, 3])
    return save_fig(fig, out_dir, "fig4_mdeapz_transfer_and_sle")


# =============================================================================
# FIGURE 5: Non-PZ blends VLE parity/AARD + full 8-temperature TPD stability map
# =============================================================================
def build_fig5(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    vle_pts = data["nonpz_ledger"]["vle_points"]
    vle_metrics = data["nonpz_vle_metrics"]
    tpd_grid = data["nonpz_tpd_grid"]
    nonpz_pkt = data["nonpz_packet"]

    fig = plt.figure(figsize=(9.0, 5.05))
    gs = fig.add_gridspec(2, 2, width_ratios=(1.02, 1.38), height_ratios=(1.15, 0.95), wspace=0.52, hspace=0.42)

    # Panel (a): Pressure parity across non-PZ blends
    ax_a = fig.add_subplot(gs[0, 0])
    p_min, p_max = 1e-2, 2e3
    gp = np.logspace(np.log10(p_min), np.log10(p_max), 200)
    ax_a.fill_between(gp, gp * 0.75, gp * 1.25, color=LIGHT_BG, zorder=0)
    ax_a.plot(gp, gp, color=CHARCOAL, lw=0.9, zorder=1)
    ax_a.plot(gp, gp * 2.0, color=SLATE, lw=0.65, ls=":", zorder=1)
    ax_a.plot(gp, gp * 0.5, color=SLATE, lw=0.65, ls=":", zorder=1)

    vle_series = [
        ("MEA+MDEA", "three_pair_fit", None, "MEA+MDEA 3-pair (cal.)", BLUE, "o", BLUE),
        ("MEA+MDEA", "transfer", None, "MEA+MDEA transfer", SLATE, "s", "none"),
        ("DEA+MDEA", "zero_fit", None, "DEA+MDEA zero-fit", GREEN, "D", GREEN),
        ("MEA+AMP", "zero_fit", "9/21 wt%", "MEA+AMP 9/21 zero-fit", VERMILION, "^", "none"),
        ("MEA+AMP", "zero_fit", "15/15 wt%", "MEA+AMP 15/15 zero-fit", AMBER, "v", "none"),
        ("MEA+AMP", "zero_fit", "21/9 wt%", "MEA+AMP 21/9 zero-fit", PLUM, "x", PLUM),
    ]
    outlier_pt = None
    for blend, arm, comp, lbl, col, mkr, mfc in vle_series:
        pts = []
        for r in vle_pts:
            if r["blend"] == blend and r["arm"] == arm and (comp is None or r["composition"] == comp):
                obs = float(r["observed_kPa"])
                pred = float(r["predicted_kPa"])
                pts.append((obs, pred))
                if blend == "MEA+AMP" and arm == "zero_fit" and comp == "21/9 wt%" and obs < 0.05:
                    outlier_pt = (obs, pred)
        is_x = mkr == "x"
        ax_a.scatter(
            [p[0] for p in pts],
            [p[1] for p in pts],
            s=17 if not is_x else 20,
            marker=mkr,
            color=col if is_x else None,
            facecolors=col if is_x else mfc,
            edgecolors=None if is_x else col,
            linewidths=0.85,
            alpha=0.84,
            label=lbl,
            zorder=4 if arm == "three_pair_fit" else 3,
        )
    metric_lookup = {(r["blend"], r["arm"], r["composition"], r["subset"]): float(r["aard_pct"]) for r in vle_metrics}
    omit_val = metric_lookup[("MEA+AMP", "zero_fit", "21/9 wt%", "omit 0.025 kPa")]
    if outlier_pt is not None:
        ax_a.annotate(
            f"{outlier_pt[0]:.3f} kPa pt\n(omit: {omit_val:.1f}%)",
            xy=outlier_pt,
            xytext=(3.2, 0.032),
            fontsize=6.3,
            color=PLUM,
            ha="left",
            arrowprops={"arrowstyle": "->", "color": PLUM, "lw": 0.75},
            bbox={"boxstyle": "round,pad=0.16", "facecolor": "white", "edgecolor": "#E0D4E8", "alpha": 0.92},
        )
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(p_min, p_max)
    ax_a.set_ylim(p_min, p_max)
    ax_a.set_xlabel("Observed $P_{\\mathrm{CO_2}}$ (kPa)")
    ax_a.set_ylabel("Predicted $P_{\\mathrm{CO_2}}$ (kPa)")
    ax_a.set_title("(a)  Non-PZ blend $P_{\\mathrm{CO_2}}$ parity", loc="left")
    ax_a.grid(True, which="major", alpha=0.25)
    ax_a.legend(loc="upper left", fontsize=5.9, handletextpad=0.25, labelspacing=0.18, borderaxespad=0.22)

    # Panel (b): Non-PZ VLE AARD summary
    ax_b = fig.add_subplot(gs[1, 0])
    aard_rows = [
        ("MEA+MDEA 3-pair [Cal.]", ("MEA+MDEA", "three_pair_fit", "2 M + 2 M", "all rows"), BLUE, "o", True),
        ("MEA+MDEA transfer", ("MEA+MDEA", "transfer", "2 M + 2 M", "all rows"), SLATE, "s", False),
        ("DEA+MDEA zero-fit", ("DEA+MDEA", "zero_fit", "2 M + 2 M", "all rows"), GREEN, "D", False),
        ("MEA+AMP 9/21 zero-fit", ("MEA+AMP", "zero_fit", "9/21 wt%", "all rows"), VERMILION, "^", False),
        ("MEA+AMP 15/15 zero-fit", ("MEA+AMP", "zero_fit", "15/15 wt%", "all rows"), AMBER, "v", False),
        ("MEA+AMP 21/9 (all / −1 pt)", ("MEA+AMP", "zero_fit", "21/9 wt%", "all rows"), PLUM, "x", False),
    ]
    for y, (_lbl, key, col, mkr, is_cal) in enumerate(aard_rows):
        if is_cal:
            ax_b.axhspan(y - 0.44, y + 0.44, color=TINT_CAL, zorder=-2)
        val = metric_lookup[key]
        ax_b.hlines(y, 0, val, color=col, lw=1.4, alpha=0.35, zorder=1)
        ax_b.plot(
            val,
            y,
            marker=mkr,
            color=col,
            mfc=col if is_cal or mkr in ("D", "x") else "white",
            ms=5.2,
            mew=1.05,
            ls="none",
            zorder=4,
        )
        ax_b.text(val + 2.0, y, f"{val:.1f}%", fontsize=6.6, color=col, va="center")
        if key[2] == "21/9 wt%":
            ax_b.plot(omit_val, y, marker="o", color=PLUM, mfc="white", ms=4.8, mew=1.0, ls="none", zorder=5)
            ax_b.text(omit_val + 1.5, y - 0.34, f"{omit_val:.1f}% (−1)", fontsize=6.1, color=PLUM, va="bottom")
    ax_b.set_yticks(range(len(aard_rows)), [r[0] for r in aard_rows])
    ax_b.set_ylim(len(aard_rows) - 0.5, -0.55)
    ax_b.set_xlim(0, 125)
    ax_b.xaxis.set_major_locator(MultipleLocator(25))
    ax_b.set_xlabel("Pressure AARD (%)")
    ax_b.set_title("(b)  VLE AARD by blend cohort", loc="left")
    ax_b.grid(axis="x", alpha=0.25)
    ax_b.tick_params(axis="y", length=0)

    # Panel (c): Full 8-temperature TPD stability domain map (MEA+MDEA 3-pair vs clean blends)
    ax_c = fig.add_subplot(gs[:, 1])
    mm_grid = [
        r for r in tpd_grid if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "grid"
    ]
    temps_k = sorted({round(float(r["T_K"]), 2) for r in mm_grid})
    alphas = sorted({round(float(r["alpha"]), 4) for r in mm_grid})
    depth_mat = np.zeros((len(temps_k), len(alphas)))
    pfac_count = np.zeros((len(temps_k), len(alphas)), dtype=int)
    t_map = {t: i for i, t in enumerate(temps_k)}
    a_map = {a: j for j, a in enumerate(alphas)}
    for r in mm_grid:
        i = t_map[round(float(r["T_K"]), 2)]
        j = a_map[round(float(r["alpha"]), 4)]
        if int(r["n_descents"]) > 0 and r["min_descent_over_RT"]:
            pfac_count[i, j] += 1
            depth = -float(r["min_descent_over_RT"])
            if depth > depth_mat[i, j]:
                depth_mat[i, j] = depth

    masked_depth = np.ma.masked_where(pfac_count == 0, depth_mat)
    # Draw clean background grid first for clear states
    clear_bg = np.ones_like(depth_mat)
    ax_c.imshow(
        clear_bg,
        origin="lower",
        aspect="auto",
        cmap=mcolors.ListedColormap(["#F2F4F7"]),
        extent=[-0.5, len(alphas) - 0.5, -0.5, len(temps_k) - 0.5],
        zorder=0,
    )
    im = ax_c.imshow(
        masked_depth,
        origin="lower",
        aspect="auto",
        cmap="YlOrRd",
        norm=mcolors.LogNorm(vmin=3e-4, vmax=0.25),
        extent=[-0.5, len(alphas) - 0.5, -0.5, len(temps_k) - 0.5],
        zorder=2,
    )
    # Mark subtle cell gridlines and single-pressure vs both-pressure markers
    for x_edge in np.arange(-0.5, len(alphas), 1.0):
        ax_c.axvline(x_edge, color="white", lw=0.7, zorder=3)
    for y_edge in np.arange(-0.5, len(temps_k), 1.0):
        ax_c.axhline(y_edge, color="white", lw=0.7, zorder=3)
    for i in range(len(temps_k)):
        for j in range(len(alphas)):
            if pfac_count[i, j] == 1:
                ax_c.text(j, i, "1", ha="center", va="center", fontsize=6.0, color=CHARCOAL, zorder=4)
            elif pfac_count[i, j] == 2:
                ax_c.text(j, i, "2", ha="center", va="center", fontsize=6.0, color="white" if depth_mat[i, j] > 0.025 else CHARCOAL, fontweight="bold", zorder=4)

    # Highlight top-temperature stability status dynamically from mm_grid
    t_top = temps_k[-1]
    top_rows = [r for r in mm_grid if abs(float(r["T_K"]) - t_top) < 1e-6]
    top_desc = sum(1 for r in top_rows if int(r["n_descents"]) > 0)
    top_total = len(top_rows)
    if top_total > 0 and top_desc == 0:
        top_color = GREEN
        top_status_lbl = f"{t_top:.2f} K ({t_top - 273.15:.0f} °C): {top_desc}/{top_total} — complete clearing"
    else:
        top_color = VERMILION
        top_status_lbl = f"{t_top:.2f} K ({t_top - 273.15:.0f} °C): {top_desc}/{top_total} descending"
    ax_c.axhline(len(temps_k) - 1.5, color=top_color, lw=1.4, ls="--", zorder=5)
    ax_c.text(
        (len(alphas) - 1) / 2.0,
        len(temps_k) - 1,
        top_status_lbl,
        ha="center",
        va="center",
        fontsize=6.8,
        color=top_color,
        fontweight="bold",
        zorder=6,
    )

    # Mark 40 C rich absorber duty parent dynamically from tpd_grid
    mm_duty = [
        r for r in tpd_grid
        if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "duty" and int(r["n_descents"]) > 0
    ]
    if mm_duty:
        a_duty = float(mm_duty[0]["alpha"])
        d_duty = float(mm_duty[0]["min_descent_over_RT"])
        j_pos = (a_duty - alphas[0]) / (alphas[1] - alphas[0])
        ax_c.plot(j_pos, 0.0, marker="D", color=BLUE, mfc="white", ms=6.2, mew=1.4, zorder=7)
        ax_c.annotate(
            f"Duty rich parent\n(α={a_duty:.3f}, {d_duty:.6f} RT)",
            xy=(j_pos, 0.0),
            xytext=(j_pos - 2.3, 2.05),
            fontsize=6.4,
            color=BLUE,
            ha="center",
            arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 0.9},
            bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": BLUE, "alpha": 0.93},
            zorder=8,
        )

    ax_c.set_xticks(range(0, len(alphas), 2), [f"{alphas[j]:.2f}" for j in range(0, len(alphas), 2)])
    ax_c.set_yticks(range(len(temps_k)), [f"{t - 273.15:.0f} °C ({t:.0f} K)" for t in temps_k])
    ax_c.set_xlabel("CO$_2$ loading, $\\alpha$ (mol CO$_2$/mol total amine)")
    ax_c.set_ylabel("Temperature")
    ax_c.set_title(f"(c)  MEA+MDEA 3-pair TPD map (15/35 wt%, {len(mm_grid)} grid states)", loc="left")

    cbar = fig.colorbar(im, ax=ax_c, pad=0.025, fraction=0.042, aspect=24)
    cbar.set_label("Deepest dense-liquid descent, $-\\min(\\mathrm{TPD}/RT)$", fontsize=7.4)

    # Full-census summary strip directly from packet_nonpz_blends.json (take largest total per blend/arm = full census)
    full_census: dict[tuple[str, str], dict[str, Any]] = {}
    for c in nonpz_pkt["tpd_census"]:
        key = (c["blend"], c["arm"])
        if key not in full_census or c["total"] > full_census[key]["total"]:
            full_census[key] = c
    c_mm = full_census[("MEA+MDEA", "three_pair_fit")]
    c_dm = full_census[("DEA+MDEA", "zero_fit")]
    c_ma = full_census[("MEA+AMP", "zero_fit")]
    n_pfac = len({r["pressure_factor"] for r in mm_grid})
    n_temps = len(temps_k)
    n_ma_stocks = len(
        {
            (round(float(r["wt1_pct"]), 1), round(float(r["wt2_pct"]), 1))
            for r in tpd_grid
            if r["blend"] == "MEA+AMP" and r["arm"] == "zero_fit"
        }
    )
    dm_status = f"clear all {n_temps} T" if c_dm["descent_states"] == 0 else f"{c_dm['descent_states']} descents"
    ma_status = f"clear all {n_temps} T" if c_ma["descent_states"] == 0 else f"{c_ma['descent_states']} descents"
    summary_txt = (
        f"Full census:  MEA+MDEA 3-pair = {c_mm['descent_states']}/{c_mm['total']} descents "
        f"(cell numbers: 1 or {n_pfac} of {n_pfac} pressure factors)   |   "
        f"DEA+MDEA zero-fit = {c_dm['descent_states']}/{c_dm['total']} ({dm_status})   |   "
        f"MEA+AMP zero-fit = {c_ma['descent_states']}/{c_ma['total']} across {n_ma_stocks} stocks ({ma_status})"
    )
    fig.text(0.50, -0.045, summary_txt, ha="center", fontsize=7.0, color=CHARCOAL)
    return save_fig(fig, out_dir, "fig5_nonpz_blends_and_tpd_map")


# =============================================================================
# Helper: collect authoritative 11-solvent (+ 2 comparison) stripper duty rows
# =============================================================================
def collect_unified_duties(data: dict[str, Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Assemble exact Q_des/Q_sens/Q_vap/Q_total + TPD counts from retained CSVs & packet."""
    p2_by_id = {s["id"]: s for s in data["paper2_packet"]["systems"]}
    single_rows = data["single_duty"]
    pz_rows = data["pz_duty_csv"]
    c4_rows = data["cesar1_c4_duty"]
    c5_rows = data["cesar1_c5_duty"]
    mp_rows = data["mdeapz_duty"]
    nonpz_rows = data["nonpz_duty"]
    nonpz_tpd = data["nonpz_tpd_grid"]

    def extract_by_temp(rows: list[dict[str, str]], case_name: str) -> dict[int, dict[str, float]]:
        out: dict[int, dict[str, float]] = {}
        for r in rows:
            if r["case"] == case_name:
                t_c = round(float(r["T_strip_K"]) - 273.15)
                out[t_c] = {
                    "Q_des": float(r["Q_des_GJ_t"]),
                    "Q_sens": float(r["Q_sens_GJ_t"]),
                    "Q_vap": float(r["Q_vap_GJ_t"]),
                    "Q_tot": float(r["Q_total_GJ_t"]),
                    "alpha_rich": float(r["alpha_rich"]),
                    "alpha_lean": float(r["alpha_lean"]),
                }
        if set(out.keys()) != {110, 120, 130}:
            raise ValueError(f"Incomplete temperatures for {case_name}: {sorted(out.keys())}")
        return out

    # Duty-parent TPD counts from exact source records
    def duty_tpd_count(sys_id: str) -> tuple[int, int, tuple[int, int] | None]:
        sys_rec = p2_by_id[sys_id]
        if sys_id == "mea-amp-zero-fit":
            rows_15 = [
                r for r in nonpz_tpd
                if r["blend"] == "MEA+AMP" and r["arm"] == "zero_fit" and r["cohort"] == "duty" and int(round(float(r["wt1_pct"]))) == 15
            ]
            rows_all = [
                r for r in nonpz_tpd
                if r["blend"] == "MEA+AMP" and r["arm"] == "zero_fit" and r["cohort"] == "duty"
            ]
            d15 = sum(1 for r in rows_15 if int(r["n_descents"]) > 0)
            t15 = len(rows_15)
            all_desc = sum(1 for r in rows_all if int(r["n_descents"]) > 0)
            all_tot = len(rows_all)
            # Cross-check 15/15 stock duty TPD against signed paper2_packet.json
            if "Duty endpoint TPD" in sys_rec["cohorts"]:
                c = sys_rec["cohorts"]["Duty endpoint TPD"]
                if (d15, t15) != (int(c["tpd_descents"]), int(c["tpd_available"])):
                    raise ValueError(
                        f"MEA+AMP 15/15 duty TPD mismatch: {(d15, t15)} != {(c['tpd_descents'], c['tpd_available'])}"
                    )
            # Cross-check three-stock duty TPD count against packet_nonpz_blends.json
            pkt_ma_duty = next(
                c for c in data["nonpz_packet"]["tpd_census"]
                if c["blend"] == "MEA+AMP" and c["arm"] == "zero_fit" and c.get("cohort") == "duty"
            )
            if (all_desc, all_tot) != (int(pkt_ma_duty["descent_states"]), int(pkt_ma_duty["total"])):
                raise ValueError(
                    f"MEA+AMP 3-stock duty TPD mismatch: {(all_desc, all_tot)} != "
                    f"{(pkt_ma_duty['descent_states'], pkt_ma_duty['total'])}"
                )
            return d15, t15, (all_desc, all_tot)
        if "Duty endpoint TPD" in sys_rec["cohorts"]:
            c = sys_rec["cohorts"]["Duty endpoint TPD"]
            return int(c["tpd_descents"]), int(c["tpd_available"]), None
        if sys_id == "mea-mdea-three-pair":
            rows = [r for r in nonpz_tpd if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "duty"]
            return sum(1 for r in rows if int(r["n_descents"]) > 0), len(rows), None
        if sys_id == "dea-mdea-zero-fit":
            rows = [r for r in nonpz_tpd if r["blend"] == "DEA+MDEA" and r["arm"] == "zero_fit" and r["cohort"] == "duty"]
            return sum(1 for r in rows if int(r["n_descents"]) > 0), len(rows), None
        m = sys_rec["metrics"]
        return int(m["tpd_descents"]), int(m["tpd_available"]), None

    selected_specs = [
        ("amp-fit-a", "AMP Fit A", "30", single_rows, "AMP", "single"),
        ("mea-mdea-three-pair", "MEA + MDEA 3-pair", "15/35", nonpz_rows, "MEA+MDEA three_pair_fit 15/35 wt%", "nonpz"),
        ("dea-mdea-zero-fit", "DEA + MDEA zero-fit", "15/35", nonpz_rows, "DEA+MDEA zero_fit 15/35 wt%", "nonpz"),
        ("cesar1-round4-c4-heat", "CESAR1 C4-heat", "26.6/12.8", c4_rows, "C4-heat", "pz_blend"),
        ("mea-amp-zero-fit", "MEA + AMP zero-fit", "15/15", nonpz_rows, "MEA+AMP zero_fit 15/15 wt%", "nonpz"),
        ("mea-pas-prime", "MEA PAS′", "30", single_rows, "MEA PAS′", "single"),
        ("mea-p0", "MEA P0", "30", single_rows, "MEA P0", "single"),
        ("pz-round4", "PZ Round 4", "30.1", pz_rows, "PZ Round 4", "pz"),
        ("dea-fit-a", "DEA Fit A", "30", single_rows, "DEA", "single"),
        ("mdea-fit-a", "MDEA Fit A", "50", single_rows, "MDEA", "single"),
        ("mdea-pz-round4-m0", "MDEA + PZ M0", "45/5", mp_rows, "M0", "pz_blend"),
    ]
    comp_specs = [
        ("cesar1-round4-c5-dicarb", "CESAR1 C5-dicarb", "26.6/12.8", c5_rows, "C5-dicarb", "pz_blend"),
        ("mdea-pz-round4-m2", "MDEA + PZ M2", "45/5", mp_rows, "M2", "pz_blend"),
    ]

    def build_entries(specs: list[tuple[Any, ...]]) -> list[dict[str, Any]]:
        entries = []
        for sys_id, label, wt_str, rows, case_name, family in specs:
            by_t = extract_by_temp(rows, case_name)
            sys_rec = p2_by_id[sys_id]
            m = sys_rec["metrics"]
            # Cross-check totals against signed paper2_packet.json
            for t_c, key in ((110, "duty_110_gj_t"), (120, "duty_120_gj_t"), (130, "duty_130_gj_t")):
                if abs(by_t[t_c]["Q_tot"] - float(m[key])) > 1e-6:
                    raise ValueError(f"Duty mismatch for {sys_id} at {t_c} C: {by_t[t_c]['Q_tot']} vs {m[key]}")
            d_desc, d_avail, three_stock_duty = duty_tpd_count(sys_id)
            entries.append(
                {
                    "id": sys_id,
                    "label": label,
                    "wt": wt_str,
                    "family": family,
                    "duties": by_t,
                    "duty_tpd_descents": d_desc,
                    "duty_tpd_available": d_avail,
                    "three_stock_duty_tpd": three_stock_duty,
                    "wider_tpd_descents": int(m["tpd_descents"]),
                    "wider_tpd_available": int(m["tpd_available"]),
                    "wider_tpd_total": int(m["tpd_total"]),
                    "conditional": d_desc > 0,
                }
            )
        return entries

    selected = sorted(build_entries(selected_specs), key=lambda e: e["duties"][110]["Q_tot"])
    comparisons = build_entries(comp_specs)
    return selected, comparisons


# =============================================================================
# FIGURE 6: Master unified 11-solvent stripper duties (120 C stack + 110-130 C)
# =============================================================================
def build_fig6(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    apply_pub_style()
    selected, _comparisons = collect_unified_duties(data)

    fig = plt.figure(figsize=(8.4, 5.05))
    gs = fig.add_gridspec(1, 2, width_ratios=(1.32, 1.05), wspace=0.14)

    # Panel (a): 120 C stacked horizontal bars (desorption / sensible / water vaporization)
    ax_a = fig.add_subplot(gs[0, 0])
    y_pos = np.arange(len(selected))
    q_des = np.array([e["duties"][120]["Q_des"] for e in selected])
    q_sens = np.array([e["duties"][120]["Q_sens"] for e in selected])
    q_vap = np.array([e["duties"][120]["Q_vap"] for e in selected])
    q_tot = np.array([e["duties"][120]["Q_tot"] for e in selected])

    bar_h = 0.64
    ax_a.barh(y_pos, q_des, height=bar_h, color=BLUE, edgecolor="white", linewidth=0.6, label="Desorption ($Q_{\\mathrm{des}}$)")
    ax_a.barh(
        y_pos,
        q_sens,
        left=q_des,
        height=bar_h,
        color=AMBER,
        edgecolor="white",
        linewidth=0.6,
        label="Sensible heat ($Q_{\\mathrm{sens}}$)",
    )
    ax_a.barh(
        y_pos,
        q_vap,
        left=q_des + q_sens,
        height=bar_h,
        color=GREEN,
        edgecolor="white",
        linewidth=0.6,
        hatch="///",
        label="Water vaporization ($Q_{\\mathrm{vap}}$)",
    )

    for i, e in enumerate(selected):
        tot_str = f"{q_tot[i]:.3f}" + ("†" if e["conditional"] else "")
        badge = f"[{e['duty_tpd_descents']}/{e['duty_tpd_available']} TPD]" if e["conditional"] else "[Clear]"
        ax_a.text(
            q_tot[i] + 0.045,
            i,
            tot_str,
            va="center",
            ha="left",
            fontsize=7.3,
            fontweight="bold",
            color=VERMILION if e["conditional"] else CHARCOAL,
        )
        ax_a.text(
            q_tot[i] + 0.54,
            i,
            badge,
            va="center",
            ha="left",
            fontsize=6.5,
            color=VERMILION if e["conditional"] else GREEN,
            fontweight="bold" if e["conditional"] else "normal",
        )
        if e["conditional"]:
            ax_a.axhspan(i - 0.45, i + 0.45, color=TINT_WARN, zorder=-2)

    y_labels = [f"{e['label']} ({e['wt']}%)" for e in selected]
    ax_a.set_yticks(y_pos, y_labels)
    ax_a.set_ylim(len(selected) - 0.45, -0.55)
    ax_a.set_xlim(0, 4.10)
    ax_a.xaxis.set_major_locator(MultipleLocator(0.5))
    ax_a.set_xlabel("Stripper screening duty at 120 °C (GJ/t CO$_2$)")
    ax_a.set_title("(a)  120 °C duty breakdown (ranked by 110 °C total)", loc="left")
    ax_a.grid(axis="x", alpha=0.25)
    ax_a.tick_params(axis="y", length=0)
    ax_a.legend(loc="lower center", bbox_to_anchor=(0.48, -0.19), ncol=3, fontsize=7.0, handlelength=1.4, columnspacing=0.8)

    # Panel (b): 110 -> 120 -> 130 C trajectories across all 11 arms with uncluttered direct labels
    ax_b = fig.add_subplot(gs[0, 1])
    temps = [110, 120, 130]
    fam_style = {
        "single": (SLATE, "--", "o"),
        "nonpz": (GREEN, "-", "s"),
        "pz": (PLUM, "-.", "D"),
        "pz_blend": (BLUE, "-", "^"),
    }
    ax_b.axvspan(125.0, 132.5, color=TINT_WARN, alpha=0.85, zorder=-2)
    ax_b.axvline(125.0, color=VERMILION, ls=":", lw=0.85, alpha=0.75)
    ax_b.text(128.75, 3.07, "130 °C donor\nreaction extrap.", fontsize=6.2, color=VERMILION, ha="center", va="top")

    end_items = []
    for e in selected:
        col, ls, mkr = fam_style[e["family"]]
        if e["conditional"]:
            col = VERMILION
            ls = ":"
        ys = [e["duties"][t]["Q_tot"] for t in temps]
        ax_b.plot(
            temps,
            ys,
            color=col,
            ls=ls,
            lw=1.45,
            marker=mkr,
            ms=3.8,
            mfc="white" if e["family"] == "single" else col,
            zorder=4 if e["family"] in ("pz", "pz_blend") or e["conditional"] else 3,
        )
        short = (
            e["label"]
            .replace(" zero-fit", "")
            .replace(" Fit A", "")
            .replace(" Round 4", "")
            .replace(" 3-pair", "†")
            .replace(" C4-heat", "")
        )
        end_items.append((ys[-1], short, col))

    # Non-overlapping right-hand direct label placement via greedy minimum-gap relaxation
    end_items.sort(key=lambda item: item[0])
    placed_y = [item[0] for item in end_items]
    min_gap = 0.036
    for _ in range(40):
        for i in range(1, len(placed_y)):
            if placed_y[i] - placed_y[i - 1] < min_gap:
                mid = 0.5 * (placed_y[i] + placed_y[i - 1])
                placed_y[i - 1] = mid - 0.5 * min_gap
                placed_y[i] = mid + 0.5 * min_gap
    for (true_y, short, col), lab_y in zip(end_items, placed_y, strict=True):
        ax_b.plot([130.5, 132.2], [true_y, lab_y], color=col, lw=0.6, alpha=0.65)
        ax_b.text(132.6, lab_y, f"{short} ({true_y:.2f})", fontsize=6.5, color=col, va="center", ha="left")

    ax_b.set_xlim(108.5, 146.0)
    ax_b.set_ylim(2.35, 3.09)
    ax_b.set_xticks([110, 120, 130])
    ax_b.set_xticklabels(["110 °C", "120 °C", "130 °C"])
    ax_b.yaxis.set_major_locator(MultipleLocator(0.1))
    ax_b.set_xlabel("Stripper temperature (°C)")
    ax_b.set_ylabel("Total screening duty (GJ/t CO$_2$)")
    ax_b.set_title("(b)  110–130 °C duty trajectories", loc="left")
    ax_b.grid(True, alpha=0.25)

    leg_b = [
        Line2D([], [], color=BLUE, ls="-", marker="^", ms=4.2, label="PZ blends"),
        Line2D([], [], color=PLUM, ls="-.", marker="D", ms=4.0, label="PZ"),
        Line2D([], [], color=GREEN, ls="-", marker="s", ms=4.0, label="Non-PZ (clear)"),
        Line2D([], [], color=VERMILION, ls=":", marker="s", ms=4.0, label="MEA+MDEA†"),
        Line2D([], [], color=SLATE, ls="--", marker="o", mfc="white", ms=4.0, label="Single amines"),
    ]
    ax_b.legend(handles=leg_b, loc="lower center", bbox_to_anchor=(0.45, -0.22), ncol=3, fontsize=6.6, handlelength=1.6, columnspacing=0.7)

    mm_entry = next(e for e in selected if e["id"] == "mea-mdea-three-pair")
    mm_duty_row = next(
        r
        for r in data["nonpz_tpd_grid"]
        if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "duty" and int(r["n_descents"]) > 0
    )
    mm_duty_tc = round(float(mm_duty_row["T_K"]) - 273.15)
    mm_duty_depth = f"{float(mm_duty_row['min_descent_over_RT']):.6f}".replace("-", "−")
    n_pz_rxns, pz_rxn_upper_k = get_pz_reaction_upper_bound(data)
    fig.text(
        0.50,
        -0.115,
        f"† MEA+MDEA 3-pair shares a {mm_duty_tc} °C rich absorber parent with a shallow TPD descent "
        f"({mm_duty_depth} RT; {mm_entry['wider_tpd_descents']}/{mm_entry['wider_tpd_total']} wider census). "
        f"130 °C values extrapolate donor organic reaction laws (e.g., PZ upper bound {pz_rxn_upper_k} K across all {n_pz_rxns} reactions).",
        ha="center",
        fontsize=6.8,
        color=CHARCOAL,
    )
    return save_fig(fig, out_dir, "fig6_unified_11solvent_duties")


# =============================================================================
# TABLES 1-4 (LaTeX booktabs + combined Markdown)
# =============================================================================
def fmt_param(val: float, *, is_sigma: bool = False, is_large: bool = False) -> str:
    if is_sigma:
        return f"{val:.5g}" if abs(val) >= 10 else f"{val:.4f}"
    if is_large:
        return f"{val:.2f}"
    return f"{val:.4f}"


def fmt_se(se: float | None, bound: str | None, *, is_large: bool = False) -> str:
    if se is None:
        return "Lower bound" if bound == "lower" else ("Upper bound" if bound == "upper" else "Fixed")
    if is_large:
        return f"{se:.2f}"
    return f"{se:.4f}"


def fmt_bounds(lo: float, hi: float) -> str:
    def _n(x: float) -> str:
        return f"{int(round(x))}" if abs(x - round(x)) < 1e-9 else f"{x:.2f}"

    return f"[{_n(lo)}, {_n(hi)}]"


def build_tables(out_dir: Path, data: dict[str, Any]) -> list[Path]:
    pz_pkt = data["pz_packet"]
    solid_laws = data["pz_solid_laws"]
    c1 = data["cesar1_packet"]
    mp = data["mdeapz_packet"]
    nonpz_pkt = data["nonpz_packet"]
    p2 = data["paper2_packet"]
    p2_by_id = {s["id"]: s for s in p2["systems"]}
    s1_by_arm = {r["arm"]: r for r in data["stage1_comparison"]["rows"]}
    pzd = data["pz_duty_json"]

    # -------------------------------------------------------------------------
    # TABLE 1: Fitted parameters, bounds, and exact conditional SEs
    # -------------------------------------------------------------------------
    pz_name_map = {
        "piperazinium/sigma": ("$\\sigma_{\\mathrm{PZH}^+}$ (tied to $\\mathrm{PZH}_2^{2+}$)$^a$", "Å", True, False),
        "piperazinium/u": ("$(u/k_{\\mathrm{B}})_{\\mathrm{PZH}^+}$ (tied to $\\mathrm{PZH}_2^{2+}$)", "K", False, True),
        "piperazinium/water-k": ("$k_{\\mathrm{PZH}^+,\\mathrm{H_2O}}$ (tied to $\\mathrm{PZH}_2^{2+}$)", "—", False, False),
        "carbamate/sigma": ("$\\sigma_{\\mathrm{PZCOO}^-}$ (tied to $\\mathrm{PZ(COO)}_2^{2-}$)$^a$", "Å", True, False),
        "carbamate/u": ("$(u/k_{\\mathrm{B}})_{\\mathrm{PZCOO}^-}$ (tied to $\\mathrm{PZ(COO)}_2^{2-}$)", "K", False, True),
        "carbamate/water-k": ("$k_{\\mathrm{PZCOO}^-,\\mathrm{H_2O}}$ (tied to $\\mathrm{PZ(COO)}_2^{2-}$)", "—", False, False),
        "protonated-piperazine-carbamate/sigma": ("$\\sigma_{\\mathrm{H^+PZCOO^-}}$$^a$", "Å", True, False),
        "protonated-piperazine-carbamate/u": ("$(u/k_{\\mathrm{B}})_{\\mathrm{H^+PZCOO^-}}$", "K", False, True),
        "P3": ("$\\Delta \\ln K_{\\mathrm{P3}}$ (PZ carbamate)", "—", False, False),
        "P4": ("$\\Delta \\ln K_{\\mathrm{P4}}$ (PZ dicarbamate)", "—", False, False),
        "P5": ("$\\Delta \\ln K_{\\mathrm{P5}}$ (zwitterion)", "—", False, False),
    }
    c4_name_map = {
        "A-P": ("$k_{\\mathrm{AMP,PZ}}$", "—", False),
        "AH-HPC": ("$k_{\\mathrm{AMPH^+,H^+PZCOO^-}}$", "—", False),
        "A-PC": ("$k_{\\mathrm{AMP,PZCOO^-}}$", "—", False),
        "A-HPC": ("$k_{\\mathrm{AMP,H^+PZCOO^-}}$", "—", False),
        "AH-HPC:s": ("$k_{T,\\mathrm{AMPH^+,H^+PZCOO^-}}$", "K", True),
    }
    m2_name_map = {
        "MDEA-PZ": ("$k_{\\mathrm{MDEA,PZ}}$", "—"),
        "MDEA-PZCOO": ("$k_{\\mathrm{MDEA,PZCOO^-}}$", "—"),
        "MDEA-PZDC": ("$k_{\\mathrm{MDEA,PZ(COO)}_2^{2-}}$", "—"),
        "MDEAH-HPZCOO": ("$k_{\\mathrm{MDEAH^+,H^+PZCOO^-}}$", "—"),
    }
    mm_name_map = {
        "mea-carbamate-anion–protonated-methyldiethanolamine": ("$k_{\\mathrm{MEACOO^-,MDEAH^+}}$", "—"),
        "bicarbonate-anion–protonated-methyldiethanolamine": ("$k_{\\mathrm{HCO_3^-,MDEAH^+}}$", "—"),
        "monoethanolamine–methyldiethanolamine": ("$k_{\\mathrm{MEA,MDEA}}$", "—"),
    }

    t1_tex_rows: list[str] = []
    t1_md_rows: list[tuple[str, str, str, str, str, str]] = []

    def add_t1_section(title_tex: str, title_md: str) -> None:
        t1_tex_rows.append(f"\\multicolumn{{6}}{{@{{}}l}}{{\\textit{{{title_tex}}}}} \\\\")
        t1_md_rows.append((f"**{title_md}**", "", "", "", "", ""))

    n_pz_coords = len(pz_pkt["round4"]["coordinates"])
    add_t1_section(
        f"Stage 1 PZ Round 4 liquid model ({n_pz_coords} fitted coordinates; Kamps-stock cut lineage$^b$)",
        f"Stage 1 PZ Round 4 liquid model ({n_pz_coords} coordinates)",
    )
    for coord in pz_pkt["round4"]["coordinates"]:
        tex_lbl, unit, is_sig, is_lg = pz_name_map[coord["name"]]
        val_s = fmt_param(float(coord["value"]), is_sigma=is_sig, is_large=is_lg)
        se_s = fmt_se(coord["conditional_SE"], coord["active_bound"], is_large=is_lg)
        bnd_s = fmt_bounds(float(coord["bounds"][0]), float(coord["bounds"][1]))
        t1_tex_rows.append(f"PZ Round 4 & {tex_lbl} & {unit} & {bnd_s} & \\textbf{{{val_s}}} & {se_s} \\\\")
        t1_md_rows.append(("PZ Round 4", coord["name"], unit, bnd_s, f"**{val_s}**", se_s))

    p_sle_kpa = int(round(float(solid_laws["pressure_Pa"]) / 1000.0))
    n_fitted_solids = sum(1 for v in solid_laws["solids"].values() if int(v["fit_rows"]) > 0)
    t1_tex_rows.append("\\addlinespace[3pt]")
    add_t1_section(
        f"Stage 1 PZ Round 4 four-solid laws ($\\ln K = a + b/T$, {p_sle_kpa} kPa; ice fixed, {n_fitted_solids} PZ solids refitted)",
        "Stage 1 PZ Round 4 four-solid laws (ln K = a + b/T)",
    )
    solid_tex_map = {
        "ice": ("Ice (fixed IAPWS-06)", False),
        "PZ·6H2O": (f"PZ$\\cdot$6H$_2$O ({solid_laws['solids']['PZ·6H2O']['fit_rows']} rows)", True),
        "PZ·½H2O": (f"PZ$\\cdot\\tfrac{{1}}{{2}}$H$_2$O ({solid_laws['solids']['PZ·½H2O']['fit_rows']} rows)", True),
        "PZ": (f"Anhydrous PZ ({solid_laws['solids']['PZ']['fit_rows']} rows)", True),
    }
    for s_key, (s_tex, is_fitted) in solid_tex_map.items():
        a_val, b_val, _ = solid_laws["law_abc"][s_key]
        se_rec = solid_laws["solids"][s_key]["conditional_standard_error"]
        a_s = f"{a_val:.4f}"
        b_s = f"{b_val:.2f}"
        if is_fitted:
            se_a = f"{se_rec['a']:.4f}"
            se_b = f"{se_rec['b_K']:.2f}"
            t1_tex_rows.append(f"PZ solids & {s_tex}, $a$ / $b$ & — / K & Unbounded & \\textbf{{{a_s}}} / \\textbf{{{b_s}}} & {se_a} / {se_b} \\\\")
            t1_md_rows.append(("PZ solids", f"{s_key} (a / b)", "— / K", "Unbounded", f"**{a_s}** / **{b_s}**", f"{se_a} / {se_b}"))
        else:
            t1_tex_rows.append(f"PZ solids & {s_tex}, $a$ / $b$ & — / K & Fixed & {a_s} / {b_s} & Fixed \\\\")
            t1_md_rows.append(("PZ solids", f"{s_key} (a / b)", "— / K", "Fixed", f"{a_s} / {b_s}", "Fixed"))

    c4_fit = c1["arms"]["C4-heat"]["fit"]
    c4_se = c1["arms"]["C4-heat"]["conditional_uncertainty"]["conditional_se"]
    n_c4_coords = len(c4_fit["keys"])
    t1_tex_rows.append("\\addlinespace[3pt]")
    add_t1_section(
        f"CESAR1 C4-heat selected blend ({n_c4_coords} fitted cross-interaction coordinates)",
        f"CESAR1 C4-heat selected blend ({n_c4_coords} coordinates)",
    )
    for key, val, lo, hi in zip(c4_fit["keys"], c4_fit["x"], c4_fit["lower"], c4_fit["upper"], strict=True):
        tex_lbl, unit, is_lg = c4_name_map[key]
        val_s = fmt_param(float(val), is_large=is_lg)
        se_s = fmt_se(float(c4_se[key]), None, is_large=is_lg)
        bnd_s = fmt_bounds(float(lo), float(hi))
        t1_tex_rows.append(f"CESAR1 C4-heat & {tex_lbl} & {unit} & {bnd_s} & \\textbf{{{val_s}}} & {se_s} \\\\")
        t1_md_rows.append(("CESAR1 C4-heat", key, unit, bnd_s, f"**{val_s}**", se_s))

    m2_mod = mp["models"]["M2"]
    m2_se = m2_mod["exact"]["standard_errors"]
    n_m2_coords = len(m2_mod["keys"])
    t1_tex_rows.append("\\addlinespace[3pt]")
    add_t1_section(
        f"MDEA+PZ M2 fitted comparison ({n_m2_coords} coordinates; zero-fit M0 is selected)",
        f"MDEA+PZ M2 fitted comparison ({n_m2_coords} coordinates; M0 selected)",
    )
    for key, val, lo, hi in zip(m2_mod["keys"], m2_mod["x"], m2_mod["lower"], m2_mod["upper"], strict=True):
        tex_lbl, unit = m2_name_map[key]
        val_s = fmt_param(float(val))
        se_s = fmt_se(float(m2_se[key]), None)
        bnd_s = fmt_bounds(float(lo), float(hi))
        t1_tex_rows.append(f"MDEA+PZ M2 & {tex_lbl} & {unit} & {bnd_s} & \\textbf{{{val_s}}} & {se_s} \\\\")
        t1_md_rows.append(("MDEA+PZ M2", key, unit, bnd_s, f"**{val_s}**", se_s))

    mm_params = p2_by_id["mea-mdea-three-pair"]["parameters"]
    n_mm_coords = len(mm_params)
    t1_tex_rows.append("\\addlinespace[3pt]")
    add_t1_section(
        f"MEA+MDEA three-pair blend ({n_mm_coords} fitted coordinates; Austgen Table III)",
        f"MEA+MDEA three-pair blend ({n_mm_coords} coordinates)",
    )
    for param in mm_params:
        tex_lbl, unit = mm_name_map[param["id"]]
        val_s = fmt_param(float(param["value"]))
        se_s = fmt_se(float(param["conditional_se"]), None)
        bnd_s = fmt_bounds(float(param["lower"]), float(param["upper"]))
        t1_tex_rows.append(f"MEA+MDEA 3-pair & {tex_lbl} & {unit} & {bnd_s} & \\textbf{{{val_s}}} & {se_s} \\\\")
        t1_md_rows.append(("MEA+MDEA 3-pair", param["id"], unit, bnd_s, f"**{val_s}**", se_s))

    sigma_targets = pz_pkt["round4"]["coordinates"][0]["targets"]
    dh_scale = next(float(t[2]) for t in sigma_targets if t[0] == "debye_huckel_diameter")
    pack_scale = next(float(t[2]) for t in sigma_targets if t[0] == "packing_diameter")
    lineage = pz_pkt["december_kamps_stock_lineage"]
    tab1_tex = "\n".join(
        [
            "\\begin{table*}[t]",
            "\\centering",
            "\\caption{Fitted ePC-SAFT parameters, optimizer bounds, and conditional standard errors for Stage 1 PZ Round 4, four-solid laws, and amine blends. Fitted values are shown in bold; fixed values appear in normal weight.}",
            "\\label{tab:paper2-parameters}",
            "\\footnotesize",
            "\\setlength{\\tabcolsep}{4.5pt}",
            "\\begin{tabular}{@{}llllrr@{}}",
            "\\toprule",
            "System / Arm & Parameter & Unit & Bounds & Value & Cond. SE \\\\",
            "\\midrule",
            *t1_tex_rows,
            "\\bottomrule",
            "\\end{tabular}",
            "\\vspace{3pt}",
            "\\begin{minipage}{\\textwidth}\\footnotesize",
            f"$^a$Segment diameters are tied to Debye--H\\\"uckel and Born diameters ({dh_scale:.1f}$\\times$) and packing diameter ({pack_scale:.2f}$\\times$). ",
            f"$^b$PZ Round 4 inherits {lineage['number_of_cuts']} December stability cuts at the Kamps source row {lineage['source_row']} stock with model-determined cut pressures and {lineage['pressure_residuals_in_objective']} Kamps pressure residuals in the objective. ",
            "Conditional SEs are evaluated at the reported solution conditional on model structure, weights, and active bounds.",
            "\\end{minipage}",
            "\\end{table*}",
            "",
        ]
    )

    # -------------------------------------------------------------------------
    # TABLE 2: Master calibration vs strictly held-out VLE & calorimetry
    # -------------------------------------------------------------------------
    # Compute CESAR1 biases directly from retained C4-heat_properties.csv
    c4_bias_map: dict[str, float] = {}
    for metric_key in sorted({r["metric"] for r in data["cesar1_c4_props"]}):
        sub = [
            r for r in data["cesar1_c4_props"]
            if r["metric"] == metric_key and r["in_comparison"] == "True" and r["status"] == "available"
        ]
        c4_bias_map[metric_key] = float(
            np.mean([(float(r["predicted"]) / float(r["observed"]) - 1.0) * 100.0 for r in sub])
        )

    t2_tex_rows: list[str] = []
    t2_md_rows: list[tuple[str, str, str, str, str, str, str]] = []

    def add_t2(sys_s: str, camp_s: str, role_s: str, n_s: str, aard: float, bias: float | None, comp_s: str) -> None:
        b_tex = f"{bias:+.2f}" if bias is not None else "—"
        t2_tex_rows.append(
            f"{sys_s} & {camp_s} & {role_s} & {n_s} & {aard:.2f} & {b_tex} & {comp_s} \\\\"
        )
        t2_md_rows.append((sys_s, camp_s, role_s, n_s, f"{aard:.2f}", b_tex, comp_s))

    # PZ Round 4 block
    t2_tex_rows.append("\\multicolumn{7}{@{}l}{\\textit{Piperazine (PZ) Stage 1 Round 4 (comparators: A12 liquid-only; Yi 2024 eNRTL fitted)}} \\\\")
    pz_d5 = p2_by_id["pz-round4"]["cohorts"]["Hilliard D.5 P_CO2 (calibration)"]
    a12_d5 = s1_by_arm["historical-a12/liquid-only"]["Hilliard_D5_CO2_AARD_percent"]
    add_t2(
        "PZ Round 4",
        "Hilliard D.5 $P_{\\mathrm{CO_2}}$",
        "Calibration",
        f"{pz_d5['n_available']}/{pz_d5['n_total']}",
        pz_d5["aard_pct"],
        pz_d5["signed_bias_pct"],
        f"A12: {a12_d5:.2f}",
    )
    pz_press_r4 = pz_pkt["pressure"]["round4"]["campaigns"]
    pz_press_a12 = pz_pkt["pressure"]["a12-liquid-only"]["campaigns"]
    pz_table_order = [
        ("Ermatchkov 2006", "P_CO2", "Ermatchkov $P_{\\mathrm{CO_2}}$", "Held out"),
        ("Derks 2005", "P_CO2", "Derks $P_{\\mathrm{CO_2}}$", "Held out"),
        ("Xu & Rochelle 2011", "P_tot", "Xu \\& Rochelle $P_{\\mathrm{tot}}$", "Held out (hot)"),
        ("Xu & Rochelle 2011", "P_CO2", "Xu \\& Rochelle $P_{\\mathrm{CO_2}}$ (der.)", "Held out (hot)"),
        ("Hartono 2021", "P_CO2", "Hartono $P_{\\mathrm{CO_2}}$", "Held out"),
        ("Hartono 2021", "P_tot", "Hartono $P_{\\mathrm{tot}}$", "Held out"),
        ("Kamps 2003", "P_tot", "Kamps $P_{\\mathrm{tot}}$$^a$", "Stab. exposure"),
        ("Hilliard 2008 D.2", "P_PZ", "Hilliard D.2 $P_{\\mathrm{PZ}}$", "Part. cal. camp."),
    ]
    for ds, qty, clab, role in pz_table_order:
        rec = pz_press_r4[ds][qty]
        a12_v = pz_press_a12[ds][qty]["aard_pct"]
        yi_rec = rec.get("yi_2024")
        if yi_rec and yi_rec.get("aard_pct") is not None:
            comp_str = f"A12: {a12_v:.2f}; Yi: {yi_rec['aard_pct']:.1f}"
        elif ds == "Kamps 2003":
            comp_str = f"A12: {a12_v:.2f}; Yi: rej."
        else:
            comp_str = f"A12: {a12_v:.2f}"
        add_t2(
            "PZ Round 4",
            clab,
            role,
            f"{rec['scored']}/{rec['rows']}",
            rec["aard_pct"],
            rec["bias_pct"],
            comp_str,
        )

    # CESAR1 block
    t2_tex_rows.append("\\addlinespace[3pt]")
    t2_tex_rows.append("\\multicolumn{7}{@{}l}{\\textit{CESAR1 (AMP+PZ) Round-4 C4-heat (comparators: Round-4 C0 zero-fit; prior A12 C5-dicarb)}} \\\\")
    c4_p = c1["arms"]["C4-heat"]["properties"]
    c0_p = c1["arms"]["C0"]["properties"]
    a12_c5_p = c1["comparisons"]["A12"]["C5-dicarb"]["properties"]
    cesar_order = [
        ("unloaded_P", "Hartono 2013 unloaded $P$", "Calibration"),
        ("Hartono_CO2", "Hartono 2021 $P_{\\mathrm{CO_2}}$", "Calibration"),
        ("Hartono_CESAR_heat", "Hartono 2021 $\\Delta H_{\\mathrm{abs}}$", "Calibration"),
        ("Hartono_CESAR_P", "Hartono 2021 $P_{\\mathrm{tot}}$", "Cal. campaign"),
        ("Morlando_P_supported", "Morlando $P_{\\mathrm{tot}}$ (in-range)", "Held out"),
        ("Morlando_heat", "Morlando $\\Delta H_{\\mathrm{abs}}$", "Held out"),
        ("Bruder_CO2", "Br\\'uder $P_{\\mathrm{CO_2}}$", "Held out"),
        ("Tong_P", "Tong $P_{\\mathrm{tot}}$", "Held out"),
        ("Li_CO2_supported", "Li $P_{\\mathrm{CO_2}}$ (in-range)", "Held out"),
    ]
    for mkey, clab, role in cesar_order:
        rec = c4_p[mkey]
        comp_str = f"C0: {c0_p[mkey]['AARD_percent']:.2f}; A12 C5: {a12_c5_p[mkey]['AARD_percent']:.2f}"
        add_t2(
            "CESAR1 C4-heat",
            clab,
            role,
            f"{rec['available']}/{rec['requested']}",
            rec["AARD_percent"],
            c4_bias_map[mkey],
            comp_str,
        )

    # MDEA+PZ block
    t2_tex_rows.append("\\addlinespace[3pt]")
    t2_tex_rows.append("\\multicolumn{7}{@{}l}{\\textit{MDEA+PZ Round-4 M0 (selected zero-fit) vs. M2 (fitted comparison) and prior A12 M0}} \\\\")
    for camp, clab, m2_role in (
        ("Kamps", "Kamps $P_{\\mathrm{tot}}$", "fit"),
        ("Bishnoi", "Bishnoi $P_{\\mathrm{CO_2}}$", "fit"),
        ("Derks", "Derks $P_{\\mathrm{CO_2}}$", "held out"),
    ):
        r0 = mp["vle_metrics"]["M0"][camp]
        r2 = mp["vle_metrics"]["M2"][camp]
        ra = mp["a12_issue_466"]["vle_metrics"]["M0"][camp]
        add_t2(
            "MDEA+PZ M0",
            clab,
            "Zero-fit pred.",
            f"{r0['scored']}/{r0['rows']}",
            r0["AARD_percent"],
            r0["bias_percent"],
            f"M2 ({m2_role}): {r2['AARD_percent']:.2f}; A12 M0: {ra['AARD_percent']:.2f}",
        )

    # Non-PZ blends block
    t2_tex_rows.append("\\addlinespace[3pt]")
    t2_tex_rows.append("\\multicolumn{7}{@{}l}{\\textit{Non-PZ amine blends (Austgen 1991; Choi 2020)}} \\\\")
    nonpz_lookup = {(r["blend"], r["arm"], r["composition"], r["subset"]): r for r in data["nonpz_vle_metrics"]}
    tr_mm = float(nonpz_lookup[("MEA+MDEA", "transfer", "2 M + 2 M", "all rows")]["aard_pct"])
    ma_21_9_min_kpa = min(
        float(r["observed_kPa"])
        for r in data["nonpz_ledger"]["vle_points"]
        if r["blend"] == "MEA+AMP" and r["arm"] == "zero_fit" and r["composition"] == "21/9 wt%"
    )
    nonpz_order = [
        ("MEA+MDEA 3-pair", "Austgen T.III $P_{\\mathrm{CO_2}}$", "Calibration", ("MEA+MDEA", "three_pair_fit", "2 M + 2 M", "all rows"), f"Transfer: {tr_mm:.2f}"),
        ("DEA+MDEA zero-fit", "Austgen T.IV $P_{\\mathrm{CO_2}}$", "Zero-fit pred.", ("DEA+MDEA", "zero_fit", "2 M + 2 M", "all rows"), "—"),
        ("MEA+AMP zero-fit", "Choi T.3 9/21 wt\\% $P_{\\mathrm{CO_2}}$", "Zero-fit pred.", ("MEA+AMP", "zero_fit", "9/21 wt%", "all rows"), "—"),
        ("MEA+AMP zero-fit", "Choi T.3 15/15 wt\\% $P_{\\mathrm{CO_2}}$", "Zero-fit pred.", ("MEA+AMP", "zero_fit", "15/15 wt%", "all rows"), "—"),
        ("MEA+AMP zero-fit", "Choi T.3 21/9 wt\\% $P_{\\mathrm{CO_2}}$ (all)", "Zero-fit pred.", ("MEA+AMP", "zero_fit", "21/9 wt%", "all rows"), "—"),
        ("MEA+AMP zero-fit", f"Choi T.3 21/9 wt\\% (omit {ma_21_9_min_kpa:.3f} kPa)", "Sensitivity", ("MEA+AMP", "zero_fit", "21/9 wt%", "omit 0.025 kPa"), "—"),
    ]
    for sys_s, clab, role, key, comp_str in nonpz_order:
        rec = nonpz_lookup[key]
        add_t2(
            sys_s,
            clab,
            role,
            f"{rec['available']}/{rec['total']}",
            float(rec["aard_pct"]),
            float(rec["bias_pct"]),
            comp_str,
        )

    kamps_excl_row = next(
        r["source_row"]
        for r in data["pz_vle_round4"]
        if r["dataset"] == "Kamps 2003" and r["status"] == "source_precipitation"
    )
    kamps_score = pz_press_r4["Kamps 2003"]["P_tot"]
    derks_mp_score = mp["vle_metrics"]["M0"]["Derks"]
    t2_note_kamps = (
        f"Kamps source row {kamps_excl_row} reports a solid precipitate and is excluded from pressure scoring "
        f"({kamps_score['scored']}/{kamps_score['rows']} scored); PZ Round 4 inherits {lineage['number_of_cuts']} "
        f"December stability cuts at the Kamps row {lineage['source_row']} stock with "
        f"{lineage['pressure_residuals_in_objective']} Kamps pressure residuals in the objective."
    )
    t2_note_comp = (
        "Yi (2024) values are eNRTL correlation AARDs on fitted datasets; "
        f"Derks MDEA+PZ has {derks_mp_score['scored']} measured rows among {derks_mp_score['rows']} listed states."
    )

    tab2_tex = "\n".join(
        [
            "\\begin{table*}[t]",
            "\\centering",
            "\\caption{Calibration versus strictly held-out VLE and calorimetry benchmarks across Stage 1 PZ Round 4, CESAR1, MDEA+PZ, and non-PZ amine blends. AARD and signed bias are reported in \\%.}",
            "\\label{tab:paper2-vle-benchmarks}",
            "\\scriptsize",
            "\\setlength{\\tabcolsep}{2.8pt}",
            "\\begin{tabular}{@{}lllrrrl@{}}",
            "\\toprule",
            "System / Arm & Campaign \\& observable & Role & \\shortstack[r]{Scored/\\\\Req.} & \\shortstack[r]{AARD\\\\(\\%)} & \\shortstack[r]{Bias\\\\(\\%)} & Comparator AARD (\\%) \\\\",
            "\\midrule",
            *t2_tex_rows,
            "\\bottomrule",
            "\\end{tabular}",
            "\\vspace{3pt}",
            "\\begin{minipage}{\\textwidth}\\footnotesize",
            f"$^a${t2_note_kamps} ",
            t2_note_comp,
            "\\end{minipage}",
            "\\end{table*}",
            "",
        ]
    )

    # -------------------------------------------------------------------------
    # TABLE 3: Complete 4-solid SLE summary
    # -------------------------------------------------------------------------
    u_r4 = pz_pkt["unloaded_sle"]["scores"]["round4"]
    inv_r4 = pz_pkt["unloaded_sle"]["phase_invariants"]["round4"]
    ld_r4 = pz_pkt["loaded_sle"]["round4"]["lean"]
    ld_a12 = pz_pkt["loaded_sle"]["a12-liquid-only"]["lean"]
    c4_sle_u = c1["arms"]["C4-heat"]["unloaded_SLE_K"]
    c5_sle_u = c1["arms"]["C5-dicarb"]["unloaded_SLE_K"]
    c4_ld_all = c1["arms"]["C4-heat"]["loaded_SLE"]["all_onsets"]
    c4_ld = [x for x in c4_ld_all if x["status"] == "available"]
    c4_undersat_min = min(float(x["alpha"]) for x in c4_ld_all if x["status"] != "available")
    c4_morlando_min = get_morlando_precipitation_threshold(data)
    c4_loaded_onsets = [r for r in data["cesar1_c4_onsets"] if r["cohort"] == "loaded"]
    c4_lo_k = int(round(min(float(r["search_lo_K"]) for r in c4_loaded_onsets)))
    c4_hi_k = int(round(max(float(r["search_hi_K"]) for r in c4_loaded_onsets)))
    c4_w_amp = c1["unloaded_mass_fractions"]["aminomethylpropanol"] * 100.0
    c4_w_pz = c1["unloaded_mass_fractions"]["piperazine"] * 100.0
    pz_sol_sat = pzd["solid_saturation"]
    pz_rich_si = max(pz_sol_sat, key=lambda x: x["max_SI_decades"])
    pz_hex_closest = max(pz_sol_sat, key=lambda x: x["SI_decades"]["PZ·6H2O"])
    pz_screen_tc = round(float(pz_rich_si["T_K"]) - 273.15)
    pz_screen_kpa = int(round(float(pz_rich_si["P_Pa"]) / 1000.0))
    pz_hex_strip_tc = round(float(pz_hex_closest["T_strip_K"]) - 273.15)

    # Three PZ solid-law calibration rows (excluding the 12 fixed-ice rows reported above)
    pz_solid_fit_rows = sum(int(u_r4["Fosbol T1"][s]["rows"]) for s in ("PZ·6H2O", "PZ·½H2O", "PZ"))
    pz_solid_law_rows = sum(int(solid_laws["solids"][s]["fit_rows"]) for s in ("PZ·6H2O", "PZ·½H2O", "PZ"))
    if pz_solid_fit_rows != pz_solid_law_rows:
        raise ValueError(f"Fosbol T1 PZ-solid row count mismatch: {pz_solid_fit_rows} != {pz_solid_law_rows}")
    freeman_n_lean = sum(int(ld_r4[k]["rows"]) for k in ("8", "10"))
    freeman_n_rich = int(pz_pkt["loaded_sle"]["round4"]["rich_limits"])
    n_declared_solids = len(solid_laws["law_abc"])

    # MDEA+PZ SLE lookup
    mp_margins = {(m["arm"], m["stock"], m["loading"]): m for m in mp["solids"]["margins"]}
    mp_n_stocks = len({m["stock"] for m in mp["solids"]["margins"]})
    mp_n_arms = len({m["arm"] for m in mp["solids"]["margins"]})
    mp_si_40 = {}
    for r in data["mdeapz_sle_grid"]:
        if r["stock"] == "45/5" and abs(float(r["T_K"]) - 313.15) < 0.01 and abs(float(r["alpha"]) - 0.25) < 0.001:
            mp_si_40[r["arm"]] = float(r["SI_PZ·6H2O_decades"])

    t3_rows: list[tuple[str, str, str, str]] = [
        (
            "Fosbøl T1 · PZ–H$_2$O (ice)",
            "Prediction (fixed law)",
            f"{u_r4['Fosbol T1']['ice']['rows']} rows",
            f"Assigned MAE {u_r4['Fosbol T1']['ice']['assigned']['mae_K']:.2f} K (bias {u_r4['Fosbol T1']['ice']['assigned']['bias_K']:+.2f} K); {u_r4['Fosbol T1']['ice']['phase_matches']}/{u_r4['Fosbol T1']['ice']['rows']} phase matches",
        ),
        (
            "Fosbøl T1 · PZ–H$_2$O (3 PZ solids)",
            "Solid-law refit",
            f"{pz_solid_fit_rows} rows",
            f"Assigned MAE {u_r4['Fosbol T1']['PZ·6H2O']['assigned']['mae_K']:.2f} K (PZ$\\cdot$6H$_2$O), {u_r4['Fosbol T1']['PZ·½H2O']['assigned']['mae_K']:.2f} K (PZ$\\cdot\\tfrac{{1}}{{2}}$H$_2$O), {u_r4['Fosbol T1']['PZ']['assigned']['mae_K']:.2f} K (PZ); E1 {inv_r4['crossings']['E1']['w_PZ']*100:.2f} wt\\% / {inv_r4['crossings']['E1']['T_K']-273.15:.2f} °C, peak {inv_r4['hexahydrate_peak']['w_PZ']*100:.2f} wt\\% / {inv_r4['hexahydrate_peak']['T_K']-273.15:.2f} °C, E2 {inv_r4['crossings']['E2']['w_PZ']*100:.2f} wt\\% / {inv_r4['crossings']['E2']['T_K']-273.15:.2f} °C, P1 {inv_r4['crossings']['P1']['w_PZ']*100:.2f} wt\\% / {inv_r4['crossings']['P1']['T_K']-273.15:.2f} °C",
        ),
        (
            "Fosbøl T2 · AMP–H$_2$O (ice)",
            "Prediction (AMP Fit A)",
            f"{u_r4['Fosbol T2']['all']['rows']} rows",
            f"Ice-onset MAE {u_r4['Fosbol T2']['all']['liquidus']['mae_K']:.2f} K (bias {u_r4['Fosbol T2']['all']['liquidus']['bias_K']:+.2f} K); {u_r4['Fosbol T2']['all']['phase_matches']}/{u_r4['Fosbol T2']['all']['rows']} matches",
        ),
        (
            "Fosbøl T3 · Unloaded CESAR1",
            "Coupled calibration",
            f"{c4_sle_u['available']} rows",
            f"First-solid MAE {c4_sle_u['MAE']:.2f} K (C4-heat, {c4_sle_u['solid_matches']}/{c4_sle_u['available']} matches) vs. {c5_sle_u['MAE']:.2f} K (C5-dicarb)",
        ),
        (
            "Hilliard App. I.1 · Unloaded PZ DSC",
            "Held-out prediction",
            f"{u_r4['Hilliard I.1']['all']['rows']} rows",
            f"Liquidus MAE {u_r4['Hilliard I.1']['all']['liquidus']['mae_K']:.2f} K, bias {u_r4['Hilliard I.1']['all']['liquidus']['bias_K']:+.2f} K, {u_r4['Hilliard I.1']['all']['phase_matches']}/{u_r4['Hilliard I.1']['all']['rows']} phase matches (5 °C/min DSC ramp)",
        ),
        (
            "Freeman Fig. 1 · Loaded 8 m & 10 m PZ",
            "Held-out prediction",
            f"{freeman_n_lean} lean + {freeman_n_rich} rich",
            f"Lean MAE: 8 m {ld_a12['8']['mae_K']:.2f} $\\to$ {ld_r4['8']['mae_K']:.2f} K (end err {ld_r4['8']['last_lean_error_K']:+.2f} K); 10 m {ld_a12['10']['mae_K']:.2f} $\\to$ {ld_r4['10']['mae_K']:.2f} K (end err {ld_r4['10']['last_lean_error_K']:+.2f} K); 10 m descends monotonically; {freeman_n_rich} rich limits undeclared (H$^+$PZCOO$^-$·H$_2$O)",
        ),
        (
            f"5 m PZ duty stock · {pz_screen_tc} °C, {pz_screen_kpa} kPa",
            "Absorber/lean screen",
            f"{len(pz_sol_sat)} endpoints",
            f"All {n_declared_solids} declared solids undersaturated; max $\\log_{{10}}(Q/K) = {pz_rich_si['max_SI_decades']:.3f}$ ({pz_rich_si['limiting_solid']}, {pz_rich_si['endpoint']}); closest PZ$\\cdot$6H$_2$O = {pz_hex_closest['SI_decades']['PZ·6H2O']:.3f} ({pz_hex_closest['endpoint']} from {pz_hex_strip_tc} °C)",
        ),
        (
            f"CESAR1 C4-heat · Loaded {c4_w_amp:.1f}/{c4_w_pz:.1f} wt\\%",
            f"{p_sle_kpa} kPa boundary",
            f"{len(c4_ld_all)} loadings",
            f"PZ$\\cdot$6H$_2$O onset falls from {c4_ld[0]['T_K']:.2f} K ($\\alpha=0$) to {c4_ld[-1]['T_K']:.2f} K ($\\alpha={c4_ld[-1]['alpha']:.2f}$); undersaturated in {c4_lo_k}--{c4_hi_k} K for $\\alpha \\geq {c4_undersat_min:.2f}$; misses Morlando rich precipitation ($\\alpha > {c4_morlando_min:.2f}$)",
        ),
        (
            f"MDEA+PZ · 45/5 & 35/15 wt\\%, {p_sle_kpa} kPa",
            "Crystallization margin",
            f"{mp_n_stocks} stocks × {mp_n_arms} arms",
            f"M0 max crossings: 45/5 {mp_margins[('M0','45/5','unloaded')]['highest_crossing']['T_K']-273.15:.2f}/{mp_margins[('M0','45/5','loaded')]['highest_crossing']['T_K']-273.15:.2f} °C; 35/15 {mp_margins[('M0','35/15','unloaded')]['highest_crossing']['T_K']-273.15:.2f}/{mp_margins[('M0','35/15','loaded')]['highest_crossing']['T_K']-273.15:.2f} °C. At 40 °C, $\\alpha=0.25$ (45/5): SI = {mp_si_40['M0']:.2f} (M0) vs. {mp_si_40['M2']:.2f} (M2); at 20 °C unloaded: {mp_margins[('M0','45/5','unloaded')]['max_hex_SI_at_293_15K']:+.3f} (M0) vs. {mp_margins[('M2','45/5','unloaded')]['max_hex_SI_at_293_15K']:+.3f} (M2)",
        ),
    ]
    t3_tex_body = [
        f"\\raggedright {b.replace('&', '\\&')} & \\raggedright {r.replace('&', '\\&')} & \\raggedright {s.replace('&', '\\&')} & {res.replace('&', '\\&')} \\\\"
        for b, r, s, res in t3_rows
    ]
    tab3_tex = "\n".join(
        [
            "\\begin{table*}[t]",
            "\\centering",
            "\\caption{Summary of four-solid liquidus and crystallization benchmarks across unloaded PZ--H$_2$O, AMP--H$_2$O, CESAR1, loaded PZ, and MDEA+PZ. Solid basis: ice, PZ$\\cdot$6H$_2$O, PZ$\\cdot\\tfrac{1}{2}$H$_2$O, and anhydrous PZ (rich-side H$^+$PZCOO$^-$\\textperiodcentered H$_2$O is omitted).}",
            "\\label{tab:paper2-sle-summary}",
            "\\scriptsize",
            "\\setlength{\\tabcolsep}{4.0pt}",
            "\\begin{tabular}{@{}p{3.2cm}p{2.2cm}p{1.8cm}p{9.3cm}@{}}",
            "\\toprule",
            "Benchmark / Condition & Role & Coverage & Round 4 Result \\\\",
            "\\midrule",
            *t3_tex_body,
            "\\bottomrule",
            "\\end{tabular}",
            "\\end{table*}",
            "",
        ]
    )

    # -------------------------------------------------------------------------
    # TABLE 4: Master 11-solvent 110 / 120 / 130 C stripper duties + comparisons
    # -------------------------------------------------------------------------
    selected, comparisons = collect_unified_duties(data)
    t4_tex_rows: list[str] = []
    t4_md_rows: list[tuple[str, str, str, str, str, str]] = []

    def fmt_duty_cell(d: dict[str, float], cond: bool, *, tex: bool) -> str:
        dag = "$^\\dagger$" if (cond and tex) else ("†" if cond else "")
        if tex:
            return f"{d['Q_des']:.3f}/{d['Q_sens']:.3f}/{d['Q_vap']:.3f}/\\textbf{{{d['Q_tot']:.3f}}}{dag}"
        return f"{d['Q_des']:.3f} / {d['Q_sens']:.3f} / {d['Q_vap']:.3f} / **{d['Q_tot']:.3f}**{dag}"

    cesar_unavail_li_tc = round(
        max(
            float(r["T_K"])
            for r in data["cesar1_c4_props"]
            if "Li" in r["metric"] and r["status"] != "available"
        )
        - 273.15
    )

    def wider_tpd_str(e: dict[str, Any], *, tex: bool) -> str:
        if e["three_stock_duty_tpd"] is not None:
            d3, t3 = e["three_stock_duty_tpd"]
            if tex:
                return f"\\begin{{tabular}}[t]{{@{{}}l@{{}}}}{d3}/{t3} (3-stk duty)\\\\{e['wider_tpd_descents']}/{e['wider_tpd_total']:,} census\\end{{tabular}}"
            return f"{d3}/{t3} (3-stock duty); {e['wider_tpd_descents']}/{e['wider_tpd_total']:,} census"
        if e["wider_tpd_total"] == e["duty_tpd_available"]:
            return "Duty set only"
        if e["wider_tpd_available"] < e["wider_tpd_total"]:
            unavail = e["wider_tpd_total"] - e["wider_tpd_available"]
            if tex:
                return f"{e['wider_tpd_descents']}/{e['wider_tpd_available']:,} avail.$^a$"
            return f"{e['wider_tpd_descents']}/{e['wider_tpd_available']:,} avail. ({unavail} unavail. at {cesar_unavail_li_tc} °C)"
        return f"{e['wider_tpd_descents']}/{e['wider_tpd_total']:,}"

    for e in selected:
        duty_tpd_s = f"{'Cond.' if e['conditional'] else 'Clear'} {e['duty_tpd_descents']}/{e['duty_tpd_available']}"
        wt_tex = f"{e['label'].replace(' + ', '+').replace('′', '$^\\prime$')} ({e['wt']})"
        wt_md = f"{e['label']} ({e['wt']})"
        t4_tex_rows.append(
            f"{wt_tex} & {fmt_duty_cell(e['duties'][110], e['conditional'], tex=True)} & "
            f"{fmt_duty_cell(e['duties'][120], e['conditional'], tex=True)} & "
            f"{fmt_duty_cell(e['duties'][130], e['conditional'], tex=True)} & "
            f"{duty_tpd_s} & {wider_tpd_str(e, tex=True)} \\\\"
        )
        t4_md_rows.append(
            (
                wt_md,
                fmt_duty_cell(e["duties"][110], e["conditional"], tex=False),
                fmt_duty_cell(e["duties"][120], e["conditional"], tex=False),
                fmt_duty_cell(e["duties"][130], e["conditional"], tex=False),
                duty_tpd_s,
                wider_tpd_str(e, tex=False),
            )
        )

    t4_tex_rows.append("\\midrule")
    t4_tex_rows.append("\\multicolumn{6}{@{}l}{\\textit{Fitted comparison arms (not selected)}} \\\\")
    for e in comparisons:
        comp_cond = e["duty_tpd_descents"] > 0
        duty_tpd_s = f"{'Cond.' if comp_cond else 'Clear'} {e['duty_tpd_descents']}/{e['duty_tpd_available']}"
        wt_tex = f"{e['label'].replace(' + ', '+')} ({e['wt']})"
        t4_tex_rows.append(
            f"{wt_tex} & {fmt_duty_cell(e['duties'][110], comp_cond, tex=True)} & "
            f"{fmt_duty_cell(e['duties'][120], comp_cond, tex=True)} & "
            f"{fmt_duty_cell(e['duties'][130], comp_cond, tex=True)} & "
            f"{duty_tpd_s} & {wider_tpd_str(e, tex=True)} \\\\"
        )
        t4_md_rows.append(
            (
                f"{e['label']} ({e['wt']}) [comp.]",
                fmt_duty_cell(e["duties"][110], comp_cond, tex=False),
                fmt_duty_cell(e["duties"][120], comp_cond, tex=False),
                fmt_duty_cell(e["duties"][130], comp_cond, tex=False),
                duty_tpd_s,
                wider_tpd_str(e, tex=False),
            )
        )

    # Pull exact shallow descent depth & temperature span for MEA+MDEA footnote from tpd_grid
    mm_duty_row = next(
        r
        for r in data["nonpz_tpd_grid"]
        if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "duty" and int(r["n_descents"]) > 0
    )
    mm_duty_d = float(mm_duty_row["min_descent_over_RT"])
    mm_duty_tc = round(float(mm_duty_row["T_K"]) - 273.15)
    mm_desc_ts = sorted(
        {
            float(r["T_K"])
            for r in data["nonpz_tpd_grid"]
            if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and int(r["n_descents"]) > 0
        }
    )
    mm_grid_rows = [
        r
        for r in data["nonpz_tpd_grid"]
        if r["blend"] == "MEA+MDEA" and r["arm"] == "three_pair_fit" and r["cohort"] == "grid"
    ]
    mm_clear_top_k = max(float(r["T_K"]) for r in mm_grid_rows)
    mm_top_rows = [r for r in mm_grid_rows if abs(float(r["T_K"]) - mm_clear_top_k) < 1e-6]
    mm_top_desc = sum(1 for r in mm_top_rows if int(r["n_descents"]) > 0)
    mm_top_clause = (
        f"and clears at {mm_clear_top_k:.2f} K"
        if mm_top_rows and mm_top_desc == 0
        else f"with {mm_top_desc}/{len(mm_top_rows)} descents at {mm_clear_top_k:.2f} K"
    )
    c_mm = next(
        c for c in nonpz_pkt["tpd_census"] if c["blend"] == "MEA+MDEA" and c["arm"] == "three_pair_fit" and "cohort" not in c
    )
    cesar_entry = next(e for e in selected if e["id"] == "cesar1-round4-c4-heat")
    cesar_unavail = cesar_entry["wider_tpd_total"] - cesar_entry["wider_tpd_available"]
    n_pz_rxns, pz_rxn_upper_k = get_pz_reaction_upper_bound(data)

    tab4_tex = "\n".join(
        [
            "\\begin{table*}[t]",
            "\\centering",
            "\\caption{Unified 11-solvent equilibrium stripper duty ranking at 110, 120, and 130 °C (40 °C absorber at 5 kPa CO$_2$, stripper lean exit at 10 kPa CO$_2$, 10 K cross-exchanger approach). Each cell lists $Q_{\\mathrm{des}}$/$Q_{\\mathrm{sens}}$/$Q_{\\mathrm{vap}}$/\\textbf{Total} in GJ/t CO$_2$, ranked by 110 °C total.}",
            "\\label{tab:paper2-stripper-duties}",
            "\\scriptsize",
            "\\setlength{\\tabcolsep}{2.0pt}",
            "\\begin{tabular}{@{}lccccl@{}}",
            "\\toprule",
            "Solvent arm (wt\\%) & 110 °C & 120 °C & 130 °C$^b$ & \\shortstack{Duty TPD\\\\(stock)} & \\shortstack[l]{Wider TPD\\\\(census)} \\\\",
            "\\midrule",
            *t4_tex_rows,
            "\\bottomrule",
            "\\end{tabular}",
            "\\vspace{3pt}",
            "\\begin{minipage}{\\textwidth}\\footnotesize",
            f"$^\\dagger$MEA+MDEA three-pair totals share a {mm_duty_tc} °C rich absorber parent with a shallow resolved TPD descent ({mm_duty_d:.6f} $RT$); the full census finds {c_mm['descent_states']}/{c_mm['total']} descents across {min(mm_desc_ts):.2f}--{max(mm_desc_ts):.2f} K {mm_top_clause}. ",
            f"$^a$CESAR1 wider census evaluates {cesar_entry['wider_tpd_available']:,} available parents with {cesar_unavail} unavailable at Li {cesar_unavail_li_tc} °C conditions. ",
            f"$^b$130 °C (403.15 K) screening duties extrapolate donor organic reaction laws beyond their retained upper temperature bounds (e.g., {pz_rxn_upper_k} K for all {n_pz_rxns} PZ organic reactions).",
            "\\end{minipage}",
            "\\end{table*}",
            "",
        ]
    )

    def tex_sanitize(text: str) -> str:
        replacements = [
            ("°C", "$^\\circ$C"),
            ("Å", "\\AA"),
            ("—", "---"),
            ("–", "--"),
            ("ø", "\\o{}"),
            ("×", "$\\times$"),
            ("·", "\\textperiodcentered{}"),
        ]
        for src, dst in replacements:
            text = text.replace(src, dst)
        return text

    # Write individual .tex tables
    written: list[Path] = []
    for fname, content in (
        ("tab1_pz_and_blend_parameters.tex", tab1_tex),
        ("tab2_vle_calorimetry_benchmarks.tex", tab2_tex),
        ("tab3_sle_summary.tex", tab3_tex),
        ("tab4_unified_11solvent_duties.tex", tab4_tex),
    ):
        p = out_dir / fname
        p.write_text(tex_sanitize(content), encoding="utf-8")
        written.append(p)

    # Write combined paper2_tables.md
    md_lines = [
        "# Paper 2 Publication Tables (Unified Round 4 Packet)",
        "",
        "Generated deterministically from the Astra-approved unified Paper 2 packet and retained upstream CSV/JSON ledgers.",
        "",
        "## Table 1 — Fitted Parameters, Bounds, and Conditional Standard Errors",
        "",
        "| System / Arm | Parameter | Unit | Bounds | Value | Cond. SE |",
        "|---|---|---|---|---:|---:|",
        *[f"| {a} | {b} | {c} | {d} | {e} | {f} |" for a, b, c, d, e, f in t1_md_rows],
        "",
        f"Notes: Segment diameters tie Debye–Hückel/Born ({dh_scale:.1f}×) and packing ({pack_scale:.2f}×) diameters. PZ Round 4 inherits {lineage['number_of_cuts']} December stability cuts at the Kamps row {lineage['source_row']} stock with model-determined cut pressures and {lineage['pressure_residuals_in_objective']} Kamps pressure residuals in the objective.",
        "",
        "## Table 2 — Calibration vs. Strictly Held-Out VLE & Calorimetry Benchmarks",
        "",
        "| System / Arm | Campaign & Observable | Role | Scored/Req. | AARD (%) | Bias (%) | Comparator AARD (%) |",
        "|---|---|---|---:|---:|---:|---|",
        *[
            f"| {a} | {b.replace('$', '').replace('\\mathrm{CO_2}', 'CO₂').replace('P_{CO₂}', 'P_CO₂').replace('\\mathrm{tot}', 'tot').replace('P_{tot}', 'P_tot').replace('\\mathrm{PZ}', 'PZ').replace('P_{PZ}', 'P_PZ').replace('\\Delta H_{\\mathrm{abs}}', 'ΔH_abs').replace('\\&', '&').replace('\\%', '%').replace(chr(92) + chr(39) + 'u', 'ú').replace('^a', 'ᵃ')} | {c} | {d} | {e} | {f} | {g} |"
            for a, b, c, d, e, f, g in t2_md_rows
        ],
        "",
        f"ᵃ {t2_note_kamps} {t2_note_comp}",
        "",
        "## Table 3 — Four-Solid Liquidus and Crystallization Summary",
        "",
        "| Benchmark / Condition | Role | Coverage | Round 4 Result |",
        "|---|---|---|---|",
        *[
            f"| {b.replace('$', '').replace('_2', '₂').replace('\\%', '%')} | {r} | {s} | {res.replace('$', '').replace('\\cdot', '·').replace('\\tfrac{1}{2}', '½').replace('\\to', '→').replace('\\alpha', 'α').replace('\\geq', '≥').replace('\\log_{10}', 'log₁₀').replace('\\%', '%').replace('_2', '₂').replace('^+', '⁺').replace('^-', '⁻').replace('--', '–')} |"
            for b, r, s, res in t3_rows
        ],
        "",
        "## Table 4 — Unified 11-Solvent Stripper Duty Ranking (110 / 120 / 130 °C)",
        "",
        "Each duty cell lists `Q_des / Q_sens / Q_vap / Total` in GJ/t CO₂, ranked by 110 °C total.",
        "",
        "| Solvent arm (unloaded wt%) | 110 °C | 120 °C | 130 °C | Duty TPD | Wider TPD |",
        "|---|---:|---:|---:|---|---|",
        *[f"| {a} | {b} | {c} | {d} | {e} | {f} |" for a, b, c, d, e, f in t4_md_rows],
        "",
        f"† MEA+MDEA three-pair shares a {mm_duty_tc} °C rich absorber parent with a shallow resolved TPD descent ({mm_duty_d:.6f} RT); the full census finds {c_mm['descent_states']}/{c_mm['total']} descents across {min(mm_desc_ts):.2f}–{max(mm_desc_ts):.2f} K {mm_top_clause}. 130 °C values extrapolate donor organic reaction laws (e.g., {pz_rxn_upper_k} K upper bound for all {n_pz_rxns} PZ organic reactions).",
        "",
    ]
    md_path = out_dir / "paper2_tables.md"
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    written.append(md_path)
    return written


def write_readme(out_dir: Path, output_entries: dict[str, dict[str, Any]]) -> Path:
    lines = [
        "# Paper 2 Publication-Ready Displays",
        "",
        "Deterministic, hash-verified publication figures (vector PDF + 300-DPI PNG) and LaTeX/Markdown tables generated solely from the Astra-approved unified Paper 2 packet ([unified packet](../unified-packet/README.md)) and retained upstream ledgers with zero EOS recomputation and zero hard-coded numbers.",
        "",
        "## Figures",
        "",
        "| File | Summary | PDF (KiB) | PNG (KiB) |",
        "|---|---|---:|---:|",
    ]
    fig_desc = [
        ("fig1_pz_heldout_vle", "Stage 1 PZ Round 4 pressure parity and calibration vs. held-out campaign AARD against A12, zero-descent anchor, and Yi (2024) eNRTL"),
        ("fig2_pz_solids_and_freeman_sle", "Unloaded PZ–H₂O 4-solid phase diagram (Fosbøl T1 + held-out Hilliard DSC, invariants E1/peak/E2/P1) and loaded 8 m & 10 m Freeman Fig. 1 SLE"),
        ("fig3_cesar1_vle_heat_sle", "CESAR1 C4-heat vs. C0 vs. prior A12 C5-dicarb VLE/calorimetry benchmarks, unloaded Fosbøl T3 parity, and loaded hexahydrate boundary"),
        ("fig4_mdeapz_transfer_and_sle", "MDEA+PZ held-out Derks & Kamps/Bishnoi parity/AARD (M0 vs. M2 vs. prior A12 M0) and 45/5 vs. 35/15 crystallization saturation-index maps"),
        ("fig5_nonpz_blends_and_tpd_map", "Non-PZ blend VLE parity/AARD (MEA+MDEA, DEA+MDEA, MEA+AMP) and full 8-temperature TPD stability domain map"),
        ("fig6_unified_11solvent_duties", "Master unified 11-solvent 120 °C duty breakdown and 110–130 °C trajectories with TPD status badges and 130 °C reaction-extrapolation window"),
    ]
    for stem, desc in fig_desc:
        pdf_kb = output_entries[f"figures/{stem}.pdf"]["bytes"] / 1024.0
        png_kb = output_entries[f"figures/{stem}.png"]["bytes"] / 1024.0
        lines.append(f"| `{stem}.{{pdf,png}}` | {desc} | {pdf_kb:.1f} | {png_kb:.1f} |")

    lines.extend(
        [
            "",
            "## Tables",
            "",
            "- `tables/tab1_pz_and_blend_parameters.tex` — Fitted parameters, bounds, and conditional SEs (PZ Round 4, 4-solid laws, CESAR1 C4-heat, MDEA+PZ M2, MEA+MDEA 3-pair) with December Kamps-stock cut lineage.",
            "- `tables/tab2_vle_calorimetry_benchmarks.tex` — Master calibration vs. strictly held-out VLE and calorimetry benchmarks.",
            "- `tables/tab3_sle_summary.tex` — Complete 4-solid SLE summary across Fosbøl T1–T3, Hilliard App. I.1, Freeman Fig. 1, 5 m PZ duty stock, CESAR1, and MDEA+PZ.",
            "- `tables/tab4_unified_11solvent_duties.tex` — Master 11-solvent 110 / 120 / 130 °C stripper duty table and comparison arms.",
            "- `tables/paper2_tables.md` — Combined Markdown edition of Tables 1–4.",
            "",
            "## Deterministic Replay",
            "",
            "```bash",
            "uv run --no-sync python analyses/paper2/displays/generate_displays.py",
            "```",
            "",
        ]
    )
    readme_path = out_dir / "README.md"
    readme_path.write_text("\n".join(lines), encoding="utf-8")
    return readme_path


def generate(out_dir: Path) -> dict[str, Any]:
    input_hashes, paper2_packet, verification_summary = verify_inputs()

    data: dict[str, Any] = {
        "paper2_packet": paper2_packet,
        "pz_duty_csv": read_csv(INPUT_PATHS["pz_duty_csv"]),
        "pz_duty_json": read_json(INPUT_PATHS["pz_duty_json"]),
        "pz_packet": read_json(INPUT_PATHS["pz_packet"]),
        "pz_solid_laws": read_json(INPUT_PATHS["pz_solid_laws"]),
        "pz_vle_round4": read_csv(INPUT_PATHS["pz_vle_round4"]),
        "pz_unloaded_sle": read_csv(INPUT_PATHS["pz_unloaded_sle"]),
        "pz_freeman_curves_r4": read_csv(INPUT_PATHS["pz_freeman_curves_r4"]),
        "pz_freeman_curves_a12": read_csv(INPUT_PATHS["pz_freeman_curves_a12"]),
        "freeman_fig1": read_csv(INPUT_PATHS["freeman_fig1"]),
        "fosbol_sle": read_csv(INPUT_PATHS["fosbol_sle"]),
        "stage1_comparison": read_json(INPUT_PATHS["stage1_comparison"]),
        "cesar1_packet": read_json(INPUT_PATHS["cesar1_packet"]),
        "cesar1_c4_props": read_csv(INPUT_PATHS["cesar1_c4_props"]),
        "cesar1_c4_onsets": read_csv(INPUT_PATHS["cesar1_c4_onsets"]),
        "cesar1_c0_onsets": read_csv(INPUT_PATHS["cesar1_c0_onsets"]),
        "cesar1_c4_duty": read_csv(INPUT_PATHS["cesar1_c4_duty"]),
        "cesar1_c5_duty": read_csv(INPUT_PATHS["cesar1_c5_duty"]),
        "mdeapz_packet": read_json(INPUT_PATHS["mdeapz_packet"]),
        "mdeapz_vle": read_csv(INPUT_PATHS["mdeapz_vle"]),
        "mdeapz_sle_grid": read_csv(INPUT_PATHS["mdeapz_sle_grid"]),
        "mdeapz_sle_bounds": read_csv(INPUT_PATHS["mdeapz_sle_bounds"]),
        "mdeapz_duty": read_csv(INPUT_PATHS["mdeapz_duty"]),
        "nonpz_packet": read_json(INPUT_PATHS["nonpz_packet"]),
        "nonpz_vle_metrics": read_csv(INPUT_PATHS["nonpz_vle_metrics"]),
        "nonpz_duty": read_csv(INPUT_PATHS["nonpz_duty"]),
        "nonpz_tpd_grid": read_csv(INPUT_PATHS["nonpz_tpd_grid"]),
        "nonpz_ledger": read_json(INPUT_PATHS["nonpz_ledger"]),
        "single_duty": read_csv(INPUT_PATHS["single_duty"]),
        "reaction_windows": read_json(INPUT_PATHS["reaction_windows"]),
        "literature_observations": read_json(INPUT_PATHS["literature_observations"]),
    }

    fig_dir = out_dir / "figures"
    tab_dir = out_dir / "tables"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tab_dir.mkdir(parents=True, exist_ok=True)

    outputs: list[Path] = []
    outputs.extend(build_fig1(fig_dir, data))
    outputs.extend(build_fig2(fig_dir, data))
    outputs.extend(build_fig3(fig_dir, data))
    outputs.extend(build_fig4(fig_dir, data))
    outputs.extend(build_fig5(fig_dir, data))
    outputs.extend(build_fig6(fig_dir, data))
    outputs.extend(build_tables(tab_dir, data))

    output_entries: dict[str, dict[str, Any]] = {}
    for path in sorted(outputs):
        rel = path.relative_to(out_dir).as_posix()
        output_entries[rel] = {
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }

    readme_path = write_readme(out_dir, output_entries)
    output_entries[readme_path.relative_to(out_dir).as_posix()] = {
        "bytes": readme_path.stat().st_size,
        "sha256": sha256_file(readme_path),
    }

    manifest = {
        "schema_version": 1,
        "generator": "analyses/paper2/displays/generate_displays.py",
        "paper2_packet_sha256": input_hashes[INPUT_PATHS["paper2_packet"]],
        "wheel": paper2_packet.get("wheel"),
        "renderer": {
            "matplotlib": matplotlib.__version__,
            "numpy": np.__version__,
            "png_dpi": 300,
            "pdf_fonttype": 42,
        },
        "input_verification": verification_summary,
        "inputs": dict(sorted(input_hashes.items())),
        "outputs": dict(sorted(output_entries.items())),
    }
    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE, help="Output directory for generated displays.")
    args = parser.parse_args()
    manifest = generate(args.output.resolve())
    print(f"Generated {len(manifest['outputs'])} display files in {args.output.resolve().name}")
    for name, info in manifest["outputs"].items():
        print(f"  {name:48s} {info['bytes']/1024:6.1f} KiB  {info['sha256'][:12]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

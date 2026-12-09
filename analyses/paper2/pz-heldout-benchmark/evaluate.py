"""Replay the source-verified single-PZ pressure and loaded liquidus benchmarks."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
import tempfile
import warnings
from collections import defaultdict
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402
from epcsaft import equilibrium as eq  # noqa: E402

from analyses.amines.wheel import verify  # noqa: E402

matplotlib.use("Agg")
from matplotlib import pyplot as plt  # noqa: E402

FOSBOL = import_module("analyses.amines.results.prototype.pz-fosbol-sle.run")
STAGE0 = FOSBOL.stage0
CHECKS = FOSBOL.blending
PZ, WATER, CO2 = FOSBOL.PZ, FOSBOL.WATER, FOSBOL.CO2
HPZCOO = "protonated-piperazine-carbamate"
ARCHIVE_HASH = "7285551c2f859ecb0e468e3404c328b668ce1d30f8789a9a3bd02483b04ccb39"
LIQUIDUS_BRACKET_K = (232.0, 395.0)
LIQUIDUS = "declared-solids liquidus"


def data_rows(receipt):
    data = FOSBOL.checked(HERE / receipt["file"], receipt["csv_sha256"])
    rows = list(csv.DictReader(data.decode().splitlines()))
    if len(rows) != receipt["rows"]:
        raise ValueError(f"Unexpected row count in {receipt['file']}")
    return rows


def observations(receipts, mass_pz):
    for name, receipt in receipts.items():
        if name.startswith("Freeman"):
            continue
        for i, raw in enumerate(data_rows(receipt), 1):
            t = float(raw["T_K"]) if "T_K" in raw else float(raw["T_C"]) + 273.15
            if "PZ_M" in raw:
                molarity = float(raw["PZ_M"])
                m = molarity / (1.0 - molarity * mass_pz)
            elif "PZ_mass_percent" in raw:
                w = float(raw["PZ_mass_percent"]) / 100
                m = w / (mass_pz * (1 - w))
            else:
                m = float(raw.get("mPZ") or raw["m_PZ"])

            if "mCO2" in raw:
                alpha = float(raw["mCO2"]) / m
            elif "alpha_per_PZ" in raw:
                alpha = float(raw["alpha_per_PZ"])
            else:
                alpha = 2 * float(raw.get("alpha_per_alkalinity", 0))

            if "quantity" in raw:
                values = {raw["quantity"]: 1000 * float(raw["pressure_kPa"])}
            else:
                values = {
                    q: float(raw[k]) * factor
                    for k, q, factor in (
                        ("pCO2_kPa", "P_CO2", 1000),
                        ("pPZ_Pa", "P_PZ", 1),
                        ("pTot_kPa", "P_tot", 1000),
                        ("p_MPa", "P_tot", 1e6),
                    )
                    if k in raw
                }

            locator = ":".join(
                f"{k} {raw[k]}"
                for k in ("pdf_page", "page", "table", "block", "column", "row")
                if k in raw
            )
            for quantity, pressure in values.items():
                if pressure <= 0 or not math.isfinite(pressure):
                    raise ValueError(f"{name} {locator}: invalid pressure {pressure}")
                yield dict(
                    dataset=name,
                    source_row=i,
                    locator=locator,
                    quantity=quantity,
                    observed_Pa=pressure,
                    T_K=t,
                    mPZ_mol_per_kg_water=m,
                    alpha_mol_CO2_per_mol_PZ=alpha,
                    source_flag=raw.get("phase", "")
                    if raw.get("decision", "").startswith("exclude")
                    else "|".join(
                        k
                        for k in ("note_D5_campaign", "note_below_1_Pa")
                        if raw.get(k) == "yes"
                    ),
                    excluded=raw.get("decision", "").startswith("exclude"),
                    derived_observation=name == "Xu & Rochelle 2011"
                    and quantity == "P_CO2",
                    pressure_seed_Pa=values.get("P_tot")
                    or float(raw.get("pH2O_Pa", 0))
                    or max(1e4, pressure),
                )


def template_for(spec, historical):
    template = spec.problem(
        "bubble", dict(T=313.15, P=1e5, water=55.5, amine=2.0, co2=1.0)
    )
    if not historical:
        template.phases = [
            template.phases[0],
            eq.Phase(
                "V",
                kind="vapor",
                support=[WATER, CO2, PZ],
                amount=eq.Pinned(0.0),
                composition_guess={WATER: 0.5, CO2: 0.4999, PZ: 0.0001},
            ),
        ]
    return template


def solve_vle(spec, template, masses, t, m, alpha, seed):
    feed = {WATER: 1 / masses[WATER], PZ: m}
    if alpha:
        feed[CO2] = m * alpha
    problem = CHECKS.make_bubble_problem(template, t, feed, seed, T_min=t, T_max=t)
    if not alpha:
        reactions = [r for r in problem.reactions if r.name in ("R1", "P1", "P2")]
        active = set(feed).union(*(r.stoichiometry for r in reactions))
        problem.reactions = reactions
        problem.phases = [
            eq.Phase(
                "L",
                kind="liquid",
                support=[s for s in spec.parameters.component_ids if s in active],
            ),
            eq.Phase("V", kind="vapor", support=[WATER, PZ], amount=eq.Pinned(0.0)),
        ]
    try:
        with warnings.catch_warnings(record=True) as caught:
            solved = CHECKS.solve_with_fallback(spec.model, problem)
        diagnostics = dict(
            solver_message=solved.message,
            solver_max_residual=CHECKS.max_abs_residual(solved),
            warnings=" | ".join(dict.fromkeys(str(w.message) for w in caught)),
        )
        values = {}
        if (
            solved.pressure is not None
            and math.isfinite(solved.pressure)
            and solved.pressure > 0
        ):
            fractions = dict(
                zip(
                    spec.parameters.component_ids,
                    solved.phase_mole_fractions(1),
                    strict=True,
                )
            )
            diagnostics["vapor_sum_error"] = abs(sum(fractions.values()) - 1)
            values = {
                "P_tot": solved.pressure,
                "P_CO2": solved.pressure * fractions[CO2],
                "P_PZ": solved.pressure * fractions[PZ],
                "P_HPZCOO": solved.pressure * fractions[HPZCOO],
            }
        passed = (
            solved.success
            and solved.requested_tolerance_met
            and bool(values)
            and diagnostics["vapor_sum_error"] <= 1e-9
        )
        return values, diagnostics, passed
    except (ValueError, RuntimeError) as exc:
        return {}, {"solver_message": f"{type(exc).__name__}: {exc}"}, False


def vle_results(model, spec, template, masses, point, receipts):
    rows, cache = [], {}
    for row in observations(receipts, masses[PZ]):
        output = dict(model=model, **row)
        rows.append(output)
        if row["excluded"]:
            output.update(status="source_precipitation", predicted_Pa=None)
            continue
        t, m, alpha = (
            row[k] for k in ("T_K", "mPZ_mol_per_kg_water", "alpha_mol_CO2_per_mol_PZ")
        )
        key = (t, m, alpha, row["pressure_seed_Pa"])
        if key not in cache:
            cache[key] = solve_vle(spec, template, masses, *key)
        values, diagnostics, passed = cache[key]
        predicted = values.get(row["quantity"])
        valid = predicted is not None and math.isfinite(predicted) and predicted > 0
        status = "scored" if passed and valid else "solver_unavailable"
        output.update(
            status=status,
            predicted_Pa=predicted if valid else None,
            calculated_P_total_Pa=values.get("P_tot"),
            calculated_P_HPZCOO_Pa=values.get("P_HPZCOO"),
            outside_source_reaction_ranges="|".join(
                r["name"]
                for r in point["reactions"]["aqueous"]
                if r["name"] in {reaction.name for reaction in template.reactions}
                and (alpha or r["name"] in ("R1", "P1", "P2"))
                and not r["correlation"]["temperature_min"]
                <= t
                <= r["correlation"]["temperature_max"]
            ),
            **diagnostics,
        )
        if status == "scored":
            output["error_Pa"] = predicted - row["observed_Pa"]
            output["error_pct"] = 100 * output["error_Pa"] / row["observed_Pa"]
    return rows


def sle_prediction(liquid, m, alpha, solid):
    w = m * liquid.masses[PZ] / (1 + m * liquid.masses[PZ])
    bracket = {}
    try:
        stage = "bracket"
        bounds = [liquid.affinity(t, w, alpha=alpha) for t in LIQUIDUS_BRACKET_K]
        lo, hi = [max(a.values()) if solid is None else a[solid] for a in bounds]
        bracket = dict(ln_saturation_at_232K=lo, ln_saturation_at_395K=hi)
        if lo * hi > 0:
            return dict(status="same_sign_at_bracket_ends", T_K=None, **bracket)
        stage = "liquidus"
        t = FOSBOL.temperature(liquid, w, alpha=alpha, solid=solid)
        a = liquid.affinity(t, w, alpha=alpha)
        governing = max(a, key=a.get)
        residual = a[governing if solid is None else solid]
        return dict(
            status="scored",
            T_K=t,
            governing_solid=governing,
            ln_saturation_at_root=residual,
            **bracket,
        )
    except (ValueError, RuntimeError) as exc:
        return dict(
            status=f"{stage}_unavailable", T_K=None, solver_message=str(exc), **bracket
        )


def grid_predictions(liquid, m, alpha):
    branches = {
        solid: sle_prediction(liquid, m, alpha, solid) for solid in FOSBOL.FORMULAS
    }
    envelope = sle_prediction(liquid, m, alpha, None)
    # At a successful envelope root, its governing branch has the same zero.
    # A successful branch root also solves the envelope when it governs there.
    for solid, branch in branches.items():
        if envelope["status"] == "scored" and envelope["governing_solid"] == solid:
            failed, solved, equivalent = branch, envelope, LIQUIDUS
        elif branch["status"] == "scored" and branch["governing_solid"] == solid:
            failed, solved, equivalent = envelope, branch, solid
        else:
            continue
        if failed["status"] == "liquidus_unavailable":
            failed.update(
                initial_status=failed["status"],
                status="scored",
                equivalent_root=equivalent,
                **{
                    k: solved[k]
                    for k in ("T_K", "governing_solid", "ln_saturation_at_root")
                },
            )
    return {**branches, LIQUIDUS: envelope}


def sle_results(liquid, receipt):
    points, curves = [], []
    for r in data_rows(receipt):
        m = int(r["mPZ_mol_per_kg_water"])
        alpha = float(r["alpha_mol_CO2_per_mol_alkalinity"])
        observed = float(r["T_C"]) + 273.15
        prediction = (
            sle_prediction(liquid, m, alpha, FOSBOL.HEX)
            if r["branch"] == "lean_hexahydrate"
            else dict(status="rich_monohydrate_law_undeclared", T_K=None)
        )
        t = prediction["T_K"]
        points.append(
            dict(
                **r,
                observed_T_K=observed,
                **prediction,
                error_K=None if t is None else t - observed,
            )
        )
    for m in (8, 10):
        for i in range(24):
            alpha = i / 50
            for solid, prediction in grid_predictions(liquid, m, alpha).items():
                curves.append(
                    dict(
                        mPZ_mol_per_kg_water=m,
                        alpha_mol_CO2_per_mol_alkalinity=alpha,
                        solid=solid,
                        **prediction,
                    )
                )
    return points, curves


def metrics(rows, error, unit):
    scored = [row for row in rows if row["status"] == "scored"]
    out = dict(rows=len(rows), scored=len(scored), unavailable=len(rows) - len(scored))
    if scored:
        errors = [r[error] for r in scored]
        out.update(
            {
                f"mae_{unit}": fmean(map(abs, errors)),
                f"bias_{unit}": fmean(errors),
                f"rmse_{unit}": math.sqrt(fmean(e * e for e in errors)),
            }
        )
    return out


def summarize_vle(rows, receipts):
    groups = defaultdict(list)
    for r in rows:
        groups[r["dataset"], r["quantity"]].append(r)
    scores = defaultdict(dict)
    for (dataset, quantity), group in groups.items():
        score = metrics(group, "error_Pa", "Pa")
        score["source_excluded"] = sum(r["excluded"] for r in group)
        score["solver_unavailable"] = score["unavailable"] - score["source_excluded"]
        yi = receipts[dataset]["comparisons"].get(quantity)
        score["yi_2024"] = yi
        relative = metrics(group, "error_pct", "pct")
        score["aard_pct"] = relative.get("mae_pct")
        score["bias_pct"] = relative.get("bias_pct")
        scores[dataset][quantity] = score
    return scores


def plot_sle(path, points, curves):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.4), sharey=True)
    styles = {
        FOSBOL.ICE: ("#59a5dd", "-."),
        FOSBOL.HEX: ("#117467", "-"),
        FOSBOL.HEMI: ("#9c6615", "-."),
        FOSBOL.ANH: ("#795db1", "-."),
        LIQUIDUS: ("#39404a", ":"),
    }
    for m, ax in zip((8, 10), axes, strict=True):
        for solid, (color, ls) in styles.items():
            series = [
                r
                for r in curves
                if r["mPZ_mol_per_kg_water"] == m and r["solid"] == solid
            ]
            ax.plot(
                [r["alpha_mol_CO2_per_mol_alkalinity"] for r in series],
                [
                    r["T_K"] - 273.15 if r["T_K"] is not None else math.nan
                    for r in series
                ],
                color=color,
                linestyle=ls,
                label=solid
                if any(r["solid"] == solid and r["T_K"] is not None for r in curves)
                else f"{solid} (no bracketed root)",
            )
        for branch, label, style in (
            ("lean_hexahydrate", "Freeman lean transitions", "ks"),
            (
                "rich_liquid_limit",
                "Freeman rich limits (H⁺PZCOO⁻·H₂O law undeclared)",
                "r^--",
            ),
        ):
            series = [
                r
                for r in points
                if int(r["mPZ_mol_per_kg_water"]) == m and r["branch"] == branch
            ]
            ax.plot(
                [float(r["alpha_mol_CO2_per_mol_alkalinity"]) for r in series],
                [float(r["T_C"]) for r in series],
                style,
                label=label,
                markersize=4,
            )
        ax.set(title=f"{m} mol PZ/kg H₂O", xlabel="CO₂ loading (mol/mol alkalinity)")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Temperature (°C)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def load_point(path, a12):
    raw = path.read_bytes()
    obj = json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)
    point = obj.get("endpoint", obj)
    if "components" in point:
        point = dict(parameters=point, reactions=a12["reactions"], coordinates=[])
        basis = "candidate PC-SAFT mapping with frozen historical A12 reactions"
    else:
        basis = "candidate endpoint parameters and declared aqueous reactions"
        point = {"coordinates": [], **point}
    return point, dict(sha256=sha256(raw).hexdigest(), basis=basis)


def run(params, variant, output):
    wheel = verify()
    receipts = STAGE0.read(HERE / "source_receipts.json")
    laws_path = FOSBOL.HERE / "summary.json"
    laws = STAGE0.read(laws_path)["law_abc"]
    output.mkdir(parents=True, exist_ok=True)
    summary = dict(
        wheel_sha256=wheel,
        source_receipts_sha256=sha256(
            (HERE / "source_receipts.json").read_bytes()
        ).hexdigest(),
        fosbol_summary_sha256=sha256(laws_path.read_bytes()).hexdigest(),
        solid_law_abc=laws,
        models={},
    )
    with tempfile.TemporaryDirectory(prefix="pz-holdout-") as tmp:
        folder = Path(tmp)
        archive = STAGE0.HERE / "a12_inputs.zip"
        FOSBOL.checked(archive, ARCHIVE_HASH)
        with ZipFile(archive) as z:
            z.extractall(folder)
        route, original, a12 = STAGE0.endpoint(folder)
        if params is None:
            point, spec = a12, original
            identity = dict(sha256=ARCHIVE_HASH, basis="frozen historical A12 archive")
            variants = (
                ("historical", "liquid-only") if variant == "both" else (variant,)
            )
        else:
            point, identity = load_point(params, a12)
            spec = route.bind(point)
            variants = ("liquid-only",)
        masses = {
            c["component_id"]: c["fixed"]["molar_mass"]["value"]["magnitude"]
            for c in point["parameters"]["components"]
        }
        # The vapor declaration does not participate in a one-liquid SLE activity calculation.
        template = template_for(spec, False)
        liquid = FOSBOL.Liquid(
            spec.model,
            spec.parameters.component_ids,
            masses,
            template.neutral_reference,
            template.reactions,
        )
        liquid.laws.update(laws)

        for label in variants:
            name = f"a12-{label}" if params is None else "candidate"
            template = template_for(spec, label == "historical")
            vle = vle_results(name, spec, template, masses, point, receipts["datasets"])
            expected = sum(
                r["rows"]
                for n, r in receipts["datasets"].items()
                if not n.startswith("Freeman")
            )
            expected += receipts["datasets"]["Xu & Rochelle 2011"]["rows"]
            assert len(vle) == expected
            STAGE0.table(output / f"vle_{name}.csv", vle)
            summary["models"][name] = dict(
                **identity,
                vapor_species=list(template.phases[1].support),
                vle=summarize_vle(vle, receipts["datasets"]),
            )

        points, curves = sle_results(
            liquid, receipts["datasets"]["Freeman 2010 Fig. 1"]
        )
        STAGE0.table(output / "freeman_sle_results.csv", points)
        STAGE0.table(output / "loaded_sle_curves.csv", curves)
        summary["loaded_sle"] = dict(
            models=list(summary["models"]),
            score_by_molality={
                m: metrics(
                    [
                        r
                        for r in points
                        if int(r["mPZ_mol_per_kg_water"]) == m
                        and r["branch"] == "lean_hexahydrate"
                    ],
                    "error_K",
                    "K",
                )
                for m in (8, 10)
            },
            rich_liquid_limits=sum(
                r["status"] == "rich_monohydrate_law_undeclared" for r in points
            ),
            grid_equivalent_roots=sum("equivalent_root" in r for r in curves),
            curve_status_counts={
                state: sum(r["status"] == state for r in curves)
                for state in sorted({r["status"] for r in curves})
            },
        )
        STAGE0.save(output / "summary.json", summary)
        plot_sle(output / "loaded_sle.png", points, curves)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--params",
        type=Path,
        help="Stage 1 endpoint JSON, fit report JSON(.gz), or raw PZ parameter mapping",
    )
    parser.add_argument(
        "--variant",
        choices=("both", "historical", "liquid-only"),
        default="both",
        help="A12 vapor support for baseline replay",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Output directory (candidate runs default to ./pz-heldout-candidate)",
    )
    args = parser.parse_args()
    if args.params is not None and args.variant == "historical":
        parser.error("Candidate endpoints use liquid-only HPZCOO")
    output = args.output or (Path("pz-heldout-candidate") if args.params else HERE)
    run(args.params, args.variant, output)


if __name__ == "__main__":
    main()

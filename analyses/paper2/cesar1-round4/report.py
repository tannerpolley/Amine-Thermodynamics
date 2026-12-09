"""Summarize retained outputs and render the closeout figure."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from tempfile import gettempdir

import numpy as np

from assessment import FACTORS, GROUPS, LOADINGS, TEMPERATURES, UNRESOLVED
import calibration as cal
from calibration import ARMS, HERE, PRIOR, ROOT, STOCK
from analyses.amines.wheel import engine_commit, verify

DUTY_TERMS = ("Q_des_GJ_t", "Q_sens_GJ_t", "Q_vap_GJ_t", "Q_total_GJ_t")
N_EXPECTED = dict(
    Hartono_CO2=43,
    Hartono_CESAR_P=79,
    Hartono_CESAR_heat=44,
    Bruder_CO2=49,
    Tong_P=99,
    Li_CO2_supported=58,
    Morlando_P_supported=236,
    Morlando_heat=128,
    unloaded_P=36,
)


def table(arm, name):
    return cal.read(HERE / f"{arm}_{name}.csv")


def metrics(rows):
    ret = {}
    for metric, n in N_EXPECTED.items():
        selected = [
            r for r in rows if r["metric"] == metric and r["in_comparison"] == "True"
        ]
        assert len(selected) == n, (metric, len(selected), n)
        good = [r for r in selected if r["status"] == "available"]
        err = [abs(float(r["predicted"]) / float(r["observed"]) - 1) for r in good]
        ret[metric] = dict(
            AARD_percent=float(100 * np.mean(err)) if err else None,
            available=len(good),
            requested=n,
        )
    return ret


def extended_properties(rows):
    requests = {
        "Morlando_140_150_all": ("Morlando_P_supported", 403.15, 423.15, 44),
        "Li_140_150": ("Li_CO2_supported", 403.15, 423.15, 15),
        "Li_160": ("Li_CO2_supported", 423.15, 433.15, 5),
    }
    result = {}
    for name, (metric, low, high, n) in requests.items():
        selected = [
            r for r in rows if r["metric"] == metric and low < float(r["T_K"]) <= high
        ]
        assert len(selected) == n, (name, len(selected))
        good = [r for r in selected if r["status"] == "available"]
        err = [abs(float(r["predicted"]) / float(r["observed"]) - 1) for r in good]
        result[name] = dict(
            AARD_percent=float(100 * np.mean(err)) if err else None,
            available=len(good),
            requested=n,
        )
    return result


def signed_errors(errors):
    if not errors:
        return dict(MAE=None, bias=None, RMSE=None)
    err = np.asarray(errors)
    return dict(
        MAE=float(np.mean(abs(err))),
        bias=float(np.mean(err)),
        RMSE=float(np.sqrt(np.mean(err**2))),
    )


def sle_metrics(rows):
    obs = [r for r in rows if r["cohort"] == "Fosbol_T3"]
    assert len(obs) == 24
    good = [r for r in obs if r["status"] == "available"]
    return dict(
        signed_errors([float(r["T_first_K"]) - float(r["observed_K"]) for r in good]),
        available=len(good),
        requested=len(obs),
        solid_matches=sum(r["first_solid"] == r["observed_solid"] for r in good),
        unflagged=signed_errors(
            [
                float(r["T_first_K"]) - float(r["observed_K"])
                for r in good
                if not r["flag"]
            ]
        ),
    )


def duty_values(rows):
    result = []
    for row in rows:
        out = {
            k: float(row[k]) if row.get(k) else None
            for k in (
                *DUTY_TERMS,
                "T_strip_K",
                "alpha_rich",
                "alpha_lean",
                "capacity_mol_per_kg_unloaded",
                "absorber_target_error_Pa",
                "lean_target_error_Pa",
            )
        }
        out.update(
            {
                k: row.get(k)
                for k in (
                    "stripper_status",
                    "stripper_donor_reaction_extrapolation",
                    "lean_original_reaction_extrapolation",
                    "hot_rich_original_reaction_extrapolation",
                )
            }
        )
        result.append(out)
    assert len(result) == 3
    return result


def duty_phase_status(cases, tpd):
    protocol = [
        r for r in tpd if r["cohort"] == "duty" and r["pressure_role"] == "protocol"
    ]
    for case in cases:
        t = case["T_strip_K"]
        checks = [
            r
            for r in protocol
            if r["endpoint"] == "absorber" or r.get("T_strip_K", r["T_K"]) == t
        ]
        witnesses = [
            trial
            for row in checks
            for trial in row.get("trials", [])
            if trial["resolved_descent"]
        ]
        incomplete = [
            r["endpoint"]
            for r in checks
            if not r["completed"]
            or any(trial["evidence"] in UNRESOLVED for trial in r.get("trials", []))
        ]
        if witnesses:
            status = "resolved descent"
        elif incomplete or len(checks) != 5:
            status = "inconclusive"
        else:
            status = "no descent in trial set"
        case.update(
            phase_status=status,
            protocol_parents=len(checks),
            protocol_incomplete_endpoints=incomplete,
            protocol_descents_by_side=dict(
                Counter(density_side(trial) for trial in witnesses)
            ),
        )
    return cases


def density_side(trial):
    side = trial["quantities"].get("density_side")
    if side in (1, 2):
        return "dense" if side == 2 else "gas"
    packing = trial.get("packing")
    return "unknown" if packing is None else "dense" if packing >= 0.1 else "gas"


def tpd_tables(arm, tpd):
    parents, witnesses = [], []
    for row in tpd:
        trials = row.get("trials", [])
        descents = [t for t in trials if t["resolved_descent"]]
        assert all(t["quantities"]["tpd_over_rt"] < 0 for t in descents)
        identity = {
            k: json.dumps(v, separators=(",", ":")) if isinstance(v, dict) else v
            for k, v in row.items()
            if k != "trials"
        }
        unresolved = sum(t["evidence"] in UNRESOLVED for t in trials)
        depth = [t["quantities"]["tpd_over_rt"] for t in descents]
        dense = sum(density_side(t) == "dense" for t in descents)
        parents.append(
            dict(
                identity,
                available=bool(row["completed"] and not unresolved),
                trial_count=len(trials),
                unresolved_trials=unresolved,
                descents=len(depth),
                dense_descents=dense,
                deepest_descent_RT=min(depth, default=None),
            )
        )
        for trial in descents:
            pair = sorted(trial["x"].items(), key=lambda cell: -cell[1])[:3]
            witnesses.append(
                dict(
                    identity,
                    side=density_side(trial),
                    trial_kind=trial["kind"],
                    depth_RT=trial["quantities"]["tpd_over_rt"],
                    packing=trial["packing"],
                    species_1=pair[0][0],
                    x_1=pair[0][1],
                    species_2=pair[1][0],
                    x_2=pair[1][1],
                    species_3=pair[2][0],
                    x_3=pair[2][1],
                )
            )
    cal.write(f"{arm}_tpd_parents.csv", parents)
    if witnesses:
        cal.write(f"{arm}_tpd_descents.csv", witnesses)
    groups = {}
    for label in dict.fromkeys(r["cohort"] for r in parents):
        subset = [r for r in parents if r["cohort"] == label]
        of_kind = [r for r in witnesses if r["cohort"] == label]
        missed = Counter(r["status"] for r in subset if not r["available"])
        groups[label] = dict(
            descent_parents=sum(r["descents"] > 0 for r in subset),
            dense_descent_parents=sum(r["dense_descents"] > 0 for r in subset),
            available=len(subset) - sum(missed.values()),
            requested=len(subset),
            trial_count=sum(r["trial_count"] for r in subset),
            unresolved_trials=sum(r["unresolved_trials"] for r in subset),
            missed=dict(missed),
            descents_by_side=dict(Counter(r["side"] for r in of_kind)),
            deepest_descent_RT=min((r["depth_RT"] for r in of_kind), default=None),
            deepest_dense_descent_RT=min(
                (r["depth_RT"] for r in of_kind if r["side"] == "dense"), default=None
            ),
        )
    assert groups["grid"]["requested"] == len(TEMPERATURES) * len(LOADINGS) * len(
        FACTORS
    )
    return groups


def old_results():
    old = cal.pz.load(PRIOR / "summary.json")
    stats = {}
    for arm in ARMS[1:]:
        row = old[arm]
        solid = cal.read(PRIOR / f"{arm}_first_onsets.csv")[:24]
        observed = cal.study.prior.solid
        stats[arm] = dict(
            properties={
                k: dict(
                    AARD_percent=v,
                    available=row["counts"][k],
                    requested=row["counts"][k],
                )
                for k, v in row["aard_percent"].items()
                if k in N_EXPECTED
            },
            nmr_MAE_mole_fraction=row["nmr_MAE_mole_fraction"],
            unloaded_SLE_K=dict(
                signed_errors(
                    [
                        float(p["T_K"]) - float(o["T_K"])
                        for p, o in zip(solid, observed, strict=True)
                    ]
                ),
                available=24,
                requested=24,
                solid_matches=row["SLE_assignments_correct"],
            ),
            loaded_SLE_first_onset_range_C=row["SLE_endpoints_C"],
            finite_TPD_parents=dict(
                requested=len(row["stability"]),
                available=sum(r["completed"] == "True" for r in row["stability"]),
                descent_parents=sum(r["descents"] > 0 for r in row["stability"]),
                trial_count=sum(r["trials"] for r in row["stability"]),
            ),
            duty=duty_values(row["duty"]),
        )
    return stats


def nmr_metrics(rows):
    assert len(rows) == 8
    good = [r for r in rows if r["status"] == "available"]
    return dict(
        available=len(good),
        requested=len(rows),
        MAE_mole_fraction={
            key: float(
                np.mean([abs(float(r[f"pred_{key}"]) - float(r[key])) for r in good])
            )
            if good
            else None
            for key in GROUPS
        },
    )


def loaded_summary(onsets, affinity):
    rows = [r for r in onsets if r["cohort"] == "loaded"]
    assert len(rows) == 17
    return dict(
        status_counts=dict(Counter(r["status"] for r in rows)),
        all_onsets=[
            dict(
                alpha=float(r["alpha"]),
                status=r["status"],
                T_K=float(r["T_first_K"]) if r["T_first_K"] else None,
                solid=r["first_solid"] or None,
            )
            for r in rows
        ],
        near_25C_rich_side=[
            dict(alpha=(r["observation"] - 1) / 20, **r["affinities"])
            for r in affinity
            if r["cohort"] == "loaded"
            and r["observation"] >= 13
            and r["T_K"] == 298
            and r["status"] == "available"
        ],
    )


def digest(path):
    return dict(
        path=path.relative_to(ROOT).as_posix(),
        sha256=sha256(path.read_bytes()).hexdigest(),
    )


def packet():
    result = dict(
        schema_version=1,
        solvent="AMP+PZ (CESAR1)",
        issues=[454, 465, 464],
        status="prototype awaiting independent review",
        engine=dict(version="0.1.2", commit=engine_commit(), wheel_sha256=verify()),
        foundation=dict(
            pz=digest(cal.ROUND4),
            pz_chart="11-coordinate primary, round 4",
            Kamps_pressure_rows_in_objective=0,
            December_Kamps_stock_cut_count=2,
            amp="frozen Paper 1 AMP Fit A",
            amp_fit_sha256=cal.AMP_HASH,
            vapor_species=[cal.W, cal.CO2, cal.AMP, cal.PZ],
        ),
        unloaded_mass_fractions=STOCK,
        loading_basis="mol CO2 per mol AMP + PZ",
        calibration_blocks={
            "Hartono2021 partial pressure": 43,
            "Hartono2013 unloaded total pressure": 36,
            "Fosbol2011 Table 3 affinity": 24,
            "Hartono2021 heat": 44,
        },
        tpd_grid=dict(T_K=TEMPERATURES, alpha=LOADINGS, relative_pressure=FACTORS),
        solids_log_K_a_b_c=cal.solid_laws(),
        comparisons={
            "A12": old_results(),
            "published_e_NRTL": cal.read(cal.study.SRC / "enrtl.csv"),
        },
    )
    arms = {}
    for arm in ARMS:
        onsets = table(arm, "onsets")
        affinity = cal.pz.load(HERE / f"{arm}_solid_affinity.json.gz")
        tpd_parts = sorted(HERE.glob(f"{arm}_tpd*.json.gz"))
        raw_tpd = [row for part in tpd_parts for row in cal.pz.load(part)]
        tpd = tpd_tables(arm, raw_tpd)
        properties = table(arm, "properties")
        record = dict(
            properties=metrics(properties),
            extrapolation=extended_properties(properties),
            nmr=nmr_metrics(table(arm, "nmr")),
            unloaded_SLE_K=sle_metrics(onsets),
            loaded_SLE=loaded_summary(onsets, affinity),
            TPD=tpd,
            duty=duty_phase_status(duty_values(table(arm, "duty")), raw_tpd),
            ledgers={
                key: f"{arm}_{key}.csv"
                for key in (
                    "properties",
                    "grid",
                    "nmr",
                    "onsets",
                    "solid_roots",
                    "tpd_parents",
                    "duty",
                    "duty_states",
                    "caloric",
                )
            },
        )
        record["ledgers"].update(
            tpd_trials=[part.name for part in tpd_parts],
            solid_affinity=f"{arm}_solid_affinity.json.gz",
        )
        if (HERE / f"{arm}_tpd_descents.csv").exists():
            record["ledgers"]["tpd_descents"] = f"{arm}_tpd_descents.csv"
        if arm != "C0":
            record["fit"] = cal.pz.load(HERE / f"{arm}.json")
            record["conditional_uncertainty"] = cal.pz.load(
                HERE / f"{arm}_uncertainty.json"
            )
            record["verification"] = cal.pz.load(HERE / f"{arm}_verification.json")
        arms[arm] = record
    result["arms"] = arms
    cal.dump("packet_cesar1_round4.json", result)
    return result


def plot(data, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    )
    fig = plt.figure(figsize=(13, 7.5), layout="constrained")
    grid = fig.add_gridspec(2, 6)
    colors = {"C0": "#626875", "C4-heat": "#007e78", "C5-dicarb": "#b44c2a"}
    markers = {"C0": "o", "C4-heat": "s", "C5-dicarb": "^"}
    fig.suptitle(
        "CESAR1 on the round-4 piperazine foundation",
        x=0.022,
        ha="left",
        fontsize=17,
        weight="bold",
    )
    for j, (key, label) in enumerate(
        (
            ("Hartono_CO2", "Hartono · CO₂ partial pressure"),
            ("Bruder_CO2", "Brúder · CO₂ partial pressure"),
            ("Morlando_P_supported", "Morlando · total pressure"),
        )
    ):
        ax = fig.add_subplot(grid[0, 2 * j : 2 * j + 2])
        lim = []
        for arm in ARMS:
            rows = [
                r
                for r in table(arm, "properties")
                if r["metric"] == key
                and r["in_comparison"] == "True"
                and r["status"] == "available"
            ]
            x, y = (
                np.asarray([float(r[k]) for r in rows])
                for k in ("observed", "predicted")
            )
            assert np.all(x > 0) and np.all(y > 0)
            ax.scatter(
                x,
                y,
                s=14,
                facecolors="none",
                edgecolors=colors[arm],
                alpha=0.57,
                linewidths=0.7,
                marker=markers[arm],
                label=arm,
            )
            lim.extend([min(x), min(y), max(x), max(y)])
        ax.plot(
            [min(lim), max(lim)],
            [min(lim), max(lim)],
            color=".48",
            linewidth=1,
            linestyle=":",
        )
        ax.set(
            xscale="log",
            yscale="log",
            title=label,
            xlabel="Observed (kPa)",
            ylabel="Calculated (kPa)",
            aspect="equal",
        )
        if j == 0:
            ax.legend(frameon=False, fontsize=8, loc="upper left")

    ax = fig.add_subplot(grid[1, :3])
    for arm in ARMS:
        rows = data["arms"][arm]["loaded_SLE"]["all_onsets"]
        available = [r for r in rows if r["status"] == "available"]
        below = [
            r for r in rows if r["status"] == "undersaturated over sampled interval"
        ]
        other = [r for r in rows if r not in available + below]
        ax.scatter(
            [r["alpha"] for r in available],
            [r["T_K"] for r in available],
            color=colors[arm],
            marker=markers[arm],
            s=24,
            label=arm,
        )
        ax.scatter(
            [r["alpha"] for r in below],
            [263] * len(below),
            color=colors[arm],
            marker="v",
            s=14,
            alpha=0.64,
        )
        ax.scatter(
            [r["alpha"] for r in other],
            [333] * len(other),
            color=colors[arm],
            marker="x",
            s=20,
        )
    ax.axvspan(0.60, 0.80, color="#8e8476", alpha=0.11)
    ax.text(
        0.79,
        303,
        "Morlando reports\nsolids above 0.60",
        ha="right",
        color="#564a40",
        fontsize=9,
    )
    ax.text(
        0.015,
        264,
        "▼  undersaturated in sampled window",
        ha="left",
        va="bottom",
        fontsize=8,
    )
    ax.set(
        title="First solid on cooling · four declared solids",
        xlim=(-0.02, 0.82),
        ylim=(261, 335),
        xlabel="Loading (mol CO₂ / mol total amine)",
        ylabel="Temperature (K)",
    )
    ax.legend(frameon=False, loc="upper right", fontsize=8)

    ax = fig.add_subplot(grid[1, 3:])
    for foundation, how in (("round 4", "-"), ("A12", "--")):
        arms = data["arms"] if foundation == "round 4" else data["comparisons"]["A12"]
        for arm in ARMS[1:]:
            rows = [r for r in arms[arm]["duty"] if r["Q_total_GJ_t"] is not None]
            ax.plot(
                [r["T_strip_K"] - 273.15 for r in rows],
                [r["Q_total_GJ_t"] for r in rows],
                color=colors[arm],
                linestyle=how,
                marker=markers[arm],
                label=f"{arm}, {foundation}",
                linewidth=1.5,
                markersize=5,
            )
    ax.set(
        title="Cyclic stripper heat",
        xlabel="Stripper temperature (°C)",
        ylabel="Duty (GJ/t CO₂)",
        xticks=(110, 120, 130),
    )
    ax.grid(axis="y", linewidth=0.4, color=".84")
    ax.legend(frameon=False, fontsize=8, ncols=2)
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--figure", type=Path, default=Path(gettempdir()) / f"{HERE.name}.png"
    )
    opts = parser.parse_args()
    plot(packet(), opts.figure)

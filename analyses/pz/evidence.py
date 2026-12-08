"""Compare replayed Stage 1 endpoints and export the census exceptions."""

import csv
import math
from collections import Counter

from analyses.amines.fit import fingerprint
from .pz import (
    ARMS,
    DONOR_HASH,
    RESULTS,
    VAPOR,
    WHEEL,
    calibration_diagnostics,
    calibration_replay,
)
from .pz import WATER_MOLAR_MASS, freeman_check, load, route_context, save


def stability_metrics(screen):
    rows = screen["rows"]
    keys = {r["key"] for r in rows}
    if len(rows) != len(keys) or len(keys) + len(screen["unsearched"]) != 3893:
        raise ValueError("The Stage 1 census must account for 3,893 distinct parents")
    minima = []
    for row in rows:
        if row["classification"] == "descent":
            minima += [t["tpd"] for t in row["optimized_descents"]]
            tpd = row["supplied"]["minimum"]
            if tpd is not None and tpd < 0:
                minima.append(tpd)
    liquid = [r["liquid_descent"] for r in rows if r.get("liquid_descent") is not None]
    return dict(
        census_complete=len(keys) == 3893,
        states=len(keys),
        counts=dict(Counter(r["classification"] for r in rows)),
        unsearched=len(screen["unsearched"]),
        liquid_descents=len(liquid),
        deepest_liquid_tpd=min(liquid, default=None),
        deepest_tpd=min(minima, default=None),
    )


def candidates(folder):
    """Only return endpoints with an identity-matched, full census."""
    for path in sorted(folder.glob("search-*.json.gz")):
        label = path.name.removeprefix("search-").removesuffix(".json.gz")
        if label == "0":
            endpoint = folder / "unpenalized.json.gz"
        elif label.startswith(("extension-", "grid-only-", "anchor-")):
            endpoint = folder / label / "fit.json.gz"
        else:
            endpoint = folder / f"round-{label}" / "fit.json.gz"
        if not endpoint.exists():
            continue
        record, screen = load(endpoint), load(path)
        if (
            record.get("endpoint") is not None
            and fingerprint(record["endpoint"]) == screen["endpoint_fingerprint"]
            and stability_metrics(screen)["census_complete"]
        ):
            yield label, record, screen


def frontier_rank(candidate):
    label, record, screen = candidate
    metrics = stability_metrics(screen)
    counts = metrics["counts"]
    strict = untouched_fit(label) and counts.get("passed", 0) == 3893
    return (
        not strict,
        metrics["liquid_descents"],
        abs(metrics["deepest_liquid_tpd"] or 0),
        counts.get("unavailable", 0),
        counts.get("descent", 0),
        record["report"]["data_cost"],
    )


def untouched_fit(label):
    return label == "0" or label.startswith(("grid-only-", "anchor-grid-only-"))


def metrics(replay, screen):
    rows = replay["rows"]
    groups = {
        g: [r for r in rows if r["group"] == g]
        for g in (
            "Hilliard",
            "NMR-mono",
            "NMR-di",
        )
    }
    if [len(g) for g in groups.values()] != [62, 121, 111]:
        raise ValueError("Calibration row membership changed")
    if replay["cost"] is None:
        raise ValueError("Calibration replay could not score all 294 rows")
    curve = [r for r in replay["freeman"]["curves"] if r["mPZ"] == 10]
    trace = [r["T_K"] for r in curve if "T_K" in r]
    return dict(
        Hilliard_D5_CO2_AARD_percent=100
        * math.fsum(abs(r["value"] / r["observed"] - 1) for r in groups["Hilliard"])
        / 62,
        Ermatchkov_2003_mono_RMSE=math.sqrt(
            math.fsum(r["residual"] ** 2 for r in groups["NMR-mono"]) / 121
        ),
        Ermatchkov_2003_di_RMSE=math.sqrt(
            math.fsum(r["residual"] ** 2 for r in groups["NMR-di"]) / 111
        ),
        data_cost=replay["cost"],
        maximum_equilibrium_residual=max(r["convergence"]["residual"] for r in rows),
        conditional_standard_error=replay["diagnostics"]
        .get("uncertainty", {})
        .get("conditional_standard_error"),
        active_bounds=replay["diagnostics"].get("active_bounds"),
        SLE_10m_20C_crossings=replay["freeman"]["crossings_at_20C"]["10"],
        SLE_10m_T_C_at_0p325=next(
            (
                r["T_K"] - 273.15
                for r in curve
                if r["alpha_per_alkalinity"] == 0.325 and "T_K" in r
            ),
            None,
        ),
        SLE_10m_decreasing=len(trace) == len(curve)
        and all(b < a for a, b in zip(trace, trace[1:])),
        **(stability_metrics(screen) if screen is not None else {}),
    )


def replay_candidate(route, record):
    point = record["endpoint"]
    spec = route.bind(point)
    replay, repeat = calibration_replay(spec), calibration_replay(route.bind(point))
    values = [r["value"] for r in replay["rows"]]
    report = record["report"]
    expected = report.get("predictions")
    if any(v is None for v in values):
        raise ValueError("An endpoint has a missing calibration prediction")
    replay["bitwise_repeat"] = values == [r["value"] for r in repeat["rows"]]
    replay["max_report_relative_prediction_delta"] = None
    if expected is not None:
        expected = expected[: len(values)]
        replay["max_report_relative_prediction_delta"] = max(
            abs(v - e) / max(1.0, abs(e)) for v, e in zip(values, expected, strict=True)
        )
        replay["max_report_pressure_delta_Pa"] = max(
            abs(v - e)
            for v, e, row in zip(values, expected, replay["rows"], strict=True)
            if row["group"] == "Hilliard"
        )
        replay["max_report_fraction_delta"] = max(
            abs(v - e)
            for v, e, row in zip(values, expected, replay["rows"], strict=True)
            if row["group"].startswith("NMR")
        )
    replay["fit_cost"] = report["data_cost"]
    replay["relative_cost_delta"] = (
        abs(replay["cost"] - report["data_cost"]) / replay["cost"]
    )
    if (
        not replay["bitwise_repeat"]
        or (replay["max_report_relative_prediction_delta"] or 0) > 1e-10
        or replay["relative_cost_delta"] > 1e-10
    ):
        raise ValueError("Retained-endpoint calibration replay disagrees with the fit")
    replay["diagnostics"] = calibration_diagnostics(route, spec, point, replay)
    replay["freeman"] = freeman_check(route, point)
    replay["endpoint_fingerprint"] = fingerprint(point)
    return replay


def exception_rows(label, screen):
    for row in screen["rows"]:
        if row["classification"] == "passed":
            continue
        feed = row.get("feed")
        yield dict(
            endpoint=label,
            state=row["key"],
            classification=row["classification"],
            T_K=row.get("T_K", row["state"].get("T")),
            stock_PZ_mol_per_kg_water=None
            if feed is None
            else feed[6] / (feed[1] * WATER_MOLAR_MASS),
            loading_CO2_mol_per_mol_PZ=None if feed is None else feed[0] / feed[6],
            pressure_Pa=row.get("pressure_Pa"),
            pressure_over_bubble=row["state"].get("c"),
            liquid_tpd_over_rt=row.get("liquid_descent"),
            vapor_tpd_over_rt=min(
                [t["tpd"] for t in row.get("optimized_descents", []) if t["side"] == 1]
                + (
                    [row["supplied"]["vapor"]]
                    if row.get("supplied", {}).get("vapor") is not None
                    and row["supplied"]["vapor"] < 0
                    else []
                ),
                default=None,
            ),
            raw_minimum_tpd=(row.get("optimized") or {}).get("raw_minimum"),
            reason=row.get("error") or (row.get("optimized") or {}).get("cause"),
        )
    for key in screen["unsearched"]:
        yield dict(endpoint=label, state=key, classification="unsearched")


def start_rows(arm, folder):
    reference = load(folder / "unpenalized.json.gz")["endpoint"]["coordinates"]
    for label in ("A12", "neutral", "continuation"):
        path = folder / f"{label}.json.gz"
        if path.is_file():
            r = load(path)
            coordinates = r.get("endpoint", {}).get("coordinates", [])
            change = None
            if coordinates:
                change = max(
                    (
                        abs(q["origin"] - base["origin"]) / base["scale"],
                        base["name"],
                    )
                    for q, base in zip(coordinates, reference, strict=True)
                )
            yield dict(
                arm=arm,
                start=label,
                status=r["report"]["status"],
                initial_cost=r["report"]["initial_cost"],
                final_cost=r["report"]["data_cost"],
                endpoint_fingerprint=r.get("endpoint_fingerprint"),
                largest_scaled_coordinate_difference=None
                if change is None
                else change[0],
                most_changed_coordinate=None if change is None else change[1],
            )


def csv_table(path, rows):
    if rows:
        with path.open("w", newline="") as out:
            writer = csv.DictWriter(
                out,
                list(dict.fromkeys(k for r in rows for k in r)),
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)


def historical_cross_seed(folder, original, corrected):
    """Check any lost liquid witness under the corrected vapor declaration."""
    from epcsaft import regression as reg

    from . import phase_pz

    prior = {r["key"]: r for r in original["rows"]}
    checks = {}
    with route_context(historical=True, vapor=VAPOR) as route:
        point = route.historical_point()
        phase_pz.init_worker(route, point, phase_pz.banks(route))
        spec = route.bind(point)
        for row in corrected["rows"]:
            old = prior[row["key"]]
            if row.get("liquid_descent") is None and old.get("deepest_liquid_witness"):
                state = dict(
                    row["state"], admitted_witness=old["deepest_liquid_witness"]
                )
                replay = phase_pz.evaluate((state, False))
                item, support = phase_pz.stability_item(route, spec, state, 1.0)
                solved = reg.predict(spec.model, item).solved
                supplied = None
                if solved is not None and solved.requested_tolerance_met:
                    item.problem.pressure = type(item.problem.pressure).fixed(
                        solved.pressure
                    )
                    bank = phase_pz.PreparedBank(spec, [state["admitted_witness"]])
                    supplied = bank.minimum(item, item.problem, solved, support)
                    depth = supplied["minimum"]
                    if supplied["evaluated"] == 1 and depth is not None and depth < 0:
                        # Supplied evaluation omits the density-side label
                        # for this fixed packing. Its liquid identity is
                        # recorded by the original stationary witness.
                        replay["liquid_descent"] = depth
                        replay["classification"] = "descent"
                        replay["supplied"] = dict(supplied, liquid=depth)
                checks[row["key"]] = dict(
                    original=old,
                    corrected_default=row,
                    corrected_cross_seed=replay,
                    original_witness_evaluated_at_corrected_parent=supplied,
                )
    save(folder / "cross-seeded-witnesses.json.gz", checks)
    return dict(
        corrected,
        rows=[
            checks[r["key"]]["corrected_cross_seed"] if r["key"] in checks else r
            for r in corrected["rows"]
        ],
    )


def compare():
    comparisons, exceptions, starts, exports = [], [], [], []
    historical = RESULTS / "historical-a12"
    for label in ("as-archived", "liquid-only"):
        replay = load(historical / f"{label}-replay.json.gz")
        search_path = historical / f"{label}-search.json.gz"
        screen = load(search_path) if search_path.is_file() else None
        name = f"historical-a12/{label}"
        row = dict(arm=name, **metrics(replay, screen))
        original_census = historical / "as-archived-search.json.gz"
        if label == "liquid-only" and screen is not None and original_census.is_file():
            augmented = historical_cross_seed(historical, load(original_census), screen)
            row["cross_seeded_census"] = stability_metrics(augmented)
        comparisons.append(row)
        if screen is not None:
            exceptions.extend(exception_rows(name, screen))
    with route_context() as route:
        for arm in ARMS:
            folder = RESULTS / arm
            starts.extend(start_rows(arm, folder))
            available = list(candidates(folder))
            fit = min(
                (c for c in available if not c[0].startswith("anchor-")),
                key=frontier_rank,
            )
            for name, record, screen in [
                fit,
                *(c for c in available if c[0].startswith("anchor-")),
            ]:
                anchor = name.startswith("anchor-")
                replay = replay_candidate(route, record)
                path = folder / (
                    f"stage1-replay-{name}.json.gz"
                    if anchor
                    else "stage1-replay.json.gz"
                )
                save(path, replay)
                case = f"{arm}/{name}" if anchor else arm
                comparisons.append(
                    dict(
                        arm=case,
                        census=name,
                        endpoint_fingerprint=fingerprint(record["endpoint"]),
                        heldout_conditions_used_in_fit=not untouched_fit(name),
                        bitwise_prediction_repeat=replay["bitwise_repeat"],
                        max_report_relative_prediction_delta=replay[
                            "max_report_relative_prediction_delta"
                        ],
                        fit_cost_delta_relative=replay["relative_cost_delta"],
                        **metrics(replay, screen),
                    )
                )
                exceptions.extend(exception_rows(case, screen))
                exports.append(((name, record, screen), arm))
    (label, record, screen), arm = min(exports, key=lambda v: frontier_rank(v[0]))
    eligible = untouched_fit(label) and stability_metrics(screen)["counts"] == {
        "passed": 3893
    }
    export = RESULTS / "wave2-candidate.json"
    save(
        export,
        dict(
            wheel=WHEEL,
            fixed_shared_donor_sha256=DONOR_HASH,
            vapor_species=VAPOR,
            arm=arm,
            census=label,
            endpoint_fingerprint=fingerprint(record["endpoint"]),
            heldout_conditions_used_in_fit=not untouched_fit(label),
            eligible_for_wave2=eligible,
            stability=stability_metrics(screen),
            calibration_cost=record["report"]["data_cost"],
            **record["endpoint"],
        ),
    )
    save(
        RESULTS / "stage1-comparison.json",
        dict(
            wheel=WHEEL,
            rows=comparisons,
            starts=starts,
            candidate=export.name,
            eligible_for_wave2=eligible,
        ),
    )
    csv_table(RESULTS / "stage1-multistart.csv", starts)
    csv_table(RESULTS / "stage1-census-exceptions.csv", exceptions)
    csv_table(
        RESULTS / "stage1-conditional-se.csv",
        [
            dict(
                endpoint=row["arm"],
                coordinate=name,
                conditional_SE=se,
                active_bound=bound,
            )
            for row in comparisons
            for name, se, bound in (
                [
                    (k, v, None)
                    for k, v in (row["conditional_standard_error"] or {}).items()
                ]
                + [(k, None, v) for k, v in (row["active_bounds"] or {}).items()]
            )
        ],
    )

"""Retain the reduced and widened amine fit comparisons in issue #446."""

from collections import defaultdict
import csv
from importlib import import_module
from math import sqrt

from . import fit, three_starts, transfer_control
from .model import evaluate, parameter_values, target_identity
from .records import RESULTS, read

SUMMARY = RESULTS / "move/shared/correlated-pairs"


def mea_pressure_rows(reported, declaration, trial, paired):
    """Use the pressure populations already declared for the MEA tables."""
    from . import mea

    spec = fit.route_for(declaration).bind(trial["endpoint"])
    templates, sources = mea.pressure_inputs(mea.PRESSURE_INPUTS)
    legacy, additions = mea.pressure_additions(spec, templates, sources)
    folder = reported["retained"].parent / "properties"
    records = {name: read(folder / f"{name}.json.gz") for name in ("expanded-pressure", "wagner", "off-window")}
    for record in records.values():
        if (record["wheel"], record["endpoint_fingerprint"]) != (paired["wheel"], paired["reported_endpoint_fingerprint"]):
            raise ValueError("MEA comparison pressures must belong to the reported fit and wheel")
    expanded = records["expanded-pressure"]
    before = [r for r in expanded["rows"] if r["group"] == "Table S6 additions"]
    extra = three_starts.transfer_property_comparison(
        pressure_population(before), pressure_population(evaluate(spec, additions)))["rows"]
    for name, rows in (
        ("Wagner", expanded["hot_wagner"] + records["wagner"]["rows"]),
        ("off-window", records["off-window"]["rows"]),
    ):
        population = pressure_population(rows, off_window=name == "off-window")
        predictions = mea.refresh_pressure_rows(spec, legacy[0], rows)
        extra.extend(three_starts.transfer_property_comparison(
            population, pressure_population(predictions, off_window=name == "off-window"))["rows"])
    rows = [dict(row, group=sources[row["identity"]]["source_key"]) if row["group"] == "common149" else row
            for row in paired["rows"] if row["property"] in ("pressure", "partial_pressure")]
    return rows + extra


def pressure_population(rows, *, off_window=False):
    population = {}
    for row in rows:
        info = row["row"]
        source = info["source"]
        if off_window:
            wt = 100 * float(info["source_coordinates"]["MEA_weight_fraction"])
            source = f"{source} ({wt:g} wt% MEA)"
        population[row["identity"]] = dict(row, group=source, property="partial_pressure",
                                          species=("carbon-dioxide",), T_K=info["temperature_K"],
                                          role="comparison only" if off_window else "not fitted")
    return population


def pressure_comparison(amine, reported, declaration, trial, paired):
    pressure = (mea_pressure_rows(reported, declaration, trial, paired) if amine == "mea" else
                [r for r in paired["rows"] if r["property"] in ("pressure", "partial_pressure")])
    source_groups = defaultdict(list)
    for row in pressure:
        source_groups[row["role"], row["group"]].append(row)
    if amine == "mea":
        source_groups["fitted", "Hilliard + Jou"] = [r for r in pressure if r["role"] == "fitted"
                                                    and r["property"] == "partial_pressure"]
        source_groups["not fitted", "Nominal 30 wt% MEA at T ≤ 353.2 K"] = [
            r for r in pressure if r["role"] == "not fitted" and r["T_K"] <= 353.2]
    groups = []
    for (role, name), rows in sorted(source_groups.items()):
        n, scores = three_starts.paired_aard(rows)
        groups.append(dict(role=role, group=name, n=len(rows), paired=n, AARD_percent=scores))
    return dict(pressure_rows=pressure, pressure_groups=groups)


def labels(groups):
    return sorted({{"gain": "Other model gains", "loss": "Simpler model loses", "no change": "Predictions move"}[
        row["accuracy"]] for row in groups if row["material_movement"]}) or ["Equivalent"]


def parameters(arm, reference, selected, comparison):
    changes = dict(comparison["parameters"])
    values = parameter_values(selected["endpoint"]["parameters"])
    errors = reference["diagnostics"]["uncertainty"]["conditional_standard_error"]
    active = reference["diagnostics"]["active_bounds"]
    for coordinate in reference["endpoint"]["coordinates"]:
        key = coordinate["identity"]
        if key in changes:
            continue
        family, target, _ = coordinate["targets"][0]
        value = values[target_identity(selected["endpoint"]["parameters"], family, target)]
        error = changes[fit.MEA_CATION_DIAMETER]["after"]["standard_error"] if arm == "M1" else None
        changes[key] = dict(before=dict(value=coordinate["origin"], standard_error=errors.get(key), bound=active.get(key)),
                            after=dict(value=value, standard_error=error, bound=None))
    return changes


def number(value, precision=".5g"):
    return "—" if value is None else format(value, precision)


def parameter_text(row):
    if row["bound"]:
        return f"{number(row['value'])} ({row['bound']} bound)"
    return (f"{number(row['value'])} ± {number(row['standard_error'])}"
            if row["standard_error"] is not None else f"{number(row['value'])} (held)")


def write_results():
    lines = ["# Correlated parameters and active bounds in the amine fits", "",
             "The five arms use wheel W and the reported weights, with 307 MEA rows and 277 MDEA rows. "
             "The objective is half the sum of squared weighted residuals. Weighted RMSE is √(2C/N). "
             "Pressure AARD uses matched observations within each source group, with the same "
             "supplementary MEA pressure populations as the reported tables.", "",
             "R divides the mean absolute change in prediction by the mean reported error. A divides "
             "the mean refit error by that same denominator. The property rows come from the fit "
             "declarations and include MDEA Kuranov row 72. #424 groups by source, role, property, "
             "species and temperature band (≤353.2 K, ≥370 K, or between) and requires at least five pairs.", "",
             "[Issue #446 design and owner decisions](https://github.com/tannerpolley/Amine-Thermodynamics/issues/446)", ""]
    paired_rows = []
    for (amine, name), arm in fit.SENSITIVITY_ARMS.items():
        reported = import_module(f"{__package__}.{amine}").FIT_SETS["reported"]
        declaration = fit.transfer_fit_set(amine, name, reported)
        folder = declaration["retained"].parent
        selected = transfer_control.fit_record(declaration)
        reference = transfer_control.fit_record(reported)
        comparison = read(folder / "properties/summary.json.gz")
        starts = read(folder / "starts/summary.json.gz")["starts"]
        nesting = read(folder / "fit/nesting.json")
        stage = folder / "phase/summary.json.gz"
        phase = read(stage) if stage.exists() else None
        if phase and phase["endpoint_fingerprint"] != comparison["endpoint_fingerprint"]:
            raise ValueError(f"{arm}: phase and properties use different endpoints")
        groups = comparison["groups"]
        moved = any(row["material_movement"] for row in groups)
        phase_status = ("Screen not triggered" if not moved else "Screen required" if phase is None else
                        f"Screen found {len(phase['new_measured_splits'])} new measured-pressure split keys "
                        f"and {len(phase['pending'])} open keys")
        reading = labels(groups)
        if moved and (phase is None or phase["pending"]):
            reading = ["Phase evidence pending"]
        elif moved and phase["new_measured_splits"]:
            reading = ["New measured-pressure liquid split"]
        count = reference["replay"]["attempted"]
        costs = [comparison[key] for key in ("objective_reported", "objective")]
        delta = costs[1] - costs[0]
        z = sqrt(2 * abs(delta) / reference["diagnostics"]["uncertainty"]["residual_variance"])
        path = f"../../{amine}/{name}"
        linear = {"M1": 0.012, "D1": 0.028, "M4": 4.3}.get(arm)
        estimate = f" The design's linear estimate of ΔC was {linear:g}." if linear is not None else ""
        lines.extend([f"## {arm} {name.replace('-', ' ')}", "",
                      f"Objective {costs[0]:.9f} → {costs[1]:.9f}. ΔC = {delta:+.6f}, z = {z:.4f}. "
                      f"Weighted RMSE {sqrt(2*costs[0]/count):.6f} → {sqrt(2*costs[1]/count):.6f}.{estimate} "
                      f"**{', '.join(reading)}.** {phase_status}.", "",
                      f"[Nesting check]({path}/fit/nesting.json) {'passed' if nesting['passed'] else 'missed'}. "
                      f"[Starts]({path}/starts/summary.json.gz), [selected fit]({path}/fit/selection.json), and "
                      f"[paired property and pressure values]({path}/properties/summary.json.gz).", "",
                      "| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |",
                      "| --- | --- | ---: | ---: | ---: | ---: | ---: |"])
        for group in comparison["pressure_groups"]:
            scores = group["AARD_percent"]
            lines.append(f"| Pressure AARD (%) | {group['role']} · {group['group']} | {group['paired']} / {group['n']} | "
                         f"{number(scores['reported'], '.2f')} | {number(scores['candidate'], '.2f')} | — | — |")
        for group in groups:
            subject = " · ".join(filter(None, (group["role"], group["group"],
                                               ", ".join(group["species"]), group["band"])))
            lines.append(f"| {group['property']} ({group['mean_unit']}) | "
                         f"{subject} | {group['paired']} / {group['n']} | "
                         f"{number(group['E_ref'])} | {number(group['E_arm'])} | "
                         f"{number(group['R'])} | {number(group['A'])} |")
        lines.extend(["", "Start results (objective, optimizer status and class)", ""])
        for label, row in starts.items():
            lines.append(f"- [{label}]({path}/fit/{label}.json.gz) {number(row['cost'], '.9f')}, "
                         f"{row['status']}, {row['class']}.")
        runtime_path = folder / "fit/runtime.json"
        if runtime_path.exists():
            runtime = read(runtime_path)
            stopped = runtime["original_service"]
            label = stopped["interrupted_start"]
            lines.extend(["", f"The {stopped['elapsed_seconds']} s service limit interrupted {label} before it "
                          f"returned a fit report. Profiling the same start and controls separately returned "
                          f"{runtime['profiled_iterations']} iterations in {runtime['fit_seconds'][label]:.1f} s. "
                          f"[Recorded timings]({path}/fit/runtime.json)."])
        lines.extend(["", "Parameter values and conditional standard errors from the two charts", ""])
        for key, change in parameters(arm, reference, selected, comparison).items():
            before, after = (change[side] for side in ("before", "after"))
            lines.append(f"- `{key}` {parameter_text(before)} → {parameter_text(after)}.")
        lines.append("")
        identities = {row["identity"] for row in comparison["rows"]}
        paired_rows.extend(dict(arm=arm, **row) for row in comparison["rows"])
        paired_rows.extend(dict(arm=arm, **row) for row in comparison["pressure_rows"]
                           if row["identity"] not in identities)
    lines.extend(["The residual variance and standard errors are conditional on each model and its active bounds. "
                  "These local refits give numerical sensitivities and comparisons against the existing observations. "
                  "The results await independent review and investigator promotion.", ""])
    SUMMARY.mkdir(parents=True, exist_ok=True)
    (SUMMARY / "README.md").write_text("\n".join(lines), encoding="utf-8")
    columns = list(dict.fromkeys(key for row in paired_rows for key in row))
    with (SUMMARY / "paired-properties.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(paired_rows)


if __name__ == "__main__":
    write_results()

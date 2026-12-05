"""Replay the refused observation cohorts without refitting."""

import copy
import json
import math
import warnings

import epcsaft

from study import (
    AMP, BASE, CESAR, CO2, HERE, PZ, SUITE, UPPER, W, write_csv,
    cesar_model, read_csv, thermal_record, widen_model, widen_problem,
)


def unloaded(model, temperature, feed):
    """Use the prior CESAR1 no-carbon support for the pressure baseline."""
    problem = BASE["make_blend_bubble"](model, temperature, feed, 1e4 * math.exp(.036*(temperature-313)))
    problem.phases[0].support = [
        W, AMP, PZ, "hydronium-cation", "hydroxide-anion", "piperazinium",
        "piperazinediium", "protonated-aminomethylpropanol",
    ]
    problem.phases[1].support = [W, AMP, PZ]
    problem.reactions = [r for r in problem.reactions if set(r.stoichiometry) <= set(problem.phases[0].support)]
    result = BASE["solve_with_fallback"](model["model"], problem)
    passed = result.success and result.requested_tolerance_met
    return dict(status="available" if passed else "missed", message=result.message,
                P_total_kPa=result.pressure/1000 if math.isfinite(result.pressure) else None,
                p_CO2_kPa=0., max_row_residual=BASE["max_abs_residual"](result))


def replay_cesar(models):
    model = cesar_model(models)
    # Requested Li 160 °C rows are outside the 150 °C prototype.
    # Their replay uses a diagnostic-only declaration, never shared with the screen.
    sensitivity = cesar_model(models, upper=433.15)
    for source, count in (("morlando", 44), ("li2013", 20)):
        path = CESAR.HERE / f"C2_{source}.csv"
        output = []
        for index, source_row in enumerate(read_csv(path), start=2):
            if "outside declared reaction interval" not in source_row["status"]:
                continue
            row = dict(source_row, prior_status=source_row["status"], retained_csv_line=index)
            alpha = float(row["alpha"])
            if source == "morlando":
                temperature = float(row["T_K"])
                feed, n = SUITE["feed_wt"](model, {AMP: float(row["w_AMP"]), PZ: float(row["w_PZ"])})
            else:
                temperature = float(row["T_C"]) + 273.15
                feed = {W: 1000/18.01528, AMP: float(row["m_AMP"]), PZ: float(row["m_PZ"])}
                n = feed[AMP] + feed[PZ]
            current = model if temperature <= UPPER else sensitivity
            row.update(T_K=temperature, outside_423K_prototype=temperature > UPPER,
                       original_reaction_extrapolation="|".join(
                           k for k, (lo, hi) in model["original_domains"].items() if not lo <= temperature <= hi),
                       P_total_kPa="", p_CO2_kPa="", status="exception")
            with warnings.catch_warnings(record=True) as caught:
                try:
                    if alpha == 0:
                        result = unloaded(current, temperature, feed)
                    else:
                        result, _, _ = SUITE["solve"](current, temperature, dict(feed, **{CO2: alpha*n}),
                                                       1e4 * math.exp(.036*(temperature-313)))
                    row.update(result)
                except Exception as exc:
                    row["message"] = f"{type(exc).__name__}: {exc}"
            row["warnings"] = " | ".join(filter(None, (row.get("warnings"), SUITE["warning_text"](caught))))
            output.append(row)
        assert len(output) == count
        if source == "morlando":
            def baseline_key(r):
                return tuple(r[k] for k in ("T_K", "w_AMP", "w_PZ", "table", "run"))

            baselines = {baseline_key(r): r["P_total_kPa"] for r in output
                         if float(r["alpha"]) == 0 and r["status"] == "available"}
            for row in output:
                baseline = baselines.get(baseline_key(row))
                if row["status"] == "available" and baseline is not None:
                    row["model_pressure_increment_kPa"] = row["P_total_kPa"] - baseline
        write_csv(HERE / f"{source}_replay.csv", output)
        print(source, sum(r["status"] == "available" for r in output), count, flush=True)


def replay_merkley(models):
    model = widen_model(SUITE["single"](models["mdea"]))
    spec = copy.copy(models["mdea"]["spec"])
    spec.model = epcsaft.Mixture(model["params"], thermochemistry=thermal_record(model))
    spec.problems = dict(spec.problems)
    path = HERE.parent / "amine-suite-stripper-blends/mdea_high_temperature_evidence.csv"
    previous = {r["identity"]: r for r in read_csv(path)
                if r["source"] == "Merkley1987" and r["status"] == "ThermochemistryUnavailable"
                and float(r["T_K"]) == 422.04}
    output = []
    widened = set()
    for record in spec.inputs["observations"]["comparisons"]:
        key = record["identity"]
        if key not in previous:
            continue
        for field in ("initial", "final", "bubble"):
            name = record.get(field)
            if name is not None and name not in widened:
                spec.problems[name] = widen_problem(spec.problems[name])
                widened.add(name)
        source = previous[key]
        with warnings.catch_warnings(record=True) as caught:
            result = spec.prediction(record)
        out = dict(identity=key, prior_status=source["status"], prior_message=source["message"],
                   T_K=source["T_K"], **result["row"])
        out.update({k: v for k, v in result.items() if k != "row"})
        out["convergence"] = json.dumps(result.get("convergence"))
        out["warnings"] = SUITE["warning_text"](caught)
        output.append(out)
    assert len(output) == len(previous) == 6
    write_csv(HERE / "merkley_replay.csv", output)
    print("Merkley", sum(r["status"] == "Available" for r in output), len(output), flush=True)


if __name__ == "__main__":
    print(SUITE["verify"](), flush=True)
    entries = SUITE["load_models"]()
    replay_cesar(entries)
    replay_merkley(entries)

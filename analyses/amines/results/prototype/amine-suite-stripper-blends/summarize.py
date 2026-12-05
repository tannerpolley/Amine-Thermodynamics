"""Account for all retained evaluations and write the study summary."""

from collections import Counter, defaultdict
import gzip
from itertools import pairwise
import json
import math
from statistics import fmean

from run import DONOR, HERE, PAS_PRIME_BLEND, PRIOR, ROOT, csv_rows, dump, engine_commit, source_receipt, verify


def blend_label(label):
    # The original retained run predates the explicit endpoint label.
    return PAS_PRIME_BLEND if label == "PAS+MDEA" else label


def grouped(rows, keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups.items()


def scores(rows, measurement, prediction):
    pairs = [(float(r[measurement]), float(r[prediction])) for r in rows
             if r["status"].lower() == "available" and r[measurement] and r[prediction]]
    errors = [v / m - 1 for m, v in pairs]
    return dict(states=len(rows), status_counts=Counter(r["status"] for r in rows),
                observations=sum(bool(r[measurement]) for r in rows), scored=len(errors),
                AARD_pct=100 * fmean(map(abs, errors)) if errors else None,
                bias_pct=100 * fmean(errors) if errors else None,
                log_RMSE=math.sqrt(fmean(math.log1p(e)**2 for e in errors)) if errors else None,
                max_abs_error_in_observed_unit=max((abs(v-m) for m, v in pairs), default=None))


def ordering(rows, by, x, y):
    counts = Counter()
    reversals = []
    for group, sample in grouped(rows, by):
        counts["groups"] += 1
        for a, b in pairwise(sorted(sample, key=lambda r: float(r[x]))):
            counts["adjacent_pairs"] += 1
            if a["status"] != "available" or b["status"] != "available":
                counts["unresolved_pairs"] += 1
                continue
            d = float(b[y])-float(a[y])
            if d <= 0:
                reversals.append(dict(zip(by, group, strict=True)) | dict(start=a[x], end=b[x], difference=d))
            else:
                counts["strict_increases"] += 1
    return dict(counts, reversals=reversals)


def tpd_summary(path):
    rows = json.loads(gzip.decompress(path.read_bytes()))
    def fields(row):
        return {k: blend_label(v) if k == "blend" else v for k, v in row.items()
                if k not in {"trials", "warnings"}}
    witnesses = [r for r in rows if r.get("dense_descents", 0) or r.get("gas_descents", 0)]
    return dict(requested=len(rows), completed=sum(r["completed"] for r in rows),
                native_trials=sum(len(r.get("trials", [])) for r in rows),
                dense_descent_trials=sum(r.get("dense_descents", 0) for r in rows),
                gas_descent_trials=sum(r.get("gas_descents", 0) for r in rows),
                unresolved_trials=sum(r.get("unresolved_trials", 0) for r in rows),
                parents_with_descents=len(witnesses),
                parents_without_witness=sum(r["completed"] for r in rows)-len(witnesses),
                witness_parents=[fields(r) for r in witnesses],
                incomplete=[fields(r) for r in rows if not r["completed"]])


def states(rows):
    available = [r for r in rows if r["status"] == "available"]
    return dict(n=len(rows), status_counts=Counter(r["status"] for r in rows),
                max_row_residual=max(float(r["max_row_residual"]) for r in available),
                max_vapor_sum_error=max(float(r["vapor_sum_error"]) for r in available),
                available_with_EOS_warning=sum(bool(r["warnings"]) for r in available))


def main():
    grid = csv_rows("mdea_grid.csv")
    smoke = csv_rows("blend_smoke.csv")
    pressures = csv_rows("blend_predictions.csv")
    for row in smoke + pressures:
        row["blend"] = blend_label(row["blend"])
    for row in pressures:
        row["role"] = "correlation" if row["arm"] == "fit" and row["eligible_for_fit"] == "True" else "prediction"
    parameters = json.loads((HERE / "blend_parameters.json").read_text())
    fitted = csv_rows("blend_fit_evaluations.csv")
    screen = csv_rows("stripper_screen.csv")
    endpoint_states = csv_rows("stripper_states.csv")
    kamps = csv_rows("kamps_table4.csv")
    derks = csv_rows("derks_vle.csv")
    bishnoi = csv_rows("bishnoi_table57.csv")
    choi = csv_rows("choi_table3.csv")
    balance = [abs(float(r[k])) for r in screen for k in ("absorber_target_error_Pa", "lean_target_error_Pa") if r[k]]
    assert len(grid) == 770 and len(smoke) == 336
    assert len(pressures) == 8 * 16 + 3 * (10 + 100 + 13 + 68)
    assert len(screen) == 24 and max(balance) < 0.1
    assert all(float(r["max_row_residual"]) <= 1e-10 for r in grid + smoke + pressures if r["status"] == "available")
    receipt_paths = [
        PRIOR / "run.py", PRIOR / "physical_co2.csv",
        HERE.parent / "pz-stage0/a12_inputs.zip",
        HERE.parent / "mea-stripper-gates/handoff_parameters.json",
        DONOR / "mdea/reported/properties/summary.json.gz",
        *(DONOR / f"{amine}/reported/fit/{name}" for amine in ("mea", "dea", "mdea", "amp")
          for name in ("A.json.gz", "selection.json")),
    ]
    summary = dict(
        engine=dict(commit=engine_commit(), wheel_sha256=verify()),
        retained_input_sha256={str(p.relative_to(ROOT)): source_receipt(p) for p in receipt_paths},
        sources={
            "Kamps 2003": dict(rows=len(kamps), sha256=kamps[0]["pdf_sha256"], pressure_observations=10),
            "Derks 2006 thesis": dict(rows=len(derks), sha256=derks[0]["pdf_sha256"], pressure_observations=84),
            "Bishnoi 2000 thesis": dict(rows=len(bishnoi), sha256=bishnoi[0]["pdf_sha256"], pressure_observations=13),
            "Choi 2020": dict(rows=len(choi), sha256=choi[0]["pdf_sha256"], pressure_observations=68),
            "Austgen 1991": dict(rows=32, sha256="8c0a6a57e5bf9e28b1f9da8022d54290506fe04b4286b6494ef8a44fd924f8db",
                                 pressure_observations=32),
        },
        mdea=dict(grid=states(grid), T_403_grid=states([r for r in grid if r["T_K"] == "403.15"]),
                  loading_monotonicity=ordering(grid, ("unloaded_mdea_wt", "T_K"), "alpha", "p_CO2_kPa"),
                  heating_monotonicity=ordering(grid, ("unloaded_mdea_wt", "alpha"), "T_K", "p_CO2_kPa"),
                  total_pressure_vs_loading=ordering(grid, ("unloaded_mdea_wt", "T_K"), "alpha", "P_total_kPa"),
                  total_pressure_vs_temperature=ordering(grid, ("unloaded_mdea_wt", "alpha"), "T_K", "P_total_kPa"),
                  high_temperature_evidence_373K_and_up=[
                      dict(group=group, role=role, unit=unit, **scores(rr, "observed", "value"))
                      for (group, role, unit), rr in grouped(
                          csv_rows("mdea_high_temperature_evidence.csv"), ("group", "role", "unit"))
                  ]),
        blends=dict(parameter_search={blend_label(label): record for label, record in parameters.items()},
                    source_and_arm=[
                        dict(blend=blend, source=source, arm=arm, role=role, **scores(rr, "observed_kPa", "predicted_kPa"))
                        for (blend, source, arm, role), rr in grouped(pressures, ("blend", "source", "arm", "role"))
                    ],
                    predictions=states(pressures), objective=states(fitted), smoke=states(smoke),
                    choi_by_composition=[
                        dict(composition=composition, arm=arm, role=role, **scores(rr, "observed_kPa", "predicted_kPa"))
                        for (composition, arm, role), rr in grouped(
                            [r for r in pressures if r["source"] == "Choi 2020"], ("composition", "arm", "role"))
                    ],
                    smoke_loading_monotonicity=ordering(smoke, ("blend", "arm", "T_K"), "alpha", "p_CO2_kPa")),
        screen=dict(cases=len(screen), status_counts=Counter(r["stripper_status"] for r in screen),
                    endpoints=states(endpoint_states), max_endpoint_CO2_target_error_Pa=max(balance),
                    complete_duty_order=[
                        dict(T_K=T[0], by_increasing_GJ_t=[
                            [r["case"], float(r["Q_total_GJ_t"])]
                            for r in sorted((r for r in rr if r["Q_total_GJ_t"]), key=lambda r: float(r["Q_total_GJ_t"]))
                        ]) for T, rr in grouped(screen, ("T_strip_K",))
                    ]),
        tpd={p.stem.removeprefix("tpd_").removesuffix(".json"): tpd_summary(p)
             for p in sorted(HERE.glob("tpd_*.json.gz"))},
    )
    assert all(summary["tpd"][k]["requested"] == n for k, n in
               (("mdea_audit", 45), ("blend_benchmark", 64), ("stripper_screen", 51)))
    # Preserve the legacy comparison so an ordering/basis regression cannot
    # masquerade as an effect of the new cross term.
    benchmarks = {(r["blend"], r["arm"], r["source"]): r for r in summary["blends"]["source_and_arm"]}
    for blend, old in (("MEA+MDEA", 129.33), ("DEA+MDEA", 17.96)):
        assert abs(benchmarks[blend, "zero", "Austgen 1991"]["AARD_pct"] - old) < .015
    for row in screen:
        components = [row[f"Q_{key}_GJ_t"] for key in ("des", "vap", "sens")]
        assert bool(row["Q_total_GJ_t"]) == all(components)
        if row["Q_total_GJ_t"]:
            assert math.isclose(float(row["Q_total_GJ_t"]), sum(map(float, components)), abs_tol=1e-12)
    dump(HERE / "summary.json", summary)
    print(f"{len(grid)} MDEA grid states, {len(pressures)} blend evaluations, {len(screen)} stripper cases")


if __name__ == "__main__":
    main()

"""Independently rebuild the retained fits and replay pressure, duty, and SLE."""

import csv
import gzip
import json
import math
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import calibration as cal
import run
import solids

HERE, PRIOR = cal.HERE, cal.PRIOR


def check(label, actual, expected, *, rtol=2e-10, atol=2e-10):
    if isinstance(actual, dict):
        assert isinstance(expected, dict) and actual.keys() == expected.keys(), label
        for key in actual:
            check(f"{label}.{key}", actual[key], expected[key], rtol=rtol, atol=atol)
    elif isinstance(actual, (tuple, list)):
        for i, (x, y) in enumerate(zip(actual, expected, strict=True)):
            check(f"{label}[{i}]", x, y, rtol=rtol, atol=atol)
    elif isinstance(actual, float):
        assert math.isclose(actual, float(expected), rel_tol=rtol, abs_tol=atol), (label, actual, expected)
    else:
        assert actual == expected, (label, actual, expected)


def replay(job):
    group, arm, item = job
    if group == "VLE":
        return group, run.campaign(arm, item, stability=False)[0]
    if group == "duty":
        return group, run.duty(arm, stability=False)[0]
    if group == "SE":
        record = PRIOR.load(f"{arm}.json")
        return group, (arm, cal.exact_se(record))
    return group, solids.sweep(run.model(arm), arm, *item)


def verify():
    PRIOR.wheel.verify()
    packet = PRIOR.load("packet_mdeapz_round4.json")
    check("input identity", run.source_hashes(), packet["input_sha256"])
    laws, solid_fit = solids.laws()
    check("solid coefficients", laws, packet["solids"]["ln_K_a_b_c"])
    check("solid fit score", solids.fit_summary(solid_fit), packet["solids"]["fit"])
    jobs = [
        *(("VLE", a, c) for c, a in product(PRIOR.DATA, run.ARMS)),
        *(("duty", a, None) for a in run.ENVELOPE_ARMS),
        *(("SE", a, None) for a in run.FIT_ARMS),
        *(("SLE", a, (stock, laws)) for a, stock in product(run.ENVELOPE_ARMS, solids.STOCKS)),
    ]
    predicted, duties, grid, boundaries = [], [], [], []
    with ProcessPoolExecutor(PRIOR.WORKERS) as pool:
        for group, value in pool.map(replay, jobs):
            if group == "VLE":
                predicted.extend(value)
            elif group == "duty":
                duties.extend(value)
            elif group == "SE":
                arm, exact = value
                check(f"{arm} exact conditional SE", exact, packet["models"][arm]["exact"])
            else:
                grid.extend(value[0])
                boundaries.extend(value[1])

    check("VLE metrics", run.metrics(predicted), packet["vle_metrics"])
    retained = PRIOR.read(HERE / "pressure_predictions.csv")
    for actual, previous in zip(predicted, retained, strict=True):
        keys = ("arm", "campaign", "role", "status")
        check("pressure row identity", [actual[k] for k in keys], [previous[k] for k in keys])
        check("pressure row", actual["predicted_kPa"], float(previous["predicted_kPa"])
              if previous["predicted_kPa"] else None)

    for arm in run.FIT_ARMS:
        for index in range(2):
            fit = PRIOR.load(f"{arm}_start{index}.json")
            with gzip.open(HERE / f"{arm}_start{index}_evaluations.json.gz", "rt") as stream:
                history = json.load(stream)
            # Verify isolation across optimizer queries, including numerical Jacobian columns.
            accepted = Counter({name: len(PRIOR.cohort(name)) for name in PRIOR.CALIBRATION[arm]})
            assert history and all(Counter(r["campaign"] for r in ev["rows"]) == accepted for ev in history)
            assert fit["success"] and fit["replay_max_abs"] < 1e-9
            check("stored fit cost", fit["cost"], fit["replay_cost"])
            candidate = PRIOR.model(dict(zip(fit["keys"], fit["x"], strict=True)))
            for row in fit["replay_rows"]:
                check("replayed fit endpoint", PRIOR.pressure(candidate, row)["predicted_kPa"], row["predicted_kPa"])

    check("SLE margins", run.sle_summary(grid, boundaries), packet["solids"]["margins"])
    with gzip.open(HERE / "sle_grid.csv.gz", "rt", newline="") as stream:
        retained_sle = list(csv.DictReader(stream))
    for actual, previous in zip(grid, retained_sle, strict=True):
        for k, v in actual.items():
            if k.startswith("SI_") or k in {"T_K", "alpha", "P_kPa"}:
                check(f"SLE cell {k}", v, float(previous[k]) if previous[k] else None)
            elif k in {"arm", "stock", "status", "limiting_solid"}:
                check(f"SLE cell {k}", v, previous[k])
    # Pressure closure and energy closure are independently recomputed checks.
    for actual, previous in zip(duties, packet["stripper_duties"], strict=True):
        check("stripper duty", actual, previous)
        assert actual["stripper_status"] == "available"
        assert abs(actual["absorber_target_error_Pa"]) < 0.01
        assert abs(actual["lean_target_error_Pa"]) < 0.01
        check("sum of duty terms", sum(actual[k] for k in run.DUTY_TERMS[:-1]), actual["Q_total_GJ_t"])
    print(f"Replayed {len(predicted)} pressure rows, six fit starts, three exact covariance matrices, "
          f"{len(grid)} SLE states and {len(duties)} complete duties.")


if __name__ == "__main__":
    verify()

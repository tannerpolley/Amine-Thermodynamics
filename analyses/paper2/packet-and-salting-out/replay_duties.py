"""Replay the five single-amine #464 duty screens with their retained declarations."""

import argparse
import gzip
import importlib
import json
import math
from pathlib import Path

from analyses.amines.wheel import ROOT, verify

HERE = Path(__file__).resolve().parent
PROTOTYPES = ROOT / "analyses/amines/results/prototype"
HIGH_T = PROTOTYPES / "epcsaft-high-t-caloric-reaction-unlock"
PAS_PARAMETERS = PROTOTYPES / "mea-stripper-gates/column-inputs/PAS-prime/parameters.json"
CASES = {
    "AMP": ("amp", 0.30),
    "MEA P0": ("mea", 0.30),
    "MEA PAS′": ("pas", 0.30),
    "DEA": ("dea", 0.30),
    "MDEA": ("mdea", 0.50),
}
TERMS = ("Q_total_GJ_t", "Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
CLASSIFICATION = ("completed", "dense_descents", "gas_descents", "unresolved_trials")


def number(row, field):
    try:
        value = float(row.get(field))
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def duty_difference(key, target, row, max_abs_tol):
    expected_terms = {term: number(target, term) for term in TERMS}
    actual_terms = {term: number(row, term) for term in TERMS}
    delta, ulps, relative, printed = {}, {}, {}, {}
    for term in TERMS:
        exp, got = expected_terms[term], actual_terms[term]
        both = exp is not None and got is not None
        delta[term] = got - exp if both else None
        ulps[term] = abs(delta[term]) / math.ulp(exp) if both else None
        relative[term] = abs(delta[term] / exp) if both and exp else None
        printed[term] = both and format(got, ".3f") == format(exp, ".3f")
    expected, actual = target.get("stripper_status"), row.get("stripper_status")
    four_ulps = all(value is not None and value <= 4 for value in ulps.values())
    return dict(
        case=key[0], T_K=key[1], retained_status=expected, replayed_status=actual,
        status_matches=expected is not None and actual == expected,
        retained_GJ_t=expected_terms, replayed_GJ_t=actual_terms,
        difference_GJ_t=delta, ulp_difference=ulps, relative_difference=relative,
        matches_at_printed_precision=all(printed.values()), matches_within_four_ulps=four_ulps,
        matches_within_tolerance=four_ulps if max_abs_tol is None else all(
            value is not None and abs(value) <= max_abs_tol for value in delta.values()
        ),
    )


def classification(row):
    return {field: row.get(field) for field in CLASSIFICATION} if row else None


def write_comparison(output, wheel, references, duties, prior, endpoints, max_abs_tol):
    differences = [duty_difference(key, references.get(key, {}), duties.get(key, {}), max_abs_tol)
                   for key in sorted(references.keys() | duties.keys())]
    tpd = []
    for key in sorted(prior.keys() | endpoints.keys()):
        exp, got = classification(prior.get(key)), classification(endpoints.get(key))
        tpd.append(dict(case=key[0], T_K=key[1], endpoint=key[2], retained_classification=exp,
                        replayed_classification=got,
                        matches_classification=exp is not None and None not in exp.values() and got == exp))
    differences_in_keys = dict(
        missing_reference_cases=sorted(references.keys() - duties.keys()),
        extra_replayed_cases=sorted(duties.keys() - references.keys()),
        missing_reference_endpoints=sorted(prior.keys() - endpoints.keys()),
        extra_replayed_endpoints=sorted(endpoints.keys() - prior.keys()),
    )
    result = dict(wheel_sha256=wheel, max_abs_tol_GJ_t=max_abs_tol,
                  duties=differences, tpd=tpd, **differences_in_keys)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if (any(differences_in_keys.values())
            or not all(row["status_matches"] and row["matches_within_tolerance"] for row in differences)
            or not all(row["matches_classification"] for row in tpd)):
        raise ValueError(f"Duty replay differs from the retained ledger. Evidence: {output}")


def replay(output=None, *, max_abs_tol=None):
    historical = (HERE / "duty_replay.json").resolve()
    output = historical if output is None else output.resolve()
    wheel = verify()
    schema = importlib.import_module("analyses.paper2.packet-and-salting-out.packet_schema")
    if output == historical and wheel != schema.WHEEL["sha256"]:
        raise ValueError("Historical duty replay requires its producer wheel. Provide a separate --output.")
    if max_abs_tol is not None and (not math.isfinite(max_abs_tol) or max_abs_tol < 0):
        raise ValueError("--max-abs-tol must be finite and nonnegative")
    study = importlib.import_module(f"analyses.amines.results.prototype.{HIGH_T.name}.study")
    suite = study.SUITE
    models = suite["BASE"]["load_reported_models"]()
    # Match load_models() in #461 for PAS′ without opening any PZ input.
    models["pas"] = dict(models["mea"], point=dict(
        models["mea"]["point"], parameters=json.loads(PAS_PARAMETERS.read_text()),
    ))
    single = {label: (study.widen_model(suite["single"](models[key])), weight)
              for label, (key, weight) in CASES.items()}
    water = {row["T_K"]: row for row in study.water_check(single["MEA P0"][0])}
    references = {(row["case"], float(row["T_strip_K"])): row
                  for row in study.read_csv(HIGH_T / "stripper_duty.csv") if row["case"] in single}
    suite["TPD"].clear()
    duties = {}
    for label, (model, weight) in single.items():
        rows, _, _ = study.screen(model, {model["a1"]: weight}, label, water)
        duties.update({(label, row["T_strip_K"]): row for row in rows})
        print(label, [row.get("Q_total_GJ_t") for row in rows], flush=True)
    with gzip.open(HIGH_T / "stripper_tpd.json.gz", "rt") as stream:
        prior = {(row["case"], row["T_K"], row["endpoint"]): row for row in json.load(stream)
                 if row["case"] in single}
    endpoints = {(row["case"], row["T_K"], row["endpoint"]): row for row in suite["TPD"]}
    write_comparison(output, wheel, references, duties, prior, endpoints, max_abs_tol)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Replay evidence path (default: retained duty_replay.json)")
    parser.add_argument("--max-abs-tol", type=float, help="Absolute tolerance in GJ/t; defaults to four ULPs")
    args = parser.parse_args()
    replay(args.output, max_abs_tol=args.max_abs_tol)


if __name__ == "__main__":
    main()

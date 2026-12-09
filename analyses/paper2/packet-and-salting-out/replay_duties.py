"""Replay the five single-amine #464 duty screens with their retained declarations."""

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


def replay():
    wheel = verify()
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
    differences = []
    for label, (model, weight) in single.items():
        duties, _, _ = study.screen(model, {model["a1"]: weight}, label, water)
        for row in duties:
            target = references.pop((label, row["T_strip_K"]))
            fields = ("Q_total_GJ_t", "Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
            if row["stripper_status"] != target["stripper_status"]:
                raise ValueError((label, row["T_strip_K"], row["stripper_status"]))
            delta = {field: row[field] - float(target[field]) for field in fields}
            differences.append({"case": label, "T_K": row["T_strip_K"], "difference_GJ_t": delta,
                                "matches_within_four_ulps": all(
                                    abs(delta[field]) <= 4 * math.ulp(float(target[field]))
                                    for field in fields)})
        print(label, [row["Q_total_GJ_t"] for row in duties], flush=True)
    if references:
        raise ValueError(f"Missing replay cases: {sorted(references)}")
    with gzip.open(HIGH_T / "stripper_tpd.json.gz", "rt") as stream:
        prior = {(row["case"], row["T_K"], row["endpoint"]): row for row in json.load(stream)
                 if row["case"] in single}
    tpd = []
    for row in suite["TPD"]:
        key = (row["case"], row["T_K"], row["endpoint"])
        target = prior.pop(key)
        fields = ("completed", "dense_descents", "gas_descents", "unresolved_trials")
        tpd.append({"case": key[0], "T_K": key[1], "endpoint": key[2],
                    "matches_classification": all(row[k] == target[k] for k in fields)})
    if prior:
        raise ValueError(f"Missing replay TPD endpoints: {sorted(prior)}")
    result = {"wheel_sha256": wheel, "duties": differences, "tpd": tpd}
    (HERE / "duty_replay.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if not all(row["matches_within_four_ulps"] for row in differences):
        raise ValueError("Duty replay differs from the retained ledger")
    if not all(row["matches_classification"] for row in tpd):
        raise ValueError("Duty endpoint TPD replay differs from retained classifications")


if __name__ == "__main__":
    replay()

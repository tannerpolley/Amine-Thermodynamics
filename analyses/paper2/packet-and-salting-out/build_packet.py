"""Assemble the frozen Paper 2 single-amine and Jou evidence with optional system packets."""

import argparse
import csv
import math
from hashlib import sha256
from pathlib import Path

from analyses.amines import fit
from analyses.amines.wheel import engine_commit, verify

from packet_schema import (
    DEFINITIONS, METRIC_FIELDS, ROOT, SCHEMA_VERSION, WHEEL, decode_data, metrics,
    pressure_metrics, read_signed_json, require, validate_packet,
    verified_bytes, with_receipt, write_packet,
)
from replay_duties import CASES, HERE, HIGH_T, PAS_PARAMETERS

PROTOTYPES = HIGH_T.parent
RESULTS = PROTOTYPES.parent
SALTING = PROTOTYPES / "epcsaft-salting-out-co2-ion"
SCORE = {
    "AMP": ("amp-fit-a", "AMP", "Fit A", "Hartono 2020 Table 4 CO₂ partial pressure (109 rows)"),
    "MEA P0": ("mea-p0", "MEA", "P0 (Fit A)", "#463 canonical MEA CO₂ partial pressure inventory"),
    "MEA PAS′": ("mea-pas-prime", "MEA", "PAS′", "#463 canonical MEA CO₂ partial pressure inventory"),
    "DEA": ("dea-fit-a", "DEA", "Fit A", "Kennard–Meisen Tables III–V reported CO₂ pressure proxy"),
    "MDEA": ("mdea-fit-a", "MDEA", "Fit A", "Kuranov 413 K held-out total bubble pressure"),
}
DUTY_T = (383.15, 393.15, 403.15)
ENDPOINTS = "#464 absorber exit, three stripper lean exits and three rich tops, compressed liquid"

def rel(path):
    return path.relative_to(ROOT).as_posix()


class Inputs:
    def __init__(self):
        self.expected = read_signed_json(HERE / "baseline_inputs.json")
        self.consumed = {rel(HERE / "baseline_inputs.json"): with_receipt(
            HERE / "baseline_inputs.json").read_text().strip()}

    def read(self, path):
        name = rel(path)
        expected = self.expected[name]
        content = decode_data(path, verified_bytes(path, expected))
        self.consumed[name] = expected
        return content


def available_pressure(rows, observed="observed", predicted="value"):
    return pressure_metrics(rows, observed, predicted, lambda r: r["status"].lower() == "available")


def salting_pressure(rows):
    return available_pressure(rows, predicted="predicted")


def opt_parameter(key, value, bounds, error=None, unit=None):
    row = dict(id=key, value=value, lower=bounds[0], upper=bounds[1], conditional_se=error)
    if unit:
        row["unit"] = unit
    return row


def fit_parameters(result):
    conditional = result["diagnostics"]["uncertainty"]["conditional_standard_error"]
    return [
        opt_parameter(q["identity"], q["origin"], q["bounds"],
                      conditional.get(q["identity"]), q.get("unit"))
        for q in result["endpoint"]["coordinates"]
    ]


def native_fit(evidence, amine):
    directory = RESULTS / f"move/{amine}/reported/fit"
    selection = evidence.read(directory / "selection.json")
    result = evidence.read(directory / "A.json.gz")
    require(selection["selected"] == "A" and result["replay_passed"]
            and fit.fingerprint(result["endpoint"]) == selection["endpoint_fingerprint"]
            and fit.evaluates(result["wheel"]), f"Frozen Fit A provenance mismatch for {amine}")
    return result


def metric_cohorts(rows):
    canonical = [r for r in rows if r["cohort"] == "All VLE"]
    in_window = [r for r in canonical if r["status"] != "OutsideDeclaredDomain"]
    return {
        "All VLE within declared window": salting_pressure(in_window),
        "Jou 1995 canonical inventory": salting_pressure([r for r in canonical if r["source"] == "Jou1995"]),
        "Jou 1995 within declared window": salting_pressure([r for r in in_window if r["source"] == "Jou1995"]),
        "Jou original 17 (GC first)": salting_pressure([r for r in rows if r["cohort"] == "Jou"]),
    }


def tpd_metrics(completed, depths):
    available = sum(done or depth is not None for done, depth in zip(completed, depths, strict=True))
    des = [depth for depth in depths if depth is not None]
    return dict(tpd_total=len(completed), tpd_available=available, tpd_descents=len(des),
                tpd_max_depth_rt=max(des, default=0.0) if available else None)


def duty_census(rows):
    depths = [
        max((-t["quantities"]["tpd_over_rt"] for t in row["trials"] if t["descent"]), default=None)
        for row in rows
    ]
    return tpd_metrics([row["completed"] and not row["unresolved_trials"] for row in rows], depths)


def evidence_notes(label, key, source_windows, reaction_windows, duty_rows):
    windows = reaction_windows[label]
    regions = source_windows[key]
    notes = [
        "Screening duty uses 313.15 K and 5 kPa CO₂ at the absorber, 10 kPa CO₂ at the "
        "stripper lean exit, and a 10 K cross-exchanger approach on the unloaded stock mass basis.",
        "Organic characterization intervals K: " +
        ", ".join(f"{r} {lo}–{hi}" for r, (lo, hi) in regions.items()) +
        ". The 383.15, 393.15 and 403.15 K hot endpoints exceed every listed organic interval.",
        "Previously executable → prototype upper bounds K: " +
        ", ".join(f"{r} {old[1]} → {windows['prototype_K'][r][1]}"
                  for r, old in windows["prior_K"].items()) +
        ". Inorganic R1–R3 source correlations cover 273.15–498.15 K.",
        "Liquid caloric and reaction-window replay verifies numerical evaluation. The organic "
        "reaction extrapolation conditions the high-temperature duties.",
        "Unloaded mass fractions: " + duty_rows[0]["fractions"],
    ]
    if key == "dea":
        notes.append("Oscarson et al. protonation calorimetry reaches 422.1 K for DEA and MDEA; "
                     "it does not extend the adopted characterization intervals.")
    return notes


def survey_pressure(label, evidence):
    if label.startswith("MEA"):
        arm = "P0" if label == "MEA P0" else "PAS-prime"
        data = evidence.read(SALTING / f"{arm}-pressure.csv")
        return salting_pressure([r for r in data if r["cohort"] == "All VLE"]), metric_cohorts(data)
    if label == "AMP":
        folder = PROTOTYPES / "amp-stripper-extension"
        tables = evidence.read(folder / "A0-partial-vle.csv")
        # Compare kPa against kPa. The alpha and observational roles stay those in #460.
        data = [dict(r, predicted_kpa=float(r["p_CO2_Pa"])/1000 if r["p_CO2_Pa"] else None) for r in tables]
        hot = [dict(r, predicted_kpa=float(r["P_Pa"])/1000 if r["P_Pa"] else None)
               for r in evidence.read(folder / "A0-hot-vle.csv")]
        return (available_pressure(data, "p_CO2_kPa", "predicted_kpa"),
                {"Hartono 2020 hot total pressure": available_pressure(hot, "P_total_kPa", "predicted_kpa")})
    if label == "DEA":
        rows = evidence.read(PROTOTYPES / "dea-stripper-extension/D0-observations.json.gz")["rows"]
        groups = ("KM", "Lawson", "Lawson-394K", "KM-VI")
    else:
        rows = evidence.read(PROTOTYPES / "amine-suite-stripper-blends/mdea_high_temperature_evidence.csv")
        groups = ("Kuranov-413K", "Kuranov", "Ermatchkov")
    primary, *other = groups
    scores = {key: available_pressure([row for row in rows if row["group"] == key]) for key in groups}
    return scores.pop(primary), {k: scores[k] for k in other}


def frozen_systems(evidence):
    high_summary = evidence.read(HIGH_T / "summary.json")
    require(high_summary["wheel_sha256"] == WHEEL["sha256"]
            and high_summary["engine_commit"] == WHEEL["commit"], "#464 wheel mismatch")
    duties = evidence.read(HIGH_T / "stripper_duty.csv")
    census = evidence.read(HIGH_T / "stripper_tpd.json.gz")
    windows = evidence.read(HIGH_T / "reaction_windows.json")
    source_windows = evidence.read(HIGH_T / "reaction_sources.json")
    replay = evidence.read(HERE / "duty_replay.json")
    require(replay["wheel_sha256"] == WHEEL["sha256"], "Duty replay wheel mismatch")
    pas_handoff = evidence.read(PROTOTYPES / "mea-stripper-gates/handoff_parameters.json")["sets"]["PAS-prime"]
    evidence.read(PAS_PARAMETERS)
    require(evidence.consumed[rel(PAS_PARAMETERS)] == pas_handoff["column_inputs"][rel(PAS_PARAMETERS)]
            == high_summary["input_sha256"][rel(PAS_PARAMETERS)], "PAS′ model receipt mismatch")
    pas_parameters = [
        opt_parameter(r["parameter"], float(r["value"]), (float(r["lower"]), float(r["upper"])),
                      float(r["endpoint_conditional_SE"]) if r["endpoint_conditional_SE"] else None)
        for r in evidence.read(PROTOTYPES / "mea-loading-error/parameters.csv")
        if r["arm"] == "PAS-prime" and r["selected"] == "True"
    ]
    require({r["id"]: r["value"] for r in pas_parameters} == pas_handoff["fitted_coordinates"],
            "PAS′ chart and handoff differ")
    for label, (key, _) in CASES.items():
        sid, system, model, cohort = SCORE[label]
        pressure, secondary = survey_pressure(label, evidence)
        if key == "pas":
            provenance = f"#450 frozen column handoff, endpoint {pas_handoff['endpoint_fingerprint']}"
            pars = pas_parameters
        else:
            result = native_fit(evidence, key)
            require(evidence.consumed[rel(RESULTS / f"move/{key}/reported/fit/A.json.gz")]
                    == high_summary["input_sha256"][rel(RESULTS / f"move/{key}/reported/fit/A.json.gz")],
                    f"#464 used a different {label} fit")
            provenance = f"Paper 1 frozen Fit A, endpoint {result['endpoint_fingerprint']}, fit wheel {result['wheel']}"
            pars = fit_parameters(result)
        case_duties = sorted((r for r in duties if r["case"] == label), key=lambda r: float(r["T_strip_K"]))
        case_tpd = [r for r in census if r["case"] == label]
        case_checks = [r for r in replay["duties"] if r["case"] == label]
        case_tpd_checks = [r for r in replay["tpd"] if r["case"] == label]
        require(tuple(float(r["T_strip_K"]) for r in case_duties) == DUTY_T
                and all(r["stripper_status"] == "available" for r in case_duties)
                and tuple(r["T_K"] for r in case_checks) == DUTY_T
                and all(r["matches_within_four_ulps"] for r in case_checks),
                f"Missing or divergent #464 duty replay for {label}")
        require(len(case_tpd) == len(case_tpd_checks) == 7
                and all(r["matches_classification"] for r in case_tpd_checks),
                f"Missing or divergent #464 endpoint TPD replay for {label}")
        tpd = duty_census(case_tpd)
        yield dict(
            id=sid, system=system, model=model, model_provenance=provenance, parameters=pars,
            pressure_cohort=cohort, tpd_cohort=ENDPOINTS,
            metrics=metrics(pressure, tpd, [float(r["Q_total_GJ_t"]) for r in case_duties]),
            cohorts={k: metrics(v) for k, v in secondary.items()},
            notes=evidence_notes(label, key if key != "pas" else "mea", source_windows, windows, case_duties),
        )


def salting_diagnostics(evidence):
    receipt = evidence.read(SALTING / "summary.json")
    diagnostic_path = HERE / "jou_diagnostics.json.gz"
    diagnostic = evidence.read(diagnostic_path)
    require(receipt["engine_commit"] == diagnostic["engine_commit"] == WHEEL["commit"]
            and receipt["wheel"] == diagnostic["wheel_sha256"] == WHEEL["sha256"], "#463 wheel mismatch")
    selected = receipt["S2_selected"]
    require(diagnostic["S2_selected"] == selected, "Diagnostic replay used a different PAS′-SO endpoint")
    systems = []
    for arm, label, point_file, count in (
        ("S1", "S1", "S1", 3), ("S2", "PAS′-SO", f"S2-{selected}", 6),
    ):
        cont_path = SALTING / f"{arm}-pressure-continuation.csv"
        evidence.read(cont_path)
        cont_name = rel(cont_path)
        require(diagnostic.get("continuation_input_sha256", {}).get(cont_name) == evidence.consumed[cont_name],
                f"Stale Jou diagnosis continuation input for {arm}")
        point = evidence.read(SALTING / f"{point_file}-point.json.gz")
        tpd_data = evidence.read(SALTING / f"{arm}-tpd.json.gz")
        require(fit.fingerprint(point) == tpd_data["fingerprint"] and tpd_data["wheel"] == WHEEL["sha256"],
                f"TPD envelope fingerprint mismatch for {arm}")
        pars = [opt_parameter(q["identity"], q["origin"], q["bounds"]) for q in point["coordinates"]]
        if arm == "S1":
            # Base coordinates remain frozen at Fit A. The Henry overlay has
            # its own fit report with independently imposed 0–1 bounds.
            pairs = ("carbon-dioxide/monoethanolamine", "carbon-dioxide/protonated-monoethanolamine",
                     "carbamate-anion/carbon-dioxide")
            overlay = evidence.read(SALTING / "S1-fit.json")["best"]["k"]
            pars.extend(opt_parameter(f"pair/{p}/k_ij", v, (0., 1.))
                        for p, v in zip(pairs, overlay, strict=True))
        data = evidence.read(SALTING / f"{arm}-pressure.csv")
        before = [r for r in data if r["cohort"] == "All VLE"]
        prior_primary = salting_pressure(before)
        prior_cohorts = metric_cohorts(data)
        require(prior_primary["n_available"] == receipt["MEA"][arm]["VLE"]["All VLE"]["n"]
                and math.isclose(prior_primary["aard_pct"], receipt["MEA"][arm]["VLE"]["All VLE"]["aard_pct"])
                and math.isclose(prior_primary["signed_bias_pct"], receipt["MEA"][arm]["VLE"]["All VLE"]["signed_bias_pct"]),
                f"Original {arm} pressure score does not reproduce")
        cases = {r["identity"]: r for r in diagnostic["rows"] if r["arm"] == arm}
        unresolved = {r["identity"] for r in before if r["status"] not in {"Available", "OutsideDeclaredDomain"}}
        require(len(cases) == count and cases.keys() == unresolved, f"Incomplete {arm} Jou case ledger")
        patched = {}
        for identity, case in cases.items():
            predicted = case["outcome"]["predicted_co2_pa"]
            if predicted is not None:
                require(case["outcome"]["classification"] == "resolved_vapor_bubble",
                        f"Unqualified Jou prediction {identity}")
                patched[identity] = predicted
        updated = [
            dict(r, predicted=patched[r["identity"]], status="Available")
            if r["cohort"] == "All VLE" and r["identity"] in patched else r for r in data
        ]
        envelope = [r["search"] for r in tpd_data["rows"]]
        tpd = tpd_metrics([r["available"] for r in envelope], [
            -r["raw_minimum"] if r["witnesses"] else None for r in envelope
        ])
        named = metric_cohorts(updated)
        named.update({f"Original {key}": v for key, v in prior_cohorts.items()})
        named["Original All VLE"] = prior_primary
        systems.append(dict(
            id=f"mea-salting-{arm.lower()}", system="MEA", model=label,
            model_provenance=f"#463 {point_file}, endpoint {fit.fingerprint(point)}", parameters=pars,
            pressure_cohort="#463 canonical MEA CO₂ partial pressure inventory",
            tpd_cohort="#463 retained 126 parent screen. The high-loading Jou trials are in the diagnostic ledger.",
            metrics=metrics(salting_pressure([r for r in updated if r["cohort"] == "All VLE"]), tpd),
            cohorts={key: metrics(value) for key, value in named.items()},
            notes=[f"{len(patched)} of {count} high-loading Jou failures qualified for pressure scoring.",
                   "Conditional SEs for the Henry-overlay and joint #463 coordinates were not retained."],
        ))
    return {"463-jou": {"source": rel(diagnostic_path), "systems": systems}}


def assemble(add_paths=()):
    require(verify() == WHEEL["sha256"] and engine_commit() == WHEEL["commit"], "Locked Engine mismatch")
    evidence = Inputs()
    packet = dict(schema_version=SCHEMA_VERSION, wheel=WHEEL, metric_definitions=DEFINITIONS,
                  systems=list(frozen_systems(evidence)), diagnostics=salting_diagnostics(evidence),
                  inputs=evidence.consumed, added_packet_sha256=[])
    for path in add_paths:
        sha = with_receipt(path).read_text().strip()
        addition = decode_data(path, verified_bytes(path, sha))
        validate_packet(addition, files=True)
        for name, digest in addition["inputs"].items():
            prior = packet["inputs"].setdefault(name, digest)
            require(prior == digest, f"Conflicting input hashes for {name}")
        for name, diagnostic in addition.get("diagnostics", {}).items():
            require(name not in packet["diagnostics"], f"Duplicate diagnostic: {name}")
            packet["diagnostics"][name] = diagnostic
        packet["systems"].extend(addition["systems"])
        packet["added_packet_sha256"].append(sha)
    packet["systems"].sort(key=lambda row: row["id"])
    packet["added_packet_sha256"].sort()
    validate_packet(packet)
    return packet


def write_comparison(path, packet):
    output = ("id", "system", "model", "pressure_cohort", "tpd_cohort", *METRIC_FIELDS)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, output, lineterminator="\n")
        writer.writeheader()
        for row in packet["systems"]:
            writer.writerow({k: row[k] for k in output if k in row} | row["metrics"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--add-packet", type=Path, action="append", default=[])
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    output = args.output or (HERE / ("paper2_packet.json" if args.add_packet else "single_amine_packet.json"))
    packet = assemble(args.add_packet)
    write_packet(output, packet)
    comparison = output.with_suffix(".csv")
    write_comparison(comparison, packet)
    print(f"{len(packet['systems'])} system rows; packet SHA-256 {sha256(output.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()

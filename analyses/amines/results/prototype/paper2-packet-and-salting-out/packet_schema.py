"""Versioned Paper 2 assembly contract and metric arithmetic."""

import csv
import gzip
import json
import math
import re
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[5]
SCHEMA_VERSION = 1
WHEEL = {
    "package": "epcsaft",
    "version": "0.1.2",
    "commit": "38fba6d496b64f932c3235359f86fc4ffa7393cf",
    "sha256": "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1",
}
PRESSURE_FIELDS = ("n_total", "n_available", "n_unavailable", "aard_pct", "signed_bias_pct", "log10_rmse")
TPD_FIELDS = ("tpd_descents", "tpd_available", "tpd_total", "tpd_max_depth_rt")
DUTY_FIELDS = ("duty_110_gj_t", "duty_120_gj_t", "duty_130_gj_t")
METRIC_FIELDS = PRESSURE_FIELDS + TPD_FIELDS + DUTY_FIELDS
DEFINITIONS = {
    "n_total": "All rows in the declared pressure cohort before numerical and scoring eligibility.",
    "n_available": "Rows in the cohort with an approved model result and finite, strictly positive observed and predicted pressures on the same basis.",
    "n_unavailable": "n_total minus n_available, including any out-of-window rows retained in this cohort.",
    "aard_pct": "100 times the mean absolute value of predicted / observed minus 1 over n_available.",
    "signed_bias_pct": "100 times the mean of predicted / observed minus 1 over n_available. Positive means overprediction.",
    "log10_rmse": "Square root of the mean squared log10(predicted / observed) over n_available.",
    "tpd_descents": "Available parent states with at least one numerically resolved descending trial. Counts parents once.",
    "tpd_available": "Parent states with a completed reported search or a numerically resolved descent.",
    "tpd_total": "All parent states in the declared finite TPD census.",
    "tpd_max_depth_rt": "Largest positive magnitude of negative TPD/RT among resolved descents. Zero for an available census with no resolved descent.",
    **{field: f"Total desorption plus steam plus sensible screening duty at {t} °C, in GJ/t CO₂."
       for field, t in zip(DUTY_FIELDS, (110, 120, 130), strict=True)},
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fields(obj, required, optional=()):
    require(isinstance(obj, dict), f"Expected object with fields {required}")
    keys = set(obj)
    require(set(required) <= keys <= set(required) | set(optional),
            f"Missing fields {sorted(set(required)-keys)}; unexpected {sorted(keys-set(required)-set(optional))}")


def digest(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def verified_bytes(path, expected):
    require(digest(expected), f"Invalid SHA-256 for {path}")
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    require(actual == expected, f"SHA-256 mismatch for {path}: expected {expected}, got {actual}")
    return raw


def root_path(key):
    path = Path(key)
    require(not path.is_absolute() and ".." not in path.parts and path.as_posix() == key,
            f"Invalid repository-relative source path: {key}")
    resolved = (ROOT / path).resolve()
    require(resolved.is_relative_to(ROOT), f"Source escapes repository: {key}")
    return resolved


def decode_data(path, raw):
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    if path.name.endswith((".csv", ".csv.gz")):
        return list(csv.DictReader(StringIO(raw.decode(), newline="")))
    if path.name.endswith((".json", ".json.gz")):
        return json.loads(raw)
    raise ValueError(f"Unsupported packet data input: {path}")


def with_receipt(path):
    return Path(str(path) + ".sha256")


def read_signed_json(path):
    return json.loads(verified_bytes(path, with_receipt(path).read_text().strip()))


def write_packet(path, packet):
    validate_packet(packet, files=True)
    raw = (json.dumps(packet, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True) + "\n").encode()
    path.write_bytes(raw)
    with_receipt(path).write_text(sha256(raw).hexdigest() + "\n")


def pressure_metrics(rows, observed, predicted, keep):
    ratios = []
    for row in rows:
        if not keep(row):
            continue
        x, y = row.get(observed), row.get(predicted)
        if x in (None, "", "-", "*") or y in (None, "", "-", "*"):
            continue
        x, y = float(x), float(y)
        if math.isfinite(x) and math.isfinite(y) and min(x, y) > 0:
            ratios.append((y / x - 1, math.log10(y) - math.log10(x)))
    n = len(ratios)
    return dict(n_total=len(rows), n_available=n, n_unavailable=len(rows)-n,
                aard_pct=100*mean(abs(r) for r, _ in ratios) if n else None,
                signed_bias_pct=100*mean(r for r, _ in ratios) if n else None,
                log10_rmse=math.sqrt(mean(v*v for _, v in ratios)) if n else None)


def metrics(pressure, tpd=None, duties=(None, None, None)):
    census = dict(tpd_descents=0, tpd_total=0, tpd_available=0, tpd_max_depth_rt=None)
    return {**pressure, **(tpd if tpd is not None else census),
            **dict(zip(DUTY_FIELDS, duties, strict=True))}


def number(value, minimum=None):
    return (type(value) in (int, float) and math.isfinite(value)
            and (minimum is None or value >= minimum))


def text(value):
    return isinstance(value, str) and bool(value.strip())


def validate_metrics(record):
    fields(record, METRIC_FIELDS)
    counts = (*PRESSURE_FIELDS[:3], *TPD_FIELDS[:3])
    require(all(type(record[key]) is int and record[key] >= 0 for key in counts),
            "Coverage counts must be nonnegative integers")
    require(record["n_total"] == record["n_available"] + record["n_unavailable"],
            "Pressure coverage does not sum to n_total")
    require(record["tpd_descents"] <= record["tpd_available"] <= record["tpd_total"],
            "TPD coverage must satisfy descents ≤ available ≤ total")
    for key in PRESSURE_FIELDS[3:]:
        value = record[key]
        require(number(value, None if key == "signed_bias_pct" else 0) if record["n_available"]
                else value is None, f"Invalid {key} for this pressure denominator")
    if record["n_available"]:
        require(abs(record["signed_bias_pct"]) <= record["aard_pct"] + 1e-12,
                "Absolute signed bias exceeds AARD")
    depth = record["tpd_max_depth_rt"]
    valid_depth = (depth is None if not record["tpd_available"]
                   else number(depth, 0) and (depth > 0 if record["tpd_descents"] else depth == 0))
    require(valid_depth, "TPD depth must reflect the resolved descent count")
    require(all(record[k] is None or number(record[k], 0) for k in DUTY_FIELDS),
            "Duty must be finite and nonnegative, or null")


def validate_system(system):
    required = ("id", "system", "model", "model_provenance", "parameters",
                "pressure_cohort", "tpd_cohort", "metrics", "notes")
    fields(system, required, ("cohorts",))
    require(all(text(system[k]) for k in ("id", "system", "model", "model_provenance",
                                          "pressure_cohort", "tpd_cohort")), "Missing system or cohort identity")
    require(re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", system["id"]) is not None,
            f"Invalid system ID {system['id']}")
    require(isinstance(system["notes"], list) and all(text(n) for n in system["notes"]), "Invalid system notes")
    require(isinstance(system["parameters"], list), "Parameters must be a list")
    seen = set()
    for par in system["parameters"]:
        fields(par, ("id", "value", "lower", "upper", "conditional_se"), ("unit",))
        require(text(par["id"]) and par["id"] not in seen and number(par["value"]), f"Invalid parameter {par}")
        seen.add(par["id"])
        for key in ("lower", "upper", "conditional_se"):
            require(par[key] is None or number(par[key], 0 if key == "conditional_se" else None),
                    f"Invalid {key} for {par['id']}")
        require((par["lower"] is None or par["lower"] <= par["value"])
                and (par["upper"] is None or par["value"] <= par["upper"]),
                f"Parameter outside retained bounds: {par['id']}")
        if "unit" in par:
            require(text(par["unit"]), f"Invalid unit for {par['id']}")
    validate_metrics(system["metrics"])
    cohorts = system.get("cohorts", {})
    require(isinstance(cohorts, dict) and all(text(k) for k in cohorts), "Invalid additional cohorts")
    for record in cohorts.values():
        validate_metrics(record)


def validate_packet(packet, *, files=False):
    fields(packet, ("schema_version", "wheel", "inputs", "systems"),
           ("metric_definitions", "diagnostics", "added_packet_sha256"))
    require(type(packet["schema_version"]) is int and packet["schema_version"] == SCHEMA_VERSION,
            "Unsupported Paper 2 schema version")
    require(packet["wheel"] == WHEEL, "Packet wheel does not match the Paper 2 lock")
    require(packet.get("metric_definitions", DEFINITIONS) == DEFINITIONS, "Packet metric definitions differ")
    sources = packet["inputs"]
    require(isinstance(sources, dict) and sources and all(digest(v) for v in sources.values()),
            "Invalid SHA-256 source manifest")
    for name, expected in sources.items():
        path = root_path(name)
        if files:
            verified_bytes(path, expected)
    require(isinstance(packet["systems"], list) and packet["systems"], "Packet has no system rows")
    seen = set()
    for system in packet["systems"]:
        validate_system(system)
        require(system["id"] not in seen, f"Duplicate system ID: {system['id']}")
        seen.add(system["id"])
    additions = packet.get("added_packet_sha256", [])
    require(isinstance(additions, list) and all(digest(v) for v in additions),
            "Invalid added packet SHA-256 list")
    diagnostics = packet.get("diagnostics", {})
    require(isinstance(diagnostics, dict) and all(text(k) for k in diagnostics), "Invalid diagnostics")
    for record in diagnostics.values():
        fields(record, ("source", "systems"))
        require(record["source"] in sources, "Diagnostic source is missing from the input manifest")
        for system in record["systems"]:
            validate_system(system)
            require(system["id"] not in seen, f"Duplicate system ID: {system['id']}")
            seen.add(system["id"])

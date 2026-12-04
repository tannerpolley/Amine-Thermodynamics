"""Fixed-endpoint MEA process qualification. Run from the repository root."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from multiprocessing import get_context
import os
from pathlib import Path
import time

from analyses.amines import fit, mea, phase, phase_completion
from analyses.amines.model import target_identity, with_parameter_values
from analyses.amines.records import RESULTS, read
from analyses.amines.wheel import verify
from epcsaft import equilibrium as eq, regression as reg

HERE = Path(__file__).resolve().parent
DECLARATION = mea.FIT_SETS["reported"]
PROTOTYPES = {
    "PAS": ("mea-rich-stripper", "PAS"),
    "PAS-prime": ("mea-loading-error", "PAS-prime"),
}
REQUESTS = RESULTS / "mea/reported/phase/requests"


def csv_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def endpoint(label):
    point, _ = fit.retained_endpoint(DECLARATION)
    if label == "P0":
        return point
    folder, arm = PROTOTYPES[label]
    values = {
        r["parameter"]: float(r["value"])
        for r in csv_rows(HERE.parent / folder / "parameters.csv")
        if r["arm"] == arm and r["selected"] == "True"
    }
    assert set(values) == {q["identity"] for q in point["coordinates"]}
    baseline = point["parameters"]
    updates = {}
    for q in point["coordinates"]:
        for family, target, factor in q["targets"]:
            if family == "k_ij_reciprocal_temperature_slope":
                name = q["identity"]
            else:
                name = target_identity(baseline, family, target)
            updates[name] = values[q["identity"]] * factor
    return dict(point, parameters=with_parameter_values(baseline, updates))


def stock(spec, weight):
    mass = {
        c["component_id"]: c["fixed"]["molar_mass"]["value"]["magnitude"]
        for c in spec.inputs["endpoint"]["components"]
    }
    return mass["monoethanolamine"] * (1 - weight) / (mass["water"] * weight)


def extension_states():
    return [
        dict(key=f"process|{w}|{T}|{a}|{c}", T=T, wt=w, a=a, c=c)
        for w in (0.25, 0.30, 0.35)
        for T in (353.15, 363.15, 373.15, 383.15, 393.15, 403.15)
        for a in [i / 20 for i in range(1, 13)]
        for c in (1.05, 3.0)
    ]


def bind(label, protocol):
    global route, spec
    point = endpoint(label)
    route = fit.route_for(DECLARATION)
    if protocol == "census":
        bank = phase.measured_trial_bank()
    else:
        name = "grid" if protocol == "extension" else protocol
        bank = phase_completion.trial_bank("mea", route, name)
    phase._bind_search(route, point, bank)
    phase_completion.route, phase_completion.spec = route, phase._spec
    phase_completion.supplied = phase._supplied
    spec = phase._spec


def grid(state):
    output = dict(state)
    try:
        item = route.stability_row(spec, state, 1.0)
        result = reg.predict(spec.model, item)
        output["prediction"] = phase.stability_payload(result)
        if result.solved is None or result.stability is None:
            return dict(output, classification="unavailable", cause=result.message)
        problem, parent = item.problem, result.solved
        problem.pressure = type(problem.pressure).fixed(parent.pressure)
        output.update(P_Pa=parent.pressure, feed_mol=problem.feed.values,
                      parent=phase.physical(spec, problem, parent))
        report = result.stability.report
        trials = phase.trials(report)
        output["native"] = dict(completed=report.completed, trials=trials)
        compiled = eq.compile_problem(spec.model, problem)
        bank = phase_completion.supplied_dispositions(item, state, parent, compiled)
        output["supplied"] = bank
        if any(t["descent"] for t in trials) or bank["negative_trials"]:
            return dict(output, classification="descent")
        if phase_completion.finite_negative(output["parent"], output["native"], bank):
            return dict(output, classification="no descent")
        cause = phase.completion_blocker(output["parent"], output["native"], bank)
        return dict(output, classification="unavailable", cause=cause)
    except (ValueError, RuntimeError) as error:
        return dict(output, classification="unavailable", cause=str(error))


def measured(row):
    output = phase._measured(row)
    disposition = "descent" if output["descent"] else "no descent" if output["available"] else "unavailable"
    return dict(output, classification=disposition)


def census(row):
    try:
        output = phase._census(row)
    except (ValueError, RuntimeError) as error:
        return dict(row, classification="unavailable", cause=str(error))
    reports = output.get("stability", ())
    descent = any(t["resolved_descent"] for r in reports for t in r["trials"]) or any(
        phase.supplied_negative(t) for r in reports for t in r["supplied_trials"]
    )
    disposition = "descent" if descent else "no descent" if output["classification"].startswith("passed-") else "unavailable"
    return dict(output, protocol_classification=output["classification"], classification=disposition)


def measured_completion(row):
    result = phase_completion.replay_measured(row)
    if row["classification"] == "descent":
        result["classification"] = "descent"
    else:
        result["classification"] = "no descent" if result.get("outcome") == phase.FINITE_NEGATIVE else "unavailable"
    return result


def write_phase(label, protocol, record):
    path = HERE / f"phase-{label}-{protocol}.json.gz"
    if protocol == "grid":
        # Keep the complete trial ledgers below the repository's tracked-file limit.
        rows = record["rows"]
        chunks = {}
        for start in range(0, len(rows), 600):
            chunk = HERE / f"phase-{label}-grid-{start // 600 + 1}.json.gz"
            fit.save(chunk, rows[start:start + 600])
            chunks[chunk.name] = sha256(chunk.read_bytes()).hexdigest()
        record = {k: v for k, v in record.items() if k != "rows"} | dict(chunks=chunks)
    fit.save(path, record)


def phase_rows(record):
    if "rows" in record:
        return record["rows"]
    rows = []
    for name, digest in record["chunks"].items():
        path = HERE / name
        assert sha256(path.read_bytes()).hexdigest() == digest, path
        rows.extend(read(path))
    return rows


def run_phase(label, protocol, pilot=False):
    start = time.monotonic()
    if protocol in ("grid", "extension"):
        requests = fit.route_for(DECLARATION).phase_states() if protocol == "grid" else extension_states()
        # Same temperature within chunks for prepared trials.
        requests.sort(key=lambda r: r["T"])
        calculate = grid
    elif protocol == "measured-completion":
        requests = read(HERE / f"phase-{label}-measured.json.gz")["rows"]
        calculate = measured_completion
    else:
        requests = read(REQUESTS / f"{protocol}.json.gz")
        calculate = {"measured": measured, "census": census}[protocol]
    if pilot:
        requests = requests[::max(1, len(requests) // 6)][:7]
    workers = min(6, int(os.environ["AGENT_HEAVY_CORES"]))
    rows = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork"),
                             initializer=bind, initargs=(label, protocol.removesuffix("-completion"))) as pool:
        for row in pool.map(calculate, requests, chunksize=3):
            rows.append(row)
            if len(rows) % 300 == 0:
                print(label, protocol, len(rows), len(requests), flush=True)
    assert len(rows) == len(requests)
    counts = dict(Counter(r["classification"] for r in rows))
    seconds = time.monotonic() - start
    print(label, protocol, counts, round(seconds, 2),
          Counter(r.get("cause") for r in rows if r.get("cause")), flush=True)
    if not pilot:
        write_phase(label, protocol, dict(wheel=verify(), endpoint_fingerprint=fit.fingerprint(endpoint(label)),
                                          protocol=protocol, counts=counts, seconds=seconds, rows=rows))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", choices=("P0", *PROTOTYPES))
    parser.add_argument("protocol", choices=("grid", "measured", "measured-completion", "census", "extension", "full"))
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    protocols = ("grid", "measured", "census", "extension") if args.protocol == "full" else (args.protocol,)
    for p in protocols:
        run_phase(args.label, p, args.pilot)

"""Regression checks for the retained Paper 2 assembly and diagnostic ledger."""

import csv
import gzip
import json
import os
import subprocess
import sys
from importlib import import_module
from pathlib import Path

import pytest

schema = import_module("analyses.amines.results.prototype.paper2-packet-and-salting-out.packet_schema")
PROTOTYPE = Path(schema.__file__).parent


def test_frozen_duty_and_jou_coverage():
    packet = schema.read_signed_json(PROTOTYPE / "single_amine_packet.json")
    schema.validate_packet(packet, files=True)
    tpd = {(row["metrics"]["tpd_available"], row["metrics"]["tpd_total"],
            row["metrics"]["tpd_descents"]) for row in packet["systems"]}
    assert len(packet["systems"]) == 5 and tpd == {(7, 7, 0)}
    for arm in ("S1", "S2"):
        key = f"analyses/amines/results/prototype/epcsaft-salting-out-co2-ion/{arm}-pressure-continuation.csv"
        assert key in packet["inputs"]
    for result in packet["diagnostics"]["463-jou"]["systems"]:
        cohort = result["cohorts"]
        assert cohort["All VLE within declared window"] == cohort["Original All VLE within declared window"]
        assert cohort["Jou 1995 canonical inventory"] == cohort["Original Jou 1995 canonical inventory"]
    with gzip.open(PROTOTYPE / "jou_diagnostics.json.gz", "rt") as stream:
        cases = json.load(stream)["rows"]
    with (PROTOTYPE / "jou_diagnostics.csv").open(newline="") as stream:
        ledger = list(csv.DictReader(stream))
    assert len(cases) == len(ledger) == 9
    for case, row in zip(cases, ledger, strict=True):
        expected = "LoadingFold" if case["temperature_K"] == 298.15 else "VaporKindRefused"
        assert case["outcome"]["classification"] == row["classification"] == expected
        assert case["outcome"]["predicted_co2_pa"] is None and not row["predicted_co2_pa"]
        assert (case["arm"], case["identity"]) == (row["arm"], row["identity"])
        assert float(row["flash_residual"]) <= 1e-10
        assert float(row["flash_aqueous_rho_mol_m3"]) > float(row["flash_co2_rich_rho_mol_m3"])
        assert float(row["flash_parent_tpd_rt"]) < 0 and float(row["flash_gibbs_decrease_rt_mol"]) > 0


def test_merge_checks_signed_additions_and_is_order_independent(tmp_path):
    single = schema.read_signed_json(PROTOTYPE / "single_amine_packet.json")
    input_key = next(iter(single["inputs"]))
    inputs = {input_key: single["inputs"][input_key]}
    paths = [tmp_path / f"extra-{n}.json" for n in (1, 2)]
    for n, path in enumerate(paths, start=1):
        schema.write_packet(path, dict(
            schema_version=schema.SCHEMA_VERSION, wheel=schema.WHEEL, inputs=inputs,
            systems=[dict(single["systems"][0], id=f"fixture-{n}")],
        ))

    def assemble(output, sources, *, check=True):
        args = [sys.executable, str(PROTOTYPE / "build_packet.py"), "--output", str(output)]
        for source in sources:
            args.extend(("--add-packet", str(source)))
        return subprocess.run(args, cwd=schema.ROOT, env=dict(os.environ, PYTHONPATH=".:src"),
                              capture_output=True, text=True, check=check)

    first, second = (tmp_path / f"merged-{i}.json" for i in (1, 2))
    assemble(first, paths)
    assemble(second, paths[::-1])
    assert first.read_bytes() == second.read_bytes()
    merged = schema.read_signed_json(first)
    assert len(merged["systems"]) == 7 and len(merged["added_packet_sha256"]) == 2

    failure = assemble(second, [paths[0], paths[0]], check=False)
    assert failure.returncode != 0 and "Duplicate system ID" in failure.stderr
    diag_collision = tmp_path / "diag-collision.json"
    schema.write_packet(diag_collision, dict(
        schema_version=schema.SCHEMA_VERSION, wheel=schema.WHEEL, inputs=inputs,
        systems=[dict(single["systems"][0], id="mea-salting-s1")],
    ))
    failure = assemble(second, [diag_collision], check=False)
    assert failure.returncode != 0 and "Duplicate system ID" in failure.stderr
    paths[0].write_bytes(paths[0].read_bytes() + b" ")
    failure = assemble(second, paths, check=False)
    assert failure.returncode != 0 and "SHA-256 mismatch" in failure.stderr

    metrics = dict(single["systems"][0]["metrics"], n_available=0)
    with pytest.raises(ValueError, match="Pressure coverage"):
        schema.validate_metrics(metrics)


def test_stale_jou_continuation_history_is_rejected(monkeypatch):
    monkeypatch.syspath_prepend(str(PROTOTYPE))
    build = import_module("build_packet")
    evidence = build.Inputs()
    orig_read = evidence.read

    def stale_read(path):
        data = orig_read(path)
        if path.name == "jou_diagnostics.json.gz":
            stale = dict(data)
            stale["continuation_input_sha256"] = dict(data["continuation_input_sha256"])
            first_key = next(iter(stale["continuation_input_sha256"]))
            stale["continuation_input_sha256"][first_key] = "0" * 64
            return stale
        return data

    monkeypatch.setattr(evidence, "read", stale_read)
    with pytest.raises(ValueError, match="Stale Jou diagnosis continuation input"):
        build.salting_diagnostics(evidence)

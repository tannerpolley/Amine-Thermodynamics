"""Historical packet write guards and failed replay evidence retention."""

import json
import os
import subprocess
import sys
from importlib import import_module

import pytest

from analyses.amines import wheel

duties = import_module("analyses.paper2.packet-and-salting-out.replay_duties")


@pytest.mark.parametrize(
    "folder, script, args, receipt, message",
    [
        ("mdeapz-round4", "run.py", ["--packet-only"], "packet_mdeapz_round4.json", "--retained-producer"),
        ("packet-and-salting-out", "replay_duties.py", [], "duty_replay.json", "Provide a separate --output"),
    ],
)
def test_historical_write_refused_by_new_wheel(folder, script, args, receipt, message):
    root = wheel.ROOT / "analyses/paper2" / folder
    path = root / receipt
    before = path.read_bytes()
    assert json.loads(before)["wheel_sha256"] != wheel.verify()
    result = subprocess.run(
        [sys.executable, str(root / script), *args], cwd=wheel.ROOT,
        env=dict(os.environ, PYTHONPATH=".:src"), capture_output=True, text=True, check=False,
    )
    assert result.returncode != 0 and message in result.stderr
    assert path.read_bytes() == before


@pytest.mark.parametrize("changed", [
    {"stripper_status": "unavailable"},
    {"Q_total_GJ_t": 1.1},
    {"Q_vap_GJ_t": None},
])
def test_duty_parity_retains_all_rows_before_refusal(tmp_path, changed):
    key = ("MEA", 383.15)
    other = ("DEA", 383.15)
    endpoint = (*key, "rich")
    target = dict.fromkeys(duties.TERMS, 1.0) | {"stripper_status": "available"}
    classification = dict(completed=True, dense_descents=0, gas_descents=0, unresolved_trials=0)
    path = tmp_path / "evidence.json"

    with pytest.raises(ValueError, match="differs from the retained ledger"):
        duties.write_comparison(
            path, "candidate", {key: target, other: target}, {key: target | changed, other: target},
            {endpoint: classification}, {endpoint: classification},
            max_abs_tol=0.01,
        )

    ledger = json.loads(path.read_text())
    case = next(row for row in ledger["duties"] if row["case"] == "MEA")
    assert case["retained_status"] == "available"
    assert case["status_matches"] == ("stripper_status" not in changed)
    assert case["matches_within_tolerance"] == ("stripper_status" in changed)
    for field in changed.keys() & set(duties.TERMS):
        assert case["retained_GJ_t"][field] == target[field]
        assert case["replayed_GJ_t"][field] == changed[field]
        assert case["difference_GJ_t"][field] == (
            None if changed[field] is None else pytest.approx(changed[field] - target[field]))
    assert len(ledger["duties"]) == 2
    assert ledger["tpd"][0]["matches_classification"]


def test_tpd_endpoint_mismatch_retains_both_identities(tmp_path):
    key = ("MEA", 383.15, "rich")
    extra = ("DEA", 383.15, "lean")
    classification = dict(completed=True, dense_descents=0, gas_descents=0, unresolved_trials=0)
    path = tmp_path / "evidence.json"
    with pytest.raises(ValueError, match="differs from the retained ledger"):
        duties.write_comparison(path, "candidate", {}, {}, {key: classification}, {extra: classification}, None)
    ledger = json.loads(path.read_text())
    assert ledger["missing_reference_endpoints"] == [list(key)]
    assert ledger["extra_replayed_endpoints"] == [list(extra)]
    assert all(not row["matches_classification"] for row in ledger["tpd"])

"""Reconcile the signed unified packet against the reviewed source ledgers."""

import csv
import gzip
import json
import os
import subprocess
import sys
from importlib import import_module
from pathlib import Path

import pytest

from analyses.amines.wheel import verify

schema = import_module("analyses.paper2.packet-and-salting-out.packet_schema")
PAPER2 = Path(schema.__file__).parent.parent
PROTOTYPES = schema.ROOT / "analyses/amines/results/prototype"
HERE = PAPER2 / "unified-packet"
W3 = PAPER2 / "nonpz-blends"
W4 = PAPER2 / "packet-and-salting-out"
W5 = PAPER2 / "pz-round4-benchmark-sle"
W6 = PAPER2 / "cesar1-round4"
W7 = PAPER2 / "mdeapz-round4"
NONPZ = [
    ("mea-mdea-three-pair", "MEA+MDEA", "three_pair_fit", "15/35"),
    ("dea-mdea-zero-fit", "DEA+MDEA", "zero_fit", "15/35"),
    ("mea-amp-zero-fit", "MEA+AMP", "zero_fit", "15/15"),
]
SINGLES = dict(zip(
    ("amp-fit-a", "dea-fit-a", "mdea-fit-a", "mea-p0", "mea-pas-prime"),
    ("AMP", "DEA", "MDEA", "MEA P0", "MEA PAS′"), strict=True,
))
CESAR1 = {f"cesar1-round4-{arm.lower()}": arm for arm in ("C4-heat", "C5-dicarb")}
MDEAPZ = {f"mdea-pz-round4-{arm.lower()}": arm for arm in ("M0", "M2")}


def read(path):
    return schema.decode_data(path, path.read_bytes())


@pytest.fixture(scope="module")
def packet():
    return schema.read_signed_json(HERE / "paper2_packet.json")


@pytest.fixture(scope="module")
def systems(packet):
    return {row["id"]: row for row in packet["systems"]}


def test_schema_receipts_and_system_ids(packet, systems):
    schema.validate_packet(packet, files=True)
    assert set(systems) == set(SINGLES) | set(CESAR1) | set(MDEAPZ) | {r[0] for r in NONPZ} | {"pz-round4"}
    diagnostic = packet["diagnostics"]["463-jou"]["systems"]
    assert {r["id"] for r in diagnostic} == {"mea-salting-s1", "mea-salting-s2"}
    ids = [r["id"] for r in packet["systems"] + diagnostic]
    assert len(ids) == len(set(ids)) == 15
    subpackets = sorted(HERE.glob("subpacket_*.json"))
    assert len(subpackets) == 4
    for path in subpackets:
        schema.validate_packet(schema.read_signed_json(path), files=True)
    assert packet["added_packet_sha256"] == sorted(schema.with_receipt(path).read_text().strip() for path in subpackets)


def test_all_duties_and_csv_export(packet, systems):
    single = read(PROTOTYPES / "epcsaft-high-t-caloric-reaction-unlock/stripper_duty.csv")
    nonpz = read(W3 / "stripper_duties.csv")
    mdeapz = read(W7 / "stripper_duty.csv")
    pz = read(HERE / "pz_round4_duty.csv")
    cases = {sid: [r for r in single if r["case"] == name] for sid, name in SINGLES.items()}
    cases |= {sid: [r for r in nonpz if r["case"] == f"{name} {arm} {stock} wt%"]
              for sid, name, arm, stock in NONPZ}
    cases |= {sid: read(W6 / f"{arm}_duty.csv") for sid, arm in CESAR1.items()}
    cases |= {sid: [r for r in mdeapz if r["case"] == arm] for sid, arm in MDEAPZ.items()}
    cases["pz-round4"] = pz

    for sid, rows in cases.items():
        rows = sorted(rows, key=lambda r: float(r["T_strip_K"]))
        assert [float(r["T_strip_K"]) for r in rows] == [383.15, 393.15, 403.15]
        for duty, metric in zip(rows, schema.DUTY_FIELDS, strict=True):
            assert duty["stripper_status"] == "available"
            assert systems[sid]["metrics"][metric] == float(duty["Q_total_GJ_t"])
            assert float(duty["Q_total_GJ_t"]) == sum(
                float(duty[name]) for name in ("Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
            )
    with (HERE / "paper2_packet.csv").open(newline="") as stream:
        exported = list(csv.DictReader(stream))
    assert [r["id"] for r in exported] == [r["id"] for r in packet["systems"]]
    for row in exported:
        source = systems[row["id"]]
        for field in schema.METRIC_FIELDS:
            assert row[field] == ("" if source["metrics"][field] is None else str(source["metrics"][field]))


def pressure_cohorts(system):
    return {system["pressure_cohort"]: system["metrics"]} | {
        key: value for key, value in system["cohorts"].items() if value["n_total"]
    }


def score_tuple(record):
    return tuple(record[key] for key in schema.PRESSURE_FIELDS)


def test_frozen_and_nonpz_pressure_metrics(packet, systems):
    frozen = schema.read_signed_json(W4 / "single_amine_packet.json")
    assert all(systems[row["id"]] == row for row in frozen["systems"])
    assert packet["diagnostics"] == frozen["diagnostics"]
    rows = read(W3 / "vle_metrics.csv")
    for sid, blend, arm, _ in NONPZ:
        scores = pressure_cohorts(systems[sid])
        expected = [r for r in rows if (r["blend"], r["arm"]) == (blend, arm)]
        assert len(scores) == len(expected)
        for row in expected:
            key = f"{row['source']} T{row['table']}, {row['composition']}, {row['subset']} ({row['role']})"
            n, available = int(row["total"]), int(row["available"])
            assert score_tuple(scores[key]) == (n, available, n-available, float(row["aard_pct"]),
                                                float(row["bias_pct"]), float(row["rmse_log10_P"]))
    mea_amp = systems["mea-amp-zero-fit"]
    assert mea_amp["pressure_cohort"] == "Choi 2020 T3, 15/15 wt%, all rows (prediction)"
    assert "Choi 2020 T3, 21/9 wt%, omit 0.025 kPa (prediction)" in mea_amp["cohorts"]
    amp_duty = mea_amp["cohorts"]["Duty endpoint TPD"]
    assert (amp_duty["tpd_descents"], amp_duty["tpd_available"], amp_duty["tpd_total"]) == (0, 13, 13)


def test_pz_pressure_metrics(systems):
    pz = read(W5 / "packet_pz_round4.json")
    scores = pressure_cohorts(systems["pz-round4"])
    assert len(scores) == 9
    for campaign, values in pz["pressure"]["round4"]["campaigns"].items():
        for quantity, record in values.items():
            (score,) = [v for k, v in scores.items() if k.startswith(f"{campaign} {quantity} (")]
            assert score_tuple(score) == (record["rows"], record["scored"], record["unavailable"],
                                          record["aard_pct"], record["bias_pct"], record["rmse_log10"])
    calibration = scores["Hilliard D.5 P_CO2 (calibration)"]
    replay = read(schema.ROOT / "analyses/pz/results/reported/stage1-replay.json.gz")
    metrics = schema.pressure_metrics([r for r in replay["rows"] if r["group"] == "Hilliard"],
                                      "observed", "value", bool)
    assert calibration["aard_pct"] == pz["round4"]["Hilliard_D5_CO2_AARD_percent"]
    for key in set(schema.PRESSURE_FIELDS) - {"aard_pct"}:
        assert calibration[key] == metrics[key]


def test_cesar1_pressure_metrics(systems):
    upstream = read(W6 / "packet_cesar1_round4.json")["arms"]
    for sid, arm in CESAR1.items():
        scores = {score["aard_pct"]: score for score in pressure_cohorts(systems[sid]).values()}
        assert len(scores) == 7
        rows = read(W6 / f"{arm}_properties.csv")
        for key, record in upstream[arm]["properties"].items():
            if "heat" in key:
                continue
            score = scores[record["AARD_percent"]]
            assert (score["n_total"], score["n_available"]) == (record["requested"], record["available"])
            group = [row for row in rows if row["metric"] == key and row["in_comparison"] == "True"]
            expected = schema.pressure_metrics(group, "observed", "predicted", lambda r: r["status"] == "available")
            assert score["signed_bias_pct"] == expected["signed_bias_pct"]
            assert score["log10_rmse"] == expected["log10_rmse"]


def test_mdeapz_pressure_metrics(systems):
    upstream = read(W7 / "packet_mdeapz_round4.json")["vle_metrics"]
    rows = read(W7 / "pressure_predictions.csv")
    for sid, arm in MDEAPZ.items():
        scores = pressure_cohorts(systems[sid])
        assert len(scores) == len(upstream[arm])
        for key, record in upstream[arm].items():
            score = scores[f"{key} ({record['role']})"]
            assert (score["n_total"], score["n_available"]) == (record["rows"], record["scored"])
            assert (score["aard_pct"], score["signed_bias_pct"]) == (record["AARD_percent"], record["bias_percent"])
            campaign, _, stock = key.partition(" ")
            observed = [r for r in rows if r["arm"] == arm and r["campaign"] == campaign]
            if stock:
                observed = [r for r in observed if f"{float(r['source_mdea']):g}/{float(r['source_pz']):g}" == stock]
            expected = schema.pressure_metrics(observed, "observed_kPa", "predicted_kPa",
                                               lambda r: r["status"] == "available")
            assert score["log10_rmse"] == expected["log10_rmse"]


def test_pz_replay_and_byte_identical_assembly(tmp_path, systems):
    retained = read(HERE / "pz_round4_duty.json")
    with gzip.open(HERE / "pz_round4_duty_details.json.gz", "rt") as stream:
        detailed = json.load(stream)
    assert len(detailed["tpd"]) == len(retained["tpd"]) == 7
    census = systems["pz-round4"]["cohorts"]["Duty endpoint TPD"]
    assert (census["tpd_descents"], census["tpd_available"], census["tpd_total"]) == (0, 7, 7)
    assert all(r["completed"] and not (r["dense_descents"] or r["gas_descents"] or r["unresolved_trials"])
               for r in detailed["tpd"])
    checks = retained["solid_saturation"]
    assert [r["endpoint"] for r in checks] == ["rich", "lean", "lean", "lean"]
    assert all(r["P_Pa"] == 100000 and r["T_K"] == 313.15 and r["status"] == "available" for r in checks)
    for row in checks:
        assert set(row["SI_decades"]) == {"ice", "PZ·6H2O", "PZ·½H2O", "PZ"}
        assert max(row["SI_decades"].values()) == row["max_SI_decades"] < 0
        assert not row["saturated"]

    assembled = tmp_path / "assembled"
    assembled.mkdir()
    env = dict(os.environ, PYTHONPATH=".:src", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    subprocess.run(
        [sys.executable, str(HERE / "assemble_paper2.py"), "--output", str(assembled)],
        cwd=schema.ROOT, check=True, env=env,
    )
    assert len(list(assembled.iterdir())) == 14
    for output in assembled.iterdir():
        assert output.read_bytes() == (HERE / output.name).read_bytes(), output.name

    recomputed = tmp_path / "recomputed"
    recomputed.mkdir()
    subprocess.run(
        [sys.executable, str(HERE / "assemble_paper2.py"), "--recompute-pz-duty", "--output", str(recomputed)],
        cwd=schema.ROOT, check=True, env=env,
    )
    assert len(list(recomputed.iterdir())) == 14
    assert read(recomputed / "pz_round4_duty.json")["wheel_sha256"] == verify()
    assert retained["wheel_sha256"] == schema.WHEEL["sha256"]
    for output in recomputed.iterdir():
        if output.name not in ("pz_round4_duty.json", "pz_round4_duty.csv", "pz_round4_duty_details.json.gz"):
            assert output.read_bytes() == (HERE / output.name).read_bytes(), output.name

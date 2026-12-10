"""Assemble the reviewed Paper 2 systems from retained results on schema v1."""

import argparse
import csv
import gzip
import io
import json
import math
import subprocess
import sys
from hashlib import sha256
from importlib import import_module
from pathlib import Path

from analyses.amines import wheel
from analyses.pz import pz

HERE = Path(__file__).resolve().parent
PROTOTYPES = "analyses.amines.results.prototype"
W4 = HERE.parent / "packet-and-salting-out"
sys.path.insert(0, str(W4))
schema = import_module("packet_schema")
build = import_module("build_packet")
sys.path.pop(0)

W3 = HERE.parent / "nonpz-blends"
W5 = HERE.parent / "pz-round4-benchmark-sle"
W6 = HERE.parent / "cesar1-round4"
W7 = HERE.parent / "mdeapz-round4"
STAGE1 = schema.ROOT / "analyses/pz"
DUTY_T = build.DUTY_T
TERMS = ("Q_des_GJ_t", "Q_sens_GJ_t", "Q_vap_GJ_t", "Q_total_GJ_t")
EMPTY_PRESSURE = schema.pressure_metrics((), "", "", bool)
PRESSURE_LABELS = {
    "Hartono_CO2": "Hartono 2021 CO₂ partial (calibration)",
    "Hartono_CESAR_P": "Hartono 2021 total (calibration campaign)",
    "unloaded_P": "Hartono 2013 unloaded total (calibration)",
    "Bruder_CO2": "Brúder CO₂ partial (held out)",
    "Tong_P": "Tong total (held out)",
    "Li_CO2_supported": "Li CO₂ partial (held out, in-range cohort)",
    "Morlando_P_supported": "Morlando total (held out, in-range cohort)",
}


def compact(value):
    return (json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n").encode()


class Evidence:
    def __init__(self, *groups):
        manifest = HERE / "reviewed_inputs.json"
        raw = manifest.read_bytes()
        self.hashes = {build.rel(manifest): sha256(raw).hexdigest()}
        reviewed = json.loads(raw)
        for group in groups:
            self.add(reviewed[group]["files"])

    def add(self, hashes):
        for name, digest in hashes.items():
            schema.require(self.hashes.setdefault(name, digest) == digest, f"Conflicting receipts for {name}")
            schema.verified_bytes(schema.root_path(name), digest)

    def read(self, path):
        raw = schema.verified_bytes(path, self.hashes[build.rel(path)])
        return schema.decode_data(path, raw)

    def packet(self, path):
        packet = self.read(path)
        engine = packet.get("engine", packet)
        schema.require(
            engine.get("commit", engine.get("engine_commit")) == schema.WHEEL["commit"]
            and engine["wheel_sha256"] == schema.WHEEL["sha256"], f"Wheel mismatch in {path.name}",
        )
        hashes = dict(packet.get("input_sha256", {}))
        if "uv.lock" in hashes:
            # The non-PZ receipt names the producer's lock at the time of the calculation.
            archived_lock = f"build/engine-wheels/main-{schema.WHEEL['commit']}/uv.lock"
            self.add({archived_lock: hashes.pop("uv.lock")})
        self.add(hashes)
        return packet


def selected(rows, **match):
    return [r for r in rows if all(r[k] == v for k, v in match.items())]


def pressure_score(n, available, aard, bias, log_rmse):
    return dict(n_total=n, n_available=available, n_unavailable=n-available,
                aard_pct=aard, signed_bias_pct=bias, log10_rmse=log_rmse)


def tpd_score(requested, available, descents, minimum):
    depth = -minimum if descents else (0.0 if available else None)
    return dict(tpd_total=requested, tpd_available=available, tpd_descents=descents,
                tpd_max_depth_rt=depth)


def duty_totals(rows):
    by_temperature = {float(row["T_strip_K"]): row for row in rows}
    schema.require(len(rows) == len(by_temperature) == 3 and set(by_temperature) == set(DUTY_T),
                   "Expected one duty row at each #464 temperature")
    for row in by_temperature.values():
        schema.require(row["stripper_status"] == "available"
                       and float(row[TERMS[-1]]) == sum(float(row[k]) for k in (TERMS[0], TERMS[2], TERMS[1])),
                       f"Incomplete duty or component closure for {row['case']}")
    return tuple(float(by_temperature[t][TERMS[-1]]) for t in DUTY_T)


def row(system_id, system, model, provenance, params, scores, primary, tpd, tpd_cohort,
        duties, notes, duty_tpd):
    return dict(
        id=system_id, system=system, model=model, model_provenance=provenance, parameters=params,
        pressure_cohort=primary, tpd_cohort=tpd_cohort,
        metrics=schema.metrics(scores[primary], tpd, duty_totals(duties)),
        cohorts={name: schema.metrics(score) for name, score in scores.items() if name != primary}
        | {"Duty endpoint TPD": schema.metrics(EMPTY_PRESSURE, duty_tpd)},
        notes=notes,
    )


def nonpz():
    evidence = Evidence("nonpz")
    source = evidence.packet(W3 / "packet_nonpz_blends.json")
    evidence.add({build.rel(W3 / name): digest for name, digest in source["outputs"].items()})
    duty_rows = evidence.read(W3 / "stripper_duties.csv")
    tpd_grid_rows = list(csv.DictReader(io.StringIO(gzip.decompress(
        schema.verified_bytes(W3 / "tpd_grid.csv.gz", source["outputs"]["tpd_grid.csv.gz"])
    ).decode())))
    results = []
    for blend, arm, stock, density_role in (
        ("MEA+MDEA", "three_pair_fit", "15/35", "Shallow absorber-rich descent: conditional duty totals."),
        ("DEA+MDEA", "zero_fit", "15/35", "Zero-fit transfer from frozen single amines."),
        ("MEA+AMP", "zero_fit", "15/15", "Matched 15/15 wt% duty (0/13 TPD; 0/39 across three stocks); 21/9 omit-0.025 kPa kept as sensitivity."),
    ):
        (model,) = selected(source["models"], blend=blend, arm=arm)
        uncertainty = selected(source["conditional_standard_errors"], blend=blend, arm=arm)
        errors = uncertainty[0]["standard_errors"] if uncertainty else []
        params = [build.opt_parameter("–".join(pair), k, (-1.0, 1.0), se)
                  for pair, k, se in zip(model["pairs"], model["k"], errors, strict=True)]
        censuses = {r.get("cohort", "all"): tpd_score(r["total"], r["available"], r["descent_states"],
                                                     r["min_descent_over_RT"])
                    for r in selected(source["tpd_census"], blend=blend, arm=arm)}
        scores = {}
        for score in selected(source["vle_metrics"], blend=blend, arm=arm):
            label = f"{score['source']} T{score['table']}, {score['composition']}, {score['subset']} ({score['role']})"
            scores[label] = pressure_score(score["total"], score["available"], score["aard_pct"],
                                           score["bias_pct"], score["rmse_log10_P"])
        primary = (next(key for key in scores if f"{stock} wt%, all rows" in key)
                   if blend == "MEA+AMP" else next(iter(scores)))
        duty_tpd = censuses["duty"]
        if blend == "MEA+AMP":
            w1, w2 = stock.split("/")
            stock_duty = [r for r in tpd_grid_rows if r["blend"] == blend and r["arm"] == arm
                          and r["cohort"] == "duty" and r["wt1_pct"] == w1 and r["wt2_pct"] == w2]
            desc = [float(r["min_descent_over_RT"]) for r in stock_duty if int(r["n_descents"]) > 0]
            duty_tpd = tpd_score(len(stock_duty), sum(r["available"] == "True" for r in stock_duty),
                                 len(desc), min(desc) if desc else None)
        duties = selected(duty_rows, case=f"{blend} {arm} {stock} wt%")
        results.append(row(
            f"{blend.lower().replace('+', '-')}-{'three-pair' if params else 'zero-fit'}", blend,
            "Three-pair fit" if params else "Zero fit", f"W3 {arm}; {stock} wt%; frozen Paper 1 donors",
            params, scores, primary, censuses["all"], "Grid, experiment and duty parents in W3",
            duties, [density_role], duty_tpd,
        ))
    return evidence, results


def replay_pz_duty(output, source, solid, evidence):
    water = {float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
             for r in evidence.read(build.HIGH_T / "water_closure.csv")}
    pz_duty = import_module("analyses.paper2.unified-packet.pz_duty")
    result = pz_duty.evaluate(source, solid, water)
    details = "pz_round4_duty_details.json.gz"
    detail_bytes = gzip.compress(compact(dict(
        bubbles=result.pop("bubbles"), calorics=result.pop("calorics"), tpd=result["tpd"],
    )), mtime=0)
    (output / details).write_bytes(detail_bytes)
    result["details_sha256"] = sha256(detail_bytes).hexdigest()
    result["tpd"] = [{k: v for k, v in r.items() if k != "trials"} for r in result["tpd"]]
    duty_path = output / "pz_round4_duty.json"
    duty_path.write_bytes(compact(result))
    # Rebuilds to scratch retain the tracked canonical input paths and must
    # reproduce their bytes before signing a new packet.
    import_module(f"{PROTOTYPES}.epcsaft-high-t-caloric-reaction-unlock.study").write_csv(
        output / "pz_round4_duty.csv", result["duty"],
    )


def _verify_pz_duty_replay(recomputed, retained, *, tol=1e-9):
    """Verify freshly computed PZ EOS duties, solids, and TPD match retained values within tol."""
    schema.require(
        retained["wheel_sha256"] == schema.WHEEL["sha256"] and wheel.evaluates(retained["wheel_sha256"])
        and recomputed["wheel_sha256"] == wheel.verify(), "PZ duty replay wheel mismatch",
    )
    schema.require(recomputed["loading_basis"] == retained["loading_basis"], "PZ duty replay loading_basis mismatch")
    for key in ("mol_PZ_per_kg_water", "PZ_unloaded_mass_fraction"):
        schema.require(math.isclose(recomputed[key], retained[key], rel_tol=tol, abs_tol=tol), f"PZ replay {key} mismatch")

    schema.require(len(recomputed["duty"]) == len(retained["duty"]), "PZ duty row count mismatch")
    for got, exp in zip(recomputed["duty"], retained["duty"], strict=True):
        for k in ("case", "T_strip_K", "absorber_status", "lean_status", "stripper_status", "lean_original_reaction_extrapolation"):
            schema.require(got[k] == exp[k], f"PZ duty replay field {k} mismatch at {exp['T_strip_K']} K")
        for k in (*TERMS, "alpha_rich", "alpha_lean", "capacity_mol_per_kg_unloaded", "capacity_mol_per_mol"):
            schema.require(
                math.isclose(got[k], exp[k], rel_tol=tol, abs_tol=tol),
                f"PZ duty replay {k} mismatch at {exp['T_strip_K']} K: {got[k]} vs {exp[k]}",
            )

    schema.require(len(recomputed["solid_saturation"]) == len(retained["solid_saturation"]), "PZ solid check count mismatch")
    for got, exp in zip(recomputed["solid_saturation"], retained["solid_saturation"], strict=True):
        for k in ("endpoint", "T_strip_K", "T_K", "P_Pa", "limiting_solid", "saturated", "status"):
            schema.require(got[k] == exp[k], f"PZ solid replay field {k} mismatch")
        schema.require(set(got["SI_decades"]) == set(exp["SI_decades"]), "PZ solid species set mismatch")
        for solid_name, exp_si in exp["SI_decades"].items():
            got_si = got["SI_decades"][solid_name]
            schema.require(
                math.isclose(got_si, exp_si, rel_tol=tol, abs_tol=tol),
                f"PZ solid SI mismatch for {solid_name}: {got_si} vs {exp_si}",
            )

    schema.require(len(recomputed["tpd"]) == len(retained["tpd"]), "PZ TPD count mismatch")
    for got, exp in zip(recomputed["tpd"], retained["tpd"], strict=True):
        for k in ("endpoint", "T_K", "completed", "dense_descents", "gas_descents", "unresolved_trials"):
            schema.require(got[k] == exp[k], f"PZ TPD replay field {k} mismatch")
        if exp.get("min_tpd_over_RT") is not None or got.get("min_tpd_over_RT") is not None:
            schema.require(
                got.get("min_tpd_over_RT") is not None
                and exp.get("min_tpd_over_RT") is not None
                and math.isclose(got["min_tpd_over_RT"], exp["min_tpd_over_RT"], rel_tol=tol, abs_tol=tol),
                f"PZ TPD min_tpd_over_RT mismatch: {got.get('min_tpd_over_RT')} vs {exp.get('min_tpd_over_RT')}",
            )


def piperazine(output, recompute_pz_duty):
    evidence = Evidence("stage1", "pz")
    source = evidence.packet(W5 / "packet_pz_round4.json")
    round4 = source["round4"]
    solid = evidence.read(W5 / "round4_solid_laws.json")
    schema.require(solid == round4["solid_laws"], "PZ solid-law receipt differs from W5 packet")
    evidence.add({
        round4["liquid_endpoint"]["path"]: round4["liquid_endpoint"]["sha256"],
        build.rel(W5 / "round4_solid_laws.json"): round4["solid_laws_sha256"],
    })
    inputs = Evidence("mdeapz", "single", "nonpz")
    inputs.packet(W7 / "packet_mdeapz_round4.json")
    inputs.packet(W3 / "packet_nonpz_blends.json")
    locked = schema.read_signed_json(W4 / "single_amine_packet.json")
    inputs.add(locked["inputs"])
    # The W7 replay identifies the exact #464 water and PZ caloric sources.
    for path in (build.HIGH_T / "water_closure.csv", build.HIGH_T / "ideal-gas-cp.json",
                 build.HIGH_T / "study.py", build.PROTOTYPES / "amine-suite-stripper-blends/run.py",
                 build.PROTOTYPES / "low-hanging-checks/run.py", build.PROTOTYPES / "amp-stripper-extension/ideal-gas-cp.json",
                 STAGE1 / "pz.py", pz.DONOR, pz.DONOR.with_name("selection.json")):
        name = build.rel(path)
        evidence.add({name: inputs.hashes[name]})
    pz_sources = evidence.read(STAGE1 / "inputs/stage1-sources.json")
    evidence.add({build.rel(STAGE1 / "inputs" / name): digest
                  for name, digest in pz_sources["input_sha256"].items()})
    for name in ("pz_round4_duty.json", "pz_round4_duty.csv", "pz_round4_duty_details.json.gz"):
        path = HERE / name
        digest = evidence.hashes[build.rel(path)]
        retained_bytes = schema.verified_bytes(path, digest)
        if not recompute_pz_duty and output != HERE:
            (output / name).write_bytes(retained_bytes)
    result = evidence.read(HERE / "pz_round4_duty.json")
    details_path = HERE / "pz_round4_duty_details.json.gz"
    schema.require(result["details_sha256"] == evidence.hashes[build.rel(details_path)], "PZ duty detail hash mismatch")
    if recompute_pz_duty:
        replay_pz_duty(output, source, solid, evidence)
        recomputed = json.loads((output / "pz_round4_duty.json").read_text(encoding="utf-8"))
        recomputed_details_sha = sha256((output / "pz_round4_duty_details.json.gz").read_bytes()).hexdigest()
        schema.require(recomputed["details_sha256"] == recomputed_details_sha, "Recomputed PZ detail hash mismatch")
        _verify_pz_duty_replay(recomputed, result)
    duty_tpd = build.duty_census(evidence.read(details_path)["tpd"])
    scores = {}
    for campaign, quantities in source["pressure"]["round4"]["campaigns"].items():
        for quantity, score in quantities.items():
            role = "held out"
            if campaign == "Kamps 2003":
                role = "stability-stock exposure"
            elif campaign == "Hilliard D.2":
                role = "partly shared calibration campaign"
            scores[f"{campaign} {quantity} ({role})"] = pressure_score(
                score["rows"], score["scored"], score["aard_pct"], score["bias_pct"], score["rmse_log10"],
            )
    replay = evidence.read(STAGE1 / "results/reported/stage1-replay.json.gz")
    schema.require(replay["endpoint_fingerprint"] == round4["endpoint_fingerprint"], "PZ calibration fingerprint mismatch")
    calibration = schema.pressure_metrics(selected(replay["rows"], group="Hilliard"), "observed", "value", bool)
    calibration["aard_pct"] = round4["Hilliard_D5_CO2_AARD_percent"]
    scores["Hilliard D.5 P_CO2 (calibration)"] = calibration
    census = round4["tpd_census"]
    tpd = tpd_score(census["states"], census["states"]-census["unsearched"],
                    census["counts"]["descent"], census["deepest_tpd"])
    params = [build.opt_parameter(q["identity"], q["value"], q["bounds"], q["conditional_SE"], q["unit"])
              for q in round4["coordinates"]]
    return evidence, [row(
        "pz-round4", "PZ", "11-coordinate Stage 1 Round 4",
        f"W1 endpoint {round4['endpoint_fingerprint']}; W5 four-solid laws", params,
        scores, "Ermatchkov 2006 P_CO2 (held out)", tpd, "W1 compressed-liquid and experimental census",
        result["duty"], [
            "Two inherited Kamps-stock stability cuts; zero Kamps pressure residuals.",
            "Three of five descents are liquid at 313.15 K, 5.07 m PZ and 1.60–1.64 mol CO₂/mol PZ.",
            "Duty stock is 5 mol PZ/kg water. Four-solid 100 kPa check at 313.15 K is in the duty ledger.",
        ], duty_tpd,
    )]


def cesar1():
    evidence = Evidence("cesar1")
    source = evidence.packet(W6 / "packet_cesar1_round4.json")
    evidence.add({
        source["foundation"]["pz"]["path"]: source["foundation"]["pz"]["sha256"],
        build.rel(build.RESULTS / "move/amp/reported/fit/A.json.gz"): source["foundation"]["amp_fit_sha256"],
    })
    results = []
    for arm in ("C4-heat", "C5-dicarb"):
        model = source["arms"][arm]
        fitted = model["fit"]
        se = model["conditional_uncertainty"]["conditional_se"]
        params = [build.opt_parameter(key, value, (lo, hi), se.get(key),
                                      "kelvin" if key.endswith(":s") else "dimensionless")
                  for key, value, lo, hi in zip(fitted["keys"], fitted["x"], fitted["lower"], fitted["upper"], strict=True)]
        props = evidence.read(W6 / model["ledgers"]["properties"])
        scores = {}
        for key, label in PRESSURE_LABELS.items():
            score = schema.pressure_metrics(selected(props, metric=key, in_comparison="True"),
                                            "observed", "predicted", lambda r: r["status"] == "available")
            score["aard_pct"] = model["properties"][key]["AARD_percent"]
            scores[label] = score
        census = list(model["TPD"].values())
        tpd = tpd_score(sum(r["requested"] for r in census), sum(r["available"] for r in census),
                        sum(r["descent_parents"] for r in census),
                        min((r["deepest_descent_RT"] for r in census if r["descent_parents"]), default=None))
        duty = model["TPD"]["duty"]
        results.append(row(
            f"cesar1-round4-{arm.lower()}", "CESAR1", arm, "W6; AMP Fit A and PZ Round 4; 26.6/12.8 wt%",
            params, scores, PRESSURE_LABELS["Hartono_CO2"], tpd, "W6 grid, experiment and duty parents",
            evidence.read(W6 / model["ledgers"]["duty"]),
            ["Promoted joint heat arm." if arm == "C4-heat" else "Comparison arm with an extra dicarbamate cross pair.",
             "Ten experimental trial parents unavailable at 160 °C; no descents in available parents."],
            tpd_score(duty["requested"], duty["available"], duty["descent_parents"], duty["deepest_descent_RT"]),
        ))
    return evidence, results


def mdeapz():
    evidence = Evidence("mdeapz")
    source = evidence.packet(W7 / "packet_mdeapz_round4.json")
    predictions = evidence.read(W7 / "pressure_predictions.csv")
    duties = evidence.read(W7 / "stripper_duty.csv")
    protocol = evidence.read(W7 / "stripper_protocol_tpd.json.gz")
    results = []
    for arm in ("M0", "M2"):
        model = source["models"][arm]
        params = [] if arm == "M0" else [
            build.opt_parameter(k, v, (lo, hi), model["exact"]["standard_errors"].get(k), "dimensionless")
            for k, v, lo, hi in zip(model["keys"], model["x"], model["lower"], model["upper"], strict=True)
        ]
        scores = {}
        for key, upstream in source["vle_metrics"][arm].items():
            campaign, _, stock = key.partition(" ")
            group = selected(predictions, arm=arm, campaign=campaign)
            if stock:
                mdea, pz = map(float, stock.split("/"))
                group = [r for r in group if (float(r["source_mdea"]), float(r["source_pz"])) == (mdea, pz)]
            pressure = schema.pressure_metrics(group, "observed_kPa", "predicted_kPa", lambda r: r["status"] == "available")
            pressure.update(aard_pct=upstream["AARD_percent"], signed_bias_pct=upstream["bias_percent"])
            scores[f"{key} ({upstream['role']})"] = pressure
        census = source["tpd_census"][arm]["all"]
        tpd = tpd_score(census["requested"], census["available"], census["descent_states"],
                        census["min_descent_over_RT"])
        results.append(row(
            f"mdea-pz-round4-{arm.lower()}", "MDEA+PZ", arm, "W7; MDEA Fit A and PZ Round 4; 45/5 wt%",
            params, scores, f"Derks ({source['vle_metrics'][arm]['Derks']['role']})", tpd,
            "W7 grid, experiments, duty/caloric pressures and fixed-pressure cold reference",
            selected(duties, case=arm),
            ["Promoted zero-fit prediction." if arm == "M0" else "Fitted comparison. Derks is strictly held out."],
            build.duty_census(selected(protocol, case=arm)),
        ))
    return evidence, results


def assemble(output, *, recompute_pz_duty=False):
    schema.require(not recompute_pz_duty or output != HERE, "PZ duty replay requires a scratch output directory")
    output.mkdir(parents=True, exist_ok=True)
    additions = {
        "nonpz": nonpz(), "pz": piperazine(output, recompute_pz_duty), "cesar1": cesar1(), "mdeapz": mdeapz(),
    }
    target = output / "paper2_packet.json"
    command = [sys.executable, str(W4 / "build_packet.py"), "--output", str(target)]
    for name, (evidence, systems) in additions.items():
        path = output / f"subpacket_{name}.json"
        schema.write_packet(path, dict(schema_version=schema.SCHEMA_VERSION, wheel=schema.WHEEL,
                                       inputs=evidence.hashes, systems=systems))
        command.extend(("--add-packet", str(path)))
    subprocess.run(command, cwd=schema.ROOT, check=True, capture_output=False)
    packet = schema.read_signed_json(target)
    schema.validate_packet(packet, files=True)
    frozen = schema.read_signed_json(W4 / "single_amine_packet.json")
    actual = {row["id"]: row for row in packet["systems"]}
    schema.require(all(actual[row["id"]] == row for row in frozen["systems"])
                   and packet["diagnostics"] == frozen["diagnostics"], "Frozen Wave 1 rows changed")
    raw = target.read_bytes()
    if len(raw) > 102400 or raw.count(b"\n") > 3000:
        raw = compact(packet)
        schema.require(len(raw) <= 102400, "Compact unified packet exceeds the 100 KiB contract")
        target.write_bytes(raw)
        schema.with_receipt(target).write_text(sha256(raw).hexdigest() + "\n")
    schema.validate_packet(schema.read_signed_json(target), files=True)
    print(f"{len(actual)} systems ({len(actual)-2} promoted); {len(raw)} bytes; SHA-256 {sha256(raw).hexdigest()}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=HERE, help="Output directory (scratch replay after canonical assembly)")
    cli.add_argument("--recompute-pz-duty", action="store_true",
                     help="Recompute the PZ duty with the Engine in scratch and verify its retained hashes")
    args = cli.parse_args()
    assemble(args.output.resolve(), recompute_pz_duty=args.recompute_pz_duty)


if __name__ == "__main__":
    main()

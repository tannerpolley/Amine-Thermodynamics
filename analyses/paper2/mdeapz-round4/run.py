"""Replay MDEA + PZ round-4 pressure, stability, caloric and solid results."""

import argparse
import csv
import gzip
import io
import json
import math
import runpy
import sys
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from itertools import product

import numpy as np

import calibration as cal
import solids

HERE, PRIOR, HOT, SUITE = cal.HERE, cal.PRIOR, cal.HOT, cal.SUITE
TEMPERATURES = tuple(np.linspace(313.15, 403.15, 8))
LOADINGS = tuple(i / 100 for i in range(5, 81, 5))
FACTORS = (1.05, 3.0)
FIT_ARMS = ("M1", "M2", "M2-reduced")
ARMS = ("M0", *FIT_ARMS)
ENVELOPE_ARMS = ("M0", "M2")
UNRESOLVED = {"unresolved", "indeterminate", "negative_plane_without_positive_donor"}
DUTY_TERMS = ("Q_des_GJ_t", "Q_sens_GJ_t", "Q_vap_GJ_t", "Q_total_GJ_t")
FRACTIONS = solids.STOCKS["45/5"]
HEX_SI = f"SI_{solids.FOSBOL.HEX}_decades"
PACKET = "packet_mdeapz_round4.json"
cal.bind_protocol()

# Reuse the native finite two-support TPD procedure used in Paper 2 non-PZ.
# Its predecessor uses a sibling import named study.
sys.path.insert(0, str(cal.PROTOTYPE_ROOT / "epcsaft-salting-out-co2-ion"))
TRANSFER = runpy.run_path(str(cal.PROTOTYPE_ROOT / "epcsaft-salting-out-co2-ion/transfer.py"))
sys.path.pop(0)

# Reuse the established AARD/bias and cohort-role implementations.
sys.modules["study"] = PRIOR
SCORES = runpy.run_path(str(cal.OLD / "replay.py"))
del sys.modules["study"]


def finite(value):
    if isinstance(value, dict):
        return {key: finite(entry) for key, entry in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite(entry) for entry in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def table(name, rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, dict.fromkeys(k for row in rows for k in row), lineterminator="\n")
    writer.writeheader()
    writer.writerows({
        k: json.dumps(v, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        if isinstance(v, (list, dict)) else v
        for k, v in row.items()
    } for row in rows)
    data = stream.getvalue().encode()
    (HERE / name).write_bytes(gzip.compress(data, mtime=0) if name.endswith(".gz") else data)


@cache
def model(arm, *, hot=False):
    changes = {}
    if arm in FIT_ARMS:
        fit = PRIOR.load(f"{arm}.json")
        changes = dict(zip(fit["keys"], fit["x"], strict=True))
    candidate = PRIOR.model(changes)
    return HOT.widen_model(candidate) if hot else candidate


def tpd(candidate, solved, factor, **identity):
    row, problem, solution = solved
    with warnings.catch_warnings(record=True) as caught:
        if row["status"] != "available":
            report = dict(completed=False, status="BubbleUnavailable", message=row["message"])
        else:
            try:
                report = TRANSFER["finite_screen"](
                    candidate["model"], candidate["params"], problem, solution, factor,
                )
            except (RuntimeError, ValueError) as exc:
                report = dict(completed=False, status=type(exc).__name__, message=str(exc))
    trials = report.pop("trials", [])
    for trial in trials:
        trial["x"] = dict(zip(candidate["params"].component_ids, trial["x"], strict=True))
    return finite(dict(
        identity, T_K=row["T_K"], pressure_factor=factor, bubble_status=row["status"],
        bubble_P_kPa=row.get("P_total_kPa"), bubble_p_CO2_kPa=row.get("p_CO2_kPa"),
        bubble_residual=row.get("max_row_residual"), bubble_message=row["message"],
        bubble_warnings=row["warnings"],
        original_reaction_extrapolation="|".join(
            k for k, (lo, hi) in candidate["original_domains"].items() if not lo <= row["T_K"] <= hi
        ),
        warnings=SUITE["warning_text"](caught), trials=trials, **report,
    ))


def stock_bubble(candidate, t, alpha, start=None):
    stock, n = SUITE["feed_wt"](candidate, FRACTIONS)
    return SUITE["solve"](candidate, t, dict(stock, **{PRIOR.CO2: alpha * n}),
                          1e4 if t < 360 else 2e5, start)


def grid_slice(arm, t):
    candidate = model(arm, hot=True)
    rows, start = [], None
    for alpha in LOADINGS:
        solved = stock_bubble(candidate, t, alpha, start)
        if solved[0]["status"] == "available":
            start = solved[2]
        rows.extend(tpd(candidate, solved, f, arm=arm, cohort="grid", alpha=alpha,
                        state=f"grid/{t:.12g}/{alpha:.2f}/{f}") for f in FACTORS)
    return rows


def campaign(arm, name, *, stability):
    candidate = model(arm, hot=stability)
    out, screens = [], []
    for row in PRIOR.cohort(name):
        solve = SUITE["solve"](candidate, row["T_K"], row["feed"],
                               2e5 if row["basis"] == "total" else 1e4)
        native = solve[0]
        metric = "P_total_kPa" if row["basis"] == "total" else "p_CO2_kPa"
        out.append(dict(
            row, **{k: v for k, v in native.items() if k != "T_K"}, arm=arm,
            predicted_kPa=native.get(metric),
            role=("unreported prediction" if row["observed_kPa"] is None
                  else SCORES["role"](arm, name)),
        ))
        if stability:
            screens.extend(tpd(candidate, solve, f, arm=arm, cohort=name, alpha=row["alpha"],
                               state=f"{name}/{row['csv_line']}/{f}",
                               source=row["source"], table=row["table"], source_row=row["source_row"],
                               pressure_reported=row["observed_kPa"] is not None)
                           for f in FACTORS)
    return out, screens


@cache
def source_reaction_domains():
    sources = json.loads((HOT.HERE / "reaction_sources.json").read_text())
    return {
        **sources["inorganic"],
        **{"mdea-" + k: v for k, v in sources["mdea"].items()},
        **{"pz-" + k: v for k, v in sources["pz"].items()},
    }


def duty(arm, *, stability):
    candidate = model(arm, hot=True)
    water = {
        float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
        for r in PRIOR.read(HOT.HERE / "water_closure.csv")
    }
    protocol_tpd = HOT.SUITE["TPD"]
    protocol_tpd.clear()
    cases, bubbles, calorics = HOT.screen(candidate, FRACTIONS, arm, water)
    assert len(protocol_tpd) == 7
    domains = source_reaction_domains()
    assert domains.keys() == candidate["domains"].keys()
    for row in (*cases, *bubbles, *calorics):
        t = row["T_K"] if "T_K" in row else row["T_strip_K"]
        row["outside_source_characterization"] = "|".join(
            k for k, (lo, hi) in domains.items() if not lo <= t <= hi
        )
    by_state = {(r["T_K"], r["alpha"]): r for r in bubbles}
    screens = []

    if stability:
        def check(t, alpha, label, group, factors=FACTORS, pressure=None):
            if alpha is None:
                return [dict(arm=arm, cohort=group, state=f"{group}/{label}/{t}/{f}", endpoint=label,
                             T_K=t, alpha=None, pressure_factor=f, status="NoPressureRoot",
                             completed=False, trials=[]) for f in factors]
            solved = stock_bubble(candidate, t, alpha)
            reference = by_state[(t, alpha)]
            if reference["status"] == "available":
                assert abs(solved[0]["P_total_kPa"] - reference["P_total_kPa"]) < 1e-9
            if pressure is not None:
                factors = (pressure / solved[0]["P_total_kPa"],) if "P_total_kPa" in solved[0] else (None,)
            return [tpd(candidate, solved, f, arm=arm, cohort=group, alpha=alpha, endpoint=label,
                        state=f"{group}/{label}/{t}/{f}") for f in factors]

        for row in protocol_tpd:
            t, alpha, label = row["T_K"], row.get("alpha"), row["endpoint"]
            screens.extend(check(t, alpha, label, "duty"))
        # The lean reboiler liquid and midpoint have additional caloric
        # pressures. Rich-top calorics share the native #464 pressure.
        for row in calorics:
            if row["endpoint"] not in {"lean", "midpoint"}:
                continue
            label = f'{row["endpoint"]} caloric at {row["T_strip_K"]} K strip'
            screens.extend(check(row["T_K"], row["alpha"], label, "duty_caloric",
                                 pressure=row["P_kPa"]))
        cold = stock_bubble(candidate, 313.15, 0.50)
        pressure = cold[0].get("P_total_kPa")
        screens.append(tpd(candidate, cold, 100 / pressure if pressure else None,
                           arm=arm, cohort="cold_reference", alpha=0.50,
                           state="cold_reference/313.15/0.50/100kPa"))
    return cases, bubbles, calorics, list(protocol_tpd), screens


def execute(job):
    label, *args = job
    if label == "grid":
        return label, grid_slice(*args)
    if label == "campaign":
        return label, campaign(*args, stability=args[0] in ENVELOPE_ARMS)
    if label == "duty":
        return label, duty(*args, stability=True)
    arm, stock, coefficients = args
    return label, solids.sweep(model(arm), arm, stock, coefficients)


def tpd_tables(rows):
    parents, descents = [], []
    for row in rows:
        trials = row["trials"]
        resolved = [r for r in trials if r["resolved_descent"]]
        dense = [r for r in resolved if (r["packing"] or 0) >= 0.1]
        unresolved = sum(r["evidence"] in UNRESOLVED for r in trials)
        quantities = [v for r in trials if (v := r["quantities"].get("tpd_over_rt")) is not None]
        parent = {k: v for k, v in row.items() if k != "trials"}
        parent.update(
            available=row["completed"] and not unresolved, n_trials=len(trials),
            n_descents=len(resolved), dense_descents=len(dense), gas_descents=len(resolved) - len(dense),
            n_unresolved=unresolved, min_tpd_over_RT=min(quantities, default=None),
            min_descent_over_RT=min((r["quantities"]["tpd_over_rt"] for r in resolved), default=None),
            min_dense_over_RT=min((r["quantities"]["tpd_over_rt"] for r in dense), default=None),
        )
        parents.append(parent)
        descents.extend(dict(parent, trial_kind=r["kind"], depth_over_RT=r["quantities"]["tpd_over_rt"],
                             packing=r["packing"], competing_composition=r["x"])
                        for r in resolved)
    return parents, descents


def tally(rows):
    def minimum(key):
        return min((r[key] for r in rows if r[key] is not None), default=None)

    return dict(requested=len(rows), available=sum(r["available"] for r in rows),
                parents_completed=sum(r["completed"] for r in rows),
                descent_states=sum(r["n_descents"] > 0 for r in rows),
                dense_descent_states=sum(r["dense_descents"] > 0 for r in rows),
                gas_descent_states=sum(r["gas_descents"] > 0 for r in rows),
                unresolved_trials=sum(r["n_unresolved"] for r in rows),
                min_descent_over_RT=minimum("min_descent_over_RT"),
                min_dense_over_RT=minimum("min_dense_over_RT"),
                unavailable_reasons=dict(Counter(r["status"] for r in rows if not r["available"])))


def metrics(predictions):
    scores = {}
    for arm in ARMS:
        selected = among(predictions, "arm", arm)
        scores[arm] = {}
        for source in PRIOR.DATA:
            group = among(selected, "campaign", source)
            scores[arm][source] = dict(SCORES["score"](group), role=SCORES["role"](arm, source))
        for mdea, pz, n, _ in SCORES["DERKS_GROUPS"]:
            rows = [r for r in selected if r["campaign"] == "Derks"
                    and (r["source_mdea"], r["source_pz"]) == (mdea, pz)]
            score = SCORES["score"](rows)
            assert score["measured"] == n and all(r["role"] != "fit" for r in rows)
            scores[arm][f"Derks {mdea:g}/{pz:g}"] = dict(score, role=SCORES["role"](arm, "Derks"))
    return scores


def among(rows, key, value):
    return [r for r in rows if r[key] == value]


def sle_summary(grid, boundaries):
    summary = []
    for arm, stock in product(ENVELOPE_ARMS, solids.STOCKS):
        rows = [r for r in among(grid, "arm", arm) if r["stock"] == stock]
        assert len(rows) == len(solids.TEMPERATURES) * len(solids.LOADINGS)
        for label, loaded in (("unloaded", False), ("loaded", True)):
            subset = [r for r in rows if bool(r["alpha"]) == loaded]
            available = among(subset, "status", "available")
            sides = [r for r in among(boundaries, "arm", arm)
                     if r["stock"] == stock and bool(r["alpha"]) == loaded]
            closest = max(available, key=lambda r: r[HEX_SI], default=None)
            last = [dict(solid=r["solid"], alpha=r["alpha"], T_K=c["T_K"])
                    for r in sides for c in r.get("crossings", []) if "T_K" in c]
            room = [r[HEX_SI] for r in available if r["T_K"] == 293.15]
            summary.append(dict(
                arm=arm, stock=stock, loading=label, requested=len(subset), available=len(available),
                hex_supersaturated=sum(r[HEX_SI] > 0 for r in available),
                any_solid_supersaturated=sum(r["max_SI_decades"] > 0 for r in available),
                max_hex_SI_decades=closest[HEX_SI] if closest else None,
                max_hex_T_K=closest["T_K"] if closest else None,
                max_hex_alpha=closest["alpha"] if closest else None,
                max_hex_SI_at_293_15K=max(room, default=None),
                highest_crossing=max(last, key=lambda r: r["T_K"], default=None),
                max_residual=max((r["max_row_residual"] for r in available), default=None),
            ))
    return summary


def source_hashes():
    files = [
        cal.ROUND4, cal.pz.DONOR, cal.OLD / "study.py", cal.OLD / "replay.py",
        cal.OLD / "summary.json", cal.OLD / "stripper_duty.csv",
        cal.OLD / "stability.csv", cal.OLD / "M2.json",
        PRIOR.PREVIOUS / "run.py", HOT.HERE / "study.py", HOT.HERE / "water_closure.csv",
        HOT.HERE / "reaction_sources.json", HOT.HERE / "ideal-gas-cp.json",
        cal.PROTOTYPE_ROOT / "low-hanging-checks/run.py", cal.ROOT / "analyses/pz/pz.py",
        solids.FOSBOL.HERE / "run.py", solids.FOSBOL.HERE / "fosbol_2011_sle.csv",
        cal.PROTOTYPE_ROOT / "epcsaft-salting-out-co2-ion/transfer.py",
        *(PRIOR.PREVIOUS / file for file in PRIOR.DATA.values()),
    ]
    return {str(p.relative_to(cal.ROOT)): sha256(p.read_bytes()).hexdigest() for p in files}


def build_packet(predictions, parents, duties, solid_laws, solid_fit, solid_grid, boundaries):
    old = json.loads((cal.OLD / "summary.json").read_text())
    old_rows = PRIOR.read(cal.OLD / "stability.csv")
    old_m2 = [r for r in old_rows if r["arm"] == "M2" and r["T_K"] == "313.15" and r["alpha"] == "0.5"]
    assert len(old_m2) == 1
    complete = {}
    for arm in ENVELOPE_ARMS:
        series = among(parents, "arm", arm)
        complete[arm] = dict(all=tally(series))
        for name in ("grid", *PRIOR.DATA, "duty", "duty_caloric", "cold_reference"):
            complete[arm][name] = tally(among(series, "cohort", name))
        assert complete[arm]["grid"]["requested"] == 256
        assert [complete[arm][k]["requested"] for k in PRIOR.DATA] == [20, 26, 200]
        assert complete[arm]["duty"]["requested"] == 14
        complete[arm]["grid_by_temperature_and_factor"] = [
            dict(T_K=t, factor=f, **tally([r for r in series if r["cohort"] == "grid"
                                         and r["T_K"] == t and r["pressure_factor"] == f]))
            for t, f in product(TEMPERATURES, FACTORS)
        ]
    fit = {}
    for arm in FIT_ARMS:
        record = PRIOR.load(f"{arm}.json")
        fit[arm] = {k: record[k] for k in ("keys", "x", "lower", "upper", "active", "cost", "fitted_data", "exact", "index")}
        fit[arm]["starts"] = [{k: v for k, v in PRIOR.load(f"{arm}_start{i}.json").items()
                               if k not in {"replay_rows", "keys", "lower", "upper", "arm"}}
                              for i in range(2)]
    old_duties = [{k: r[k] for k in ("case", "T_strip_K", *DUTY_TERMS)}
                  for r in old["stripper_duty"] if r["case"] in ENVELOPE_ARMS]
    return dict(
        schema_version=1, blend="MDEA+PZ", engine_commit=PRIOR.wheel.engine_commit(),
        wheel_sha256=PRIOR.wheel.verify(), input_sha256=source_hashes(),
        stage1_pz=dict(endpoint=str(cal.ROUND4.relative_to(cal.ROOT)), coordinates=11,
                       foundation_commit="41756d4fe20c070725034fa042c28ea8e1c1c32e",
                       Kamps_stock_stability_cuts_in_ancestry=2, Kamps_pressure_residuals_in_objective=0,
                       HPZCOO_vapor=False, tied_Born_diameters=True),
        models={"M0": {"cross_pairs": {}}, **fit},
        qr_directions=PRIOR.load("directions.json"), vle_metrics=metrics(predictions),
        cohort_sizes={k: dict(requested=n, measured=m) for k, n, m in (
            ("Kamps", 10, 10), ("Bishnoi", 13, 13), ("Derks", 100, 84))},
        grid=dict(T_K=TEMPERATURES, alpha=LOADINGS, pressure_factors=FACTORS, stock_wt_pct=[45, 5]),
        tpd_census=complete,
        cold_reference=[r for r in parents if r["cohort"] == "cold_reference"
                        or (r["cohort"] == "grid" and r["T_K"] == 313.15 and r["alpha"] == 0.50)],
        solids=dict(P_kPa=100, alpha=solids.LOADINGS, T_K=solids.TEMPERATURES,
                    ln_K_a_b_c=solid_laws, fit=solids.fit_summary(solid_fit),
                    margins=sle_summary(solid_grid, boundaries)),
        stripper_duties=duties,
        a12_issue_466=dict(vle_metrics={a: old["scores"][a] for a in ENVELOPE_ARMS},
                           tpd=old["tpd"], cold_M2=old_m2[0], stripper_duties=old_duties),
        published_benchmarks=dict(
            Kamps_Pitzer_transfer_percent_approx=35,
            Derks_eEOS_Kamps_fitted_AAD_percent=6.5,
            Derks_eEOS_group_AAD_percent=[r[-1] for r in SCORES["DERKS_GROUPS"]],
            Derks_eEOS_roles="Derks et al. (2010) Table 16 reports predictions on 3 blend compositions",
        ),
    )


def run():
    if PRIOR.wheel.verify() != cal.pz.WHEEL:
        raise ValueError("MDEA + PZ regeneration requires the historical producer wheel")
    laws, solid_fit = solids.laws()
    table("solid_fit.csv", solid_fit)
    print("Round-4 Fosbøl solid laws refitted", flush=True)
    grids = [("grid", a, t) for t, a in product(TEMPERATURES, ENVELOPE_ARMS)]
    campaigns = [("campaign", a, c) for c, a in product(PRIOR.DATA, ARMS)]
    duty_jobs = [("duty", a) for a in ENVELOPE_ARMS]
    solid_jobs = [("solids", a, stock, laws) for a, stock in product(ENVELOPE_ARMS, solids.STOCKS)]
    predictions, parents, solid_grid, boundaries = [], [], [], []
    duties, duty_bubbles, calorics, protocol_tpd = [], [], [], []
    with ProcessPoolExecutor(PRIOR.WORKERS) as pool:
        for label, result in pool.map(execute, duty_jobs + solid_jobs + grids + campaigns):
            if label == "grid":
                parents.extend(result)
            elif label == "campaign":
                predictions.extend(result[0])
                parents.extend(result[1])
            elif label == "duty":
                for block, rows in zip((duties, duty_bubbles, calorics, protocol_tpd, parents), result, strict=True):
                    block.extend(rows)
            else:
                solid_grid.extend(result[0])
                boundaries.extend(result[1])
            if label != "grid":
                print(f"{label}: {len(result[0])} rows retained", flush=True)
    assert len({(r["arm"], r["state"]) for r in parents}) == len(parents)
    for a in ENVELOPE_ARMS:
        PRIOR.dump(f"tpd_{a}.json.gz", among(parents, "arm", a))
    parent_rows, descents = tpd_tables(parents)
    table("tpd_parents.csv.gz", parent_rows)
    table("tpd_descents.csv", descents)
    table("sle_grid.csv.gz", solid_grid)
    table("sle_boundaries.csv", boundaries)
    table("pressure_predictions.csv", predictions)
    table("stripper_duty.csv", duties)
    table("stripper_bubbles.csv", duty_bubbles)
    table("stripper_calorics.csv", calorics)
    PRIOR.dump("stripper_protocol_tpd.json.gz", protocol_tpd)
    write_packet(assemble_packet())


def read_table(name, *, floats=(), objects=()):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(HERE / name, "rt", newline="") as stream:
        rows = list(csv.DictReader(stream))
    parsers = {**dict.fromkeys(floats, float), **dict.fromkeys(objects, json.loads)}
    for row in rows:
        for key, parse in parsers.items():
            row[key] = parse(row[key]) if row[key] else None
    return rows


def export_packet(*, retained_producer=False):
    current = PRIOR.wheel.verify()
    retained = json.loads((HERE / PACKET).read_text())
    producer = retained["wheel_sha256"]
    if retained_producer:
        if producer != cal.pz.WHEEL or not PRIOR.wheel.evaluates(producer):
            raise ValueError("The locked wheel is not qualified for the retained MDEA + PZ producer")
        packet = dict(retained, input_sha256=source_hashes())
    else:
        if current != producer or current != cal.pz.WHEEL:
            raise ValueError("Historical MDEA + PZ packet requires its producer wheel or --retained-producer")
        packet = assemble_packet()
    write_packet(packet)


def write_packet(packet):
    data = (json.dumps(packet, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if len(data) > 100 * 1024:
        raise ValueError("MDEA + PZ packet exceeds 100 KiB")
    (HERE / PACKET).write_bytes(data)


def assemble_packet():
    predictions = read_table(
        "pressure_predictions.csv",
        floats=("observed_kPa", "predicted_kPa", "max_row_residual", "source_mdea", "source_pz"),
    )
    parents = []
    for arm in ENVELOPE_ARMS:
        with gzip.open(HERE / f"tpd_{arm}.json.gz", "rt") as stream:
            parents.extend(tpd_tables(json.load(stream))[0])
    string_fields = {"case", "fractions", "absorber_status", "lean_status", "stripper_status",
                     "outside_source_characterization", "co2_warnings"}
    duty_file = "stripper_duty.csv"
    columns = PRIOR.read(HERE / duty_file)[0].keys()
    duty_floats = tuple(k for k in columns if k not in string_fields
                        and not k.endswith(("status", "extrapolation")))
    duties = read_table(duty_file, floats=duty_floats)
    solid_fit = read_table("solid_fit.csv", floats=("a", "b", "c", "observed_K", "fitted_K"))
    laws = {r["solid"]: [r[k] for k in ("a", "b", "c")] for r in solid_fit}
    grid = read_table("sle_grid.csv.gz",
                      floats=("alpha", "T_K", "max_row_residual", "max_SI_decades", HEX_SI))
    boundaries = read_table("sle_boundaries.csv", floats=("alpha",), objects=("crossings",))
    return build_packet(predictions, parents, duties, laws, solid_fit, grid, boundaries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet-only", action="store_true", help="Assemble from retained ledgers")
    parser.add_argument("--retained-producer", action="store_true", help="Refresh only retained input digests")
    args = parser.parse_args()
    if args.retained_producer and not args.packet_only:
        parser.error("--retained-producer requires --packet-only")
    if args.packet_only:
        export_packet(retained_producer=args.retained_producer)
    else:
        run()


if __name__ == "__main__":
    main()

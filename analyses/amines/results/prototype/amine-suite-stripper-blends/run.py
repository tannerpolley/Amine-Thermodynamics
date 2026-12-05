"""Issue 461 calculations on the pinned wheel, independent of plot generation."""
# ruff: noqa: E402

import copy
import csv
import gzip
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import runpy
import sys
import warnings
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import epcsaft
import numpy as np
from epcsaft import equilibrium as eq
from scipy.optimize import brentq, minimize_scalar

from analyses.amines import phase, salt
from analyses.amines.wheel import engine_commit, verify

PRIOR = HERE.parent / "low-hanging-checks"
BASE = runpy.run_path(str(PRIOR / "run.py"))
DONOR = ROOT / "analyses/amines/results/move"
PAS_PRIME_BLEND = "MEA PAS′+MDEA"
PZ = "piperazine"
CO2 = "carbon-dioxide"
MDEA = "methyldiethanolamine"
WATER = "water"
ABS = 313.15
STRIP = (383.15, 393.15, 403.15)
TPD = []
AMP = "aminomethylpropanol"


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def csv_rows(name):
    with (HERE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def source_receipt(path):
    return sha256(path.read_bytes()).hexdigest()


def reaction_window(entry):
    return {r.name: (r.correlation.temperature_min, r.correlation.temperature_max)
            for r in entry["bubble_template"].reactions}


def load_models():
    models = BASE["load_reported_models"]()
    pas = copy.copy(models["mea"])
    directory = HERE.parent / "mea-stripper-gates"
    receipt = json.loads((directory / "handoff_parameters.json").read_text())["sets"]["PAS-prime"]
    for path, digest in receipt["column_inputs"].items():
        assert source_receipt(ROOT / path) == digest, path
    path = directory / "column-inputs/PAS-prime/parameters.json"
    pas["point"] = copy.copy(pas["point"])
    pas["point"]["parameters"] = json.loads(path.read_text())
    models["pas"] = pas
    with ZipFile(HERE.parent / "pz-stage0/a12_inputs.zip") as archive:
        a12 = json.loads(archive.read("previous.json"))["reference"]
        raw = {}
        for key, record in (("parameters", a12), ("reactions", a12["reactions"])):
            content = archive.read(record["path"])
            assert sha256(content).hexdigest() == record["sha256"]
            raw[key] = json.loads(content)
    models["pz"] = dict(point=raw)
    BASE["AMINE_IDS"].update(pz=PZ, pas=BASE["AMINE_IDS"]["mea"])
    return models


def blend_base(models, first, second):
    model = BASE["assemble_blend"](models, first, second, cross_assoc=True)
    # The precursor broadens every reaction window. Restore each donor's
    # executable window without modifying its transferred coefficients.
    domains = {}
    for i, name in enumerate((first, second)):
        entry = models[name]
        native = reaction_window(entry) if name != "pz" else {
            r["name"]: (r["correlation"]["temperature_min"], r["correlation"]["temperature_max"])
            for r in entry["point"]["reactions"]["aqueous"]
        }
        for key, limits in native.items():
            if key in {"R1", "R2", "R3"}:
                if i == 0:
                    domains[key] = limits
            else:
                domains[f"{name}-{key}"] = limits
    assert set(domains) == {r["name"] for r in model["reactions"]}
    for reaction in model["reactions"]:
        lo, hi = domains[reaction["name"]]
        reaction["correlation"].update(temperature_min=lo, temperature_max=hi)
    model["domains"] = domains
    model["thermal_refs"] = [models[k] for k in (first, second) if k != "pz"]
    if second == "pz":
        charges = {c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
                   for c in model["mapping"]["components"]}
        ratios = model["neutral_ref"]["solute_molality_ratios"]
        # The precursor distributes net charge by cation count. PZH2++ must
        # contribute two equivalents to the same dilute reference construction.
        cations = [c for c in ratios if charges[c] > 0 and c != "hydronium-cation"]
        net = sum(charges[c] * v for c, v in ratios.items() if c not in cations)
        for c in cations:
            ratios[c] = -net / sum(charges[k] for k in cations)
        assert abs(sum(charges[c] * v for c, v in ratios.items())) < 1e-14
        assert list(bubble(model, 353.14, {
            MDEA: 1.975, PZ: 1.966, CO2: 2.526, WATER: 1 / BASE["M_WATER"]
        }, 1e5).phases[1].support) == [WATER, CO2, MDEA, PZ]
    return model


def set_cross(base, pair, value):
    result = copy.copy(base)
    result["mapping"] = mapping = copy.deepcopy(base["mapping"])
    a, b = sorted(pair)
    salt.set_pair(mapping, a, b, salt.k_node(
        mapping, f"pair/{a}/{b}/k_ij", value,
        dict(source_id="issue-461", locator="cross-ion comparison"),
    ))
    result["params"] = epcsaft.Parameters.from_mapping(mapping)
    result["model"] = epcsaft.Mixture(result["params"])
    return result


def k_value(mapping, pair):
    node = next(c for p in mapping["pairs"]
                if {p["component_id_a"], p["component_id_b"]} == set(pair)
                for c in p["coefficients"] if c["family"] == "k_ij")
    return float(node["value"]["magnitude"])


def single(entry):
    params = entry["point"]["parameters"]
    parsed = epcsaft.Parameters.from_mapping(params)
    return dict(mapping=params, params=parsed, model=epcsaft.Mixture(parsed),
                masses=entry["masses"], template=entry["bubble_template"],
                domains=reaction_window(entry), thermal_refs=[entry], a1=entry["amine_id"])


def feed_wt(model, fractions):
    """Feed moles per kg unloaded solvent and total analytical amine moles."""
    feed = {key: weight / model["masses"][key] for key, weight in fractions.items()}
    n_amine = sum(feed.values())
    feed[WATER] = (1 - sum(fractions.values())) / model["masses"][WATER]
    assert abs(sum(model["masses"][k] * v for k, v in feed.items()) - 1) < 1e-14
    return feed, n_amine


def bubble(model, T, feed, guess):
    if "template" not in model:
        pb = BASE["make_blend_bubble"](model, T, feed, P_guess_Pa=guess)
        if model["a2"] == PZ:
            pb.phases[1].support = [WATER, CO2, MDEA, PZ]
        return pb
    pb = copy.copy(model["template"])
    pb.T, pb.P, pb.feed = T, eq.Free(guess), eq.Amounts(feed)
    return pb


def warning_text(caught):
    return " | ".join(dict.fromkeys(str(w.message) for w in caught))


def solve(model, T, feed, guess=1e4, start=None):
    ids = list(model["params"].component_ids)
    vapor_species = [WATER, CO2, model["a1"]]
    if "a2" in model:
        vapor_species.append(model["a2"])
    outside = [k for k, (lo, hi) in model["domains"].items() if not lo <= T <= hi]
    row = dict(T_K=T, outside_reactions="|".join(outside), status="exception")
    pb = res = None
    with warnings.catch_warnings(record=True) as caught:
        try:
            pb = bubble(model, T, feed, guess)
            res = BASE["solve_with_fallback"](model["model"], pb, start=start)
            passed = bool(res.success and res.requested_tolerance_met)
            row.update(status="available" if passed else "missed", message=res.message,
                       max_row_residual=BASE["max_abs_residual"](res))
            if math.isfinite(res.pressure) and res.pressure > 0:
                row["P_total_kPa"] = float(res.pressure / 1000)
                y = res.phase_mole_fractions(1)
                row.update({f"y_{key}": float(y[ids.index(key)]) for key in vapor_species})
                row["p_CO2_kPa"] = row[f"y_{CO2}"] * row["P_total_kPa"]
                row["vapor_sum_error"] = abs(sum(row[f"y_{key}"] for key in vapor_species) - 1)
                if passed:
                    assert row["vapor_sum_error"] < 1e-9
        except Exception as exc:
            row.update(status="exception", message=f"{type(exc).__name__}: {exc}")
    row["warnings"] = warning_text(caught)
    return row, pb, res


def stability(model, solved, **identity):
    row, pb, res = solved
    out = dict(**identity, T_K=row["T_K"], bubble_status=row["status"], completed=False)
    TPD.append(out)
    if row["status"] != "available":
        out["status"] = "bubble unavailable"
        return
    with warnings.catch_warnings(record=True) as caught:
        try:
            P = max(1e5, 1.05 * res.pressure)
            liquid = BASE["make_liquid_problem"](pb, P, res)
            parent = BASE["solve_with_fallback"](model["model"], liquid)
            out.update(P_kPa=P / 1000, parent_residual=BASE["max_abs_residual"](parent))
            if not (parent.success and parent.requested_tolerance_met):
                out["status"] = f"parent missed: {parent.message}"
                return
            trials = copy.copy(liquid)
            trials.phases = [eq.Phase("trial-L", kind="liquid", support=pb.phases[0].support),
                             eq.Phase("trial-V", kind="vapor", support=pb.phases[1].support)]
            options = eq.StabilityOptions()
            options.trials = trials._native(model["model"]).phases
            report = eq.stability_test(eq.compile_problem(model["model"], liquid), parent, options)
            retained = []
            for native, trial in zip(report.trials, phase.trials(report), strict=True):
                split = native.split_coordinates
                trial["trial_packing"] = math.exp(split[-1]) if split and math.isfinite(split[-1]) else None
                # Some failed native trials carry NaNs. JSON null retains the trial and its diagnostic.
                trial["quantities"] = {k: v if math.isfinite(v) else None for k, v in trial["quantities"].items()}
                retained.append(trial)
            finite = [t["quantities"].get("tpd_over_rt") for t in retained]
            descents = [t for t in retained if t["descent"]]
            dense = sum((t["trial_packing"] or 0) >= 0.1 for t in descents)
            out.update(status=report.message, completed=bool(report.completed), trials=retained,
                       min_tpd_over_RT=min((x for x in finite if x is not None), default=None),
                       dense_descents=dense, gas_descents=len(descents)-dense,
                       unresolved_trials=sum(t["evidence"] in {
                           "unresolved", "indeterminate", "negative_plane_without_positive_donor"
                       } for t in retained))
        except Exception as exc:
            out["status"] = f"{type(exc).__name__}: {exc}"
        finally:
            out["warnings"] = warning_text(caught)


def mdea_audit(models):
    model = single(models["mdea"])
    rows = []
    for wt in (0.30, 0.35, 0.40, 0.45, 0.50):
        feed, n = feed_wt(model, {MDEA: wt})
        for T in np.linspace(303.15, 403.15, 11).round(2):
            guess = 1e4 if T <= 353.15 else 2e5
            start = None
            for alpha in np.linspace(0.05, 0.70, 14).round(2):
                solved = solve(model, float(T), dict(feed, **{CO2: float(alpha * n)}), guess, start)
                row, _, result = solved
                rows.append(dict(unloaded_mdea_wt=wt, alpha=float(alpha), **row))
                if row["status"] == "available":
                    start, guess = result, result.pressure
                if wt in (0.30, 0.40, 0.50) and T in (303.15, 313.15, *STRIP) and alpha in (0.05, 0.35, 0.70):
                    stability(model, solved, study="mdea-grid", unloaded_mdea_wt=wt, alpha=float(alpha))
    assert len(rows) == 770 and len(TPD) == 45
    BASE["write_csv"](HERE / "mdea_grid.csv", rows)
    mdea_evidence()


def mdea_evidence():
    path = DONOR / "mdea/reported/properties/summary.json.gz"
    with gzip.open(path, "rt") as stream:
        retained = json.load(stream)
    rows = []
    for row in retained["rows"]:
        if not row.get("T_K") or row["T_K"] < 373 or row["unit"] not in {"Pa", "J/mol"}:
            continue
        keep = ("identity", "group", "role", "T_K", "unit", "status", "observed", "value", "message")
        basis = row["basis"]
        rows.append({k: row[k] for k in keep} | dict(
            source=row["row"].get("source_key"), source_row=row["row"].get("source_row"),
            observable=basis.get("kind") if isinstance(basis, dict) else basis,
            pressure_basis=row["row"].get("pressure_basis"),
            source_domain=json.dumps(row["outside_ranges"], sort_keys=True),
            ledger_wheel=retained["wheel"], ledger_sha256=source_receipt(path)))
    BASE["write_csv"](HERE / "mdea_high_temperature_evidence.csv", rows)


def cross_pairs():
    carbamate = "carbamate-anion"
    mdeah = f"protonated-{MDEA}"
    meah = "protonated-monoethanolamine"
    deah = "protonated-diethanolamine"
    amph = f"protonated-{AMP}"
    pzcoo = "piperazine-carbamate"
    return {
        ("mea", "mdea"): ((f"mea-{carbamate}", mdeah), (carbamate, meah)),
        ("dea", "mdea"): ((f"dea-{carbamate}", mdeah), (carbamate, deah)),
        ("pas", "mdea"): ((f"pas-{carbamate}", mdeah), (carbamate, meah)),
        ("mdea", "pz"): ((pzcoo, mdeah), (pzcoo, "piperazinium")),
        ("mea", "amp"): ((f"mea-{carbamate}", amph), (carbamate, meah)),
        ("amp", "mdea"): ((f"amp-{carbamate}", mdeah), (carbamate, amph)),
    }


def prepared_blend(models, names):
    pair, donor_pair = cross_pairs()[names]
    base = blend_base(models, *names)
    donor = "pz" if names == ("mdea", "pz") else names[0]
    inherit = k_value(models[donor]["point"]["parameters"], donor_pair)
    assert k_value(base["mapping"], pair) == 0
    return base, pair, inherit


def molar_inputs(base, amounts):
    water, *_ = BASE["solve_water_moles_for_molarity"](base, *amounts)
    return {base["a1"]: amounts[0], base["a2"]: amounts[1], WATER: water}


def observations(base, names):
    if names == ("mea", "amp"):
        rows = []
        for r in csv_rows("choi_table3.csv"):
            w = int(r["MEA_wt_percent"])
            feed, n = feed_wt(base, {base["a1"]: w/100, base["a2"]: (30-w)/100})
            a = float(r["alpha"])
            rows.append(dict(source=r["source"], source_row=int(r["row"]), table=r["table"],
                             composition=f"{w}/{30-w} wt%", T_K=float(r["T_K"]), alpha=a,
                             observed_kPa=float(r["p_CO2_kPa"]), basis="partial",
                             eligible_for_fit=w == 15, feed=dict(feed, **{CO2: a*n})))
        return rows
    if names == ("mdea", "pz"):
        rows = []
        for r in csv_rows("kamps_table4.csv"):
            a, b, c = (float(r[k]) for k in ("MDEA_mol_per_kg_water", "PZ_mol_per_kg_water", "CO2_mol_per_kg_water"))
            rows.append(dict(source=r["source"], source_row=int(r["row"]), table=r["table"],
                             T_K=float(r["T_K"]), alpha=c / (a + b), observed_kPa=1000 * float(r["total_pressure_MPa"]),
                             basis="total", eligible_for_fit=True, feed={MDEA: a, PZ: b, WATER: 1 / BASE["M_WATER"], CO2: c}))
        feeds = {}
        for r in csv_rows("derks_vle.csv") + csv_rows("bishnoi_table57.csv"):
            c = (float(r["MDEA_mol_L"]), float(r["PZ_mol_L"]))
            if c not in feeds:
                feeds[c] = molar_inputs(base, c)
            alpha = float(r["alpha"])
            rows.append(dict(source=r["source"], source_row=int(r["row"]), table=r["table"],
                             T_K=float(r["T_K"]), alpha=alpha,
                             observed_kPa=(float(r["p_CO2_Pa"])/1000 if "p_CO2_Pa" in r else
                                           float(r["p_CO2_kPa"]) if r["p_CO2_kPa"] else None),
                             basis="partial", eligible_for_fit=False, feed=dict(feeds[c], **{CO2: alpha * sum(c)})))
        return rows
    if names[1] == "mdea" and names[0] in {"mea", "dea", "pas"}:
        table = "IV" if names[0] == "dea" else "III"
        feed = molar_inputs(base, (2.0, 2.0))
        rows = []
        for i, (temp, p, a, b) in enumerate(BASE[f"AUSTGEN_1991_TABLE_{table}"], 1):
            alpha = (a + b) / 2
            rows.append(dict(source="Austgen 1991", source_row=i, table=table, T_K=temp + 273.15,
                             alpha=alpha, observed_kPa=p, basis="partial", eligible_for_fit=names[0] != "pas",
                             feed=dict(feed, **{CO2: 4 * alpha})))
        return rows
    return []


def predict(model, rows, blend, arm, k):
    results = []
    for row in rows:
        obs = row["observed_kPa"]
        guess = max(5000, 1000 * (obs or 0) + (0 if row["basis"] == "total" else 10000))
        result, _, _ = solve(model, row["T_K"], row["feed"], guess)
        result["predicted_kPa"] = result.get("P_total_kPa" if row["basis"] == "total" else "p_CO2_kPa")
        results.append(dict(row, **result, blend=blend, arm=arm, k_cross=k))
    return results


def evaluation_role(arm, eligible_for_fit):
    return "correlation" if arm == "fit" and eligible_for_fit else "prediction"


def blend_benchmark(models):
    rows, fit_evaluations, records, smoke = [], [], {}, []
    for names in cross_pairs():
        base, pair, inherit = prepared_blend(models, names)
        name = PAS_PRIME_BLEND if names == ("pas", "mdea") else "+".join(names).upper()
        source = observations(base, names)
        fit_rows = [r for r in source if r["eligible_for_fit"]]
        transfer = set_cross(base, pair, inherit)
        arms = [("zero", 0.0, base), ("transfer", inherit, transfer)]
        result = dict(pair=pair, transferred_k=inherit, domains_K=base["domains"], fit_rows=len(fit_rows))
        if fit_rows:
            scores = {}

            def objective(k):
                k = float(k)
                if k in scores:
                    return scores[k]
                trial = predict(set_cross(base, pair, k), fit_rows, name, "fit objective", k)
                fit_evaluations.extend(trial)
                if all(r["status"] == "available" and r["predicted_kPa"] > 0 for r in trial):
                    scores[k] = float(np.mean([math.log(r["predicted_kPa"] / r["observed_kPa"])**2
                                               for r in trial]))
                else:
                    scores[k] = math.inf
                return scores[k]

            coarse = sorted(set(np.linspace(-1., 0.8, 10).tolist() + [inherit, 0.]))
            for k in coarse:
                objective(k)
            best = min(range(len(coarse)), key=lambda i: scores[coarse[i]])
            refined = minimize_scalar(objective, method="bounded",
                                      bounds=(coarse[max(0, best-1)], coarse[min(len(coarse)-1, best+1)]),
                                      options=dict(xatol=0.001, maxiter=30))
            k = min(scores, key=scores.get)
            if math.isfinite(scores[k]):
                arms.append(("fit", k, set_cross(base, pair, k)))
            result.update(best_k=k, search_interval=[coarse[0], coarse[-1]],
                          objective_log_pressure_mse=scores[k] if math.isfinite(scores[k]) else None,
                          evaluated=len(scores), refine_success=bool(refined.success),
                          active_bound=k in (coarse[0], coarse[-1]))
        records[name] = result
        for arm, k, model in arms:
            for row in predict(model, source, name, arm, k):
                row["evaluation_role"] = evaluation_role(arm, row["eligible_for_fit"])
                rows.append(row)
            fractions = {model["a1"]: .15, model["a2"]: .35}
            if names == ("mdea", "pz"):
                fractions = {MDEA: .45, PZ: .05}
            feed, n = feed_wt(model, fractions)
            for T in (ABS, 353.15, STRIP[1]):
                start = None
                for alpha in (.05, .15, .25, .35, .50, .65, .80):
                    solved = solve(model, T, dict(feed, **{CO2: alpha * n}), 1e4 if T < 360 else 2e5, start)
                    if solved[0]["status"] == "available":
                        start = solved[2]
                    smoke.append(dict(blend=name, arm=arm, k_cross=k, alpha=alpha,
                                      amine1_wt=fractions[model["a1"]], amine2_wt=fractions[model["a2"]], **solved[0]))
                    if T != 353.15 and alpha in (.15, .50):
                        stability(model, solved, study="blend", blend=name, arm=arm, alpha=alpha, k_cross=k)
        print(f"{name}: inherited {inherit}, fit {result.get('best_k')}", flush=True)
    for path, values in (("blend_predictions.csv", rows), ("blend_fit_evaluations.csv", fit_evaluations),
                         ("blend_smoke.csv", smoke)):
        for row in values:
            if "feed" in row:
                row["feed"] = json.dumps(row["feed"], sort_keys=True)
        BASE["write_csv"](HERE / path, values)
    dump(HERE / "blend_parameters.json", records)


def add_thermal(model, *, water_gauge=False):
    """Fill absent neutral Cp with a gauge for same-temperature heats only."""
    intervals = {}
    ref_pressure = model["thermal_refs"][0]["spec"].thermal.standard_pressure
    for entry in model["thermal_refs"]:
        spec = entry["spec"]
        assert spec.thermal.standard_pressure == ref_pressure
        for cid, span in zip(spec.parameters.component_ids, spec.thermal.component_intervals, strict=True):
            if span and cid not in intervals:
                intervals[cid] = span
    amines = [model["a1"]]
    if "a2" in model:
        amines.append(model["a2"])
    missing = [amine for amine in amines if amine not in intervals]
    for component in missing + ([WATER] if water_gauge else []):
        zero = epcsaft.IdealCorrelation(epcsaft.IdealPolynomial([0.], 298.15, 0., 0.), ref_pressure)
        intervals[component] = [epcsaft.IdealInterval(250., 500., True, True, zero)]
    thermal = epcsaft.ThermochemistryRecord(ref_pressure, [intervals.get(cid, []) for cid in model["params"].component_ids])
    result = epcsaft.Mixture(model["params"], thermochemistry=thermal)
    return result, missing


def liquid_caloric(model, thermal_model, solved, P):
    _, problem, solution = solved
    record = dict(caloric_status="unavailable", H_J=None, Cp_J_per_apparent_mol=None)
    with warnings.catch_warnings(record=True) as caught:
        try:
            problem = BASE["make_liquid_problem"](problem, P, solution)
            result = BASE["solve_with_fallback"](thermal_model, problem)
            record.update(liquid_status=result.message, liquid_max_residual=BASE["max_abs_residual"](result))
            if not (result.requested_tolerance_met and result.success):
                return record
            obs = [eq.SolvedStateObservable(kind, 0) for kind in (
                eq.SolvedStateObservableKind.SystemEnthalpy,
                eq.SolvedStateObservableKind.EquilibriumIsobaricHeatCapacity,
            )]
            direction = eq.SolvedStateActionDirection(0., 0., [0.] * len(model["params"].component_ids), [])
            compiled = eq.compile_problem(thermal_model, problem)
            H, cp = eq.solved_state_first_actions(compiled, result, obs, [direction])[0].results
            record.update(caloric_status=H.status.name, caloric_message=H.diagnostic_message,
                          cp_native_status=cp.status.name, cp_message=cp.diagnostic_message)
            if H.status.name == "Available":
                record["H_J"] = float(H.value)
            if cp.status.name == "Available":
                record["Cp_J_per_apparent_mol"] = float(cp.value)
        except Exception as exc:
            record["caloric_message"] = f"{type(exc).__name__}: {exc}"
        finally:
            record["warnings"] = warning_text(caught)
    return record


def close_loading(evaluate, T, p_target):
    # Keep the precursor's bracket and search on log(partial pressure).
    previous = None
    for alpha in (1e-4, .0005, .002, .01, .03, .06, .1, .15, .2, .3, .4, .5, .6, .7, .8, .9, .98):
        row = evaluate(T, alpha)[0]
        if row["outside_reactions"] and row["status"] != "available":
            return None, row["message"]
        if row["status"] != "available":
            previous = None
            continue
        error = row["p_CO2_kPa"] - p_target
        if previous is not None and previous[1] <= 0 <= error:
            def residual(a):
                state = evaluate(T, a)[0]
                if state["status"] != "available":
                    raise ValueError(state["message"])
                return math.log(state["p_CO2_kPa"] / p_target)
            try:
                return float(brentq(residual, previous[0], alpha, xtol=1e-8)), "available"
            except ValueError as exc:
                return None, f"inner bubble solve: {exc}"
        previous = (alpha, error)
    return None, "no adjacent available pressure bracket"


def stripper_screen(models):
    mea = models["mea"]
    solvents = {
        "MEA P0": (single(mea), .30, None),
        "MEA PAS′": (single(models["pas"]), .30, None),
        "DEA": (single(models["dea"]), .30, None),
        "MDEA": (single(models["mdea"]), .50, None),
        "AMP": (single(models["amp"]), .30, None),
    }
    for label, names, wa, wb in (
        ("MEA+MDEA", ("mea", "mdea"), .15, .35),
        ("DEA+MDEA", ("dea", "mdea"), .15, .35),
        ("MDEA+PZ", ("mdea", "pz"), .45, .05),
    ):
        base, pair, inherit = prepared_blend(models, names)
        # The screening basis uses the source-based transfer arm across blends.
        solvents[label] = (set_cross(base, pair, inherit), wa, wb)

    co2 = BASE["build_pure_species_model"](mea["point"], mea["spec"].thermal, CO2)
    water = BASE["build_pure_species_model"](mea["point"], mea["spec"].thermal, WATER)
    conversion = 1e6 * BASE["M_CO2"]
    latent = {}
    for T in STRIP:
        with warnings.catch_warnings(record=True) as caught:
            sat = eq.solve_equilibrium(water, water.saturation(T))
            assert sat.requested_tolerance_met, sat.message
            vapor = water.state(T, P=sat.pressure, phase="vapor", derived_properties=True)
            liquid = water.state(T, P=sat.pressure, phase="liquid", derived_properties=True)
            jump = vapor.residual_enthalpy - liquid.residual_enthalpy
            if vapor.total_enthalpy is not None:
                assert abs(jump - (vapor.total_enthalpy - liquid.total_enthalpy)) < 1e-8
            latent[T] = dict(P_kPa=sat.pressure / 1000, latent_J_mol=jump,
                             direct_total_enthalpy_available=vapor.total_enthalpy is not None,
                             warnings=warning_text(caught))
    dump(HERE / "stripper_water_reference.json", {str(k): v for k, v in latent.items()})

    cases, states, caloric = [], [], []
    for label, (model, wa, wb) in solvents.items():
        fractions = {model["a1"]: wa}
        if wb is not None:
            fractions[model["a2"]] = wb
        feed, n = feed_wt(model, fractions)
        thermal, missing = add_thermal(model)
        cache = {}

        def evaluate(T, a):
            key = T, a
            if key not in cache:
                trial = solve(model, T, dict(feed, **{CO2: a * n}), 1e4 if T < 360 else 2e5)
                cache[key] = trial
                states.append(dict(case=label, alpha=a, **trial[0]))
            return cache[key]

        rich, absorber_status = close_loading(evaluate, ABS, 5.)
        rich_abs = evaluate(ABS, rich) if rich is not None else None
        if rich_abs is not None:
            stability(model, rich_abs, study="stripper", case=label, endpoint="absorber", alpha=rich)
        for T in STRIP:
            lean, lean_status = close_loading(evaluate, T, 10.)
            result = dict(case=label, T_strip_K=T, amine1_wt=wa, amine2_wt=wb,
                          absorber_status=absorber_status, lean_status=lean_status,
                          alpha_rich=rich, alpha_lean=lean, missing_ideal_Cp="|".join(missing),
                          stripper_status="endpoint unavailable")
            cases.append(result)
            endpoint_map = []
            if rich_abs is not None:
                endpoint_map.append(("abs_exit", rich_abs))
            hot = evaluate(T, rich) if rich is not None else None
            if hot is not None:
                endpoint_map.append(("strip_rich_top", hot))
                stability(model, hot, study="stripper", case=label, endpoint="strip rich top", alpha=rich)
            if lean is not None:
                bottom = evaluate(T, lean)
                endpoint_map.append(("strip_lean_exit", bottom))
                stability(model, bottom, study="stripper", case=label, endpoint="strip lean exit", alpha=lean)
            for code, endpoint in endpoint_map:
                row = endpoint[0]
                for key in row:
                    if key.startswith("y_"):
                        result[f"{code}_{key}_ppm"] = row[key] * 1e6
                    elif key in {"status", "P_total_kPa", "p_CO2_kPa", "max_row_residual"}:
                        result[f"{code}_{key}"] = row[key]
            if rich is None or lean is None:
                continue
            capacity = (rich - lean) * n
            result.update(capacity_mol_per_kg_unloaded=capacity, capacity_mol_per_mol=rich - lean,
                          absorber_target_error_Pa=(rich_abs[0]["p_CO2_kPa"] - 5.) * 1000,
                          lean_target_error_Pa=(bottom[0]["p_CO2_kPa"] - 10.) * 1000)
            if capacity <= 0 or hot[0]["status"] != "available":
                result["stripper_status"] = "nonpositive swing" if capacity <= 0 else "hot rich bubble unavailable"
                continue
            P = max(1e5, 1.05 * hot[2].pressure)
            jump = latent[T]["latent_J_mol"]
            result.update(common_hot_liquid_P_kPa=P/1000, latent_water_kJ_mol=jump/1000,
                          Q_vap_GJ_t=hot[0][f"y_{WATER}"] / hot[0][f"y_{CO2}"] * jump / conversion)
            hot_thermal = thermal
            result["hot_water_ideal_gauge"] = not latent[T]["direct_total_enthalpy_available"]
            if result["hot_water_ideal_gauge"]:
                # At fixed T, equal analytical water is present at both endpoints.
                hot_thermal, _ = add_thermal(model, water_gauge=True)
            hot_rich = liquid_caloric(model, hot_thermal, hot, P)
            hot_lean = liquid_caloric(model, hot_thermal, bottom, P)
            caloric.extend([dict(case=label, T_strip_K=T, endpoint="rich", alpha=rich, P_kPa=P/1000, **hot_rich),
                            dict(case=label, T_strip_K=T, endpoint="lean", alpha=lean, P_kPa=P/1000, **hot_lean)])
            if hot_rich["H_J"] is not None and hot_lean["H_J"] is not None:
                with warnings.catch_warnings(record=True) as caught:
                    hv = co2.state(T, P=P, phase="vapor", derived_properties=True).total_enthalpy
                result["pure_CO2_warnings"] = warning_text(caught)
                if hv is not None:
                    result["Q_des_GJ_t"] = (hot_lean["H_J"] + capacity * hv - hot_rich["H_J"]) / capacity / conversion
            T_mid = (ABS + T) / 2
            a_mid = (rich + lean) / 2
            mid = evaluate(T_mid, a_mid)
            if mid[0]["status"] == "available":
                P_mid = max(1e5, 1.05 * mid[2].pressure)
                mid_cal = liquid_caloric(model, thermal, mid, P_mid)
                caloric.append(dict(case=label, T_strip_K=T, endpoint="midpoint", alpha=a_mid, P_kPa=P_mid/1000, **mid_cal))
                if not missing and mid_cal["Cp_J_per_apparent_mol"] is not None:
                    n_total = sum(feed.values()) + a_mid * n
                    cp = mid_cal["Cp_J_per_apparent_mol"] * n_total
                    result["Cp_mid_kJ_kg_loaded_K"] = cp / (1 + a_mid * n * BASE["M_CO2"]) / 1000
                    result["Q_sens_GJ_t"] = cp * 10 / capacity / conversion
            duties = ("Q_des_GJ_t", "Q_vap_GJ_t", "Q_sens_GJ_t")
            if all(key in result for key in duties):
                result["Q_total_GJ_t"] = sum(result[key] for key in duties)
                result["stripper_status"] = "available"
            else:
                result["stripper_status"] = "partial caloric evidence"
        print(f"{label}: absorber loading {rich}", flush=True)
    assert len(cases) == 24
    for path, rows in (("stripper_screen.csv", cases), ("stripper_states.csv", states), ("stripper_caloric.csv", caloric)):
        BASE["write_csv"](HERE / path, rows)


def duty_diagnosis(models):
    """Separate pressure, temperature, loading and caloric-reference effects."""
    base, pair, value = prepared_blend(models, ("mea", "mdea"))
    blend = set_cross(base, pair, value)
    thermal, _ = add_thermal(blend)
    water_gauge, _ = add_thermal(blend, water_gauge=True)
    mea = models["mea"]
    co2 = BASE["build_pure_species_model"](mea["point"], mea["spec"].thermal, CO2)
    feed, n = feed_wt(blend, {blend["a1"]: .15, MDEA: .35})
    states = [r for r in csv_rows("stripper_screen.csv") if r["case"] == "MEA+MDEA" and float(r["T_strip_K"]) < 400]
    p_values = [float(r["common_hot_liquid_P_kPa"]) * 1000 for r in states]
    alphas = [float(r["alpha_lean"]) for r in states]
    ar = float(states[0]["alpha_rich"])
    rows = []
    for T in STRIP[:2]:
        for P in p_values:
            with warnings.catch_warnings(record=True):
                h_v = co2.state(T, P=P, phase="vapor", derived_properties=True).total_enthalpy
            rich = solve(blend, T, dict(feed, **{CO2: ar * n}), P)
            h_r = liquid_caloric(blend, thermal, rich, P)
            for a in alphas:
                lean = solve(blend, T, dict(feed, **{CO2: a * n}), P)
                h_l = liquid_caloric(blend, thermal, lean, P)
                allowed = rich[0]["P_total_kPa"] * 1000 <= P
                row = dict(T_K=T, P_kPa=P/1000, alpha_rich=ar, alpha_lean=a, vapor_CO2_J_mol=h_v,
                           above_rich_bubble=allowed, rich_bubble_status=rich[0]["status"],
                           rich_bubble_kPa=rich[0]["P_total_kPa"], rich_H_J=h_r["H_J"],
                           lean_H_J=h_l["H_J"], rich_H_status=h_r["caloric_status"],
                           lean_H_status=h_l["caloric_status"], rich_liquid_residual=h_r["liquid_max_residual"],
                           lean_liquid_residual=h_l["liquid_max_residual"])
                if h_r["H_J"] is not None and h_l["H_J"] is not None:
                    delta = (ar-a) * n
                    h = (h_l["H_J"] + delta * h_v - h_r["H_J"]) / delta
                    row["Q_des_kJ_per_mol"] = h/1000
                    if T == STRIP[1] and P == p_values[1]:
                        g_r = liquid_caloric(blend, water_gauge, rich, P)
                        g_l = liquid_caloric(blend, water_gauge, lean, P)
                        h_gauge = (g_l["H_J"] + delta * h_v - g_r["H_J"]) / delta
                        row["water_gauge_difference_J_mol"] = h_gauge-h
                        assert abs(h_gauge-h) < 1e-5
                rows.append(row)
    BASE["write_csv"](HERE / "mea_mdea_duty_diagnosis.csv", rows)


if __name__ == "__main__":
    part = sys.argv[1]
    print(f"{part}: pinned Engine {engine_commit()} / {verify()}", flush=True)
    models = load_models()
    globals()[part](models)
    if TPD:
        (HERE / f"tpd_{part}.json.gz").write_bytes(gzip.compress(json.dumps(TPD, allow_nan=False).encode(), mtime=0))

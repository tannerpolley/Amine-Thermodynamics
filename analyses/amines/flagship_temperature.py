"""Issue 485. Conditional temperature-law experiments on the locked Engine."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import copy, deepcopy
from multiprocessing import get_context
import csv
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from math import exp, fsum, isclose
from statistics import fmean
from time import monotonic

import epcsaft
from epcsaft import equilibrium as eq

from . import amp, dea, fit, mdea, mea, model, phase, phase_completion, phase_pairs, salt, wheel
from . import transfer_control as tc
from .records import ROOT, RESULTS, input_path, read
from MEA.common.workers import worker_count

OUT = RESULTS / "flagship/temperature"
WORK = ROOT / ".pse-runs/flagship-temperature"
PROTOTYPE = RESULTS / "prototype"
PAPER = ROOT / "analyses/paper2"
NAMES = ("without-hot-pressures", "reported")
IONS = (salt.HCO3, salt.CO3)
SOURCE = dict(source_id="flagship-temperature", locator="#485")
LOCK = "9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08"


def hashes(*paths):
    return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths}


def retain(name, **payload):
    fit.save(OUT / f"{name}.json.gz", dict(wheel=wheel.verify(), engine_commit=wheel.engine_commit(), **payload))


def law(a, slope, reference, reciprocal):
    return dict(a=a, slope=slope, reference_K=reference, slope_unit="K" if reciprocal else "1/K")


def evaluate(row, T):
    b, t0 = row["slope"], row["reference_K"]
    if row["slope_unit"] == "K":
        # Round once at export, avoiding cancellation in the reciprocal difference.
        k = Fraction(row["a"]) + Fraction(b) * (1 / Fraction(T) - 1 / Fraction(t0))
        return float(k), -b / T**2, 2 * b / T**3
    return row["a"] + b * (T - t0), b, 0.0


def rebase(row, reference):
    a, b, t0, t1 = map(Fraction, (row["a"], row["slope"], row["reference_K"], reference))
    shifted = a + b * (1 / t1 - 1 / t0)
    result = dict(row, a=float(shifted), reference_K=reference)
    for T in (t0, t1):
        assert a + b * (1 / T - 1 / t0) == shifted + b * (1 / T - 1 / t1)
    for t in (row["reference_K"], reference):
        before, after = evaluate(row, t), evaluate(result, t)
        assert before == after
    return result


def salts():
    definition = salt.FIT_SETS["sodium-salts"]
    path = definition["retained"] / "summary.json.gz"
    retained = read(path)
    assert wheel.evaluates(retained["wheel"])
    base = definition["declaration"]
    tr = salt.T_SALT
    original = retained["stages"]["1c-carbonate"]["laws"]
    linear = {i: (r["a0"], r["a1"]) for i, r in original.items()}
    assert linear[salt.NA] == (-1.0, salt.NA_SLOPE) and linear[salt.CO3][0] == -1
    # Before its own stage carbonate stays at Held's -0.25, exactly as in 1b.
    start = {i: (r["a0"], r["a1"]) for i, r in retained["stages"]["1a-sodium"]["laws"].items()}
    stages = {}
    for name, group, active in definition["stages"][1:]:
        prior = retained["stages"][name]
        baseline = salt.salt_document({i: (r["a0"], r["a1"]) for i, r in prior["laws"].items()}, base)
        replay = salt.predict(
            baseline, salt.carbonate_rows(epcsaft.Parameters.from_mapping(baseline), {group}, base=base)
        )
        baseline_cost = 0.5 * fsum(((r["value"] - r["observed"]) / 0.01) ** 2 for r in replay)
        assert isclose(baseline_cost, prior["final_cost"], rel_tol=1e-7)
        ion = active[0][0]
        a, b = linear[ion]
        start[ion] = a, -b * tr**2
        start, report = salt.salt_fit(
            name, start, active, lambda p: salt.carbonate_rows(p, {group}, base=base), base=base, reciprocal=True
        )
        rows = report.pop("rows")
        report.pop("laws")
        report.update(
            linear_replay_cost=baseline_cost,
            linear_on_bound=prior["on_bound"],
            stage_laws={i: law(*start[i], tr, i in IONS) for i in start},
        )
        cost = 0.5 * fsum(((r["value"] - r["observed"]) / 0.01) ** 2 for r in rows)
        assert report["usable"] and report["replay_maximum_difference"] < 1e-8
        assert isclose(cost, report["final_cost"], rel_tol=1e-7)
        stages[group] = dict(report, replay_cost=cost)
    groups = ("NaHCO3", "Na2CO3", "mixed")
    paired, laws, scores, trends = {}, {}, {}, {}
    for mode, parameters in (("linear", linear), ("reciprocal", start)):
        reciprocal = mode == "reciprocal"
        laws[mode] = {i: law(*parameters[i], tr, reciprocal) for i in IONS}
        mapping = salt.salt_document(parameters, base, reciprocal=reciprocal)
        p = epcsaft.Parameters.from_mapping(mapping)
        scores[mode], trends[mode] = {}, {}
        for group in groups:
            data = salt.carbonate_rows(p, {group}, base=base)
            predicted = salt.predict(mapping, data)
            before = retained["rows"][group]
            assert len(data) == len(before) == 45
            inputs = [{k: v for k, v in r.items() if k != "item"} for r in data]
            assert inputs == [
                {k: v for k, v in r.items() if k not in ("value", "relative_error", "status")} for r in before
            ]
            paired.setdefault(group, inputs)
            for current, old, record in zip(predicted, before, paired[group], strict=True):
                if "unavailable" in current:
                    continue
                if not reciprocal:
                    assert abs(current["value"] - old["value"]) < 1e-8
                record[mode] = dict(phi=current["value"], residual=current["value"] - current["observed"])
            scores[mode][group] = salt.aard(predicted)
            trends[mode][group] = {
                str(T): fmean(r[mode]["residual"] for r in paired[group] if r["T"] == T and mode in r)
                for T in sorted({r["T"] for r in data})
            }
    export = {i: rebase(r, salt.T_RECORD) for i, r in laws["reciprocal"].items()}
    temperatures = sorted({r["T"] for r in paired["NaHCO3"]} | {333.15, 353.15, 373.2, 393.2})
    extrapolation = {
        str(t): {m: {i: evaluate(r, t)[0] for i, r in d.items()} for m, d in laws.items()} for t in temperatures
    }
    retain(
        "salts",
        inputs=hashes(path, base, salt.INPUTS / "peiper-pitzer-1982-table6.csv"),
        row_hash=fit.fingerprint(
            [[r["salt"], r["T"], r["m"], r.get("observed")] for g in groups for r in paired[g]]
        ),
        composition_hash=fit.fingerprint([r.get("composition_mol_per_kg") for g in groups for r in paired[g]]),
        P_Pa=salt.P_SALT,
        phi_scale=0.01,
        stages=stages,
        laws=laws,
        export=export,
        scores=scores,
        mean_phi_residual_by_K=trends,
        k_by_K=extrapolation,
        rows=paired,
    )
    print(scores, export)


def water_pair(point, component):
    return next(
        p
        for p in point["parameters"]["pairs"]
        if {p["component_id_a"], p["component_id_b"]} == {component, salt.W}
    )


def amp_point(name, mode):
    original, _ = fit.retained_endpoint(amp.FIT_SETS[name])
    point = deepcopy(original)
    if mode == "reciprocal":
        data = read(OUT / "salts.json.gz")
        assert data["wheel"] == wheel.verify()
        for ion in IONS:
            r = rebase(data["laws"][mode][ion], salt.T_RECORD)
            assert r == data["export"][ion]
            pair = water_pair(point, ion)
            assert len(pair["coefficients"]) == 1
            pair["coefficients"] = salt.reciprocal_nodes(salt.LAWS[ion], r["a"], r["slope"], salt.T_RECORD, SOURCE)
        restored = deepcopy(point)
        for ion in IONS:
            water_pair(restored, ion)["coefficients"] = water_pair(original, ion)["coefficients"]
        assert restored == original
    return point


def screen(name, mode):
    d = amp.FIT_SETS[name]
    point = amp_point(name, mode)
    route = fit.route_for(d)
    target = WORK / mode / name
    phase.fresh_searches("amp", route, point, target, resume=True)
    source = target / "supplied.json.gz"
    screen = read(source)
    fingerprint = fit.fingerprint(point)
    identity = wheel.verify(), fingerprint, fit.fingerprint(screen)
    tc.replay_phase_stage(
        phase_pairs,
        "amp",
        name,
        "supplied",
        target / "pairs.json.gz",
        identity,
        declaration=d,
        endpoint=(point, dict(endpoint_fingerprint=fingerprint)),
        source=source,
        workers=2,
    )
    completion = target / "completion.json.gz"
    if completion.exists():
        record = read(completion)
        assert tuple(record[k] for k in ("wheel", "endpoint_fingerprint", "stage_fingerprint")) == identity
    elif mode == "linear" and name == NAMES[0]:
        phase_completion.run(
            "amp",
            name,
            "supplied",
            completion,
            declaration=d,
            endpoint=(point, dict(endpoint_fingerprint=fingerprint)),
            source=source,
            workers=2,
        )
    else:
        complete_fresh(d, point, route, screen, completion)


def complete_fresh(d, point, route, screen, target):
    """#441 pilot/reuse protocol on this endpoint's freshly evaluated supplied bank.

    Rebuild each parent and repeat the native trials. Recheck the two ends of
    each applicable trial count before using that same run's exhaustive counts.
    """
    started = monotonic()
    states = {s["key"]: s for s in phase.states(route, route.bind(point))}
    grouped = {}
    for row in screen["rows"]:
        if row["key"] not in screen["aliases"] and not phase.search_descent(row):
            grouped.setdefault(row["supplied_trial_counts"]["available"], []).append(row)
    tasks = [
        (states[r["key"]], r, "pilot" if i in (0, len(group) - 1) else "reuse")
        for group in grouped.values()
        for i, r in enumerate(group)
    ]
    bank = phase_completion.trial_bank("amp", route, "supplied")
    with ProcessPoolExecutor(
        max_workers=2,
        mp_context=get_context("fork"),
        initializer=phase_completion.bind_worker,
        initargs=(d, point, bank),
    ) as pool:
        rows = list(pool.map(phase_completion.replay_task, tasks, chunksize=4))
    fit.save(
        target,
        dict(
            wheel=wheel.verify(),
            endpoint_fingerprint=fit.fingerprint(point),
            stage_fingerprint=fit.fingerprint(screen),
            bank_fingerprint=fit.fingerprint(bank),
            rows=rows,
            seconds=monotonic() - started,
            outcomes=dict(Counter(r.get("outcome", "open") for r in rows)),
        ),
    )


def laws_of(point):
    out = {}
    for p in point["parameters"]["pairs"]:
        if salt.W not in (p["component_id_a"], p["component_id_b"]):
            continue
        (other,) = {p["component_id_a"], p["component_id_b"]} - {salt.W}
        c = {n["family"]: n for n in p["coefficients"]}
        if t := c.get("k_ij", {}).get("temperature_law"):
            a, b = [v["coefficient"]["value"]["magnitude"] for v in t["terms"]]
            row = law(a, b, t["reference_temperature"]["magnitude"], False)
        elif b := c.get("k_ij_reciprocal_temperature_slope"):
            row = law(
                c["k_ij"]["value"]["magnitude"],
                b["value"]["magnitude"],
                b["reference_temperature"]["magnitude"],
                True,
            )
        else:
            continue
        if row["slope"]:
            out[other] = row
    return out


def replace_law(point, other, row):
    pair = water_pair(point, other)
    (identity,) = [c["identity"] for c in pair["coefficients"] if c["family"] == "k_ij"]
    nodes = (
        salt.reciprocal_nodes(identity, row["a"], row["slope"], row["reference_K"], SOURCE)
        if row["slope_unit"] == "K"
        else [salt.law_node(identity, row["a"], row["slope"], row["reference_K"], SOURCE)]
    )
    pair["coefficients"] = [c for c in pair["coefficients"] if not c["family"].startswith("k_ij")] + nodes


def onset(point):
    """Use the original refined hull with the actual isothermal k at each temperature."""
    chart = deepcopy(point)
    r = laws_of(point)[mdea.MDEA]
    probes = []

    def gap(T):
        k = evaluate(r, T)[0]
        replace_law(chart, mdea.MDEA, law(k, 0.0, T, False))
        (check,) = mdea.binary_gap(chart, measured=[("onset", T, 1466000.0)], measured_only=True)
        probes.append(dict(check, k=k))
        return bool(check["gaps"])

    lo, hi = 422.04, 430.0
    low, high = gap(lo), gap(hi)
    if not low and high:
        while hi - lo > 0.01:
            mid = (lo + hi) / 2
            if gap(mid):
                hi = mid
            else:
                lo = mid
    return dict(bracket_K=[lo, hi] if not low and high else None, probes=probes)


def verify_objective(spec, manifest):
    # 0.2.2 serializes four additional, unset energy/volume constraints.
    rows = model.row_manifest(spec)["fitted"]
    for row in rows:
        for state in row["states"].values():
            for key in (
                "enthalpy_j_per_mol",
                "entropy_j_per_mol_k",
                "internal_energy_j_per_mol",
                "volume_m3_per_mol",
            ):
                assert state.pop(key, None) is None
    assert len(rows) == 277 and fit.fingerprint(rows) == fit.fingerprint(manifest["rows"]["fitted"])


def mdea_study():
    d = mdea.FIT_SETS["reported"]
    original, selection = fit.retained_endpoint(d)
    manifest = read(d["retained"] / "manifest.json.gz")
    linear = laws_of(original)[mdea.MDEA]
    t = linear["reference_K"]
    assert t == 423.0
    point = deepcopy(original)
    tangent = law(linear["a"], -t * t * linear["slope"], t, True)
    replace_law(point, mdea.MDEA, tangent)
    point["coordinates"] = point["coordinates"][:2]
    for q, key, family, factor in zip(
        point["coordinates"],
        ("a", "slope"),
        ("k_ij", "k_ij_reciprocal_temperature_slope"),
        (1.0, t * t),
        strict=True,
    ):
        q.update(
            identity=family,
            targets=[[family, [mdea.MDEA, salt.W], 1.0]],
            origin=tangent[key],
            scale=q["scale"] * factor,
            bounds=[b * factor for b in q["bounds"]],
        )
    spec = fit.bind_fit(d, point)
    verify_objective(spec, manifest)
    spec.spec["optimizer"] = dict(manifest["fit_controls"], workers=2)
    _, report, _ = spec.fit()
    fit.save(WORK / "mdea-fit.json.gz", report)
    assert report["usable"], report["message"]
    print(report["status"], report["physical"], report["final_cost"], flush=True)
    refit = deepcopy(point)
    replace_law(refit, mdea.MDEA, law(*report["physical"], t, True))
    results = {}
    for label, endpoint in (("reported", original), ("tangent", point), ("refit", refit)):
        spec = fit.bind_fit(d, endpoint)
        rows = spec.inputs["observations"]
        verify_objective(spec, manifest)
        replay = model.replay(spec)
        holdout = [spec.prediction(r) for r in rows["comparisons"] if r["group"] == "Kuranov-413K"]
        values = replay["rows"] + holdout
        stats = {}
        for g in sorted({r["group"] for r in values}):
            group = [r for r in values if r["group"] == g]
            stats[g] = dict(
                n=len(group), aard_percent=100 * fmean(abs(r["value"] / r["observed"] - 1) for r in group)
            )
        expected = {
            "reported": selection["cost"],
            "tangent": report["initial_cost"],
            "refit": report["final_cost"],
        }[label]
        assert isclose(replay["cost"], expected, rel_tol=1e-7)
        results[label] = dict(
            law=laws_of(endpoint)[mdea.MDEA],
            objective=replay["cost"],
            scores=stats,
            rows=[
                {
                    k: r[k]
                    for k in (
                        "identity",
                        "group",
                        "unit",
                        "observed",
                        "value",
                        "convergence",
                        "status",
                        "residual",
                    )
                }
                for r in values
            ],
            gap=onset(endpoint),
        )
        print(label, replay["cost"], stats, results[label]["gap"]["bracket_K"], flush=True)
    retain(
        "mdea",
        inputs=hashes(d["retained"] / "manifest.json.gz", d["retained"] / (selection["selected"] + ".json.gz")),
        objective_hash=fit.fingerprint(manifest["rows"]["fitted"]),
        coordinates=point["coordinates"],
        report=report,
        results=results,
    )


def toggle(point, keys, T, frozen):
    out = deepcopy(point)
    laws = laws_of(point)
    for key in keys:
        a, b, _ = evaluate(laws[key], T)
        replace_law(out, key, law(a, 0.0 if frozen else b, T, False))
    return out


def fixed_x(mix, T, P, rho, x, original):
    state = mix.state(T, rho=rho, x=x, derived_properties=True)
    R = epcsaft.GAS_CONSTANT_J_PER_MOL_K
    errors = []
    for step in (0.02, 0.01, 0.005):
        f = [mix.state(T + d, rho=rho, x=x).residual_helmholtz for d in (step, -step)]
        sides = [mix.state(T + d, P=P, x=x, phase="liquid", derived_properties=True) for d in (step, -step)]
        fd_h = R * T * (state.compressibility_factor - 1) - R * T * T * (f[0] - f[1]) / (2 * step)
        fd_cp = (sides[0].residual_enthalpy - sides[1].residual_enthalpy) / (2 * step)
        errors.append(
            dict(
                step_K=step,
                h_error_J_mol=state.residual_enthalpy - fd_h,
                cp_error_J_mol_K=state.residual_isobaric_heat_capacity - fd_cp,
                relative_density_offsets=[s.molar_density / rho - 1 for s in sides],
            )
        )
    return (
        state.residual_enthalpy,
        state.residual_isobaric_heat_capacity,
        dict(
            pressure_difference_Pa=state.pressure - original.pressure,
            max_ln_phi_difference=max(
                abs(a - b)
                for a, b in zip(state.log_fugacity_coefficient, original.log_fugacity_coefficient, strict=True)
            ),
            FD=errors,
        ),
    )


def caloric_state(high, verification, entry, T, wt):
    point = entry["point"]
    case = high.widen_model(high.SUITE["single"](entry))
    thermal = high.thermal_record(case)
    feed, n = high.SUITE["feed_wt"](case, {case["a1"]: wt})
    problems = []
    for alpha in (0.25, 0.20):
        row, pb, solution = high.SUITE["solve"](
            case, T, dict(feed, **{high.CO2: alpha * n}), 1e4 if T < 360 else 2e5
        )
        if row["status"] != "available":
            raise ValueError(row)
        if alpha == 0.25:
            bubble = solution.pressure
            P = max(1e5, 1.05 * bubble)
        assert P > solution.pressure
        problems.append(high.BASE["make_liquid_problem"](pb, P, solution))
    gas = high.pure(case, high.CO2, thermal).state(T, P=P, phase="vapor", derived_properties=True).total_enthalpy
    full = epcsaft.Mixture(case["params"], thermochemistry=thermal)
    center = eq.solve_equilibrium(full, problems[0])
    assert center.requested_tolerance_met
    x, rho = list(center.phase_mole_fractions(0)), center.molar_densities[0]
    reference = full.state(T, rho=rho, x=x)

    def measure(mix):
        h, cp, checks = fixed_x(mix, T, P, rho, x, reference)
        enthalpies, errors, residuals = [], [], []
        for problem in problems:
            result = eq.solve_equilibrium(mix, problem)
            if not result.requested_tolerance_met:
                raise ValueError(result.message)
            errors.append(result.convergence.residual)
            state = mix.state(T, rho=result.molar_densities[0], x=result.phase_mole_fractions(0))
            residuals.append(state.residual_enthalpy * result.amounts[0])
            values = verification.first_actions(
                mix,
                problem,
                result,
                [verification.observable(k, 0) for k in ("SystemEnthalpy", "EquilibriumIsobaricHeatCapacity")],
                [(0.0, 0.0, None)],
            )[0]
            enthalpies.append(values[0][0])
            if len(enthalpies) == 1:
                equilibrium_cp = values[1][0]
        # The native equilibrium Cp is per mole of analytical feed.
        step = verification.LIQUID_STEP_K
        side_H = []
        for offset in (step, -step):
            probe = copy(problems[0])
            probe.T = T + offset
            result = eq.solve_equilibrium(mix, probe)
            if not result.requested_tolerance_met:
                raise ValueError(result.message)
            errors.append(result.convergence.residual)
            side_H.append(
                verification.first_actions(
                    mix, probe, result, [verification.observable("SystemEnthalpy", 0)], [(0.0, 0.0, None)]
                )[0][0][0]
            )
        fd = (side_H[0] - side_H[1]) / (2 * step * fsum(problems[0].feed.values.values()))
        checks.update(
            max_solve_residual=max(errors), H_J=enthalpies, cp_eq_FD_error=equilibrium_cp - fd, cp_eq_step_K=step
        )
        dh = (enthalpies[0] - enthalpies[1]) / (0.05 * n) - gas
        residual = (residuals[0] - residuals[1]) / (0.05 * n)
        return dict(
            h_R=h,
            cp_R=cp,
            absorption=dh,
            cp_eq=equilibrium_cp,
            absorption_liquid_residual=residual,
            absorption_remainder=dh - residual,
        ), checks

    base, check = measure(full)
    results = {}
    laws = laws_of(point)
    for other in (*laws, "all"):
        keys = list(laws) if other == "all" else [other]
        toggles = {}
        for label in ("tangent", "frozen"):
            variant = toggle(point, keys, T, label == "frozen")
            params = epcsaft.Parameters.from_mapping(variant["parameters"])
            values, tests = measure(epcsaft.Mixture(params, thermochemistry=thermal))
            toggles[label] = dict(values=values, checks=tests)
        tangent, frozen = [toggles[k]["values"] for k in ("tangent", "frozen")]
        results[other] = dict(
            toggles,
            curvature={k: base[k] - tangent[k] for k in base},
            slope={k: tangent[k] - frozen[k] for k in base},
            total={k: base[k] - frozen[k] for k in base},
        )
    cross = {
        key: {k: results["all"][key][k] - fsum(results[o][key][k] for o in laws) for k in base}
        for key in ("curvature", "slope", "total")
    }
    return dict(
        T_K=T,
        extended_duty=T == 403.15,
        stock_mass_fraction=wt,
        alpha=0.25,
        P_Pa=P,
        bubble_Pa=bubble,
        rho_mol_m3=rho,
        x=x,
        original_reaction_extrapolations=[
            k for k, (lo, hi) in case["original_domains"].items() if not lo <= T <= hi
        ],
        mol_amine=n,
        gas_H_J_mol=gas,
        full=base,
        checks=check,
        toggles=results,
        cross=cross,
    )


def calorics():
    high = import_module("analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.study")
    v = import_module("analyses.paper2.mea-salting-out-slopes.verify_slopes")
    models = high.BASE["load_reported_models"]()
    so = v.verified_point()
    assert so["reactions"] == models["mea"]["point"]["reactions"]
    models["mea-SO"] = dict(models["mea"], point=so)
    laws, records = {}, {}
    inputs = {}
    for key, module in (("mea", mea), ("dea", dea), ("mdea", mdea), ("amp", amp)):
        d = module.FIT_SETS["reported"]
        endpoint, selection = fit.retained_endpoint(d)
        assert models[key]["point"] == endpoint
        inputs.update(hashes(d["retained"] / (selection["selected"] + ".json.gz")))
    for label, entry in models.items():
        point = entry["point"]
        if label != "mea-SO":
            for key, row in laws_of(point).items():
                donor = (
                    "sodium salts"
                    if key in IONS
                    else "inherited CO2-water #170"
                    if key == high.CO2
                    else "DEA binary #425"
                    if key == "diethanolamine"
                    else label
                )
                value = dict(row, donor=donor)
                assert laws.setdefault(key, value) == value
        rows = []
        for T in (313.15, 353.15, 373.15, 393.15, 403.15):
            if label == "mea-SO" and T == 403.15:
                continue
            row = caloric_state(high, v, entry, T, 0.50 if label == "mdea" else 0.30)
            print(label, T, row["full"], row["toggles"]["all"]["total"], flush=True)
            rows.append(row)
            fit.save(WORK / f"caloric-{label}.json.gz", rows)
        records[label] = dict(
            endpoint=fit.fingerprint(point),
            species=list(entry["spec"].parameters.component_ids),
            water_laws=laws_of(point),
            rows=rows,
        )
    assert len(laws) == 11
    path = PAPER / "cesar1-round4/C4-heat.json"
    cesar = read(path)
    values = dict(zip(cesar["keys"], cesar["x"], strict=True))
    retain(
        "calorics",
        inputs=inputs
        | hashes(
            path,
            v.study.HERE / "S2-B-point.json.gz",
            high.HERE / "ideal-gas-cp.json",
            high.HERE.parent / "amp-stripper-extension/ideal-gas-cp.json",
        ),
        water_laws=laws,
        CESAR1=dict(
            law(values["AH-HPC"], values["AH-HPC:s"], 333.0, True), pair="AMPH+ / HPZCOO", donor="C4-heat"
        ),
        basis=dict(
            h_R="J/mol species",
            cp_R="J/mol species/K",
            cp_eq="J/mol apparent feed/K",
            absorption="J/mol CO2 added from 0.20 to 0.25 at fixed P,T; negative exothermic",
        ),
        models=records,
    )


def gap_check():
    definition = mdea.FIT_SETS["reported"]
    original, selection = fit.retained_endpoint(definition)
    d = read(OUT / "mdea.json.gz")
    critical = mdea.binary_gap(original)
    assert critical["pressure_Pa"] == 1466000.0
    rows = []
    for check in critical["rows"]:
        t = check["T_K"]
        probes = {}
        for name, entry in d["results"].items():
            row = entry["law"]
            k = evaluate(row, t)[0]
            probes[name] = dict(k=k, margin_to_no_gap=check["k_no_gap"] - k)
        rows.append(dict(check, laws=probes))
    retain(
        "mdea-gap",
        inputs=hashes(
            OUT / "mdea.json.gz",
            definition["retained"] / "selection.json",
            definition["retained"] / f"{selection['selected']}.json.gz",
            input_path(mdea.BOUNDED_BINARY / "critical-k.json"),
            input_path(ROOT / "analyses/fixed_reaction_reference/results/display-replays/mdea-binary-onset.json.gz"),
        ),
        pressure_Pa=critical["pressure_Pa"],
        compositions=critical["compositions"],
        rows=rows,
        reported_onset_tests=critical["onset_tests"],
    )


def mechanism():
    wide = PROTOTYPE / "mea-wide-bounds"
    so = PROTOTYPE / "epcsaft-salting-out-co2-ion"
    inputs = {}

    def selected(path, **fields):
        inputs.update(hashes(path))
        with path.open() as stream:
            return [
                r
                for r in csv.DictReader(stream)
                if r["selected"] == "True" and all(r[k] == v for k, v in fields.items())
            ]

    (start,) = selected(wide / "starts.csv")
    initial, final = float(start["initial_objective"]), float(start["replay_objective"])
    absorber = {}
    for folder, label in ((PROTOTYPE / "mea-loading-error", "PAS-prime"), (wide, "PAS-prime-wide")):
        (row,) = selected(
            folder / "pressure-summary.csv",
            arm=label,
            scoring_loading="GC first",
            group="absorber",
            source="All rows",
        )
        absorber[label] = dict(n=int(row["n_scored"]), aard_percent=float(row["AARD_percent"]))
    inputs.update(hashes(so / "summary.json", so / "S2-B-fit.json"))
    coords = read(so / "S2-B-fit.json")["coordinates"]
    parameters = {
        r["parameter"]: dict(
            P0=float(r["reported_value"]),
            PAS_prime=float(r["PAS_prime_value"]),
            wide=float(r["value"]),
            SO=coords[r["parameter"]],
            wide_bound=r["endpoint_bound"],
            reported_bound=r["reported_bound"],
        )
        for r in selected(wide / "parameters.csv")
    }
    summary = read(so / "summary.json")
    assert summary["S2_selected"] == "B"
    evidence = {}
    for label in ("P0", "S2"):
        result = summary["MEA"][label]
        evidence[label] = {
            k: result[k] for k in ("Wong_Hc", "Wong_molecular_CO2", "N2O_Hc", "Wong_slopes", "fixed_P_Hc")
        }
        evidence[label]["Dugas"] = [
            dict(
                T_K=float(r["T_K"]),
                alpha=float(r["alpha"]),
                observed_Pa=float(r["observed"]),
                predicted_Pa=float(r["predicted"]),
                deficit_percent=100 * (1 - float(r["predicted"]) / float(r["observed"])),
            )
            for r in result["Dugas_rich"]
        ]
    retain(
        "mechanism",
        inputs=inputs,
        parameters=parameters,
        absorber=absorber,
        objective=dict(PAS_prime=initial, PAS_prime_wide=final, change_percent=100 * (final / initial - 1)),
        evidence=evidence,
        units="k dimensionless at 313.15 K, B in K, diameters angstrom, energy/kB in K, Henry in Pa m3/mol",
        roles="S2-B calibration includes Wong Henry and N2O analogy. Molecular CO2 uses the same Wong cells.",
    )


def pair_check(pair, T, P):
    diag = pair["diagnostics"]
    tol = diag["row_tolerance"]
    return (
        pair["confirmed"]
        and pair["requested_tolerance_met"]
        and min(pair["amounts_mol"]) > 0
        and phase.distinct_phases(pair["phases"], pair["densities_mol_m3"])
        and phase.phase_closure(diag, P, tol, temperature=T)
        and max(map(abs, diag["residuals"])) <= tol
        and pair["Gibbs_decrease_over_RT_mol"] > pair["numerical_error_over_RT_mol"]
    )


def diagnose_starts(route, spec, states, entries):
    """Recover residuals omitted by confirm_descents for refused non-topology starts."""
    by_key = {r["key"]: r for r in entries}
    for key, entry in by_key.items():
        failed = [
            (i, a)
            for i, a in enumerate(entry["attempts"])
            if not a["confirmed"]
            and not a.get("diagnostics")
            and not any(s in a["message"] for s in ("coalesced", "vanished"))
        ]
        if not failed:
            continue
        item = phase.stability_row(route, spec, states[key], 1.0)
        parent = item.problem
        parent.pressure = type(parent.pressure).fixed(entry["pressure_Pa"])
        center = eq.solve_equilibrium(spec.model, parent)
        compiled = eq.compile_problem(spec.model, parent)
        report = eq.stability_test(compiled, center, item.stability_options)
        primary = (list(center.phase_mole_fractions(0)), center.packing_fractions[0])
        # Match the insertion order of confirm_descents, including supplied roots.
        native = [
            t
            for t in report.trials
            if t.resolved_descent and t.quantities.get("density_side") == 2 and t.split_coordinates
        ]
        guesses = []
        n = len(spec.parameters.component_ids)
        for trial in reversed(sorted(native, key=lambda t: t.quantities["split_delta_g_over_rt"])):
            z = trial.split_coordinates
            donor = (
                (list(map(exp, z[:n])), exp(z[n + 1])) if len(z) == n + 4 + len(trial.phase.support) else primary
            )
            guesses.append([donor, (list(trial.composition), exp(z[-1]))])
        for w in entry["supplied_pressure_roots"]:
            if w.get("reclosed_quantities", {}).get("tpd_over_rt", 0) < 0:
                root = min(
                    phase.matched(w["roots"], parent.row_tolerance), key=lambda r: r["log_density_distance"]
                )
                if root["returned"] == "liquid":
                    q = w["witness"]["quantities"]
                    packing = q["packing_fraction"] * root["density"] / q["molar_density_mol_m3"]
                    guesses.append([primary, (w["witness"]["phase"]["composition"], packing)])
        for i, a in failed:
            if origin := a.get("seed_from"):
                seed = phase_pairs.confirmed(by_key[origin])
                guess = list(zip(seed["phases"], seed["packings"], strict=True))
            else:
                guess = guesses[i]
            replay = phase.coexistence(spec, parent, None, guess, inspect=phase_pairs.solve_record)
            assert replay["message"] == a["message"], (key, i, replay["message"], a["message"])
            diag = replay["diagnostics"]
            residual = max(map(abs, diag["residuals"]), default=None)
            a.update(
                replay=diag,
                max_scaled_residual=residual,
                residual_over_tolerance=residual / parent.row_tolerance if residual is not None else None,
            )


def census(name, mode):
    directory = WORK / mode / name
    native, screened, completion, pairs = [
        read(directory / f"{stage}.json.gz") for stage in ("native", "supplied", "completion", "pairs")
    ]
    d = amp.FIT_SETS[name]
    point = amp_point(name, mode)
    route = fit.route_for(d)
    spec = route.bind(point)
    for record in (native, screened, completion, pairs):
        assert record["wheel"] == wheel.verify() and record["endpoint_fingerprint"] == fit.fingerprint(point)
    assert completion["stage_fingerprint"] == pairs["stage_fingerprint"] == fit.fingerprint(screened)
    bank = phase.phase_trial_banks("amp", route)["supplied"]
    assert completion["bank_fingerprint"] == fit.fingerprint(bank)
    population = tc.phase_population("amp", route, point, screened, completion, pairs)
    aliases = screened["aliases"]
    assert native["aliases"] == aliases
    unique = population.keys() - aliases.keys()
    assert len(population) == len(native["rows"]) == len(screened["rows"]) == 666 and len(unique) == 630
    completed = {r["key"]: r for r in completion["rows"]}
    confirmed = {r["key"]: r for r in pairs["rows"]}
    assert completed.keys().isdisjoint(confirmed) and completed.keys() | confirmed.keys() == unique
    masses = {
        r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"]
        for r in point["parameters"]["components"]
    }
    amine = route.config["amine"]
    requests, seeds = {}, {}
    for n, s in zip(native["rows"], screened["rows"], strict=True):
        key = s["key"]
        assert n["key"] == key and n["conditions"] == s["conditions"]
        assert n["completed"] and s["completed"] and not s["supplied_trial_counts"]["unavailable"]
        row = population[key]
        feed = dict(zip(spec.parameters.component_ids, row["feed_mol"], strict=True))
        amount = feed[amine]
        mass = amount * masses[amine]
        stock = mass / (mass + feed["water"] * masses["water"]) if mass else 0.0
        entry = requests[key] = dict(
            {
                k: row[k]
                for k in (
                    "T_K",
                    "P_Pa",
                    "bubble_Pa",
                    "observed_Pa",
                    "alias_of",
                    "feed_mol",
                    "mode",
                    "pressure_basis",
                    "outcome",
                )
            },
            stock_wt_percent=100 * stock,
            alpha=feed["carbon-dioxide"] / amount if amount else None,
            native_min_TPD_RT=n["raw_minimum"],
            native_value=n["value"],
            native_uncertainty=n["uncertainty"],
            supplied_min_TPD_RT=s.get("supplied_minimum_tpd"),
            supplied_counts=s["supplied_trial_counts"],
        )
        if key in aliases:
            continue
        if key in completed:
            c = completed[key]
            if row["outcome"] != phase.FINITE_NEGATIVE:
                entry["refusal"] = c
                continue
            assert phase_completion.finite_negative(c["parent"], c["native"], c["supplied"])
            assert c.get("supplied_parent", c["parent"])["physical_checks_pass"]
            entry["completion"] = dict(
                supplied=c["supplied"]["counts"],
                native_complete=c["native"]["completed"],
                parent_closed=c["parent"]["physical_checks_pass"],
                fresh_counts_reused=c["supplied"].get("submitted_dispositions", False),
                pilot_minimum_reproduced=c["supplied"].get("submitted_minimum_reproduced", False),
            )
            entry.update(
                parent_residual=max(map(abs, c["parent"]["residuals"])),
                row_tolerance=c["parent"]["row_tolerance"],
                native_trials=len(c["native"]["trials"]),
            )
        elif row["outcome"] == tc.LIQUIDS:
            pair = tc.pair_seed(screened, pairs, key)["pair"]
            assert pair_check(pair, row["T_K"], row["P_Pa"]), key
            seeds[key] = pair
            entry.update(
                Gibbs_decrease_RT=pair["Gibbs_decrease_over_RT_mol"],
                numerical_error_RT=pair["numerical_error_over_RT_mol"],
                equilibrium_residual=pair["max_abs_equilibrium_residual"],
                recovery="direct" if "pair" in confirmed[key] else "continuation or carved start",
            )
        else:
            entry["refusal"] = confirmed[key]
    historical = d["retained"].parent / "phase"
    source = d["retained"]
    inputs = hashes(
        historical / "supplied.json.gz",
        source / "selection.json",
        d["declaration"],
        source / (read(source / "selection.json")["selected"] + ".json.gz"),
        OUT / "salts.json.gz",
    )
    if mode == "linear":
        old = read(historical / "supplied.json.gz")
        direct = {r["key"] for r in old["classifications"] if phase_pairs.confirmed(r)}
        recovered = set()
        if name == NAMES[0]:
            path = historical / "two-liquid-pairs.json.gz"
            inputs.update(hashes(path))
            recovered = {r["key"] for r in read(path)["rows"] if r["outcome"] == tc.LIQUIDS}
        assert seeds.keys() == direct | recovered and aliases == old["aliases"]
    states = {s["key"]: s for s in phase.states(route, spec)}
    for protocol in (native, screened):
        diagnose_starts(route, spec, states, protocol["classifications"])
    data = dict(
        endpoint=fit.fingerprint(point),
        inputs=inputs,
        bank_hash=fit.fingerprint(bank),
        states_hash=fit.fingerprint(states),
        aliases=aliases,
        species=list(spec.parameters.component_ids),
        seconds={
            k: v["seconds"]
            for k, v in zip(
                ("native", "supplied", "completion", "pairs"), (native, screened, completion, pairs), strict=True
            )
        },
        requests=requests,
        counts=dict(Counter(requests[k]["outcome"] for k in unique)),
        native_confirmations=native["classifications"],
        supplied_confirmations=screened["classifications"],
        recoveries=[r for r in pairs["rows"] if "pair" not in r],
    )
    return data, seeds, population, states


def replay_controls(route, spec, state, pressure, pair, record):
    """Recover failed fixed_control solves in archive then native split order."""
    for index, attempt in enumerate(record["attempts"]):
        if attempt["confirmed"] or attempt.get("diagnostics") or attempt.get("replay"):
            continue
        if any(token in attempt["message"] for token in ("vanished", "coalesced")):
            continue
        item = phase.stability_row(route, spec, state, 1.0)
        parent = item.problem
        parent.pressure = type(parent.pressure).fixed(pressure)
        if index == 0:
            guesses = list(zip(pair["phases"], pair["packings"], strict=True))
        else:
            item.pressure_reference = None
            center = eq.solve_equilibrium(spec.model, parent)
            report = eq.stability_test(eq.compile_problem(spec.model, parent), center, item.stability_options)
            n = len(center.phase_mole_fractions(0))
            native = [
                t for t in report.trials
                if t.resolved_descent and t.split_coordinates
                and t.quantities.get("density_side") == 2 and len(t.phase.support) == n
            ]
            trial = sorted(native, key=lambda t: t.quantities["split_delta_g_over_rt"])[index - 1]
            z = trial.split_coordinates
            donor = (list(center.phase_mole_fractions(0)), center.packing_fractions[0])
            if len(z) == 2 * n + 4:
                donor = (list(map(exp, z[:n])), exp(z[n + 1]))
            guesses = [donor, (list(trial.composition), exp(z[-1]))]
        replay = phase.coexistence(spec, parent, None, guesses, inspect=phase_pairs.solve_record)
        assert replay["message"] == attempt["message"]
        attempt["replay"] = replay["diagnostics"]


def measured_pairs(name, mode, checks, seeds, states):
    """Use the closed measured-pressure pair to probe competing vapor supports."""
    route = fit.route_for(amp.FIT_SETS[name])
    spec = route.bind(amp_point(name, mode))
    for key, row in checks.items():
        if row["outcome"] != tc.LIQUIDS:
            continue
        result = row["result"]
        pair = phase_pairs.confirmed(result) or next(
            p for group in result["carved_starts"] for p in group["pairs"] if p["confirmed"]
        )
        assert pair_check(pair, row["T_K"], row["pressure_Pa"])
        first = result["attempts"][0]
        if not first["confirmed"] and not any(s in first["message"] for s in ("coalesced", "vanished")):
            parent = phase.stability_row(route, spec, states[key], 1.0).problem
            parent.pressure = type(parent.pressure).fixed(row["pressure_Pa"])
            seed = seeds[key]
            replay = phase.coexistence(
                spec,
                parent,
                None,
                list(zip(seed["phases"], seed["packings"], strict=True)),
                inspect=phase_pairs.solve_record,
            )
            assert replay["message"] == first["message"]
            first["replay"] = replay["diagnostics"]
        alternatives = phase.fixed_control(
            route, spec, states[key], row["pressure_Pa"], dict(pair=pair), assemblages=True
        )
        replay_controls(route, spec, states[key], row["pressure_Pa"], pair, alternatives)
        if not phase_pairs.confirmed(alternatives):
            # Composition guesses alone can coalesce. Reconstruct the already
            # qualified amount-resolved solution for the omitted-phase test.
            problem = phase.stability_row(route, spec, states[key], 1.0).problem
            problem.pressure = type(problem.pressure).fixed(row["pressure_Pa"])
            center = eq.solve_equilibrium(spec.model, problem)
            original = problem.phases
            support = list(range(len(spec.parameters.component_ids)))
            problem.phases = [
                phase.assemblage_phase(original[0], label, "Liquid", support) for label in ("L1", "L2")
            ]
            group = next(g for g in result["carved_starts"] if phase_pairs.confirmed({"attempts": g["pairs"]}))
            total, x0, x = center.amounts[0], center.phase_mole_fractions(0), group["composition"]
            starts = [
                eq.EquilibriumStart(
                    amounts=[total * (1 - f), total * f],
                    compositions=[[(x0[i] - f * x[i]) / (1 - f) for i in support], x],
                    packing_fractions=[center.packing_fractions[0], group["packing"]],
                )
                for f in group["starts"]
            ]
            limits = eq.EquilibriumWorkLimits(
                attempts=len(starts), attempt_iterations=400, iterations=400 * len(starts)
            )
            batch = phase_pairs._core.solve_equilibrium_starts(spec.model._model, problem, starts, limits)
            solved = batch.results[group["pairs"].index(pair)]
            assert solved.message == pair["message"]
            compiled = eq.compile_problem(spec.model, problem)
            problem.phases = original
            checked = phase.coexistence_result(
                spec, problem, alternatives["parent_gibbs_RT_mol"], compiled, solved
            )
            assert pair_check(checked, row["T_K"], row["pressure_Pa"])
            alternatives["attempts"].append(dict(checked, seed="replayed successful carved start"))
            phase.amp_candidates(spec, route, problem, alternatives, (compiled, solved))
        row["competition"] = alternatives


def controls(name, mode, seeds, population, states, other_seeds, measured):
    point = amp_point(name, mode)
    route = fit.route_for(amp.FIT_SETS[name])
    spec = route.bind(point)
    bank = phase.SuppliedTrials(spec, phase.phase_trial_banks("amp", route)["supplied"])
    checks, cross = {}, {}
    start = monotonic()
    path = WORK / mode / name / "controls.json.gz"
    signature = fit.fingerprint([wheel.verify(), point, bank.witnesses, sorted(measured), seeds, other_seeds])
    if path.exists():
        saved = read(path)
        if saved["signature"] == signature:
            return saved["checks"], saved["cross"], saved["seconds"]
    for key in sorted(measured):
        pair = seeds.get(key) or other_seeds[key]
        checks[key] = tc.confirm_pressure(route, point, spec, bank, states[key], population[key], dict(pair=pair))
        checks[key].pop("seed", None)
        checks[key]["seed_sha256"] = fit.fingerprint(pair)
        print(mode, name, key, checks[key]["outcome"], checks[key].get("blocker"), flush=True)
    for key in sorted(other_seeds.keys() - seeds.keys()):
        pair = other_seeds[key]
        witness = dict(
            kind="Liquid",
            support=list(range(len(spec.parameters.component_ids))),
            composition=pair["phases"][1],
            packing=pair["packings"][1],
        )
        record = phase.fixed_control(
            route, spec, states[key], population[key]["P_Pa"], dict(pair=pair, witness=witness)
        )
        replay_controls(route, spec, states[key], population[key]["P_Pa"], pair, record)
        cross[key] = dict(
            outcome=phase.phase_outcome(record),
            attempts=record["attempts"],
            supplied=record.get("supplied"),
            seed_sha256=fit.fingerprint(pair),
            status=record["status"],
            parent_residual=max(map(abs, record["residuals"]), default=None),
            row_tolerance=record["declaration"]["row_tolerance"],
            parent_closed=record.get("physical_checks_pass"),
        )
    seconds = monotonic() - start
    fit.save(path, dict(signature=signature, checks=checks, cross=cross, seconds=seconds))
    return checks, cross, seconds


def cross():
    cells = {(name, mode): census(name, mode) for name in NAMES for mode in ("linear", "reciprocal")}
    measured = {k for _, seeds, pop, _ in cells.values() for k in seeds if pop[k]["mode"] == "total pressure"}
    summary = {}
    tasks = {}
    for (name, mode), (data, seeds, pop, states) in cells.items():
        other = "linear" if mode == "reciprocal" else "reciprocal"
        previous, prior, _, _ = cells[name, other]
        for field in ("states_hash", "bank_hash", "aliases", "species"):
            assert data[field] == previous[field]
        for key, row in data["requests"].items():
            old = previous["requests"][key]
            assert all(
                row[k] == old[k] for k in ("T_K", "feed_mol", "observed_Pa", "pressure_basis", "mode", "alias_of")
            )
            if row["bubble_Pa"] is None:
                assert row["P_Pa"] == old["P_Pa"]
            else:
                assert isclose(row["P_Pa"] / row["bubble_Pa"], old["P_Pa"] / old["bubble_Pa"])
        other_name = NAMES[1 - NAMES.index(name)]
        donors = cells[other_name, other][1] | cells[other_name, mode][1] | prior
        tasks[name, mode] = name, mode, seeds, pop, states, donors, measured
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context("fork")) as pool:
        futures = {key: pool.submit(controls, *args) for key, args in tasks.items()}
    for (name, mode), future in futures.items():
        data, seeds, _, _ = cells[name, mode]
        measured_checks, witnesses, seconds = future.result()
        started = monotonic()
        measured_pairs(name, mode, measured_checks, seeds, cells[name, mode][3])
        data["seconds"]["controls"] = seconds + monotonic() - started
        retain(f"amp-{mode}-{name}", **data, measured=measured_checks, cross_seeded=witnesses)
        summary[f"{mode}-{name}"] = dict(
            counts=data["counts"],
            measured=dict(Counter(v["outcome"] for v in measured_checks.values())),
            measured_competition=dict(
                Counter(
                    v["competition"]["lowest_found"]["support"]
                    for v in measured_checks.values()
                    if "competition" in v
                )
            ),
            cross_seeded=dict(Counter(v["outcome"] for v in witnesses.values())),
            seconds=data["seconds"],
            minimum_TPD_RT=min(
                v
                for r in data["requests"].values()
                for v in (r["native_min_TPD_RT"], r["supplied_min_TPD_RT"])
                if v is not None
            ),
            split_ranges={
                k: [min(values), max(values)]
                for k in ("T_K", "alpha", "stock_wt_percent")
                if (values := [data["requests"][key][k] for key in seeds])
            },
        )
    switches = {
        name: dict(
            lost=sorted(cells[name, "linear"][1].keys() - cells[name, "reciprocal"][1].keys()),
            gained=sorted(cells[name, "reciprocal"][1].keys() - cells[name, "linear"][1].keys()),
            both=len(cells[name, "reciprocal"][1].keys() & cells[name, "linear"][1].keys()),
        )
        for name in NAMES
    }
    inputs = hashes(*(OUT / f"amp-{cell}.json.gz" for cell in summary))
    retain("cross", inputs=inputs, cells=summary, switches=switches)
    print(summary, switches)
    for row in summary.values():
        assert set(row["counts"]) <= {phase.FINITE_NEGATIVE, tc.LIQUIDS}
        assert tc.OPEN not in row["measured"]
        assert set(row["cross_seeded"]) <= {"finite search, no resolved descent"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("all", "salts", "screen", "cross", "calorics", "mdea", "mechanism"))
    args = parser.parse_args()
    if worker_count() != 2 or wheel.verify() != LOCK or not wheel.engine_commit().startswith("a8a8c44f"):
        parser.error("Use the locked 0.2.2 Engine and AGENT_HEAVY_CORES=2")
    WORK.mkdir(exist_ok=True, parents=True)
    for name, run in (
        ("salts", salts),
        ("screen", None),
        ("cross", cross),
        ("calorics", calorics),
        ("mdea", mdea_study),
        ("mechanism", mechanism),
    ):
        if args.stage not in ("all", name):
            continue
        started = monotonic()
        if name == "screen":
            for mode in ("linear", "reciprocal"):
                for endpoint in NAMES:
                    screen(endpoint, mode)
        else:
            run()
            if name == "mdea":
                gap_check()
        print(name, round(monotonic() - started, 1), "s", flush=True)


if __name__ == "__main__":
    main()

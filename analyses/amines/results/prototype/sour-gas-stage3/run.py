"""Issue 453. Single-acid-gas bubble pressures on the frozen MEA and DEA endpoints."""

import csv
import gzip
import importlib.util
import json
import os
import warnings
from collections import defaultdict
from copy import copy, deepcopy
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import isfinite
from pathlib import Path
from statistics import median

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent


def sibling(name):
    spec = importlib.util.spec_from_file_location(name, HERE.with_name(name) / "run.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


stage1 = sibling("sour-gas-stage1")
pas = sibling("low-hanging-checks")
base, s, eq = stage1.base, stage1.s, stage1.eq
from analyses.amines import fit, mea  # noqa: E402
from analyses.amines.phase import (  # noqa: E402
    assemblage_phase,
    dilute_vapor_connection,
    no_descent,
    trials,
)
from epcsaft.parameters import document_mapping  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

W, H2S, HS, H, OH = s.W, s.H2S, s.HS, s.H, s.OH
AMINES = {"MEA": "monoethanolamine", "DEA": "diethanolamine"}
ARMS = ("B3", "S1-transfer", "PAS-prime")
PRESSURE_PA = {"psia": 6894.757293168, "mmHg": 133.322387415, "kPa": 1000}


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def fit_path(amine):
    return HERE.parents[1] / "move" / amine.lower() / "reported/fit/A.json.gz"


@cache
def point(amine, arm):
    with gzip.open(fit_path(amine)) as f:
        record = json.load(f)
    assert s.evaluates(record["wheel"])
    pt = record["endpoint"]
    return pas.load_pas_prime_point({"point": pt}) if arm == "PAS-prime" else pt


def masses(amine):
    return {
        c["component_id"]: s.component_mass(c)
        for c in point(amine, "B3")["parameters"]["components"]
    }


@cache
def stock(amine, concentration, T):
    """Stage 1 jou_stock basis, using the unloaded Fit A for all arms."""
    a = AMINES[amine]
    mw, ma = (masses(amine)[i] for i in (W, a))
    model = base.mixture(point(amine, "B3")["parameters"], [W, a])

    def density(m):
        feed = {W: 1 / mw, a: m}
        x = [feed[i] / sum(feed.values()) for i in model.component_ids]
        return model.state(T, P=101325, x=x, phase="liquid").molar_density

    m = brentq(lambda m: m * density(m) / (1 / mw + m) / 1000 - concentration, 0.01, 20)
    return m, density(m) * (1 + ma * m) / (1 / mw + m)


def measurements():
    rows = []
    for r in read_csv(HERE / "mea_dea_h2s_data.csv"):
        amine, c = r["amine"], float(r["stock"])
        if r["stock_unit"] == "wt%":
            m = c / ((100 - c) * masses(amine)[AMINES[amine]])
        else:
            m = stock(amine, c, 298.15)[0]
        t = float(r["temperature"])
        T = 273.15 + ((t - 32) * 5 / 9 if r["temperature_unit"] == "degF" else t)
        rows.append(
            dict(
                case=r["case"],
                source=r["source"],
                kind="experiment",
                amine=amine,
                stock=r["stock"] + " " + r["stock_unit"],
                T_K=T,
                loading=float(r["loading_mol_H2S_per_mol_amine"]),
                molality=m,
                p_H2S_exp_Pa=PRESSURE_PA[r["pressure_unit"]] * float(r["pressure"]),
            )
        )
    return rows


def sweep():
    rows = []
    for amine, T, alpha in product(
        AMINES, s.SWEEP_TEMPERATURES, (0.2, 0.4, 0.6, 0.8, 1.0)
    ):
        rows.append(
            dict(
                case=f"{amine}-grid-{T}-{alpha}",
                kind="sweep",
                source="grid",
                amine=amine,
                stock="30 wt%",
                T_K=T,
                loading=alpha,
                molality=0.3 / (0.7 * masses(amine)[AMINES[amine]]),
            )
        )
    return rows


@cache
def model(amine, arm):
    a = AMINES[amine]
    ah = "protonated-" + a
    ids = (W, a, H2S, ah, HS, H, OH)
    original = point(amine, arm)
    frozen = original["parameters"]
    doc = deepcopy(frozen)
    _, sulfide, _, _, _, binary = stage1.declaration()
    doc["sources"].extend(
        p for p in sulfide["sources"] if p["source_id"] in ("stage0b", "wangler-stage0")
    )
    doc["components"].extend(
        c for c in sulfide["components"] if c["component_id"] in (H2S, HS)
    )
    comps = {c["component_id"]: c for c in doc["components"]}
    z = {i: comps[i]["fixed"]["charge_number"]["value"]["magnitude"] for i in ids}
    # Stage 0b's binary fit and hydrosulfide salt fit use independent linear laws.
    water_hs = next(
        p
        for p in sulfide["pairs"]
        if {p["component_id_a"], p["component_id_b"]} == {W, HS}
    )
    doc["pairs"].append(deepcopy(water_hs))
    for i, j in combinations(ids, 2):
        pair = {i, j}
        if not pair.intersection((HS, H2S)) or z[i] * z[j] > 0 or pair == {W, HS}:
            continue
        ident = "pair/" + "/".join(sorted(pair)) + "/k_ij"
        if pair == {W, H2S}:
            node = base.salt.law_node(ident, *binary, base.TREF, base.SOURCE)
        else:
            value = float(arm == "S1-transfer" and pair == {ah, HS})
            node = base.salt.k_node(
                doc,
                ident,
                value,
                {"source_id": "stage0b", "locator": f"#453 Stage 3 {arm}"},
            )
        base.salt.set_pair(doc, i, j, node)
    mixture = base.mixture(doc, list(ids))
    assert set(mixture.component_ids) == set(ids)
    # Compare the actual Engine document to the full Fit A, including inactive carbon
    # records. The seven-species mixture controls which records participate in the solve.
    bound = document_mapping(mixture.parameters)
    for key, records in frozen.items():
        if key in ("components", "pairs", "sources"):
            assert bound[key][: len(records)] == records, key
        else:
            assert bound[key] == records, key
    reactions = []
    for r in original["reactions"]["aqueous"]:
        if r["name"] not in ("R1", "R5" if amine == "MEA" else "DEA-dissociation"):
            continue
        nu = {i: n for i, n in r["stoichiometry"].items() if n}
        rx = eq.Reaction(
            nu,
            name=r["name"],
            correlation=eq.ReactionLogPolynomial(**r["correlation"]),
            reference=eq.ReactionReference(
                getattr(eq.ReferenceSourceBasis, r["reference"]["source_basis"]),
                r["reference"]["reference_pressure_pa"],
            ),
        )
        assert rx.stoichiometry == nu and set(nu) <= set(ids)
        assert all(getattr(rx.correlation, k) == v for k, v in r["correlation"].items())
        assert (
            rx.reference.reference_pressure_pa
            == r["reference"]["reference_pressure_pa"]
        )
        assert rx.reference.source_basis.name == r["reference"]["source_basis"]
        reactions.append(rx)
    reactions.append(base.base()[2][-1])
    assert (
        len(reactions) == 3 and reactions[-1].reference.reference_pressure_pa == 100000
    )
    assert (
        reactions[-1].reference.source_basis.name == "RawMoleFractionInfiniteDilution"
    )
    ref = eq.NeutralReference(
        solvent=W,
        standard_molality_mol_per_kg=1.0,
        solute_molality_ratios={i: 0.125 for i in ids if i != W},
    )
    assert sum(z[i] * ratio for i, ratio in ref.solute_molality_ratios.items()) == 0
    return mixture, reactions, ref, z


def evaluate_group(task):
    arm, mode, rows = task
    amine = rows[0]["amine"]
    a = AMINES[amine]
    ah = "protonated-" + a
    mix, reactions, ref, z = model(amine, arm)
    ids = mix.component_ids
    vapor = (W, a, H2S)
    water = 1 / masses(amine)[W]
    evaluated = []
    start = None
    for state in sorted(rows, key=lambda r: r["loading"]):
        m, alpha, T = (state[k] for k in ("molality", "loading", "T_K"))
        acid = m * alpha
        extent = 0.9 * min(m, acid)
        amounts = {
            W: water,
            a: m - extent,
            H2S: acid - extent,
            ah: extent,
            HS: extent,
            H: 1e-8,
            OH: 1e-8,
        }
        feed = eq.Amounts({W: water, a: m, H2S: acid})
        seeds = [("continuation", start)] if start else []
        seeds.append(
            (
                "stoichiometric",
                (
                    1e5 * (0.5 + 5 * alpha),
                    {i: v / sum(amounts.values()) for i, v in amounts.items()},
                    {W: 0.1, a: 1e-4, H2S: 0.8999},
                ),
            )
        )
        outside = [
            r.name
            for r in reactions
            if not r.correlation.temperature_min <= T <= r.correlation.temperature_max
        ]
        row = dict(
            **state,
            arm=arm,
            role="prediction" if arm == "B3" else "diagnostic",
            outside_reaction_range=" | ".join(outside),
            status="unavailable",
            loading_band=stage1.loading_band(alpha),
        )
        row["evaluation"] = mode
        active = reactions
        if mode == "range_extrapolation":
            assert outside
            active = []
            for reaction in reactions:
                r = copy(reaction)
                law = reaction.correlation
                fields = (
                    "a",
                    "b",
                    "c",
                    "d",
                    "e",
                    "f",
                    "reference_temperature",
                    "temperature_min",
                    "standard_state_id",
                )
                r.correlation = eq.ReactionLogPolynomial(
                    **{k: getattr(law, k) for k in fields},
                    temperature_max=max(T, law.temperature_max),
                )
                active.append(r)
        history, messages = [], set()
        for name, (p, x, y) in seeds:
            problem = eq.Problem(
                T=T,
                P=eq.Free(p),
                feed=feed,
                phases=[
                    eq.Phase("L", kind="liquid", support=ids, composition_guess=x),
                    eq.Phase(
                        "V",
                        kind="vapor",
                        support=vapor,
                        amount=eq.Pinned(0.0),
                        composition_guess=y,
                    ),
                ],
                reactions=active,
                neutral_reference=ref,
            )
            with warnings.catch_warnings(record=True) as emitted:
                warnings.simplefilter("always", base.DomainWarning)
                try:
                    res = eq.solve_equilibrium(mix, problem)
                except s.epcsaft.ParameterError as exc:
                    if not outside or "outside reaction correlation" not in str(exc):
                        raise
                    history.append(str(exc))
                    break
            messages.update(str(w.message) for w in emitted)
            history.append(name + ": " + res.message)
            residual = max(
                (abs(v) for v in res.classified_residuals if isfinite(v)), default=None
            )
            if res.pressure is None:
                row.setdefault("max_scaled_residual", residual)
                continue
            x = dict(zip(ids, res.phase_mole_fractions(0), strict=True))
            y = dict(zip(ids, res.phase_mole_fractions(1), strict=True))
            liq, vap = res.amounts
            row.update(
                status="passed"
                if res.success and res.requested_tolerance_met
                else "missed",
                max_scaled_residual=residual,
                p_total_pred_Pa=res.pressure,
                p_H2S_pred_Pa=res.pressure * y[H2S],
                y_H2S=y[H2S],
                x_H2S=x[H2S],
                x_HS=x[HS],
                acid_as_HS_fraction=liq * x[HS] / acid,
                sulfur_balance_mol=liq * (x[H2S] + x[HS]) - acid,
                amine_balance_mol=liq * (x[a] + x[ah]) - m,
                charge_balance_mol=liq * sum(z[i] * x[i] for i in ids),
                vapor_amount_mol=vap,
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", base.DomainWarning)
                trace, connected = dilute_vapor_connection(
                    mix, T, [y[i] for i in ids], res.molar_densities[1]
                )
            row.update(
                vapor_connected_to_dilute=connected,
                min_vapor_dP_drho=min(trace["dP_drho"]),
                rho_V_mol_m3=res.molar_densities[1],
                rho_L_mol_m3=res.molar_densities[0],
                requested_tolerance_met=res.requested_tolerance_met,
            )
            if not connected:
                row["status"] = "missed"
            if row["status"] == "passed":
                start = res.pressure, x, {i: y[i] for i in vapor}
                break
        if "p_H2S_exp_Pa" in row and "p_H2S_pred_Pa" in row:
            row["relative_error_pct"] = 100 * (
                row["p_H2S_pred_Pa"] / row["p_H2S_exp_Pa"] - 1
            )
        row.update(
            solver_attempts=" | ".join(history),
            domain_warnings=" | ".join(sorted(messages)),
        )
        evaluated.append(row)
    return evaluated


def stability(row):
    amine = row["amine"]
    mix, reactions, ref, _ = model(amine, "B3")
    a = AMINES[amine]
    m, alpha = row["molality"], row["loading"]
    p = row.get("p_total_pred_Pa")
    report = dict(case=row["case"], status="unavailable", P_Pa=p)
    if row["status"] != "passed":
        return report
    nhs = m * alpha * row["acid_as_HS_fraction"]
    feed = {W: 1 / masses(amine)[W], a: m, H2S: m * alpha}
    amounts = {
        **feed,
        a: m - nhs,
        H2S: m * alpha - nhs,
        HS: nhs,
        "protonated-" + a: nhs,
        H: 1e-8,
        OH: 1e-8,
    }
    liquid = eq.Phase(
        "L",
        kind="liquid",
        support=mix.component_ids,
        composition_guess={i: v / sum(amounts.values()) for i, v in amounts.items()},
    )
    parent = eq.Problem(
        T=row["T_K"],
        P=p,
        feed=eq.Amounts(feed),
        phases=[liquid],
        reactions=reactions,
        neutral_reference=ref,
    )
    res = eq.solve_equilibrium(mix, parent)
    report["parent_message"] = res.message
    if not res.requested_tolerance_met:
        return report
    opts = eq.StabilityOptions()
    template = parent._native(mix).phases[0]
    opts.trials = [assemblage_phase(template, "L2", "Liquid", template.support)]
    opts.plane_value_errors = True
    result = eq.stability_test(eq.compile_problem(mix, parent), res, opts)
    records = trials(result)
    status = (
        "passed"
        if no_descent(result.completed, records)
        else ("missed" if any(t["descent"] for t in records) else "unavailable")
    )
    return report | dict(
        status=status,
        completed=result.completed,
        message=result.message,
        trials=records,
    )


def dugas_check():
    pt = point("MEA", "PAS-prime")
    spec = fit.route_for(mea.FIT_SETS["reported"]).bind(pt)
    template = next(
        p
        for p in spec.problems.values()
        if p.reactions and len(p.phases) == 2 and p.feed.values.get("carbon-dioxide")
    )
    obs = read_csv(HERE.with_name("mea-loading-error") / "dugas.csv")
    records = []
    for row in (r for r in obs if r["arm"] == "PAS-prime" and r["selected"] == "True"):
        feed = {
            W: 1 / masses("MEA")[W],
            AMINES["MEA"]: 7.0,
            "carbon-dioxide": 7 * float(row["loading_mol_CO2_per_mol_MEA"]),
        }
        problem = pas.make_bubble_problem(template, float(row["T_K"]), feed)
        res = pas.solve_with_fallback(spec.model, problem)
        reference = float(row["predicted_Pa"])
        pred = (
            None
            if res.pressure is None
            else res.pressure
            * res.phase_mole_fractions(1)[
                spec.model.component_ids.index("carbon-dioxide")
            ]
        )
        status = (
            "unavailable"
            if pred is None
            else "passed"
            if res.requested_tolerance_met and round(pred) == round(reference)
            else "missed"
        )
        records.append(
            dict(
                case=row["identity"],
                reference_Pa=reference,
                replay_Pa=pred,
                status=status,
                message=res.message,
            )
        )
    assert len(records) == 6
    return records


def campaign(pool, rows, arm, mode="declared"):
    groups = defaultdict(list)
    for r in rows:
        if arm == "PAS-prime" and r["amine"] != "MEA":
            continue
        groups[r["amine"], r["source"], r["stock"], r["T_K"]].append(r)
    tasks = [(arm, mode, group) for group in groups.values()]
    return [row for block in pool.map(evaluate_group, tasks) for row in block]


def breakdown(rows):
    return {
        "/".join(keys): stage1.grouped(rows, keys)
        for keys in (
            ("arm", "amine"),
            ("arm", "amine", "source"),
            ("arm", "amine", "source", "stock"),
            ("arm", "amine", "T_K"),
            ("arm", "amine", "loading_band"),
            ("arm", "amine", "source", "stock", "T_K"),
        )
    }


def paired_shifts(rows):
    baseline = {
        r["case"]: r for r in rows if r["arm"] == "B3" and r["status"] == "passed"
    }
    groups = defaultdict(list)
    for row in rows:
        if (
            row["arm"] == "B3"
            or row["case"] not in baseline
            or row["status"] != "passed"
        ):
            continue
        groups[row["amine"], row["arm"]].append(
            row["p_H2S_pred_Pa"] / baseline[row["case"]]["p_H2S_pred_Pa"]
        )
    return [
        dict(
            amine=a,
            arm=arm,
            n=len(ratios),
            increased=sum(v > 1 for v in ratios),
            median_pressure_ratio=median(ratios),
        )
        for (a, arm), ratios in groups.items()
    ]


def main():
    from multiprocessing import get_context

    rows = measurements()
    sensitivity = []
    stocks = []
    for amine, concentration in (("MEA", 2.5), ("MEA", 5.0), ("DEA", 2.0)):
        label = str(concentration) + (" N" if amine == "MEA" else " kmol/m3")
        m295, rho295 = stock(amine, concentration, 295.0)
        m298, rho298 = stock(amine, concentration, 298.15)
        stocks.append(
            dict(
                amine=amine,
                stock=label,
                molality_298K=m298,
                density_298K_kg_m3=rho298,
                molality_295K=m295,
                density_295K_kg_m3=rho295,
            )
        )
        sensitivity.extend(
            r | {"molality": m295}
            for r in rows
            if r["amine"] == amine and r["stock"] == label
        )
    with get_context("fork").Pool(
        min(3, int(os.environ.get("AGENT_HEAVY_CORES", 3)))
    ) as pool:
        measured = [r for arm in ARMS for r in campaign(pool, rows, arm)]
        experiments = {r["case"]: r for r in rows}
        extrapolated = []
        for arm in ARMS:
            outside = [
                experiments[r["case"]]
                for r in measured
                if r["arm"] == arm and r["outside_reaction_range"]
            ]
            extrapolated.extend(campaign(pool, outside, arm, "range_extrapolation"))
        grid = campaign(pool, sweep(), "B3")
        estimated = campaign(pool, sensitivity, "B3", "stock_295K")
    full = [r for r in measured if not r["outside_reaction_range"]] + extrapolated
    assert len(full) == len(measured) and len(
        {(r["arm"], r["case"]) for r in full}
    ) == len(full)
    all_rows = measured + extrapolated + grid + estimated
    with (HERE / "results.csv").open("w") as f:
        w = csv.DictWriter(
            f, dict.fromkeys(k for r in all_rows for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(all_rows)
    tpd = [
        stability(r)
        for r in grid
        if (r["T_K"], r["loading"]) in ((313.15, 0.2), (353.15, 0.6), (393.15, 1.0))
    ]
    grid = [r | {"series": r["amine"]} for r in grid]
    mdea = json.loads((HERE.with_name("sour-gas-stage1") / "summary.json").read_text())
    summary = dict(
        wheel=stage1.declaration()[0]["engine"],
        fit_A_sha256={a: sha256(fit_path(a).read_bytes()).hexdigest() for a in AMINES},
        stock_conversion=stocks,
        declared=breakdown(measured),
        including_extrapolation=breakdown(full),
        extrapolation_only=stage1.grouped(extrapolated, ("arm", "amine")),
        stock_295K=stage1.grouped(estimated, ("amine", "stock")),
        sweep=stage1.grouped(grid, ("amine",)),
        monotonic_loading=stage1.monotonic(grid, "T_K", "loading"),
        monotonic_temperature=stage1.monotonic(grid, "loading", "T_K"),
        native_liquid_TPD=tpd,
        dugas_PAS_prime=dugas_check(),
        paired_pressure_shift=paired_shifts(measured),
        stage1_MDEA={
            arm: {k: mdea[arm][k] for k in ("by_role", "by_source")}
            for arm in ("B3", "S1")
        },
    )
    (HERE / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()

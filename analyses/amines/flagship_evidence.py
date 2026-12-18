"""#487. Fixed-vector evidence and retrospective MEA campaign comparisons.

Run with uv run --locked python -m analyses.amines.flagship_evidence STAGE.
The all stage stops before optimization. Only folds launches the eight starts.
"""

import argparse
import csv
import gzip
import hashlib
import importlib
import json
import math
import os
from collections import Counter, defaultdict
from copy import deepcopy
from functools import cache
from pathlib import Path

import numpy as np

from . import dea, fit, mea, phase, wheel
from .model import parameter_values, with_parameter_values
from epcsaft import equilibrium as eq, regression as reg

ROOT = wheel.ROOT
PROTO = Path(__file__).resolve().parent / "results/prototype"
SO = PROTO / "epcsaft-salting-out-co2-ion"
DEA = PROTO / "dea-stripper-extension"
OUT = PROTO.parent / "flagship/evidence"
SCRATCH = ROOT / ".pse-runs/flagship-evidence"
MANIFEST = "two-fold-manifests.json.gz"
VLE = ROOT / "data/reference/MEA/observations/vapor_liquid_equilibrium"
ARMS = ("P0", "PAS-prime", "PAS-prime-SO")


@cache
def study():
    return importlib.import_module(f"analyses.amines.results.prototype.{SO.name}.study")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def save(name, result):
    OUT.mkdir(parents=True, exist_ok=True)
    if name == "t2-exclusion-census.json":
        # Keep each census record on one diffable line within the tracked JSON cap.
        other = {k: v for k, v in result.items() if k != "rows"}
        body = json.dumps(
            other, indent=2, sort_keys=True, allow_nan=False
        ).removesuffix("\n}")
        records = ",\n".join(
            json.dumps(r, ensure_ascii=False, allow_nan=False) for r in result["rows"]
        )
        data = (body + ',\n  "rows": [\n' + records + "\n  ]\n}\n").encode()
    else:
        data = (
            json.dumps(result, indent=2, allow_nan=False, sort_keys=True) + "\n"
        ).encode()
    (OUT / name).write_bytes(
        gzip.compress(data, mtime=0) if name.endswith(".gz") else data
    )


def point(arm):
    return (
        fit.read(SO / "S2-B-point.json.gz")
        if arm == ARMS[-1]
        else study().controls()[arm]
    )


def metrics(rows, predicted="predicted"):
    y, p = np.array([(float(r["observed"]), float(r[predicted])) for r in rows]).T
    err = p - y
    rel = 100 * err[y != 0] / y[y != 0]
    return dict(
        n=len(y),
        mae=float(abs(err).mean()),
        rmse=float(np.sqrt(np.mean(err**2))),
        signed_mean=float(err.mean()),
        relative_n=len(rel),
        aard=float(abs(rel).mean()) if len(rel) else None,
        relative_bias=float(rel.mean()) if len(rel) else None,
    )


def heat_inputs():
    rd = study().readiness
    vin = {r["record_id"]: r for r in read(rd.VINJARAPU)}
    kim = {r["record_id"]: r for r in read(rd.KIM["kim"])}
    scales = {r["id"]: float(r["scale_J_mol_CO2"]) for r in read(rd.ARCIS)}
    for r in read(rd.OUT / "property-rows.csv"):
        if r["arm"] != "P0" or r["property"] != "Absorption enthalpy":
            continue
        key, source = r["identity"], r["source"]
        v, k = vin.get(key), kim.get(key)
        y = float(r["observed"])
        flags = (
            []
            if not k
            else [f for f in ("source_inconsistent", "first_120") if k[f] == "True"]
        )
        scale = scales.get(key)
        if k:
            scale = abs(y) * 10 * float(k["heat_uncertainty_relative_percent_reported"])
        if source == "Kim2014":
            # No tabulated uncertainties. Use the same relative heat scale as Kim 2007.
            scale = abs(y) * 22
        yield dict(
            identity=key,
            source=source,
            T_K=float(r["T_K"]),
            observed=y,
            pressure=float(v["system_pressure_bar"]) * 1e5
            if v
            else float(r["system_pressure_Pa"]),
            loading=float(v["CO2_loading_mol_per_mol_MEA"] if v else r["loading"]),
            previous_loading=float(r["previous_loading"] or 0),
            loading_ceiling=0.60 if source.startswith("Kim") else (1.59 if v else None),
            basis="semi-differential" if source.startswith("Kim") else "integral",
            fitted=r["role"] == "Original fitted",
            flags=" ".join(flags),
            near_zero=abs(y) < 10,
            scale_J_mol=scale,
            run=k["run"] if k else "",
        )


def heat_replay(endpoint, rows):
    spec = study().ROUTE.bind(endpoint)
    templates, _ = mea.pressure_inputs(mea.PRESSURE_INPUTS)
    return list(mea.heat_intervals(spec, endpoint["parameters"], templates, rows))


def rich_diagnosis(rows):
    s = study()
    base, endpoint = point("P0"), point(ARMS[-1])
    before, after = [parameter_values(p["parameters"]) for p in (base, endpoint)]
    spec = s.ROUTE.bind(endpoint)

    def bubble(a):
        return phase.stability_row(
            s.ROUTE, spec, dict(T=313.15, wt=0.30, a=a, c=1.0), 1.0
        ).pressure_reference

    def follow(path):
        seed = None
        for a, fraction in path:
            model = spec.model
            if fraction != 1:
                mapping = with_parameter_values(
                    endpoint["parameters"],
                    {
                        key: before.get(key, 0.0)
                        + fraction * (v - before.get(key, 0.0))
                        for key, v in after.items()
                        if v != before.get(key, 0.0)
                    },
                )
                model = s.model(mapping, spec.thermal)
            result = eq.solve_equilibrium(model, bubble(a), start=seed)
            row = dict(
                alpha=a,
                fraction=fraction,
                residual=result.convergence.residual,
                pressure_Pa=result.pressure,
                met=result.requested_tolerance_met,
                packing=list(result.packing_fractions),
            )
            if not row["met"]:
                yield dict(row, message=result.message)
                break
            seed = result
            yield row

    rich = sorted(
        (
            r
            for r in rows
            if r["identity"].startswith("vinjarapu2024_source_table4_")
            and r["end_loading"] >= 0.89
        ),
        key=lambda r: r["end_loading"],
    )
    loading = list(follow((i / 100, 1.0) for i in range(67, 160)))
    # Bracket the actual phase-kind boundary beyond the last converged step.
    # Use a one-mol MEA feed so the native CO2 bracket is also an alpha bracket.
    diagnostic = importlib.import_module(
        "analyses.paper2.packet-and-salting-out.diagnose_jou"
    )
    parent = next(
        p
        for p in spec.problems.values()
        if p.reactions and len(p.phases) == 2 and p.feed.values.get(s.CO2, 0) > 0
    )
    masses = {
        r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"]
        for r in endpoint["parameters"]["components"]
    }
    problem = s.low.make_bubble_problem(parent, 313.15, s.feed(masses, 0.30, 1.59), 3e6)
    attempts, end, _, _ = diagnostic.loading_path(problem, spec.model)
    checks = []
    for row in rich:
        a, P = row["end_loading"], row["pressure"]
        state = dict(T=row["T_K"], wt=0.3, a=a, c=1.0)
        fixed = phase.fixed_control(s.ROUTE, spec, state, P, None)
        split = fixed["liquid_vapor"]
        branch = list(follow((a, i / 20) for i in range(21)))
        b = next(
            (x["pressure_Pa"] for x in loading if x["alpha"] == a and x["met"]), None
        )
        checks.append(
            dict(
                identity=row["identity"],
                alpha=a,
                apparatus_Pa=P,
                bubble_Pa=b,
                bubble_minus_apparatus_Pa=None if b is None else b - P,
                direct=str(row[ARMS[-1] + "_diagnostic"]),
                disposition="bubble above apparatus pressure"
                if b is not None
                else "above the vapor-kind boundary on the continued bubble branch",
                parameter_continuation=branch,
                instability=fixed["instability"],
                feed_mol=fixed["feed_mol"],
                species=fixed["species"],
                parent_residual=max(map(abs, fixed["residuals"])),
                parent_closure=fixed["physical_checks_pass"],
                minimum_TPD_RT=fixed["minimum_trial"]["quantities"]["tpd_over_rt"],
                split_residual=max(map(abs, split["residuals"])),
                split={
                    k: split[k]
                    for k in (
                        "qualified",
                        "amounts_mol",
                        "vapor_connected",
                        "phases",
                        "physical_checks_pass",
                        "balances",
                        "Gibbs_decrease_over_RT_mol",
                        "numerical_error_over_RT_mol",
                    )
                },
            )
        )
    save(
        "vinjarapu-ultra-rich-diagnosis.json",
        dict(
            wheel=wheel.verify(),
            T_K=313.15,
            wt=0.30,
            arm=ARMS[-1],
            branch_search=attempts,
            branch_end=end,
            row_tolerance=1e-10,
            loading_continuation=loading,
            rows=checks,
            interpretation="The one-mol MEA continuation brackets vapor-kind refusal in mol CO2/mol MEA. The limiting pressure is not a bubble pressure at the three higher feeds. Independent fixed-pressure splits have lower Gibbs energy than the closed homogeneous feeds. This comparison does not establish global stability.",
        ),
    )
    assert len(checks) == 4 and all(
        c["split"]["qualified"] and c["parent_closure"] for c in checks
    )
    assert (
        end["boundary"]["condition"] == "VaporKindRefused"
        and end["below_boundary"]["tolerance_met"]
    )
    assert checks[0]["bubble_minus_apparatus_Pa"] > 0 and all(
        c["alpha"] > max(end["boundary"]["feed_bracket_co2_mol"]) for c in checks[1:]
    )


def caloric():
    inputs = list(heat_inputs())
    ledger = [dict(r) for r in inputs]
    for arm in ARMS:
        for out, r in zip(ledger, heat_replay(point(arm), inputs), strict=True):
            out[arm] = r["predicted"]
            out[arm + "_status"] = r["status"]
            out[arm + "_diagnostic"] = r["diagnostic"]
            out[arm + "_error"] = (
                None if r["predicted"] is None else r["predicted"] - r["observed"]
            )
    groups = defaultdict(list)
    for r in ledger:
        r["start_loading"] = r.pop("previous_loading")
        r["end_loading"] = r.pop("loading")
        r["common"] = all(r[a] is not None for a in ARMS)
        if r["common"]:
            groups[(r["source"], r["T_K"], r["fitted"])].append(r)
    write("mea-caloric-ledger.csv", ledger)
    save(
        "mea-caloric-summary.json",
        dict(
            wheel=wheel.verify(),
            requested=len(ledger),
            common=sum(r["common"] for r in ledger),
            unit="kJ released/mol CO2",
            near_zero="abs(observed) < 10 kJ/mol",
            pressure_unit="Pa",
            extrapolation="The organic reaction correlations are used beyond their original 323 K source limit in the hotter cohorts. Apparatus pressures exceed the nominal reference pressure.",
            interval_basis="Kim starts inferred from successive endpoints within run. All nonzero denominators retained.",
            dispositions={a: Counter(r[a + "_status"] for r in ledger) for a in ARMS},
            groups=[
                dict(
                    source=k[0],
                    T_K=k[1],
                    fitted=k[2],
                    **{a: metrics(v, a) for a in ARMS},
                )
                for k, v in groups.items()
            ],
        ),
    )
    rich_diagnosis(ledger)


def dea_packets():
    data = fit.read(DEA / "D0-observations.json.gz")
    rows = data["rows"]
    arcis, km, lawson = [], [], []
    for r in rows:
        group = r["group"]
        if group not in ("Arcis", "KM", "Lawson-394K"):
            continue
        assert r["status"] == "Available" and r["requested_tolerance_met"]
        md = dict(
            identity=r["identity"],
            T_K=r["T_K"],
            loading=r["loading"],
            arm="D0",
            source=group,
        )
        raw = r["row"]
        if group == "Arcis":
            arcis.append(
                dict(
                    md,
                    observed=-r["observed"] / 1000,
                    predicted=-r["value"] / 1000,
                    weight_fraction=raw["DEA_mass_fraction"],
                    P_Pa=r["measured_P_Pa"],
                    bubble_P_Pa=r["bubble_P_Pa"],
                    outlet=r["heat_phase"],
                    expanded_u_kJ_mol=raw["expanded_uncertainty_kJ_mol_CO2"],
                    extension_fit=r["T_K"] == 372.9 and r["loading"] <= 0.25,
                )
            )
        elif group == "KM":
            hot = r["T_K"] > 413.15
            dilute = raw["DEA_wt_percent"] == "10"
            flag = bool(r["data_flag"])
            km.append(
                dict(
                    md,
                    observed=r["observed"],
                    predicted=r["value"],
                    table=raw["table"],
                    source_row=raw["source_row"],
                    wt_percent=raw["DEA_wt_percent"],
                    total_kPa=raw["total_pressure_kPa"],
                    subtraction_flag=flag,
                    admitted=not (hot or dilute or flag),
                    screened_hot=hot and not flag,
                    cool_dilute=dilute and not hot,
                )
            )
        else:
            lawson.append(dict(md, observed=r["observed"], predicted=r["value"]))
    write("dea-459-arcis.csv", arcis)
    write("dea-459-kennard-meisen.csv", km)
    save(
        "dea-459-summary.json",
        dict(
            arm="D0 / reported Fit A only. Cohort admission refers to D1/D2.",
            wheel=data["wheel"],
            fingerprint=data["fingerprint"],
            arcis_basis="kJ released per mol injected CO2. The source denominator (injected or absorbed) is unresolved. Vapor is allowed when bubble pressure exceeds apparatus pressure.",
            KM_basis="Printed total minus unloaded solvent pressure vs model yCO2 P (Pa). Subtraction flags overlap stock cuts.",
            arcis_322=metrics([r for r in arcis if r["T_K"] == 322.5]),
            arcis_373=metrics([r for r in arcis if r["T_K"] == 372.9]),
            arcis_373_high=metrics(
                [r for r in arcis if r["T_K"] == 372.9 and not r["extension_fit"]]
            ),
            KM_all=metrics(km),
            KM={
                k: metrics([r for r in km if r[k]])
                for k in ("admitted", "screened_hot", "cool_dilute", "subtraction_flag")
            },
            Lawson_direct_Pa=lawson,
            Lawson_394=metrics(lawson),
        ),
    )
    return {r["identity"]: r["value"] for r in rows if r["group"] == "Carson"}


def carson():
    reference = dea_packets()
    declaration = dea.FIT_SETS["reported"]
    endpoint, _ = fit.retained_endpoint(declaration)
    route = fit.route_for(declaration)
    assert isinstance(route, dea.RepairedDEA)
    spec = route.bind(endpoint)
    mass = {
        r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"]
        for r in endpoint["parameters"]["components"]
    }
    source = read(ROOT / "data/reference/DEA/Carson2000_Table2_DEA.csv")
    inputs = read(ROOT / "analyses/dea_transfer/inputs/carson-2000.csv")
    obs, curves, stocks = [], [], []
    for w in (0.1, 0.2, 0.3):
        water = mass[dea.DIETHANOLAMINE] / mass[dea.WATER] * (1 - w) / w
        stock = []
        for raw, r in zip(source, inputs, strict=True):
            if float(raw["DEA_mass_fraction"]) != w:
                continue
            x = float(raw["x_CO2"])
            alpha = float(r["alpha"])
            assert math.isclose(x * (1 + water) / (1 - x), alpha, rel_tol=1e-10)
            assert (
                raw == json.loads(r["source"])
                and float(r["P"]) == 101325
                and float(r["T"]) == 298.15
            )
            stock.append(
                dict(
                    identity=r["identity"],
                    weight_fraction=w,
                    run=raw["run"],
                    x_CO2=x,
                    loading=alpha,
                    observed=-float(r["observed"]) / 1000,
                )
            )
        stock.sort(key=lambda r: r["loading"])
        a = np.array([r["loading"] for r in stock])
        assert a.min() > 0
        grid = sorted(set(a) | set(np.linspace(a.min(), a.max(), 101)))
        values = {}
        for alpha in grid:
            state = dict(T=298.15, P=101325.0, alpha=float(alpha), water=water)
            observation = reg.addition_enthalpy(
                spec.parameters,
                spec.problem("zero-liquid", state),
                spec.problem("loaded-liquid", state),
                {"carbon-dioxide": 1.0},
                float(alpha),
                state["T"],
                state["P"],
                phase="vapor",
                observed=0.0,
                form="difference",
                scale=1000.0,
            )
            prediction = reg.predict(spec.model, observation)
            if (
                prediction.status.name != "Available"
                or not prediction.requested_tolerance_met
            ):
                raise RuntimeError((state, prediction.message))
            values[alpha] = -prediction.value / 1000
            curves.append(
                dict(weight_fraction=w, loading=alpha, predicted=values[alpha])
            )
        for r in stock:
            r["predicted"] = values[r["loading"]]
            r["error"] = r["predicted"] - r["observed"]
            assert math.isclose(
                r["predicted"], -reference[r["identity"]] / 1000, rel_tol=1e-8
            )
        obs.extend(stock)
        slopes = np.diff(list(values.values())) / np.diff(grid)
        stocks.append(
            dict(
                weight_fraction=w,
                **metrics(stock),
                first=stock[0],
                last=stock[-1],
                positive_errors=sum(r["error"] > 0 for r in stock),
                slope_range=[float(slopes.min()), float(slopes.max())],
                linear_slopes={
                    k: float(np.polyfit(a, [r[k] for r in stock], 1)[0])
                    for k in ("observed", "predicted")
                },
            )
        )
    write("dea-carson-curves.csv", curves)
    write("dea-carson-observations.csv", obs)
    save(
        "dea-carson-summary.json",
        dict(
            wheel=wheel.verify(),
            arm="RepairedDEA Fit A",
            basis="Integral kJ released per mol CO2 from zero loading, vapor reference",
            T_K=298.15,
            P_Pa=101325,
            stocks=stocks,
            aggregate=metrics(obs),
        ),
    )
    assert len(obs) == len(reference) == 50 and round(metrics(obs)["aard"], 2) == 1.29


def offstock(row):
    return (
        row["source"] in ("Hilliard2008", "Aronu2011")
        and abs(row["MEA_mass_fraction"] - 0.30) > 0.05
    )


def loading_sigma(r, alpha, method):
    source = r["source"]
    if source in ("Aronu2011", "Xu2011"):
        return 0.01
    if source in ("Hilliard2008", "Mamun2005", "Jou1995"):
        return alpha * (0.03 if method == "BaCO3 only" else 0.02)
    if source == "Tong2012":
        return 0.006
    if source == "Idris2014":
        return float(r["coordinates"]["CO2_loading_uncertainty"])
    if source == "Wagner2013":
        idx = int(r["identity"].split("-")[-2]) - 1
        w = read(VLE / "Wagner_2013_VLE.csv")[idx]
        return float(w["CO2_loading_uncertainty_reported"]) / float(
            w["MEA_concentration_reported"]
        )
    raise ValueError(source)


def pressure_scales():
    s = study()
    spec = s.ROUTE.bind(point("P0"))
    fitted, inv, templates = s.pressure_input(spec)
    old = {r["identity"]: r for r in read(s.LOADING / "pressure-scales.csv")}
    extra, errors = [], {}
    for key, r in inv.items():
        if key not in old and not offstock(r):
            continue
        ref = old.get(key, {})
        a = float(ref.get("loading", r["loading"]))
        sigma = loading_sigma(r, a, ref.get("Jou_loading_method"))
        pressures = []
        for offset in (-5e-5, 5e-5):
            record = s.record_for(
                spec, r, next(iter(fitted.values())), templates, a + offset
            )
            pred = reg.predict(spec.model, spec.observation(record))
            if pred.status.name != "Available" or not pred.requested_tolerance_met:
                raise RuntimeError((key, offset, pred.message))
            pressures.append(pred.value)
        slope = (math.log(pressures[1]) - math.log(pressures[0])) / 1e-4
        scale = math.hypot(0.30, sigma * slope)
        if ref:
            assert math.isclose(sigma, float(ref["loading_uncertainty"])), key
            errors[key] = abs(scale / float(ref["scale"]) - 1)
        else:
            extra.append(
                dict(
                    identity=key,
                    source=r["source"],
                    wt=r["MEA_mass_fraction"],
                    T_K=r["T_K"],
                    loading=a,
                    observed=r["observed"],
                    sigma=sigma,
                    minus_Pa=pressures[0],
                    plus_Pa=pressures[1],
                    slope=slope,
                    scale=scale,
                    weight=1 / scale**2,
                )
            )
    return extra, errors


def isotherms():
    data = defaultdict(list)
    for source in (
        "Aronu",
        "Idris",
        "Hilliard",
        "Jou",
        "Ma'mun",
        "Xu",
        "Tong",
        "Wagner",
        "Dugas",
    ):
        (path,) = VLE.glob(source.replace("'", "") + "_????_VLE.csv")
        for r in read(path):
            if "CO2_pressure" in r:
                if float(r["MEA_weight_fraction"]) != 0.30:
                    continue
                t = float(r.get("temperature_series_C") or r["temperature"]) + 273.15
                a, p = float(r["CO2_loading"]), float(r["CO2_pressure"])
                up, ua = 0.02, 0.02 * a
                if source == "Jou":
                    up, ua = 0.0, 0.03 * a
                elif source == "Xu":
                    up = ua = 0.0
                elif source == "Idris":
                    up, ua = (
                        float(r["CO2_pressure_uncertainty"]) / p,
                        float(r["CO2_loading_uncertainty"]),
                    )
            else:
                t = float(r["temperature_reported"]) + (
                    273.15 if r["temperature_unit"] == "°C" else 0.0
                )
                a, p = (
                    float(r["CO2_loading_reported"]),
                    float(r["CO2_pressure_reported"]),
                )
                if source == "Wagner":
                    if r["CO2_pressure_unit"] != "kPa":
                        continue
                    m = float(r["MEA_concentration_reported"])
                    a /= m
                    up, ua = (
                        max(0.02, 0.4 / p),
                        math.hypot(
                            0.001 * a, float(r["CO2_loading_uncertainty_reported"]) / m
                        ),
                    )
                elif source == "Tong":
                    up, ua = (
                        float(r["measurement_pressure_standard_uncertainty_reported"])
                        / p,
                        0.006,
                    )
                else:
                    p /= 1000
                    up, ua = 0.05, 0.05 * a
            for nominal in (313, 333, 373, 393):
                if abs(t - nominal - 0.15) <= 2:
                    data[source, nominal].append((a, p, up, ua))
    return {k: sorted(v) for k, v in data.items()}


def bracket(A, B, low, high):
    for a, p, up, ua in A:
        if not low <= a <= high:
            continue
        left = max((r for r in B if r[0] <= a), default=None)
        right = min((r for r in B if r[0] >= a), default=None)
        if not left or not right:
            continue
        if left[0] == right[0]:
            right = min(r for r in B if r[0] > a)
        slope = math.log(right[1] / left[1]) / (right[0] - left[0])
        f = (a - left[0]) / (right[0] - left[0])
        ratio = p / (left[1] * math.exp(slope * (a - left[0])))
        u = math.hypot(
            up,
            slope * ua,
            (1 - f) * left[2] + f * right[2],
            slope * ((1 - f) * left[3] + f * right[3]),
        )
        yield dict(
            alpha=a,
            p_kPa=p,
            bracket=[left[0], right[0]],
            ratio=ratio,
            delta=math.log(ratio) / slope,
            u=u,
            within=abs(math.log(ratio)) <= 2 * u,
        )


def reconciliation():
    data = isotherms()
    report = ROOT / "docs/scientific/research/mea-vle-reconciliation.md"
    pairs, details = [], []
    for line in report.read_text().splitlines():
        if not line.startswith("| ") or " → " not in line or line.startswith("| A →"):
            continue
        label, *fields = [s.strip() for s in line.strip("|").split("|")]
        A, B = label.split(" → ")
        rich = len(fields) == 4
        T = 313 if rich else int(fields.pop(0))
        region = "rich" if rich else "absorber" if T < 350 else "stripper"
        limits = (
            (0.5, 0.6)
            if rich
            else (0.35, 0.50)
            if T < 350
            else (0.15, 0.5)
            if T == 393
            else (0.0, 2.0)
        )
        rows = list(bracket(data[A, T], data[B, T], *limits))
        ratio, delta = [
            float(np.median([r[k] for r in rows])) for k in ("ratio", "delta")
        ]
        within = sum(r["within"] for r in rows)
        n, x, y, c = fields
        matched = (
            len(rows) == int(n)
            and round(ratio, 2) == float(x)
            and round(delta, 3) == float(y.replace("−", "-"))
            and c == f"{within}/{len(rows)}"
        )
        pairs.append(
            dict(
                region=region,
                A=A,
                B=B,
                T_K=T,
                n=len(rows),
                median_ratio=ratio,
                median_delta=delta,
                within_2u=within,
                matched=matched,
            )
        )
        details.append(dict(pairs[-1], observations=rows))
    dual = next(
        r
        for r in read(study().LOADING / "jou-dual-loadings.csv")
        if float(r["observed_Pa"]) == 604
    )
    sensitivity = {
        k: next(bracket([(float(dual[k]), 0.604, 0.0, 0.0)], data["Aronu", 313], 0, 1))[
            "ratio"
        ]
        for k in ("alpha_gc", "alpha_retained", "alpha_baco3")
    }
    write("t3-interlab-reconciliation.csv", pairs)
    save(
        "t3-interlab-reconciliation.json",
        dict(
            pairs=details,
            Jou_604_Pa=sensitivity,
            reference=str(report.relative_to(ROOT)),
            uncertainty="Conditional log-pressure screen. Aronu borrows Ma'mun 2% on pressure and loading. Jou uses 3% loading from below 0.3 and no pressure term. Xu uses partner only. Tong uses total-pressure error. Wagner combines both molalities.",
        ),
    )
    assert len(pairs) == 30 and all(r["matched"] for r in pairs), [
        r for r in pairs if not r["matched"]
    ]


HOLD = {"A": ("Aronu2011", "Arcis2011"), "B": ("Hilliard2008", "Kim2007", "Kim2014")}
ANCHOR_COST = 201.03429882769836


def stock(row):
    w = float(row["MEA_mass_fraction"])
    return min((0.15, 0.175, 0.3, 0.4, 0.45), key=lambda x: abs(w - x))


def original():
    s = study()
    scales = {r["identity"]: r for r in read(s.LOADING / "pressure-scales.csv")}
    for r in read(s.LOADING / "objective-residuals.csv"):
        if r["arm"] != "PAS-prime" or r["selected"] != "True":
            continue
        key = r["identity"]
        kind = "heat" if r["constructor"] == "addition_enthalpy" else r["kind"]
        term = dict(
            identity=key,
            group=r["group"],
            kind=kind,
            observed=float(r["observed"]),
            weight=float(r["weight"]),
            form=r["residual_form"],
        )
        if key in scales:
            ref = scales[key]
            term.update(
                source=ref["source"],
                loading=float(ref["loading"]),
                rebuild=ref["loading"] != ref["retained_loading"]
                or ref["group"] != "existing fitted",
                series=ref["source"] + ":0.3",
            )
        elif kind == "heat":
            term.update(source="Vinjarapu2024", series="Vinjarapu2024:313.15")
        else:
            term.update(source="Hilliard2008" if r["group"] == "Cp" else r["group"])
        yield term


def inputs_for(fold, extra):
    for r in extra:
        if r["source"] in HOLD[fold]:
            continue
        aronu = r["source"] == "Aronu2011"
        yield dict(
            identity=r["identity"],
            source=r["source"],
            kind="partial_pressure",
            group="absorber" if aronu else "common149",
            form="log_ratio",
            series=f"{r['source']}:{stock(dict(MEA_mass_fraction=r['wt']))}",
            loading=float(r["loading"]),
            observed=float(r["observed"]),
            weight=float(r["weight"]),
            rebuild=True,
        )
    for r in heat_inputs():
        if r["source"] not in HOLD["B" if fold == "A" else "A"][1:] or r["flags"]:
            continue
        if r["loading_ceiling"] and r["loading"] > r["loading_ceiling"]:
            continue
        yield dict(
            identity=r["identity"],
            source=r["source"],
            kind="heat",
            group="common149",
            series=f"{r['source']}:{r['T_K']}:{r['run']}",
            weight=1.0,
            form="difference",
            observed=-1000 * r["observed"],
            interval=r,
        )


def strata(terms):
    groups = defaultdict(list)
    for r in terms:
        groups[r["group"] + "/" + r["kind"]].append(r)
    return groups


def totals(terms):
    return {k: math.fsum(r["weight"] for r in v) for k, v in strata(terms).items()}


def designs(extra):
    base = list(original())
    result = {}
    for fold, held in HOLD.items():
        restricted = [r for r in base if r["source"] not in held]
        expanded = deepcopy(restricted) + list(inputs_for(fold, extra))
        weights = totals(restricted)
        for name, terms in strata(expanded).items():
            if len(terms) == len(strata(restricted)[name]):
                continue
            blocks = defaultdict(list)
            for r in terms:
                blocks[r["series"]].append(r)
            for block in blocks.values():
                factor = (
                    weights[name] / len(blocks) / math.fsum(r["weight"] for r in block)
                )
                for r in block:
                    r["weight"] *= factor
        assert all(
            math.isclose(totals(expanded)[k], v, rel_tol=1e-14)
            for k, v in weights.items()
        )
        result[fold] = dict(
            held_out=held,
            restricted=restricted,
            expanded=expanded,
            weights={
                k: totals(v)
                for k, v in (("restricted", restricted), ("expanded", expanded))
            },
        )
    return result


def heat_observation(spec, term):
    r = term["interval"]
    example = next(
        x
        for x in spec.inputs["observations"]["fitted"]
        if x["constructor"] == "addition_enthalpy"
    )
    parent = spec.problems[example["initial"]]
    mass = {
        x["component_id"]: x["fixed"]["molar_mass"]["value"]["magnitude"]
        for x in spec.inputs["endpoint"]["components"]
    }

    def liquid(a):
        return eq.Problem(
            T=r["T_K"],
            P=r["pressure"],
            feed=eq.Amounts(study().feed(mass, 0.3, a)),
            phases=[eq.Phase("L", kind="liquid", support=mea.COMPONENT_IDS)],
            reactions=parent.reactions,
            neutral_reference=parent.neutral_reference,
        )

    a, b = r["previous_loading"], r["loading"]
    return reg.addition_enthalpy(
        spec.parameters,
        liquid(a),
        liquid(b),
        {"carbon-dioxide": 1.0},
        b - a,
        r["T_K"],
        r["pressure"],
        phase="vapor",
        observed=term["observed"],
        form="difference",
        scale=r["scale_J_mol"],
    )


def observations(spec, terms):
    s = study()
    fitted, inv, templates = s.pressure_input(spec)
    native = {r["identity"]: r for r in spec.inputs["observations"]["fitted"]}
    for r in terms:
        key = r["identity"]
        if "interval" in r:
            yield heat_observation(spec, r)
            continue
        record = (
            s.record_for(
                spec, inv[key], next(iter(fitted.values())), templates, r["loading"]
            )
            if r.get("rebuild")
            else native[key]
        )
        assert math.isclose(
            r["observed"], record["arguments"]["observed"], rel_tol=1e-10
        )
        yield spec.observation(record)


class Objective:
    """Same native derivatives and bounded physical finite differences as #463."""

    def __init__(self, terms, endpoint=None):
        self.terms = terms
        self.point = endpoint or point(ARMS[-1])
        self.spec = study().ROUTE.bind(self.point)
        self.chart = self.spec.coordinates()
        self.physical = study().Physical(self.spec, self.point)
        self.obs = list(observations(self.spec, terms))
        self.y = np.array([r["observed"] for r in terms])
        self.scale_y = np.array([o.scale for o in self.obs])
        self.log = np.array([r["form"] == "log_ratio" for r in terms])
        self.weight = np.sqrt([r["weight"] for r in terms])
        self.origin, self.scale, lo, hi = np.array(
            [[q["origin"], q["scale"], *q["bounds"]] for q in self.point["coordinates"]]
        ).T
        self.bounds = ((lo - self.origin) / self.scale, (hi - self.origin) / self.scale)
        self.last = None

    def start(self, label):
        if label == "S2-B":
            return np.zeros(len(self.origin))
        p0 = parameter_values(point("P0")["parameters"])
        values = np.array(
            [p0.get(q["identity"], 0.0) for q in self.point["coordinates"]]
        )
        return np.clip((values - self.origin) / self.scale, *self.bounds)

    def endpoint(self, u):
        p = deepcopy(self.point)
        values = self.origin + self.scale * u
        p["parameters"] = study().apply_coordinates(self.point, values)
        for q, v in zip(p["coordinates"], values, strict=True):
            q["origin"] = float(v)
        return p

    def physical_r(self, u):
        mapping = study().apply_coordinates(self.point, self.origin + self.scale * u)
        rows = list(self.physical.rows(study().model(mapping, self.spec.thermal)))
        if any(r["status"] != "Available" for r in rows):
            raise RuntimeError([r for r in rows if r["status"] != "Available"])
        return study().residuals(rows, ("Hc",))

    def evaluate(self, u):
        if self.last is None or not np.array_equal(self.last[0], u):
            n = reg.differentiate(
                self.spec.parameters,
                self.chart,
                self.obs,
                optimizer=u,
                thermochemistry=self.spec.thermal,
            )
            failed = [
                r["identity"]
                for r, s in zip(self.terms, n.statuses, strict=True)
                if s.name != "Available"
            ]
            p = np.asarray(n.predictions)
            if failed or not np.all(np.isfinite(p)) or np.any(p[self.log] <= 0):
                raise ValueError((failed, n.first_numerical_failure))
            rr = (p - self.y) / self.scale_y
            rr[self.log] = np.log(p[self.log] / self.y[self.log])
            jac = np.asarray(n.residual_optimizer_gradient).reshape(len(rr), len(u))
            self.last = (
                u.copy(),
                np.r_[rr * self.weight, self.physical_r(u)],
                jac * self.weight[:, None],
            )
        return self.last[1]

    def jac(self, u):
        from scipy.optimize._numdiff import approx_derivative

        residual = self.evaluate(u)
        diff = approx_derivative(
            self.physical_r,
            u,
            method="2-point",
            abs_step=2e-4,
            bounds=self.bounds,
            f0=residual[len(self.obs) :],
        )
        return np.vstack((self.last[2], diff))


def anchor():
    obj = Objective(list(original()))
    rr = obj.evaluate(obj.start("S2-B"))
    cost = float(rr @ rr / 2)
    return dict(
        cost=cost,
        relative_error=abs(cost / ANCHOR_COST - 1),
        native=len(obj.obs),
        Wong=len(obj.physical.wong),
        N2O=len(obj.physical.n2o),
        terms=len(rr),
        wheel=wheel.verify(),
        engine_commit=wheel.engine_commit(),
        endpoint=fit.fingerprint(obj.point),
        reference=ANCHOR_COST,
        passed=len(rr) == 469 and math.isclose(cost, ANCHOR_COST, rel_tol=1e-10),
    )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze(extra, errors):
    write("offstock-pressure-scales.csv", extra)
    scales = dict(
        wheel=wheel.verify(),
        reference=fit.fingerprint(point("P0")),
        sha256=digest(OUT / "offstock-pressure-scales.csv"),
        h=0.00005,
        n=len(extra),
        counts=Counter(str(stock(dict(MEA_mass_fraction=r["wt"]))) for r in extra),
        reference_n=len(errors),
        max_relative_error=max(errors.values()),
        tolerance=1e-8,
        retained_sha256=digest(study().LOADING / "pressure-scales.csv"),
    )
    save("offstock-pressure-scales.json", scales)
    if (
        len(errors) != 157
        or scales["max_relative_error"] > scales["tolerance"]
        or len(extra) != 94
    ):
        raise ValueError(scales)
    design = designs(read(OUT / "offstock-pressure-scales.csv"))
    s = study()
    spec = s.ROUTE.bind(point(ARMS[-1]))
    inv = s.pressure_input(spec)[1]
    for fold, plan in design.items():
        plan["test_ids"] = sorted(
            [key for key, r in inv.items() if r["source"] in HOLD[fold]]
            + [r["identity"] for r in heat_inputs() if r["source"] in HOLD[fold]]
            + [r["identity"] for r in original() if r["group"] == "Cp" and fold == "B"]
        )
        for arm in ("restricted", "expanded"):
            keys = [r["identity"] for r in plan[arm]]
            assert len(keys) == len(set(keys)) and set(keys).isdisjoint(
                plan["test_ids"]
            )
    assert set(design["A"]["test_ids"]).isdisjoint(design["B"]["test_ids"])
    save(
        MANIFEST,
        dict(
            folds=design,
            wheel=wheel.verify(),
            scales_sha256=scales["sha256"],
            anchor_sha256=digest(OUT / "s2b-anchor-gate.json"),
            chart=point(ARMS[-1])["coordinates"],
            physical=dict(
                Wong=29,
                N2O=23,
                log_scale=0.30,
                weight=1.0,
                Wong_sha256=digest(s.WONG),
                N2O_sha256=digest(s.N2O),
            ),
            weights="Equal series shares in augmented group/kind strata, proportional to original weights within series. Off-stock Aronu and Hilliard share their nominal pressure strata, irrespective of temperature. Heat scales use Arcis F4 and Kim 2007 2.2% (borrowed for Kim 2014).",
            exposure="Retrospective incremental tests. R4/R5 adoption reviewed 36 Aronu and 30 Hilliard pressures plus Kim heat. See 016e0330f45651d51746f7ad609f42b5cc25ce81 analyses/mea_parameter_bundle/results/reaction-temperature-fit/{README.md,full-validation-targets.csv} and analyses/evidence-map.qmd. P0 saw Hilliard pressure and Cp. S2-B saw both pressure campaigns, Hilliard Cp and fixed-vector caloric assessment informed study design. No independent model-selection claim.",
        ),
    )


def prefit():
    import time

    gate = anchor()
    save("s2b-anchor-gate.json", gate)
    if not gate["passed"]:
        raise ValueError(gate)
    freeze(*pressure_scales())
    terms = fit.read(OUT / MANIFEST)["folds"]["A"]["restricted"]
    obj = Objective(terms)
    u = obj.start("S2-B")
    t = time.monotonic()
    residual = obj.evaluate(u)
    t1 = time.monotonic()
    jac = obj.jac(u)
    t2 = time.monotonic()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    fit.save(
        SCRATCH / "timing.json",
        dict(
            objective_s=t1 - t,
            jacobian_s=t2 - t1,
            cost=float(residual @ residual / 2),
            shape=list(jac.shape),
            finite=bool(np.isfinite(jac).all()),
        ),
    )


def span(block, key, suffix=""):
    values = [float(r[key]) for r in block if r.get(key) not in (None, "")]
    if not values:
        return "not specified"
    lo, hi = min(values), max(values)
    return (f"{lo:.6g}" if lo == hi else f"{lo:.6g}–{hi:.6g}") + suffix


def groups(records, key):
    blocks = defaultdict(list)
    for record in records:
        blocks[key(record)].append(record)
    return blocks


def property_fields(block):
    first = block[0]
    raw = [r["row"] for r in block]
    row = raw[0]
    unit = first["unit"]
    source = row.get("source_key", first["identity"].split(":")[0])
    locators = sorted(
        {
            str(
                r.get("source_table") or r.get("source_locator") or r.get("table", "")
            ).split(", PDF")[0]
            for r in raw
        }
    )
    locator = ", ".join(locators)
    stock = next(
        (
            k
            for k in row
            if k.endswith(
                ("mass_fraction", "mass_percent", "kmol_per_m3", "wt_percent")
            )
            or k
            in (
                "m_MDEA_mol_per_kg_H2O",
                "m_MDEA_mol_kg_water",
                "liquid_x_MDEA",
                "x_AMP",
                "x_water",
            )
        ),
        None,
    )
    loading = next(
        (k for k in row if k.startswith("alpha") or k in ("loading", "loadNMR")), None
    )
    if first["group"] == "Carson":
        alpha = span([r["arguments"] for r in block], "amount")
    elif loading:
        alpha = span(raw, loading)
    elif stock and stock.startswith("m_MDEA") and float(row[stock]):
        alpha = span(
            [
                dict(a=float(r[stock.replace("MDEA", "CO2")]) / float(r[stock]))
                for r in raw
            ],
            "a",
        )
    else:
        alpha = "saturation protocol" if source.startswith("Merkley") else "unloaded"
    quantity = {
        "Pa": "pressure",
        "J/mol": "absorption heat",
        "J/mol CO2": "absorption heat",
        "J/mol mixture": "excess enthalpy",
        "J/(mol-feed K)": "heat capacity",
        "kg/m3": "density",
        "kg/m^3": "density",
    }.get(unit, "composition")
    if unit == "Pa":
        quantity = (
            "CO2 partial pressure"
            if first.get("kind") == "partial_pressure"
            else "total pressure"
        )
    if stock:
        concentration = f"{stock} {span(raw, stock)}"
    else:
        feeds = [r["states"]["problem"]["feed"]["values"] for r in block]
        assert all(
            f.get("aminomethylpropanol", f.get("methyldiethanolamine")) == 1
            for f in feeds
        )
        concentration = span(feeds, "water", " mol water/mol amine")
    form = first.get("arguments", {}).get("form")
    apparatus = "not specified"
    if first["group"].startswith(("Bottinger", "nmr", "Jakobsen")):
        apparatus = "NMR"
    elif first["group"] == "Ermatchkov":
        apparatus = "headspace GC"
    elif first["group"] == "Sedighi":
        apparatus = "spiral tube and U-manometer"
    elif source == "hartono-2021":
        locator = "T7"
        apparatus = "reaction calorimeter"
    elif source.startswith("hartono-2013"):
        source, locator = "Hartono 2013", "T3"
    elif first["group"] == "Lal":
        apparatus = "GC"
    elif source.startswith("Kuranov"):
        apparatus = "synthetic bubble point"
    elif first["group"] == "Carson":
        apparatus = "calorimeter"
    return dict(
        source_table=f"{source} {locator}".strip(),
        quantity=quantity,
        units=unit,
        temperature=span(block, "T_K", " K"),
        stock=concentration,
        loading=alpha,
        apparatus=apparatus,
        error_model=form or "retained Fit A residual"
        if first.get("role") == "fitted"
        else "comparison only",
    )


def census():
    paper = ROOT / "analyses/paper2"
    packet = paper / "unified-packet/paper2_packet.json"
    assert digest(packet) == packet.with_suffix(".json.sha256").read_text().strip()
    signed = fit.read(packet)
    rows = []

    def add(
        system,
        basis,
        cohort,
        disposition,
        n,
        *,
        source_table,
        reason,
        temperature,
        stock,
        loading,
        apparatus="not specified",
        quantity="CO2 partial pressure",
        units="Pa",
        error_model="relative pressure error",
        **kwargs,
    ):
        rows.append(
            dict(
                system=system,
                basis=basis,
                cohort=cohort,
                disposition=disposition,
                n=n,
                source_table=source_table,
                apparatus=apparatus,
                quantity=quantity,
                units=units,
                temperature=temperature,
                stock=stock,
                loading=loading,
                reason=reason,
                error_model=error_model,
                **kwargs,
            )
        )

    # Source methods and locators in research/mea-vle-reconciliation.md.
    methods = {
        "Jou1995": ("Jou 1995 T2", "Jerguson cell, GC"),
        "Hilliard2008": ("Hilliard 2008 §2.3.4", "stirred reactor, FTIR"),
        "Aronu2011": ("Aronu 2011 T4", "circulation cell, NDIR"),
        "Idris2014": ("Idris 2014 T2", "one-bottle cell, GC"),
        "Wagner2013": ("Wagner 2013 T6", "headspace GC"),
        "Mamun2005": ("Ma'mun 2005 pp.631–633", "circulation cell, IR"),
        "Xu2011": ("Xu 2011 Eq.1", "autoclave or calorimeter"),
        "Tong2012": ("Tong 2012 T3", "static cell"),
    }
    jou = {}
    for path in sorted(
        (paper / "mea-salting-out-slopes/results/PAS-prime-SO").glob("jou-*.json.gz")
    ):
        r = fit.read(path)["row"]
        outcome = r["outcome"]
        split = outcome["dense_split"]
        assert (
            split["residual"] < 1e-10
            and split["delta_g_rt_mol"] > 0
            and split["parent_tpd_rt"] < 0
        )
        jou[r["identity"]] = dict(T_K=r["temperature_K"], alpha=r["alpha"], **outcome)
        add(
            "MEA",
            "SO Jou",
            r["identity"],
            outcome["classification"],
            1,
            T_K=r["temperature_K"],
            alpha=r["alpha"],
            source_table=methods["Jou1995"][0],
            apparatus=methods["Jou1995"][1],
            stock="30 wt%",
            temperature=f"{r['temperature_K']} K",
            loading=str(r["alpha"]),
            reason="SO loading fold"
            if outcome["classification"] == "LoadingFold"
            else "SO vapor kind refused",
            error_model="unscored",
            dense_P_Pa=split["pressure_pa"],
            delta_G_RT=split["delta_g_rt_mol"],
        )
    labels = ("P0", "PAS'", "PAS'-SO")
    for arm, label in zip(("P0", "PAS-prime", "S2"), labels):
        pressure = [
            r for r in read(SO / f"{arm}-pressure.csv") if r["cohort"] == "All VLE"
        ]
        assert len({r["identity"] for r in pressure}) == len(pressure) == 441
        for status, block in groups(pressure, lambda r: r["status"]).items():
            reason = {
                "Available": "canonical comparison",
                "OutsideDeclaredDomain": "outside reactive 293.15–393.15 K interval",
                "CentralSolveUnavailable": "Jou: three loading folds and three vapor-kind refusals",
            }[status]
            add(
                "MEA",
                "canonical partial pressure",
                arm,
                status,
                len(block),
                source_table=", ".join(sorted({r["source"] for r in block})),
                apparatus="multiple VLE methods"
                if len({r["source"] for r in block}) > 1
                else methods[block[0]["source"]][1],
                temperature=span(block, "T_K", " K"),
                stock=span(block, "wt", " mass fraction"),
                loading=span(block, "alpha"),
                reason=reason,
                error_model="relative pressure error"
                if status == "Available"
                else "unscored",
                requested=len(pressure),
                **{label: len(block)},
            )
        if arm == "S2":
            assert {
                r["identity"]
                for r in pressure
                if r["status"] == "CentralSolveUnavailable"
            } == set(jou)
    scales = read(study().LOADING / "pressure-scales.csv")
    stocks = {r["identity"]: r["wt"] for r in pressure}
    for group in ("existing fitted", "absorber", "stripper"):
        block = [r for r in scales if r["group"] == group]
        assert (
            len(block) == {"existing fitted": 47, "absorber": 23, "stripper": 87}[group]
        )
        for source, selected in groups(block, lambda r: r["source"]).items():
            table, apparatus = methods[source]
            add(
                "MEA",
                "GC-first pressure fit",
                source,
                group,
                len(selected),
                source_table=table,
                apparatus=apparatus,
                temperature=span(selected, "T_K", " K"),
                loading=span(selected, "loading"),
                stock=span(
                    [dict(w=stocks[r["identity"]]) for r in selected],
                    "w",
                    " mass fraction",
                ),
                reason={
                    "existing fitted": "original pressure calibration",
                    "absorber": "#449 rich absorber static VLE, 313–333 K, alpha 0.35–0.50",
                    "stripper": "#450 hot inventory extent, 373–393 K, alpha 0.00333–0.941",
                }[group],
                error_model="PAS' and PAS'-SO: ln ratio / hypot(0.30, slope × u(alpha))",
                **{
                    "P0": len(selected) if group == "existing fitted" else 0,
                    "PAS'": len(selected),
                    "PAS'-SO": len(selected),
                },
            )
    dual = read(study().LOADING / "jou-dual-loadings.csv")
    for (population, rule), block in groups(
        dual, lambda r: (r["population"], r["retained_rule"])
    ).items():
        add(
            "MEA",
            "Jou canonical dual loading",
            population,
            rule,
            len(block),
            source_table=methods["Jou1995"][0],
            apparatus=methods["Jou1995"][1],
            temperature=span(block, "T_K", " K"),
            stock="30 wt%",
            loading=span(block, "alpha_retained"),
            reason="original CSV mean of GC and BaCO3"
            if rule == "arithmetic mean"
            else "#450 additions prefer GC where available",
        )
    kim = read(VLE / "Kim_2014_VLE.csv")
    for reason, block in groups(
        kim,
        lambda r: (
            "negative subtraction"
            if float(r["pCO2_kPa_reported"]) < 0
            else "constant solvent assumption"
        ),
    ).items():
        add(
            "MEA",
            "Kim 2014 pressure",
            reason,
            "excluded",
            len(block),
            source_table="Kim 2014 A1-1",
            apparatus="reaction calorimeter",
            units="kPa",
            temperature=span(block, "temperature_degC", " °C"),
            stock="30 wt%",
            loading=span(block, "CO2_loading_mol_per_mol_MEA"),
            reason="negative partial pressure after subtraction"
            if reason.startswith("negative")
            else "subtraction assumes constant solvent pressure",
            error_model="unscored",
        )
    heat = read(OUT / "mea-caloric-ledger.csv")

    def heat_role(r):
        if r["fitted"] == "True":
            return "fitted"
        if r["common"] == "True":
            return "comparison"
        return (
            "above Kim ceiling"
            if r["P0_status"] == "above_ceiling"
            else "outside common liquid support"
        )

    for (source, role), block in groups(
        heat, lambda r: (r["source"], heat_role(r))
    ).items():
        table, scale = {
            "Kim2007": ("Kim 2007 T1–3", "2.2% reported"),
            "Kim2014": ("Kim 2014 A1-1", "2.2% borrowed from Kim 2007"),
            "Arcis2011": ("Arcis 2011 T5", span(block, "scale_J_mol", " J/mol CO2")),
            "Vinjarapu2024": (
                "Vinjarapu 2024 T4–5" if role == "comparison" else "Vinjarapu 2024 T4",
                span(block, "scale_J_mol", " J/mol CO2")
                if role == "fitted"
                else "unweighted assessment",
            ),
        }[source]
        reason = {
            "above Kim ceiling": "#245: alpha ≤ 0.60 matches species and finite phase-search range, not a physical limit",
            "outside common liquid support": "bubble pressure above experiment or SO vapor-kind refusal at the three richest feeds",
            "comparison": "common liquid assessment",
            "fitted": "original Table 4 calibration",
        }[role]
        if source == "Vinjarapu2024":
            reason += ". 1.59 is the Table 4 maximum"
        add(
            "MEA",
            "heat",
            source,
            role,
            len(block),
            source_table=table,
            apparatus="reaction calorimeter"
            if source.startswith("Kim")
            else "flow calorimeter",
            quantity=block[0]["basis"] + " heat",
            units="kJ/mol CO2",
            temperature=span(block, "T_K", " K"),
            stock="30 wt%",
            loading=span(block, "end_loading"),
            reason=reason,
            error_model=scale,
            **{
                label: sum(r[arm + "_status"] == "available" for r in block)
                for arm, label in zip(ARMS, labels)
            },
        )

    def selected_status(r, arm):
        value = r[arm + "_status"]
        return value if value in ("available", "above_ceiling") else "unmatched"

    for status in ("available", "unmatched", "above_ceiling"):
        counts = {
            label: sum(selected_status(r, arm) == status for r in heat)
            for arm, label in zip(ARMS, labels)
        }
        block = [
            r for r in heat if any(selected_status(r, arm) == status for arm in ARMS)
        ]
        add(
            "MEA",
            "heat coverage",
            "all heats",
            status,
            len(block),
            source_table="Kim 2007/2014, Arcis 2011, Vinjarapu 2024",
            apparatus="calorimeter",
            temperature=span(block, "T_K", " K"),
            stock="30 wt%",
            loading=span(block, "end_loading"),
            quantity="heat",
            units="kJ/mol CO2",
            reason={
                "available": "liquid heat returned",
                "unmatched": "pressure gate or unavailable bubble solve",
                "above_ceiling": "#245: alpha ≤ 0.60 matches species and finite phase-search range",
            }[status],
            error_model="source-specific heat scales",
            requested=len(heat),
            common=sum(r["common"] == "True" for r in heat),
            **counts,
        )
    for amine in ("DEA", "MDEA", "AMP"):
        folder = PROTO.parent / "move" / amine.lower() / "reported"
        summary = fit.read(folder / "properties/summary.json.gz")
        declared = fit.read(folder / "fit/manifest.json.gz")["rows"]
        props = summary["rows"]
        assert Counter(r["identity"] for r in props) == Counter(
            r["identity"] for block in declared.values() for r in block
        )
        inputs = {r["identity"]: r for block in declared.values() for r in block}
        counts = defaultdict(list)
        for r in props:
            r.update(
                {k: inputs[r["identity"]][k] for k in ("kind", "states", "arguments")}
            )
            outside = any(v is True for v in r["outside_ranges"].values())
            role = r["role"]
            if r["status"] != "Available":
                role = "unavailable: " + r["status"]
            elif r["group"] == "Lal" and r["observed"] < 50:
                role = "excluded from fit below 50 Pa"
            counts[r["group"], role, outside, r["unit"]].append(r)
        for (group, role, outside, _), block in counts.items():
            reason = role
            if role.startswith("unavailable"):
                assert all("record excludes temperature" in r["message"] for r in block)
                reason = "thermochemistry record excludes temperature"
            elif role.startswith("excluded"):
                reason = "Lal pp.681–684: larger errors below 50 Pa, GC resolution and titration concerns"
            elif outside:
                reason += " outside reaction characterization range"
            add(
                amine,
                "reported properties",
                group,
                role,
                len(block),
                extrapolated=outside,
                reason=reason,
                **property_fields(block),
            )
        if amine == "MDEA":
            r = summary["additional_Kuranov_72"]
            raw = next(
                x
                for x in read(
                    ROOT
                    / "data/reference/MDEA/Kuranov_1996_CO2_MDEA_total_pressure.csv"
                )
                if x["source_row"] == r["row"]["source_row"]
            )
            add(
                amine,
                "supplemental comparison",
                r["identity"],
                r["status"],
                1,
                extrapolated=True,
                reason="supplemental reaction extrapolation",
                **property_fields([dict(r, row=raw, T_K=raw["temperature_K"])]),
            )
            mdea = {r["identity"]: r for r in props}
    extension = [r for r in read(DEA / "observations.csv") if r["arm"] == "D0"]
    sources = {
        "HajiSulaiman": ("Haji-Sulaiman 1998 T2", "2 mol/L"),
        "Lee": ("Lee 1972 TII", "2 mol/L"),
        "KM": ("Kennard-Meisen 1984 TIII–V", "10–30 wt%"),
        "KM-VI": ("Kennard-Meisen 1984 TVI", "25 wt%"),
    }
    for key, kind in (("Arcis", "heat"), ("Arcis-density", "density")):
        raw = read(DEA / f"Arcis2012_ThermoML_{kind}.csv")
        sources[key] = (
            "Arcis 2012 ThermoML " + kind,
            span(raw, "DEA_mass_fraction", " mass fraction"),
        )
    for (group, status), block in groups(
        (r for r in extension if r["source"] in sources),
        lambda r: (r["source"], r["status"]),
    ).items():
        table, stock = sources[group]
        add(
            "DEA",
            "#459 D0 comparison",
            group,
            status,
            len(block),
            source_table=table,
            stock=stock,
            temperature=span(block, "T_K", " K"),
            loading=span(block, "loading"),
            units=block[0]["unit"],
            quantity={"Arcis": "absorption heat", "Arcis-density": "density"}.get(
                group, "CO2 partial pressure"
            ),
            reason="row 8 prints 104.0.727 kPa"
            if status == "InvalidPrintedPressure"
            else "D0 assessment",
            error_model="unscored"
            if status == "InvalidPrintedPressure"
            else "expanded uncertainty"
            if group.startswith("Arcis")
            else "relative pressure error",
        )
    arcis = read(OUT / "dea-459-arcis.csv")
    for (temperature, fitted), block in groups(
        (r for r in arcis if r["arm"] == "D0"),
        lambda r: (float(r["T_K"]), r["extension_fit"] == "True"),
    ).items():
        disposition, reason = {
            (372.9, True): (
                "admitted",
                "alpha <= 0.25: liquid outlets in D0/D1/D2 make injected and absorbed CO2 loadings identical",
            ),
            (372.9, False): (
                "high_loading",
                "alpha > 0.25: injected versus absorbed CO2 basis unresolved outside the liquid-outlet cut",
            ),
            (322.5, False): ("lower_temperature", "lower-temperature holdout outside the 372.9 K fit"),
        }[temperature, fitted]
        add(
            "DEA",
            "#459 overlapping D1/D2 screens",
            "Arcis",
            disposition,
            len(block),
            source_table=sources["Arcis"][0],
            stock=span(block, "weight_fraction", " mass fraction"),
            temperature=span(block, "T_K", " K"),
            loading=span(block, "loading"),
            quantity="absorption heat",
            units="kJ/mol CO2",
            reason=reason,
            error_model="reported expanded uncertainty, equal row weights within cohort"
            if fitted
            else "expanded uncertainty",
        )
    km = read(OUT / "dea-459-kennard-meisen.csv")
    for k, v in fit.read(OUT / "dea-459-summary.json")["KM"].items():
        block = [r for r in km if r["arm"] == "D0" and r[k] == "True"]
        assert len(block) == v["n"]
        add(
            "DEA",
            "#459 overlapping D1/D2 screens",
            "KM",
            k,
            len(block),
            source_table=sources["KM"][0],
            error_model="log-pressure ratio, scale 0.12 (fit), relative pressure error (assessment)"
            if k == "admitted"
            else "relative pressure error",
            stock=span(block, "wt_percent", " wt%"),
            temperature=span(block, "T_K", " K"),
            loading=span(block, "loading"),
            reason={
                "admitted": "20/30 wt%, 100–140 °C, subtraction screen passed",
                "cool_dilute": "10 wt% dilute comparison",
                "screened_hot": "150–205 °C hot holdout",
                "subtraction_flag": "total minus partial nonpositive or >2 kPa from isotherm median",
            }[k],
        )
    pz_rows = read(paper / "pz-round4-benchmark-sle/vle_round4.csv")
    d2 = {
        r["row"]: r["note_D5_campaign"]
        for r in read(paper / "pz-heldout-benchmark/hilliard-d2.csv")
    }
    m0 = [
        r
        for r in read(paper / "mdeapz-round4/pressure_predictions.csv")
        if r["arm"] == "M0"
    ]
    blends = fit.read(paper / "nonpz-blends/calculation_ledger.json.gz")["vle_points"]
    cesar = paper / "cesar1-round4"
    properties = read(cesar / "C4-heat_properties.csv")
    cesar_stock = "26.6/12.8 wt% AMP/PZ"
    high = read(
        PROTO / "amine-suite-stripper-blends/mdea_high_temperature_evidence.csv"
    )

    def packet_block(system, name):
        meta = dict(
            source_table=name.split(" (")[0],
            units="kPa",
            quantity="CO2 partial pressure",
        )
        if system == "MDEA+PZ":
            campaign = name.split()[0]
            block = [r for r in m0 if r["campaign"] == campaign]

            def stock(r):
                return f"{float(r['source_mdea']):g}/{float(r['source_pz']):g}"

            if "/" in name:
                block = [r for r in block if stock(r) == name.split()[1]]
            meta.update(
                source_table=block[0]["source"]
                + " T"
                + ",".join(sorted({r["table"] for r in block})),
                stock=", ".join(sorted({stock(r) for r in block}))
                + (" mol/kg water" if campaign == "Kamps" else " M"),
                quantity="CO2 partial pressure"
                if block[0]["basis"] == "partial"
                else "total pressure",
            )
        elif system == "PZ":
            if "D.5" in name:
                block = read(ROOT / "analyses/pz/inputs/hilliard-d5.csv")
                meta.update(
                    apparatus="low-temperature FTIR",
                    stock=span(block, "mPZ", " mol/kg water"),
                    loading=span(block, "alpha_per_PZ"),
                )
            else:
                block = [
                    r
                    for r in pz_rows
                    if name.startswith(r["dataset"] + " " + r["quantity"])
                ]
                locator = {
                    "Ermatchkov 2006": "T1–3",
                    "Derks 2005": "T8–9",
                    "Xu & Rochelle 2011": "T1",
                    "Kamps 2003": "T3",
                    "Hartono 2021": "T4–5",
                    "Hilliard 2008 D.2": "",
                }
                dataset = block[0]["dataset"]
                if dataset == "Kamps 2003":
                    meta["apparatus"] = "synthetic bubble point"
                meta.update(
                    source_table=(dataset + " " + locator[dataset]).strip(),
                    stock=span(block, "mPZ_mol_per_kg_water", " mol/kg water"),
                    loading=span(block, "alpha_mol_CO2_per_mol_PZ"),
                    quantity=block[0]["quantity"],
                    units="Pa",
                )
        elif system == "CESAR1":
            metric = {
                "Brúder": "Bruder_CO2",
                "Li": "Li_CO2_supported",
                "Morlando": "Morlando_P_supported",
                "Tong": "Tong_P",
                "Hartono 2013": "unloaded_P",
                "Hartono 2021 total": "Hartono_CESAR_P",
                "Hartono 2021 CO₂": "Hartono_CO2",
            }
            key = next(v for k, v in metric.items() if name.startswith(k))
            block = [
                r
                for r in properties
                if r["metric"] == key and r["in_comparison"] == "True"
            ]
            meta.update(
                stock=cesar_stock,
                source_table=name.split(" (")[0]
                + " T"
                + ",".join(sorted({r["table"] for r in block})),
                quantity="total pressure"
                if "total" in name
                else "CO2 partial pressure",
            )
        elif system == "AMP":
            kind = "hot" if "total" in name else "partial"
            block = read(PROTO / f"amp-stripper-extension/A0-{kind}-vle.csv")
            meta.update(
                stock=span(block, "w_AMP", " mass fraction"),
                source_table="Hartono 2020 T"
                + ",".join(sorted({r["table"] for r in block})),
                quantity="total pressure" if kind == "hot" else "CO2 partial pressure",
            )
        elif system == "MDEA":
            group = "Kuranov-413K" if "413" in name else name
            block = [mdea[r["identity"]] for r in high if r["group"] == group]
            meta = property_fields(block)
            meta["quantity"] = (
                "total pressure"
                if group.startswith("Kuranov")
                else "CO2 partial pressure"
            )
        else:
            block = [
                r
                for r in blends
                if r["blend"] == system
                and r["composition"] in name
                and r["arm"] in ("zero_fit", "three_pair_fit")
                and not ("omit" in name and float(r["observed_kPa"]) == 0.025)
            ]
            meta.update(
                stock=block[0]["composition"],
                source_table=block[0]["source"] + " T" + block[0]["table"],
            )
        meta.setdefault("loading", span(block, "alpha"))
        meta.update(
            temperature=span(block, "T_K", " K"),
            error_model="AARD, signed bias, log10 RMSE",
        )
        return block, meta

    for system in signed["systems"]:
        if system["id"] in ("cesar1-round4-c5-dicarb", "mdea-pz-round4-m2") or system[
            "system"
        ] in ("MEA", "DEA"):
            continue
        for name, m in {
            system["pressure_cohort"]: system["metrics"],
            **system["cohorts"],
        }.items():
            if not m["n_total"]:
                continue
            solvent = system["system"]
            block, meta = packet_block(solvent, name)
            # The packet heading names only T4, but the 109 rows span Tables 4–6.
            if solvent == "AMP" and "Table 4" in name:
                name = name.replace("Table 4", "Tables 4–6")
            assert (
                len(block) == m["n_total"] == m["n_available"] + m["n_unavailable"]
            ), name
            if "Hilliard 2008 D.2" in name:
                assert {r["source_row"] for r in block} == set(d2) and all(
                    r["status"] == "scored" for r in block
                )
                for flag, subset in groups(
                    block, lambda r: d2[r["source_row"]]
                ).items():
                    assert flag in ("yes", "no")
                    shared = flag == "yes"
                    add(
                        solvent,
                        system["id"],
                        "Hilliard 2008 D.2 P_PZ",
                        "scored",
                        len(subset),
                        note_D5_campaign=flag,
                        reason="distinct PZ measurements sharing D.5 calibration campaign"
                        if shared
                        else "unshared with D.5 calibration campaign",
                        **dict(
                            meta,
                            temperature=span(subset, "T_K", " K"),
                            stock=span(subset, "mPZ_mol_per_kg_water", " mol/kg water"),
                        ),
                    )
                continue
            if solvent == "MDEA+PZ":
                assert all(
                    r["status"] == "available" and r["predicted_kPa"] for r in block
                )
                assert all(
                    (not r["observed_kPa"]) == (r["role"] == "unreported prediction")
                    for r in block
                )
                assert sum(not r["observed_kPa"] for r in block) == m["n_unavailable"]
            scored = meta.copy()
            if m["n_unavailable"]:
                if solvent == "MDEA+PZ":
                    admitted = [r for r in block if r["observed_kPa"]]
                    omitted = [r for r in block if not r["observed_kPa"]]
                    key = "alpha"
                else:
                    assert "Kamps 2003" in name
                    admitted = [r for r in block if r["status"] == "scored"]
                    omitted = [
                        r for r in block if r["status"] == "source_precipitation"
                    ]
                    key = "alpha_mol_CO2_per_mol_PZ"
                    for subset, fields in ((admitted, scored), (omitted, meta)):
                        fields["stock"] = span(
                            subset, "mPZ_mol_per_kg_water", " mol/kg water"
                        )
                assert (
                    len(admitted) == m["n_available"]
                    and len(omitted) == m["n_unavailable"]
                )
                for subset, fields in ((admitted, scored), (omitted, meta)):
                    fields.update(
                        temperature=span(subset, "T_K", " K"), loading=span(subset, key)
                    )
            add(
                solvent,
                system["id"],
                name,
                "scored",
                m["n_available"],
                reason="pressure comparison"
                if "omit" not in name
                else "0.025 kPa point dominates relative error",
                **scored,
            )
            if m["n_unavailable"]:
                if "Kamps 2003" in name:
                    disposition, reason = (
                        "excluded precipitate",
                        "row 8 observed precipitation outside liquid VLE",
                    )
                else:
                    assert solvent == "MDEA+PZ" and name.startswith("Derks")
                    disposition, reason = (
                        "unused, pressure unreported",
                        "prediction available, measured pressure absent",
                    )
                add(
                    solvent,
                    system["id"],
                    name,
                    disposition,
                    m["n_unavailable"],
                    reason=reason,
                    **dict(meta, error_model="unscored"),
                )
    kamps = read(ROOT / "analyses/pz/inputs/kamps2003-table3.csv")
    assert (
        sum(r["decision"].startswith("score") for r in kamps) == 94 and len(kamps) == 95
    )
    assert kamps[67]["row"] == "68"
    pz = next(r for r in signed["systems"] if r["id"] == "pz-round4")
    assert any(
        "Two inherited Kamps-stock stability cuts" in note for note in pz["notes"]
    )
    add(
        "PZ",
        "stability exposure",
        "Kamps row 68",
        "two inherited cuts, zero fitted pressure residuals",
        2,
        source_table="Kamps 2003 T3 r68",
        apparatus="model constraint",
        temperature=kamps[67]["T_K"] + " K",
        stock=kamps[67]["mPZ"] + " mol/kg water",
        loading=kamps[67]["alpha_per_PZ"],
        quantity="stability constraints",
        units="count",
        reason="stock used for stability constraints only",
        error_model="no pressure residual",
    )
    for (dataset, quantity), block in groups(
        (
            r
            for r in pz_rows
            if r["status"] == "scored" and r["outside_source_reaction_ranges"]
        ),
        lambda r: (r["dataset"], r["quantity"]),
    ).items():
        add(
            "PZ",
            "subset of scored rows",
            dataset + " " + quantity,
            "extrapolated",
            len(block),
            extrapolated=True,
            source_table=dataset + " T1",
            stock=span(block, "mPZ_mol_per_kg_water", " mol/kg water"),
            temperature=span(block, "T_K", " K"),
            loading=span(block, "alpha_mol_CO2_per_mol_PZ"),
            quantity=quantity,
            reason="outside reaction characterization range",
        )
    for r in read(paper / "nonpz-blends/vle_metrics.csv"):
        if r["arm"] == "zero_fit" and r["excluded_source_row"]:
            add(
                r["blend"],
                "sensitivity only",
                r["source"] + " " + r["composition"],
                r["subset"],
                1,
                T_K=float(r["excluded_T_K"]),
                alpha=float(r["excluded_alpha"]),
                source_table=r["source"] + " T" + r["table"],
                units="kPa",
                stock=r["composition"],
                temperature=r["excluded_T_K"] + " K",
                loading=r["excluded_alpha"],
                reason="0.025 kPa point dominates relative error, retained in full score",
            )

    def cesar_role(r):
        if r["status"] != "available":
            return "excluded outside declaration"
        return (
            "unused unloaded reference"
            if float(r["alpha"]) == 0
            else "unused hot continuation"
        )

    for (metric, status, hot), block in groups(
        (r for r in properties if r["in_comparison"] != "True"),
        lambda r: (
            r["metric"],
            cesar_role(r),
            float(r["T_K"]) > 403.15 and r["status"] == "available",
        ),
    ).items():
        add(
            "CESAR1",
            "C4-heat",
            metric,
            status,
            len(block),
            extrapolated=hot,
            source_table=metric.split("_")[0]
            + " T"
            + ",".join(sorted({r["table"] for r in block})),
            temperature=span(block, "T_K", " K"),
            stock=cesar_stock,
            loading=span(block, "alpha"),
            units="kPa",
            quantity="total pressure"
            if metric.startswith("Morlando")
            else "CO2 partial pressure",
            reason={
                "excluded outside declaration": "433.15 K exceeds 423.15 K declaration",
                "unused unloaded reference": "loaded comparison excludes zero loading",
                "unused hot continuation": "above #465 comparison limit 403.15 K",
            }[status],
            error_model="unscored",
        )
    tpd = [
        r for r in read(cesar / "C4-heat_tpd_parents.csv") if r["available"] != "True"
    ]
    add(
        "CESAR1",
        "phase requests",
        "Li 433.15 K",
        "unavailable",
        len(tpd),
        source_table="Li",
        apparatus="model search",
        temperature=span(tpd, "T_K", " K"),
        stock=cesar_stock,
        loading=span(tpd, "alpha"),
        quantity="TPD searches",
        units="count",
        reason="433.15 K exceeds 423.15 K bubble declaration",
        error_model="unscored",
    )
    write("t2-exclusion-census.csv", rows)
    save(
        "t2-exclusion-census.json",
        dict(
            rows=rows,
            jou=jou,
            dual_loadings=dual,
            windows=dict(
                absorber="313.15–333.15 K, 0.35–0.50",
                stripper="373.15–393.15 K, 0.00333–0.941",
                reactive="293.15–393.15 K",
                Kim_ceiling=0.60,
            ),
            packet_sha256=digest(packet),
            packet_wheel=signed["wheel"],
            reading="Arm columns count the named disposition, except heat source rows count returned heats. Heat coverage n is the union across arms, common includes fitted heats. Loading is mol CO2 per mol analytical amine unless specified. Apparatus marked not specified is absent from the retained ledger. Separate views. Packet and original groups overlap, including pressure totals and subgroups. Extrapolated flags identify reactions used outside characterization. Not fitted rows remain assessments. Kamps cuts are model constraints.",
        ),
    )
    reconciliation()


def validate_plan():
    manifest = fit.read(OUT / MANIFEST)
    gate = fit.read(OUT / "s2b-anchor-gate.json")
    frozen = fit.read(OUT / "offstock-pressure-scales.json")
    if not (
        gate["passed"]
        and abs(gate["cost"] / ANCHOR_COST - 1) <= 1e-10
        and gate["terms"] == 469
        and manifest["anchor_sha256"] == digest(OUT / "s2b-anchor-gate.json")
        and manifest["scales_sha256"]
        == frozen["sha256"]
        == digest(OUT / "offstock-pressure-scales.csv")
        and frozen["retained_sha256"] == digest(study().LOADING / "pressure-scales.csv")
        and manifest["wheel"] == gate["wheel"] == frozen["wheel"] == wheel.verify()
        and manifest["chart"] == point(ARMS[-1])["coordinates"]
        and gate["endpoint"] == fit.fingerprint(point(ARMS[-1]))
        and frozen["reference"] == fit.fingerprint(point("P0"))
        and manifest["physical"]["Wong_sha256"] == digest(study().WONG)
        and manifest["physical"]["N2O_sha256"] == digest(study().N2O)
    ):
        raise ValueError("Anchor, scale, wheel or physical inputs changed")
    expected = designs(read(OUT / "offstock-pressure-scales.csv"))
    for fold, plan in manifest["folds"].items():
        for arm in ("restricted", "expanded"):
            if plan[arm] != expected[fold][arm]:
                raise ValueError(f"Changed training ledger {fold}/{arm}")
    return manifest


def optimize(terms, label, folder):
    from scipy.optimize import least_squares
    from scipy.optimize._lsq.common import find_active_constraints

    obj = Objective(terms)
    history = []

    def evaluate(u):
        try:
            rr = obj.evaluate(u)
        except (RuntimeError, ValueError) as error:
            fit.save(
                folder / "failed-trial.json", dict(u=u.tolist(), message=str(error))
            )
            raise
        history.append(dict(u=u.tolist(), cost=float(rr @ rr / 2)))
        fit.save(folder / "trials.json", history)
        return rr

    def jacobian(u):
        # TRF requests the Jacobian only at accepted points. A rejected trial
        # must never replace the last accepted iterate on a timeout.
        fit.save(
            folder / "accepted.json",
            dict(
                endpoint=obj.endpoint(u),
                cost=history[-1]["cost"],
                residuals=obj.evaluate(u).tolist(),
                active=find_active_constraints(u, *obj.bounds, rtol=1e-8).tolist(),
                evaluations=len(history),
            ),
        )
        return obj.jac(u)

    result = least_squares(
        evaluate,
        obj.start(label),
        jac=jacobian,
        bounds=obj.bounds,
        max_nfev=75,
        ftol=1e-9,
        xtol=1e-8,
        gtol=1e-7,
        x_scale="jac",
    )
    endpoint = obj.endpoint(result.x)
    fit.save(folder / "point.json.gz", endpoint)
    replay = Objective(terms, endpoint)
    preds = [reg.predict(replay.spec.model, o) for o in replay.obs]
    bad = [
        r["identity"]
        for r, p in zip(terms, preds, strict=True)
        if p.status.name != "Available" or not p.requested_tolerance_met
    ]
    if bad:
        raise RuntimeError(("endpoint replay", bad))
    rr = np.r_[
        np.array([p.residual for p in preds]) * replay.weight,
        replay.physical_r(np.zeros(14)),
    ]
    cost = float(rr @ rr / 2)
    fit.save(
        folder / "result.json",
        dict(
            label=label,
            status=int(result.status),
            message=result.message,
            cost=float(result.cost),
            optimality=float(result.optimality),
            active=result.active_mask.tolist(),
            evaluations=result.nfev,
            replay_cost=cost,
            replay_residuals=rr.tolist(),
            passed=bool(
                result.success and math.isclose(cost, result.cost, rel_tol=1e-8)
            ),
        ),
    )


def run_start(terms, label, folder, timeout=1100):
    """Isolate a native solver timeout and preserve all earlier evaluations."""
    import multiprocessing
    import time

    folder.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    job = multiprocessing.get_context("spawn").Process(
        target=optimize, args=(terms, label, folder)
    )
    job.start()
    job.join(timeout)
    timed_out = job.is_alive()
    if timed_out:
        job.kill()
        job.join()
    report = (
        fit.read(folder / "result.json")
        if job.exitcode == 0
        else dict(
            label=label,
            passed=False,
            failure="timeout" if timed_out else "solver exception",
        )
    )
    report.update(seconds=time.monotonic() - start, exitcode=job.exitcode)
    if (folder / "point.json.gz").exists():
        report["endpoint"] = fit.read(folder / "point.json.gz")
    if job.exitcode:
        report["status"] = report["failure"]
        for name in ("accepted", "failed-trial"):
            if (folder / f"{name}.json").exists():
                report.update(fit.read(folder / f"{name}.json"))
        if (folder / "trials.json").exists():
            report["completed_trials"] = len(fit.read(folder / "trials.json"))
    fit.save(folder / "receipt.json", report)
    return report


def fold_heats(spec, endpoint, templates, template):
    """Guard the rich Vinjarapu bubble before the shared pressure comparison."""
    s = study()
    mapping = endpoint["parameters"]
    masses = {
        x["component_id"]: x["fixed"]["molar_mass"]["value"]["magnitude"]
        for x in mapping["components"]
    }
    # Match mea.heat_intervals' analytical water amount on the source feed basis.
    water = masses[s.MEA] * 0.7 / (0.3 * masses[s.WATER])
    source = mea.load_state_packet()["observations"][0]["request"]["reaction_system"]
    _, amine_mass, water_mass = source["molar_masses_kg_per_mol"][:3]
    fraction = amine_mass / (amine_mass + water * water_mass)
    ordinary = []
    for r in heat_inputs():
        if r["source"] == "Vinjarapu2024" and r["loading"] >= 0.89:
            coords = dict(
                source_key="model-curve",
                MEA_weight_fraction=fraction,
                temperature_reported_C=r["T_K"] - 273.15,
            )
            probe = s.record_for(
                spec, dict(r, coordinates=coords), template, templates, r["loading"]
            )
            result = eq.solve_equilibrium(spec.model, spec.problems[probe["problem"]])
            # Residual closure alone can accompany a rejected vapor root with
            # no pressure. Never compare that missing pressure to the apparatus.
            if result.pressure is None and result.requested_tolerance_met:
                yield dict(
                    r,
                    status="bubble_unavailable",
                    predicted=None,
                    residual=result.convergence.residual,
                    diagnostic=result.message,
                )
                continue
        ordinary.append(r)
    yield from mea.heat_intervals(spec, mapping, templates, ordinary)


def jou_path(spec, problem):
    """Follow the selected endpoint's branch on the original analytical feed."""
    diagnostic = importlib.import_module(
        "analyses.paper2.packet-and-salting-out.diagnose_jou"
    )
    attempts, end, start, candidate = diagnostic.loading_path(problem, spec.model)
    if end and (below := end.get("below_boundary")) and not below["tolerance_met"]:
        # The near-boundary verification uses the default work budget. Check
        # the very same feed with loading_path's branch-search budget.
        nearby = diagnostic.with_co2(problem, below["feed_co2_mol"])
        check = eq.solve_equilibrium(
            spec.model,
            nearby,
            start=start,
            work_limit=20_000,
            branch_end_work_limit=50_000,
        )
        end["below_boundary_recheck"] = diagnostic.state(check)
    return dict(
        target_CO2_mol=problem.feed.values[study().CO2],
        attempts=attempts,
        end=end,
        recovered=diagnostic.qualified_bubble(spec, problem, candidate),
    )


def assessment(endpoint, fold, terms):
    s = study()
    spec = s.ROUTE.bind(endpoint)
    fitted, inventory, templates = s.pressure_input(spec)
    rows = []
    training = {r["identity"] for r in terms}

    def record(group, key, y, p, status, **kwargs):
        rows.append(
            dict(
                group=group,
                identity=key,
                observed=y,
                predicted=p,
                status=status,
                trained=key in training,
                **kwargs,
            )
        )

    nominal = {r["identity"]: r for r in original() if r["kind"] == "partial_pressure"}
    for key, r in inventory.items():
        a = nominal.get(key, {}).get("loading", r["loading"])
        changed = a != r["loading"]
        source = dict(r, loading=a, coordinates=dict(r["coordinates"], CO2_loading=a))
        p = s.readiness.pressure_prediction(
            spec,
            next(iter(fitted.values())),
            templates,
            source,
            None if changed else fitted.get(key),
        )
        record(
            f"pressure/{r['source']}/{stock(r)}",
            key,
            r["observed"],
            p.get("value"),
            p["status"],
            T_K=r["T_K"],
            loading=a,
            wt=r["MEA_mass_fraction"],
            guardrail=not offstock(r),
            cohort=nominal.get(key, {}).get("group"),
            held=r["source"] in HOLD[fold],
            message=p.get("message"),
            convergence=p.get("convergence"),
        )
        if p["status"] == "CentralSolveUnavailable" and r["source"] == "Jou1995":
            rows[-1]["continuation"] = jou_path(spec, spec.problems[key])
    for r in fold_heats(spec, endpoint, templates, next(iter(fitted.values()))):
        record(
            f"heat/{r['source']}/{r['T_K']}",
            r["identity"],
            r["observed"],
            r["predicted"],
            "Available" if r["status"] == "available" else r["status"],
            held=r["source"] in HOLD[fold]
            or (r["source"] == "Vinjarapu2024" and r["T_K"] == 393.15),
            flags=r["flags"],
            basis=r["basis"],
            pressure_Pa=r["pressure"],
            near_zero=r["near_zero"],
            diagnostic=r["diagnostic"],
            residual=r.get("residual"),
            start_loading=r["previous_loading"],
            end_loading=r["loading"],
        )
        if r["source"] == "Vinjarapu2024" and r["status"] != "available":
            state = dict(T=r["T_K"], wt=0.30, a=r["loading"], c=1.0)
            fixed = phase.fixed_control(s.ROUTE, spec, state, r["pressure"], None)
            split = fixed["liquid_vapor"]
            rows[-1]["fixed_pressure"] = dict(
                minimum_TPD_RT=fixed["minimum_trial"]["quantities"]["tpd_over_rt"],
                parent_residual=max(map(abs, fixed["residuals"])),
                parent_closure=fixed["physical_checks_pass"],
                split_residual=max(map(abs, split["residuals"])),
                split=split,
            )
    for r in spec.inputs["observations"]["fitted"]:
        if r["group"] == "Cp" or r["kind"] in (
            "mole_fraction",
            "amount_ratio",
            "phase_density",
        ):
            p = spec.prediction(r)
            cp = r["group"] == "Cp"
            family = "density" if r["kind"] == "phase_density" else "species"
            record(
                "Cp/Hilliard" if cp else family + "/" + r["group"],
                r["identity"],
                p["observed"],
                p.get("value"),
                p["status"],
                held=cp and fold == "B",
                kind=r["kind"],
                unit=p["unit"],
                convergence=p.get("convergence"),
                message=p.get("message"),
            )
    for r in s.Physical(spec, endpoint).rows(spec.model):
        record(
            "Henry/" + r["dataset"],
            r["identity"],
            r["observed_Hc"],
            r.get("predicted_Hc"),
            r["status"],
            held=False,
            T_K=r["T_K"],
            wt=r["wt"],
            loading=r["alpha"],
            pressure_Pa=r["P_Pa"],
            residual=r.get("residual"),
            message=r.get("message"),
        )
        rows[-1]["trained"] = True
    return rows


def matched(a, b):
    paired = defaultdict(list)
    by_key = {(r["group"], r["identity"]): r for r in b}
    for x in a:
        y = by_key.pop((x["group"], x["identity"]))
        assert x["observed"] == y["observed"]
        groups = [x["group"]]
        if x.get("guardrail"):
            groups.append("pressure/nominal guardrail")
        if x.get("cohort"):
            groups.append("pressure/" + x["cohort"])
        for group in groups:
            pair = (x, y)
            paired[group].append(pair)
            if x.get("flags"):
                paired[group + "/diagnostic"].append(pair)
    assert not by_key
    out = {}
    for group, pairs in paired.items():
        ok = [
            pair
            for pair in pairs
            if all(
                r["status"] == "Available" and r["predicted"] is not None for r in pair
            )
            and (not pair[0].get("flags") or group.endswith("/diagnostic"))
        ]
        out[group] = dict(
            requested=len(pairs),
            matched=len(ok),
            restricted=metrics([x for x, y in ok]) if ok else None,
            expanded=metrics([y for x, y in ok]) if ok else None,
        )
    return out


def tpd(endpoint):
    from itertools import product

    route = study().ROUTE
    spec = route.bind(endpoint)
    for w, t, a in product(
        (0.15, 0.175, 0.25, 0.30, 0.35, 0.40, 0.45),
        (303.15, 313.15, 333.15, 353.15, 373.15, 393.15),
        (0.05, 0.15, 0.25, 0.35, 0.45, 0.50, 0.60),
    ):
        state = dict(key=f"{w}/{t}/{a}", wt=w, T=t, a=a, c=1.05)
        result = phase.native_search(route, spec, state, conditions=True)
        classification = phase.search_class(result["search"])
        if classification in ("descent", "unavailable"):
            item = phase.stability_row(route, spec, state, 1.0)
            pred = reg.predict(spec.model, item)
            result["residual"] = pred.convergence.residual if pred.convergence else None
            result["tolerance_met"] = pred.requested_tolerance_met
        yield dict(result, classification=classification)


def compare_starts(starts):
    """Differences at independently replayed endpoints in the frozen chart."""
    warm, cold = starts
    if not all(r["passed"] for r in starts):
        return None
    shift = {
        a["identity"]: (b["origin"] - a["origin"]) / a["scale"]
        for a, b in zip(
            warm["endpoint"]["coordinates"],
            cold["endpoint"]["coordinates"],
            strict=True,
        )
    }
    return dict(
        P0_minus_S2B_cost=cold["replay_cost"] - warm["replay_cost"],
        P0_minus_S2B_scaled=shift,
        same_active_bounds=warm["active"] == cold["active"],
        max_abs_weighted_residual_change=max(
            abs(a - b)
            for a, b in zip(
                warm["replay_residuals"], cold["replay_residuals"], strict=True
            )
        ),
    )


def assess_fit(fold, arm, terms, receipts, manifest_hash):
    packet = dict(
        wheel=wheel.verify(),
        manifest=manifest_hash,
        intended_use="Retrospective sensitivity only. No automatic donor promotion or duty substitution.",
        starts=receipts,
        comparison=compare_starts(receipts),
    )
    path = OUT / f"fold-{fold}-{arm}.json.gz"
    eligible = [r for r in receipts if r["passed"]]
    if not eligible:
        fit.save(path, dict(packet, selected=None))
        return None
    best = min(eligible, key=lambda r: r["replay_cost"])
    endpoint = best["endpoint"]
    rows = assessment(endpoint, fold, terms)
    searches = list(tpd(endpoint))
    fit.save(
        path,
        dict(
            packet, selected=best["label"], endpoint=endpoint, rows=rows, tpd=searches
        ),
    )
    return rows


def folds():
    from concurrent.futures import ThreadPoolExecutor

    manifest = validate_plan()
    # Keep the pre-fit digest over the exact frozen JSON, independent of compression.
    root = (
        SCRATCH
        / hashlib.sha256(gzip.decompress((OUT / MANIFEST).read_bytes())).hexdigest()
    )
    completed = {}
    for fold, plan in manifest["folds"].items():
        for arm in ("restricted", "expanded"):
            folder = root / fold / arm

            def launch(label):
                path = folder / label
                if (path / "receipt.json").exists():
                    return fit.read(path / "receipt.json")
                return run_start(plan[arm], label, path)

            workers = min(2, int(os.environ.get("AGENT_HEAVY_CORES", 2)))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                completed[fold, arm] = list(pool.map(launch, ("S2-B", "P0")))
    for fold, plan in manifest["folds"].items():
        scores = []
        for arm in ("restricted", "expanded"):
            receipts = completed[fold, arm]
            rows = assess_fit(fold, arm, plan[arm], receipts, root.name)
            if rows is not None:
                scores.append(rows)
        if len(scores) == 2:
            save(f"fold-{fold}-matched.json", matched(*scores))
    failed = [p for p in root.glob("*/*/*/receipt.json") if not fit.read(p)["passed"]]
    if failed:
        raise RuntimeError(f"Unqualified starts retained at {failed}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    actions = {
        "caloric": caloric,
        "dea": carson,
        "census": census,
        "prefit": prefit,
        "folds": folds,
    }
    cli.add_argument("stage", choices=[*actions, "all"])
    stage = cli.parse_args().stage
    if not wheel.evaluates(fit.read(SO / "S2-B-fit.json")["wheel"]):
        raise RuntimeError("Unqualified S2-B evaluator")
    if stage == "all":
        for f in (caloric, carson, census, prefit):
            f()
    else:
        actions[stage]()


if __name__ == "__main__":
    main()

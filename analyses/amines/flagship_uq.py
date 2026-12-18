"""Conditional refits on the retained calibration charts for #486.

Run with python -m analyses.amines.flagship_uq --preflight OWNER. Donors stay fixed.
"""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from copy import deepcopy
from functools import cache
import csv
from importlib import import_module
import math
import os
from time import monotonic, process_time
import traceback

import epcsaft
from epcsaft import regression as reg
import numpy as np
from scipy.optimize import least_squares
from MEA.solvent_specification import output_uncertainty
from . import fit, salt, wheel

OUT = wheel.ROOT / ".pse-runs/flagship-uq/pilot"
PROTO = wheel.ROOT / "analyses/amines/results/prototype"
SINGLES = ("mea", "dea", "mdea", "amp")
SALT = salt.FIT_SETS["sodium-salts"]
SALTS = tuple(s[0] for s in SALT["stages"])
SOLIDS = ("PZ·6H2O", "PZ·½H2O", "PZ")
OWNERS = ("pz", "SO", "PAS", *SINGLES, "C4-heat", "MEA+MDEA", *SALTS, *SOLIDS)
FRACTIONS = (0.01, 0.05, 0.2, 0.5)


def engine():
    return import_module("analyses.paper2.mea-salting-out-slopes.ablation").engine()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def term(identity, group, kind, block, weight, observed, *, links=(), **extra):
    return dict(
        identity=identity,
        group=group,
        kind=kind,
        block=block,
        weight=float(weight),
        observed=float(observed),
        links=list(links),
        **extra,
    )


def blocks(rows):
    """Validate evidence links before drawing, including cross-property links."""
    owners, strata = {}, defaultdict(lambda: defaultdict(float))
    for r in rows:
        b = r["block"]
        for key in [r["identity"], *r["links"]]:
            if owners.setdefault(key, b) != b:
                raise ValueError(f"split covariance block {key}")
        if not b or not math.isfinite(r["weight"]) or r["weight"] <= 0:
            raise ValueError(r)
        strata[r["group"], r["kind"]][b] += r["weight"]
    return strata


def draws(rows, count, universe=None):
    strata = blocks(rows)
    names = sorted(universe or {r["block"] for r in rows})
    raw = np.random.Generator(np.random.PCG64(484)).exponential(size=(count, len(names)))
    index = {k: i for i, k in enumerate(names)}
    normalized, ledger = {}, []
    for (group, kind), weights in strata.items():
        ids = sorted(weights)
        W = np.array([weights[b] for b in ids])
        e = raw[:, [index[b] for b in ids]]
        w = np.ones_like(e) if len(ids) == 1 else e * (W.sum() / (e @ W))[:, None]
        np.testing.assert_allclose(w @ W, W.sum(), rtol=1e-12, atol=0)
        ledger.append(
            dict(
                group=group,
                kind=kind,
                blocks=ids,
                conditional=len(ids) == 1,
                base_weight=W.tolist(),
                multipliers=w.tolist(),
            )
        )
        for b, col in zip(ids, w.T, strict=True):
            normalized[group, kind, b] = col
    matrix = np.stack([normalized[r["group"], r["kind"], r["block"]] for r in rows], axis=1)
    return matrix, dict(seed=484, blocks=names, exponential=raw.tolist(), strata=ledger)


def native_terms(name, records):
    """Register identifiable series within source, grouping shared stocks and runs.

    Temperature series without a run identifier are within-source sensitivity
    blocks. They do not establish independent laboratories or preparations.
    """
    pressure = {r["identity"]: r for r in table(PROTO / "mea-loading-error/pressure-scales.csv")}
    rows = []
    for r in records:
        i, g, k = r["identity"], r["group"], r["kind"]
        src = r.get("row", {})
        links = []
        if name in ("mea", "PAS", "SO"):
            if k == "partial_pressure":
                b = pressure[i]["source"]
            else:
                b = i.split("_")[0].split("-")[0]
                b = {"AMU": "Amundsen2009", "cai1996": "Cai1996"}.get(b, b)
                links = [i.split("::")[0]]
        elif name == "pz":
            if g.startswith("NMR"):
                b = "Ermatchkov2003/T" + src["table"]
                links = [src["identity"]]
            else:
                b = "Hilliard/" + src["solution"]
        elif name == "amp":
            if g == "binary":
                b = f"Hartono2013/{round(float(src['t_C']))}"
                links = ["binary/" + src["row"]]
            elif g == "nmr":
                b = "Ciftja2014/" + src["table"]
                links = [b + "/" + src["alpha_NMR_mol_CO2_per_mol_AMP"]]
            else:
                b = i.split(":")[0] + "/" + src["T_K"]
        else:
            b = src["source_key"]
            if g == "Carson":
                b += "/" + src[name.upper() + "_mass_fraction"] + "/" + src["run"]
                links = [b]
            elif g.startswith("Kuranov"):
                b += "/" + src["m_MDEA_mol_per_kg_H2O"]
            elif g == "Kim":
                b += "/" + src["series"]
            elif g in ("loaded-density", "unloaded-density", "Cp"):
                b += "/" + src.get("MDEA_mass_fraction", src.get("MDEA_mass_percent"))
            elif g == "Jakobsen":
                links = [b + "/" + src["source_row"]]
        args = r.get("arguments", r)
        rows.append(
            term(
                i,
                g,
                k,
                b,
                r["weight"],
                args["observed"],
                links=links,
                constructor=r["constructor"],
                form=args.get("form", r.get("residual_form")),
                scale=float(args.get("scale", 1)),
            )
        )
    return rows


def paired_draws(charts, count):
    """Share the raw draw for every common campaign across estimable charts."""
    universe = {r["block"] for obj in charts for r in obj.rows}
    return {obj.name: draws(obj.rows, count, universe) for obj in charts}


def axis(identity, origin, bounds, scale=1.0, unit="1", **extra):
    return dict(identity=identity, origin=origin, bounds=bounds, scale=scale, unit=unit, **extra)


def unit(q):
    if "unit" in q:
        return q["unit"]
    family = next(iter(q.get("targets", [])), [""])[0]
    return {
        "segment_diameter": "Å",
        "dispersion_energy_over_k": "K",
        "k_ij_reciprocal_temperature_slope": "K",
    }.get(
        family,
        "J/mol" if q.get("kind") == "reaction_enthalpy_shift" else "1/K" if "/a1" in q["identity"] else "1",
    )


@cache
def hydrolysis_offset(name):
    source = fit.read(
        wheel.ROOT / f"analyses/{name}_transfer/results/salt-anchored-435/hydrolysis/shift.json"
    )
    decl = import_module("analyses.amines." + name).FIT_SETS["reported"]
    point = fit.retained_endpoint(decl)[0]
    law = next(r["correlation"] for r in point["reactions"]["aqueous"] if r["name"] == "carbamate-hydrolysis")
    return -(law["b"] - source["source_law"]["b"]) * epcsaft.GAS_CONSTANT_J_PER_MOL_K


def report_hydrolysis(name, coords):
    (q,) = (q for q in coords if q.get("kind") == "reaction_enthalpy_shift")
    shift = hydrolysis_offset(name)
    q.update(archived_increment_J_mol=shift, increment_bounds_J_mol=[x + shift for x in q["bounds"]])


class Chart:
    def __init__(self, name, coords, rows, expected, donor, controls):
        self.name, self.coords, self.rows, self.expected, self.donor, self.controls = (
            name,
            coords,
            rows,
            expected,
            donor,
            controls,
        )
        self.x, self.scale, self.lo, self.hi = np.array(
            [[q["origin"], q["scale"], *q["bounds"]] for q in coords], float
        ).T
        self.ids = [q["identity"] for q in coords]
        self.ones = np.ones(len(rows))
        self.extra = {}

    def active(self, x):
        return {
            self.ids[j]: side
            for j, v in enumerate(x)
            for side, b in (("lower", self.lo[j]), ("upper", self.hi[j]))
            if abs(v - b) <= 1e-6 * self.scale[j]
        }

    def census(self):
        coords = [dict(q, unit=unit(q)) for q in self.coords]
        if self.name in ("dea", "amp"):
            report_hydrolysis(self.name, coords)
        return dict(
            owner=self.name,
            coordinates=coords,
            active=self.active(self.x),
            donor=self.donor,
            controls=self.controls,
            row_weight_hash=fit.fingerprint(self.rows),
            terms=len(self.rows),
            expected=self.expected,
            rows=self.rows,
            **self.extra,
        )

    def result(self, x, r, J, predictions, status, *, fixed=None, **extra):
        x, r = np.asarray(x), np.asarray(r)
        if not all(np.isfinite(v).all() for v in (x, r, J, predictions)):
            raise ValueError("nonfinite fit result")
        if np.any(x < self.lo - 1e-12) or np.any(x > self.hi + 1e-12):
            raise ValueError((x, r))
        grad = J.T @ r
        free = np.arange(len(x)) != fixed
        pg = np.clip(-grad, ((self.lo - x) / self.scale)[free], ((self.hi - x) / self.scale)[free])
        norm = float(np.max(abs(pg), initial=0))
        metrics = defaultdict(list)
        for row, v in zip(self.rows, predictions, strict=True):
            if row["observed"]:
                metrics["/".join([row["group"], row["kind"]])].append(abs(v / row["observed"] - 1) * 100)
        return dict(
            x=x.tolist(),
            cost=float(r @ r / 2),
            residuals=r.tolist(),
            predictions=list(map(float, predictions)),
            metrics={k: float(np.mean(v)) for k, v in metrics.items()},
            active=self.active(x),
            status=status,
            projected_gradient=pg.tolist(),
            projected_gradient_inf=norm,
            stationary=norm <= self.controls.get("gradient_tolerance", self.controls.get("gtol", 1e-8)),
            **extra,
        )


def reweighted_covariance(cov, w):
    """Whiten first, then scale each innovation, including correlated pairs."""
    # L' = L diag(1/sqrt(w)), hence inv(L') = diag(sqrt(w)) inv(L).
    # Left scaling L instead would reweight the raw observations before whitening.
    scaled = np.linalg.cholesky(cov) / np.sqrt(w)[None, :]
    return scaled @ scaled.T


class Native(Chart):
    """Native independent coordinates. Parameter completion stays in the Engine."""

    def __init__(self, name, point, route, spec, records, obs, cost, controls, donor, cuts=()):
        super().__init__(
            name, point["coordinates"], native_terms(name, records), cost, donor, dict(controls, workers=1)
        )
        self.point, self.route, self.spec, self.obs, self.cuts = point, route, spec, obs, list(cuts)
        if name == "PAS":
            for row, item in zip(self.rows, obs, strict=True):
                row["scale"] = item.scale
        self.weights = np.array([r["weight"] for r in self.rows])
        self.cov = spec.spec.get("measurement_covariance")
        self.extra["endpoint_hash"] = fit.fingerprint(point)
        if self.cov is not None:
            self.extra["covariance_hash"] = fit.fingerprint(self.cov)
            for i, j in zip(*np.nonzero(np.triu(self.cov, 1)), strict=True):
                if self.rows[i]["block"] != self.rows[j]["block"]:
                    raise ValueError("split native covariance")

    def complete(self, x):
        u = (x - self.x) / self.scale
        c = self.spec.coordinates()
        if any(q.get("kind", "").startswith("reaction") for q in self.coords):
            chart = reg.differentiate(
                self.spec.parameters, c, self.obs[:1], optimizer=u, thermochemistry=self.spec.thermal
            ).chart
        else:
            chart = reg.evaluate_coordinates(
                self.spec.parameters, c, u, [], thermochemistry=self.spec.thermal
            )
        return self.route.endpoint_mapping(
            self.point,
            dict(physical=chart.physical, optimizer=u, reactions=self.spec.fitted_reactions(chart)),
            self.coords,
        )

    def replay(self):
        s = self.spec
        if self.name == "pz":
            from analyses.pz import pz

            a = pz.calibration_replay(s)
            data = [v["weighted_residual"] for v in a["rows"]]
            pred = [v["value"] for v in a["rows"]]
        else:
            out = [reg.predict(s.model, o) for o in self.obs]
            if not all(v.status.name == "Available" and v.requested_tolerance_met for v in out):
                raise ValueError("unavailable replay")
            data = np.sqrt(self.weights) * np.array([v.residual for v in out])
            pred = [v.value for v in out]
        pen = [reg.predict(s.model, o).residual for o in self.cuts]
        ev = reg.differentiate(
            s.parameters,
            s.coordinates(),
            self.obs + self.cuts,
            optimizer=np.zeros(len(self.x)),
            thermochemistry=s.thermal,
        )
        if any(v.name != "Available" for v in ev.statuses):
            raise ValueError(ev.first_numerical_failure)
        J = np.array(ev.residual_optimizer_gradient).reshape(-1, len(self.x))
        n = len(data)
        J[:n] = s.whiten(J[:n]) if self.cov is not None else J[:n] * np.sqrt(self.weights[:, None])
        return self.result(
            self.x,
            np.r_[data, pen],
            J,
            pred,
            "replayed",
            data_cost=float(np.dot(data, data) / 2),
            stability_cost=float(np.dot(pen, pen) / 2),
        )

    def solve(self, start, w, fixed=None):
        s, obs, cuts = self.spec, self.obs, self.cuts
        free = np.arange(len(start)) != fixed
        if fixed is not None:
            pinned = self.complete(np.where(free, self.x, start))
            pinned["coordinates"].pop(fixed)
            s = self.route.bind(pinned)
            if self.name == "PAS":
                _, obs, _ = ablation().study.fit_rows(s)
            else:
                obs = [s.observation(r) for r in s.inputs["observations"]["fitted"]]
            if cuts:
                cuts = self.cut_rows(s)
        cov = self.cov
        weights = self.weights * w
        if cov is not None:
            if not np.all(w == 1):
                cov = reweighted_covariance(cov, w)
            weights = self.weights
        u = ((start - self.x) / self.scale)[free]
        (res,) = reg.fit(
            s.parameters,
            s.coordinates(),
            obs + cuts,
            weights=np.r_[weights, np.ones(len(cuts))].tolist(),
            uncertainty=output_uncertainty(cov, len(cuts)),
            thermochemistry=s.thermal,
            controls=reg.FitControls(**self.controls),
            starts=[u],
        )
        if not res.optimizer:
            raise ValueError((res.message, str(res.first_numerical_failure)))
        x = start.copy()
        x[free] = self.x[free] + self.scale[free] * np.asarray(res.optimizer)
        J = np.asarray(res.optimizer_jacobian).reshape(-1, int(free.sum()))
        if self.cov is not None:
            # PZ observations are raw differences, with fixed independent penalty terms appended.
            delta = np.array(res.predictions[: len(obs)]) - [r["observed"] for r in self.rows]
            check = np.sqrt(w) * self.spec.whiten(delta)
            np.testing.assert_allclose(check, res.weighted_residuals[: len(obs)], rtol=1e-10, atol=1e-10)
        return self.result(
            x,
            res.weighted_residuals,
            J,
            res.predictions[: len(obs)],
            str(res.status),
            fixed=fixed,
            message=res.message,
            iterations=res.iterations,
            solver_cost=res.final_cost,
            data_cost=res.data_cost,
            stability_cost=res.stability_cost,
            usable=res.usable,
            trial_failures=res.trial_failures,
            iteration_costs=list(res.iteration_costs),
            failures=[
                dict(
                    trial=f.trial,
                    observation=f.observation,
                    status=f.status.name,
                    message=f.message,
                    jacobian=f.jacobian,
                )
                for f in res.failures
            ],
        )


def ablation():
    return import_module("analyses.paper2.mea-salting-out-slopes.ablation")


def single(name):
    decl = import_module("analyses.amines." + ("mea" if name == "PAS" else name)).FIT_SETS["reported"]
    route = fit.route_for(decl)
    # manifest() is generation-only and requires the original wheel.
    m = fit.read(decl["retained"] / "manifest.json.gz")
    if not wheel.evaluates(m["wheel"]):
        raise ValueError("unqualified retained manifest")
    if name == "PAS":
        study = ablation().study
        point = study.point_for("PAS-prime")
        spec = route.bind(point)
        rows, obs, _ = study.fit_rows(spec)
        (record,) = (
            r
            for r in table(study.LOADING / "starts.csv")
            if r["arm"] == "PAS-prime" and r["selected"] == "True"
        )
        cost = float(record["replay_objective"])
        donor = "MEA P0, mea-loading-error/PAS-prime E"
    else:
        point, sel = fit.retained_endpoint(decl)
        spec = fit.bind_fit(decl, point)
        rows = spec.inputs["observations"]["fitted"]
        if [(r["identity"], r["weight"]) for r in rows] != [
            (r["identity"], r["weight"]) for r in m["rows"]["fitted"]
        ]:
            raise ValueError("retained row/weight mismatch")
        obs = [spec.observation(r) for r in rows]
        cost = sel["cost"]
        donor = (
            "sodium-salts" if name == "mea" else "MEA P0 and sodium-salts"
        ) + f"; {name}/reported/{sel['selected']}"
    obj = Native(name, point, route, spec, rows, obs, cost, m["fit_controls"], donor)
    if name in ("mea", "amp"):
        starts = fit.read(decl["retained"].parent / "alternate-starts/manifest.json.gz")
        if [q["identity"] for q in starts["start_A_declaration"]["coordinates"]] != obj.ids:
            raise ValueError("alternate start axes")
        obj.alt = next(iter(starts["starts"].values()))["vector"]
    elif name == "PAS":
        alt = {
            r["parameter"]: float(r["start_value"])
            for r in table(study.LOADING / "parameters.csv")
            if r["arm"] == "PAS-prime" and r["start"] == "B"
        }
        obj.alt = [alt[k] for k in obj.ids]
    obj.extra["manifest_hash"] = fit.fingerprint(m)
    return obj


class SO(Chart):
    def __init__(self):
        ab = ablation()
        point, receipt = ab.baseline()
        self.obj = ab.Objective(point)
        rows = native_terms("SO", self.obj.ledger)
        for row, item in zip(rows, self.obj.observations, strict=True):
            row["scale"] = item.scale
        for r, _ in self.obj.physical.n2o + self.obj.physical.wong:
            rows.append(
                term(
                    r["identity"],
                    r["dataset"],
                    "Hc",
                    r.get("source", r["dataset"]),
                    1 / 0.30**2,
                    r["observed_Hc"],
                )
            )
        super().__init__(
            "SO",
            point["coordinates"],
            rows,
            receipt["cost"],
            "S2-B on PAS-prime, fixed R4/R5",
            dict(max_nfev=75, ftol=1e-9, xtol=1e-8, gtol=1e-7, x_scale="jac"),
        )
        self.extra["endpoint_hash"] = fit.fingerprint(point)
        alt = fit.read(ab.study.HERE / "S2-A-fit.json")["coordinates"]
        self.alt = [alt[k] for k in self.ids]
        if [(r["identity"], r["weight"]) for r in rows[:417]] != [
            (r["identity"], r["weight"]) for r in receipt["residuals"]
        ]:
            raise ValueError("SO native ledger differs from S2-B")

    def replay(self):
        record = ablation().replay(self.obj.point, self.obj)
        r = np.r_[
            [v["weighted_residual"] for v in record["native"]],
            ablation().physical_residuals(record["physical"]),
        ]
        pred = [v["prediction"] for v in record["native"]] + [v["predicted_Hc"] for v in record["physical"]]
        return self.result(self.x, r, self.obj.jac(np.zeros(len(self.x))), pred, "replayed")

    def solve(self, start, w, fixed=None):
        free = np.arange(len(start)) != fixed

        def expand(u):
            a = (start - self.x) / self.scale
            a[free] = u
            return a

        root = np.sqrt(w)
        res = least_squares(
            lambda u: root * self.obj.evaluate(expand(u)),
            ((start - self.x) / self.scale)[free],
            jac=lambda u: root[:, None] * self.obj.jac(expand(u))[:, free],
            bounds=tuple(a[free] for a in self.obj.bounds),
            **self.controls,
        )
        u = expand(res.x)
        replay = ablation().replay(self.obj.endpoint(u), self.obj)
        pred = [v["prediction"] for v in replay["native"]] + [v["predicted_Hc"] for v in replay["physical"]]
        return self.result(
            self.x + u * self.scale,
            res.fun,
            res.jac,
            pred,
            res.status,
            fixed=fixed,
            usable=res.success,
            message=res.message,
            iterations=res.nfev,
            solver_cost=res.cost,
            replay_unweighted=replay["cost"],
        )

    def complete(self, x):
        return self.obj.endpoint((x - self.x) / self.scale)


def chart(name, stack):
    if name in SINGLES or name == "PAS":
        return single(name)
    if name == "SO":
        return SO()
    if name in SALTS:
        return Salt(name)
    from analyses.paper2 import flagship_uq as paper

    if name == "pz":
        return paper.piperazine(stack)
    if name in SOLIDS:
        return paper.Solid(name, stack)
    return paper.Cesar() if name == "C4-heat" else paper.Blend()


def timed(func, *args):
    t, c = monotonic(), process_time()
    record = func(*args)
    return dict(record, wall_s=monotonic() - t, core_s=process_time() - c)


def profile_step(obj, center, j, value, start=None):
    x = np.array(center["x"] if start is None else start, dtype=float)
    x[j] = value
    r = obj.solve(x, obj.ones, j)
    if not np.isclose(r["x"][j], value, rtol=0, atol=1e-12):
        raise ValueError("profile coordinate moved")
    return dict(
        r,
        index=j,
        coordinate=obj.ids[j],
        pinned=value,
        distance=value - center["x"][j],
        twice_delta=2 * (r["cost"] - center["cost"]),
    )


def pilot_pin(obj, center):
    x = np.array(center["x"])
    active = obj.active(obj.x) | obj.active(x)
    j = obj.ids.index(next(iter(active))) if active else 0
    step = 0.01 * (obj.hi[j] - obj.lo[j]) if np.isfinite(obj.hi[j]) else 0.5 * obj.scale[j]
    return j, float(x[j] + (step if x[j] + step <= obj.hi[j] else -step))


def preflight(name):
    """Checkpoint one owner before any resampling or constrained fit."""
    with ExitStack() as stack:
        obj = chart(name, stack)
        d = dict(owner=name, engine=engine(), census=obj.census())
        path = OUT.parent / f"{name}.json"
        a = d["archive"] = timed(obj.replay)
        fit.save(path, d)
        if abs(a["cost"] - obj.expected) > (1e-10 if name in ("SO", "C4-heat") else 5e-7):
            raise ValueError(f"{name}: archived objective mismatch")
        c = d["center"] = timed(obj.solve, obj.x, obj.ones)
        fit.save(path, d)
        unit = d["unit"] = timed(obj.solve, np.array(c["x"]), obj.ones)
        fit.save(path, d)
        if (
            not c["usable"]
            or not unit["usable"]
            or abs(unit["cost"] - c["cost"]) > 1e-6 * max(1, abs(c["cost"]))
        ):
            raise ValueError(f"{name}: unit-weight continuation")
        if name not in SALTS + SOLIDS:
            for r in (a, c):
                r["propagation"] = timed(propagation, obj, np.array(r["x"]))
                if name == "C4-heat":
                    r["printed_metrics"] = obj.printed_metrics(r["x"])
                fit.save(path, d)
        return d


def printed_changes(d):
    """C4-heat parameters and comparison metrics at the packet's table precision."""
    if d["owner"] != "C4-heat":
        raise ValueError(d["owner"])
    ids = [q["identity"] for q in d["census"]["coordinates"]]

    def printed(r):
        parameters = {
            k: format(v, ".2f" if k.endswith(":s") else ".4f") for k, v in zip(ids, r["x"], strict=True)
        }
        return parameters | {
            k: format(v, ".3f" if k.endswith("_GJ_t") else ".2f") for k, v in r["printed_metrics"].items()
        }

    a, c = map(printed, (d["archive"], d["center"]))
    return {k: [v, c[k]] for k, v in a.items() if v != c[k]}


def pilot(name):
    t, c = monotonic(), process_time()
    path = OUT / (name + ".json")
    data = dict(owner=name, engine=engine())

    def save():
        data.update(wall_s=monotonic() - t, core_s=process_time() - c)
        fit.save(path, data)

    try:
        with ExitStack() as stack:
            obj = chart(name, stack)
            data["census"] = obj.census()
            if name not in SALTS + SOLIDS:
                matrix, data["draws"] = draws(obj.rows, 1)
            save()
            a = data["archive"] = timed(obj.replay)
            tolerance = 1e-10 if name == "SO" else 5e-7
            data["archive_match"] = abs(a["cost"] - obj.expected) <= tolerance
            save()
            if not data["archive_match"]:
                raise ValueError((a["cost"], obj.expected))
            center = data["center"] = timed(obj.solve, obj.x, obj.ones)
            save()
            x = np.array(center["x"])
            u = data["unit"] = timed(obj.solve, x, obj.ones)
            data["unit_error"] = abs(u["cost"] - center["cost"]) / max(1, abs(center["cost"]))
            save()
            if name not in SALTS + SOLIDS + ("pz",) and not np.array_equal(matrix[0], obj.ones):
                data["draw"] = timed(obj.solve, x, matrix[0])
                save()
                if data["draw"]["status"] == "limit_reached" and name in SINGLES + ("PAS",):
                    previous = data["draw"]
                    new = timed(continue_draw, obj, previous, matrix[0])
                    for k in ("wall_s", "core_s"):
                        new[k] += previous[k]
                    data["draw"] = new
                save()
            data["profile"] = timed(profile_step, obj, center, *pilot_pin(obj, center))
            save()
    except Exception:
        data["error"] = traceback.format_exc()
    save()
    return name, data.get("error", "done")


class Salt(Chart):
    def __init__(self, name):
        retained = fit.read(SALT["retained"] / "summary.json.gz")
        if not wheel.evaluates(retained["wheel"]):
            raise ValueError("salt producer")
        stage = retained["stages"][name]
        self.laws = {k: (v["a0"], v["a1"]) for k, v in stage["laws"].items()}
        _, self.group, self.active_terms = next(s for s in SALT["stages"] if s[0] == name)
        coords = [
            axis(
                salt.LAWS[i] + f"/a{p}",
                self.laws[i][p],
                salt.BOUNDS[p],
                salt.SCALES[p],
                "1/K" if p else "1",
                reference_K=salt.T_SALT,
            )
            for i, p in self.active_terms
        ]
        self.base = SALT["declaration"]
        self.parameters, self.obs, records = self.bind(self.laws)
        rows = [
            term(
                f"{self.group}/{r['T']}/{r['m']}",
                self.group,
                "osmotic",
                str(r["T"]),
                1,
                r["observed"],
                scale=o.scale,
            )
            for r, o in zip(records, self.obs, strict=True)
        ]
        if [(r["T"], r["m"], r["observed"]) for r in records] != [
            (r["T"], r["m"], r["observed"]) for r in stage["rows"]
        ]:
            raise ValueError("salt rows changed")
        super().__init__(
            name,
            coords,
            rows,
            stage["final_cost"],
            dict(
                base=str(self.base.relative_to(wheel.ROOT)),
                fixed_laws=stage["laws"],
                source="Held 2014 and preceding archived sodium stages",
            ),
            dict(
                maximum_iterations=200,
                maximum_elapsed_time_seconds=3600.0,
                workers=1,
                function_tolerance=1e-12,
                parameter_tolerance=1e-12,
                gradient_tolerance=1e-10,
            ),
        )

    def bind(self, laws):
        p = epcsaft.Parameters.from_mapping(salt.salt_document(laws, self.base))
        rows = (
            salt.nacl_rows(p)
            if self.group == "NaCl"
            else salt.carbonate_rows(p, {self.group}, base=self.base)
        )
        return p, [r["item"] for r in rows], rows

    def native(self, p, free):
        return [
            reg.coordinate(
                p,
                [("temperature_law_coefficient", self.ids[j], 1.0)],
                origin=self.x[j],
                bounds=(self.lo[j], self.hi[j]),
                scale=self.scale[j],
            )
            for j in np.flatnonzero(free)
        ]

    def replay(self):
        return self.evaluate(self.x, None, self.ones, "replayed")

    def evaluate(self, x, fixed, w, status, **extra):
        laws = deepcopy(self.laws)
        for value, (i, power) in zip(x, self.active_terms, strict=True):
            v = list(laws[i])
            v[power] = float(value)
            laws[i] = tuple(v)
        p, obs, _ = self.bind(laws)
        out = [reg.predict(epcsaft.Mixture(p), o) for o in obs]
        if any(v.status.name != "Available" for v in out):
            raise ValueError("unavailable osmotic prediction")
        free = np.arange(len(x)) != fixed
        J = np.empty((len(obs), 0))
        if free.any():
            ev = reg.differentiate(
                self.parameters,
                self.native(self.parameters, np.ones(len(x), bool)),
                self.obs,
                optimizer=(x - self.x) / self.scale,
            )
            J = np.array(ev.residual_optimizer_gradient).reshape(len(obs), -1)[:, free]
        return self.result(
            x,
            np.sqrt(w) * [v.residual for v in out],
            J * np.sqrt(w[:, None]),
            [v.value for v in out],
            status,
            fixed=fixed,
            **extra,
        )

    def solve(self, start, w, fixed=None):
        x = start.copy()
        free = np.arange(len(x)) != fixed
        if not free.any():
            return self.evaluate(x, fixed, w, "fixed", usable=True)
        laws = deepcopy(self.laws)
        if fixed is not None:
            ion, power = self.active_terms[fixed]
            values = list(laws[ion])
            values[power] = x[fixed]
            laws[ion] = tuple(values)
        p, obs, _ = self.bind(laws)
        (res,) = reg.fit(
            p,
            self.native(p, free),
            [o for o, v in zip(obs, w, strict=True) if v],
            controls=reg.FitControls(**self.controls),
            starts=[((start - self.x) / self.scale)[free]],
        )
        x[free] = self.x[free] + self.scale[free] * res.optimizer
        return self.evaluate(
            x, fixed, w, res.status, solver_cost=res.final_cost, usable=res.usable, message=res.message
        )


def leave_series_out(obj):
    if obj.name not in SALTS + SOLIDS:
        raise ValueError("deterministic sensitivity only")
    series = [r["block"] for r in obj.rows]
    for k in sorted(set(series)):
        mask = (np.array(series) != k).astype(float)
        if mask.sum() < len(obj.x):
            yield k, dict(status="insufficient remaining series")
        else:
            yield k, obj.solve(obj.x, mask)


def propagation(obj, x):
    """#461 differential absorption heat and two 313.15 K bubble pressures."""
    from types import SimpleNamespace

    hot = import_module("analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.study")
    co2 = hot.CO2
    if obj.name == "MEA+MDEA":
        model = obj.model(x)
        fractions = {model["a1"]: 0.15, model["a2"]: 0.35}
    elif obj.name == "C4-heat":
        cal = obj.cal
        mixture = cal.mixture(dict(zip(obj.ids, x, strict=True)))
        return {
            **{
                f"{label}_pCO2_kPa": mixture.bubble(313.15, a)[0]["pCO2_kPa"]
                for label, a in (("lean", 0.2), ("rich", 0.4))
            },
            "minus_dH_kJ_mol": cal.joint.evaluate.heat(mixture, 313.15, 0.2),
        }
    else:
        point = obj.complete(x)
        route = ablation().study.ROUTE if obj.name == "SO" else obj.route
        spec = route.bind(point)
        masses = {
            r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"]
            for r in point["parameters"]["components"]
        }
        if obj.name == "pz":
            template = import_module("analyses.paper2.pz-heldout-benchmark.evaluate").template_for(
                spec, False
            )
            amine = hot.PZ
            fraction = 5 * masses[amine] / (1 + 5 * masses[amine])
        else:
            template = next(
                p
                for p in spec.problems.values()
                if p.reactions and len(p.phases) == 2 and p.feed.values.get(co2, 0) > 0
            )
            amine = hot.BASE["AMINE_IDS"][obj.name if obj.name in SINGLES else "mea"]
            fraction = 0.3
        model = hot.SUITE["single"](
            dict(point=point, spec=spec, bubble_template=template, masses=masses, amine_id=amine)
        )
        if obj.name == "pz":
            from . import mdea

            decl = mdea.FIT_SETS["reported"]
            model["thermal_refs"] = [dict(spec=fit.bind_fit(decl, fit.retained_endpoint(decl)[0]))]
        fractions = {amine: fraction}
    thermal = hot.thermal_record(model)
    liquid = epcsaft.Mixture(model["params"], thermochemistry=thermal)
    vapor = hot.pure(model, co2, thermal)
    feed, n = hot.SUITE["feed_wt"](model, fractions)
    result = {}
    for label, a in (("lean", 0.2), ("rich", 0.4)):
        amounts = dict(feed, **{co2: n * a})
        row, pb, state = hot.SUITE["solve"](model, 313.15, amounts)
        if row["status"] != "available":
            raise ValueError(row)
        result[label + "_pCO2_kPa"] = row["p_CO2_kPa"]
        if label == "lean":
            entry = dict(spec=SimpleNamespace(parameters=model["params"]), bubble_template=pb)
            heat = hot.BASE["eval_caloric_point"](
                entry, vapor, liquid, False, 313.15, amounts, max(1e5, 1.05 * state.pressure), state
            )
            if not heat["ok"]:
                raise ValueError(heat)
            result["dH_abs_kJ_mol"] = heat["dH_abs_kJ_mol"]
    return result


def score(name):
    path = OUT / (name + ".json")
    d = fit.read(path)
    if "center" not in d or name in SALTS + SOLIDS:
        return
    with ExitStack() as stack:
        obj = chart(name, stack)
        # Guard against scoring a changed observation basis after a pilot restart.
        if [(r["identity"], r["weight"]) for r in d["census"]["rows"]] != [
            (r["identity"], r["weight"]) for r in obj.rows
        ]:
            raise ValueError("pilot ledger changed")
        d["census"] = obj.census()
        cache = {}
        for key in ("archive", "center", "draw"):
            if key not in d:
                continue
            x = tuple(d[key]["x"])
            if x not in cache:
                cache[x] = timed(propagation, obj, np.array(x))
            d[key]["propagation"] = cache[x]
        fit.save(path, d)


def compare(d):
    """Retain raw values and all candidate reporting precisions, including rounding ties."""
    rows = []

    def add(role, key, a, b):
        printed = {str(n): [format(a, f".{n}g"), format(b, f".{n}g")] for n in (4, 5, 6)}
        rows.append(
            dict(
                role=role,
                key=key,
                archive=a,
                continued=b,
                printed=printed,
                changed=[n for n, (u, v) in printed.items() if u != v],
            )
        )

    a, c = d["archive"], d["center"]
    for q, u, v in zip(d["census"]["coordinates"], a["x"], c["x"], strict=True):
        if q.get("kind") == "reaction_enthalpy_shift":
            shift = hydrolysis_offset(d["owner"])
            u, v = u + shift, v + shift
        add("parameter", q["identity"], u, v)
    for role in ("metrics", "propagation"):
        for k, u in a.get(role, {}).items():
            if k not in ("wall_s", "core_s"):
                add(role, k, u, c[role][k])
    return dict(stop=any(r["changed"] for r in rows), rows=rows)


def profile_grid(obj, center, j, samples):
    """Signed physical targets. Extend interior grids through the observed spread."""
    value = center["x"][j]
    side = (obj.active(obj.x) | obj.active(center["x"])).get(obj.ids[j])
    lo, hi = obj.lo[j], obj.hi[j]
    if side:
        return [[lo + f * (hi - lo) if side == "lower" else hi - f * (hi - lo) for f in FRACTIONS]]
    if obj.name in SOLIDS:
        sd = obj.scale[j]
        limits = [value - 2 * sd, value + 2 * sd]
    elif obj.name in SALTS:
        sd = 0.1 * (hi - lo)
        limits = [lo, hi]
    else:
        values = np.asarray(samples)[:, j]
        sd = float(np.std(values, ddof=1))
        if not np.isfinite(sd) or sd <= 0:
            raise ValueError("interior profile needs resolved bootstrap spread")
        limits = [min(values), max(values)]
    grids = []
    for sign, bound, limit in zip((-1, 1), (lo, hi), limits, strict=True):
        grid = []
        f = 0.5
        while True:
            v = float(np.clip(value + sign * f * sd, lo, hi))
            grid.append(v)
            if v == bound or (f >= 1 and sign * (v - limit) >= 0):
                break
            f *= 2
        grids.append(grid)
    return grids


def profile(obj, center, j, samples, alternate=None):
    if alternate is None:
        alternate = getattr(obj, "alt", None)
    yield dict(center, index=j, coordinate=obj.ids[j], pinned=center["x"][j], distance=0.0, twice_delta=0.0)
    for targets in profile_grid(obj, center, j, samples):
        last = center
        for value in targets:
            current = profile_step(obj, center, j, value, last["x"])
            yield current
            if (last["active"].keys() - {obj.ids[j]}) != (current["active"].keys() - {obj.ids[j]}):
                yield profile_step(obj, center, j, (last["x"][j] + value) / 2, last["x"])
            last = current
        if alternate is not None:
            other = profile_step(obj, center, j, targets[-1], alternate)
            yield dict(other, alternate=True)
            if abs(other["cost"] - last["cost"]) > 1e-6 * max(1, abs(last["cost"])):
                mid = (targets[-1] + (targets[-2] if len(targets) > 1 else center["x"][j])) / 2
                for start in (other, last):
                    yield profile_step(obj, center, j, mid, start["x"])


def continue_draw(obj, result, w):
    """Same controls and two replay-gated continuations as fit.continue_fit."""
    if obj.name not in SINGLES + ("PAS",):
        return result
    for _ in range(2):
        if result["status"] != "limit_reached":
            break
        point = obj.complete(np.array(result["x"]))
        spec = obj.route.bind(point)
        if obj.name == "PAS":
            _, obs, _ = ablation().study.fit_rows(spec)
        else:
            obs = [spec.observation(r) for r in spec.inputs["observations"]["fitted"]]
        pred = [reg.predict(spec.model, o) for o in obs]
        if not all(v.status.name == "Available" and v.requested_tolerance_met for v in pred):
            raise ValueError("unavailable continuation replay")
        r = np.sqrt(w * obj.weights) * np.array([v.residual for v in pred])
        result["replay_cost"] = float(r @ r / 2)
        if not math.isclose(result["replay_cost"], result["cost"], rel_tol=1e-8):
            raise ValueError("continuation replay cost")
        result = dict(obj.solve(np.array(result["x"]), w), previous_stage=result)
    return result


def forecast(d):
    """Minimum grids only. The pilot estimates marginal cost, not a time guarantee."""
    name = d["owner"]
    active = d["census"]["active"] | d.get("center", {}).get("active", {})
    n = len(d["census"]["coordinates"])
    pins = len(active)
    # Deterministic charts cover every coefficient in place of bootstrap ranges.
    interior = n - pins if name in SALTS + SOLIDS + ("mea",) else int(name == "PAS")
    points = 4 * pins + 4 * interior
    if name in SOLIDS:
        points = 6 * n
    if name in SALTS:
        points = 4 * pins + 10 * interior
    alternate_checks = pins + 2 * interior if name in ("mea", "amp", "SO", "PAS", "pz") else 0
    points += alternate_checks
    if "profile" not in d or (name not in SALTS + SOLIDS and "draw" not in d):
        return dict(profile_points=points, unmeasured=True)
    per_draw = d.get("draw", {}).get("wall_s", 0) + d.get("draw", {}).get("propagation", {}).get("wall_s", 0)
    series = len({v["block"] for v in d["census"]["rows"]}) if name in SALTS + SOLIDS else 0
    base = points * d["profile"]["wall_s"] + (series if series > 1 else 0) * d["center"]["wall_s"]
    return dict(
        profile_points=points,
        alternate_checks=alternate_checks,
        series=series,
        profile_and_deletion_s=base,
        per_draw_s=per_draw,
        minutes_at_five={str(b): (base + b * per_draw) / 300 for b in (16, 32, 64)},
    )


def summarize():
    data = {name: fit.read(OUT / (name + ".json")) for name in OWNERS}
    census = {name: d["census"] for name, d in data.items() if "census" in d}
    for name, c in census.items():
        c["identity_weight_hash"] = fit.fingerprint([(r["identity"], r["weight"]) for r in c["rows"]])
        c["archive_stationary"] = data[name].get("archive", {}).get("stationary")
        c["center_active"] = data[name].get("center", {}).get("active")
    for name in ("dea", "amp"):
        if name in census:
            report_hydrolysis(name, census[name]["coordinates"])
    fit.save(OUT / "census.json", census)
    comparisons = {
        name: compare(d) if "center" in d else dict(unavailable=d.get("error", "incomplete"))
        for name, d in data.items()
    }
    fit.save(OUT / "center_comparison.json", comparisons)
    pilots = {}
    for name, d in data.items():
        r = {k: d.get(k) for k in ("wall_s", "core_s", "archive_match", "unit_error", "error")}
        r["forecast"] = forecast(d) if name in census else dict(unmeasured=True)
        for stage in ("archive", "center", "unit", "draw", "profile"):
            if stage in d:
                r[stage] = {
                    k: v
                    for k, v in d[stage].items()
                    if k
                    not in ("predictions", "residuals", "previous_stage", "metrics", "projected_gradient")
                }
        for clock in ("wall_s", "core_s"):
            seen = set()
            for stage in ("archive", "center", "draw"):
                if stage in d and "propagation" in d[stage]:
                    x = tuple(d[stage]["x"])
                    if x not in seen:
                        r[clock] += d[stage]["propagation"][clock]
                        seen.add(x)
        pilots[name] = r
    minutes = {
        str(n): sum(p["forecast"].get("minutes_at_five", {}).get(str(n), 0) for p in pilots.values())
        for n in (16, 32, 64)
    }
    missing = [k for k, p in pilots.items() if p["forecast"].get("unmeasured")]
    (wide,) = (
        r
        for r in table(PROTO / "mea-wide-bounds/starts.csv")
        if r["selected"] == "True" and r["arm"] == "PAS-prime-wide"
    )
    undecided = [
        (name, stage)
        for name, d in data.items()
        for stage in ("center", "unit", "draw", "profile")
        if stage in d
        and (
            not d[stage].get("usable", True)
            or d[stage]["status"] == "limit_reached"
            or d[stage].get("twice_delta", 0) < -1e-6 * max(1, d["center"]["cost"])
        )
    ]
    result = dict(
        undecided=undecided,
        engine=engine(),
        owners=pilots,
        coordinates=sum(len(c["coordinates"]) for c in census.values()),
        forecasts_complete=not missing,
        insufficient_budget_even_before_unmeasured=minutes["32"] > 110,
        conditional_series="Source or stock/run where identified. Isotherm and table groupings indicate within-source sensitivity only.",
        pressurized_heat="Differential absorption enthalpy at max(1 bar, 1.05 times bubble pressure)",
        not_stationary=[k for k, d in data.items() if "center" in d and not d["center"]["stationary"]],
        conditional_on="Fixed retained donors, chart, native data selection, covariance and stability cuts",
        propagation="313.15 K, alpha 0.2 and 0.4 mol CO2/mol amine, differential heat at 0.2; 30 wt% singles, 5 m PZ, 15+35 wt% MEA+MDEA",
        pas_wide_cost=float(wide["replay_objective"]),
        printed_shift=[n for n, r in comparisons.items() if r.get("stop")],
        unmeasured=missing,
        minutes_at_five_lower_estimate=minutes,
        budget_minutes=110,
        forecast_basis="Single-worker elapsed time per draw/profile, perfect scheduling, minimum grids only. Includes retained alternate extrema. Excludes extra spread bracketing and adaptive refinements.",
        stop=bool(
            missing
            or undecided
            or any(d.get("error") for d in data.values())
            or any(r.get("stop") for r in comparisons.values())
            or minutes["32"] > 110
            or any(d.get("unit_error", math.inf) > 1e-6 or not d.get("archive_match") for d in data.values())
        ),
    )
    fit.save(OUT / "pilot_summary.json", result)
    return result


def run_owner(name):
    name, status = pilot(name)
    if status == "done":
        try:
            score(name)
        except Exception:
            path = OUT / (name + ".json")
            d = fit.read(path)
            status = d["error"] = traceback.format_exc()
            fit.save(path, d)
    return name, status


def main():
    if any(os.environ.get(k) != "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")):
        raise ValueError("set each native thread count to one")
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--preflight", choices=OWNERS)
    name = parser.parse_args().preflight
    if name:
        d = preflight(name)
        changes = printed_changes(d) if name == "C4-heat" else compare(d)["stop"]
        print(name, "printed changes", changes)
        return int(bool(changes))

    workers = min(5, int(os.environ["AGENT_HEAVY_CORES"]))
    # Legacy owners use conflicting top-level sibling imports. Isolate each chart.
    with ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=1) as pool:
        for name, status in pool.map(run_owner, OWNERS):
            print(name, status, flush=True)
    return int(summarize()["stop"])


if __name__ == "__main__":
    raise SystemExit(main())

"""PZ chemistry, calibration chart and Paper 1 shared parameter binding."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import epcsaft
import numpy as np
from epcsaft import equilibrium as eq

from analyses.amines.model import (
    Route,
    parameter_values,
    target_identity,
    with_parameter_values,
)
from analyses.amines.wheel import ROOT, evaluates, verify

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
RESULTS = HERE / "results"
ARCHIVE = ROOT / "analyses/amines/results/prototype/pz-stage0/a12_inputs.zip"
DONOR = ROOT / "analyses/amines/results/move/mdea/reported/fit/A.json.gz"
DONOR_HASH = "e955c252bc664459fbf03cf9e27050b1ef4f5b86be3bc7d792949e8fcbcf2bc0"
WHEEL = "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
PZ = "piperazine"
HPZCOO = "protonated-piperazine-carbamate"
WATER_MOLAR_MASS = 0.0180153  # kg/mol, A12 stock convention
VAPOR = ["water", "carbon-dioxide", PZ]
ARMS = ("reported", "a12-control-12", "piperidine-permittivity")
SHARED = {
    "water",
    "carbon-dioxide",
    "hydroxide-anion",
    "hydronium-cation",
    "carbonate-anion",
    "bicarbonate-anion",
}


def csv_rows(name):
    with (INPUTS / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def save(path, value):
    data = (json.dumps(value, allow_nan=False, separators=(",", ":")) + "\n").encode()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)
    tmp.replace(path)


def checked(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Input fingerprint mismatch: {path}")
    return path


@contextmanager
def route_context(*, historical=False, vapor=VAPOR, retained_evaluation=False):
    for name, digest in load(INPUTS / "stage1-sources.json")["input_sha256"].items():
        checked(INPUTS / name, digest)
    if not (evaluates(WHEEL) if retained_evaluation else verify() == WHEEL):
        raise ValueError("Stage 1 requires the qualified 0.1.2 wheel")
    with TemporaryDirectory(prefix="pz-stage1-") as tmp:
        with ZipFile(
            checked(
                ARCHIVE,
                "7285551c2f859ecb0e468e3404c328b668ce1d30f8789a9a3bd02483b04ccb39",
            )
        ) as archive:
            archive.extractall(tmp)
        yield PZRoute(
            Path(tmp) / "previous.json",
            reference_pressure_pa=None if historical else 100_000.0,
            vapor=vapor,
        )


def proxy_dielectric(mapping):
    pure = epcsaft.Pure(epcsaft.Parameters.from_mapping(mapping, components=[PZ]))
    T = np.arange(313.15, 394.0, 5.0)
    rho = []
    for t in T:
        problem = eq.Problem(
            T=t,
            P=eq.Free(1e4),
            feed=eq.Amounts({PZ: 1.0}),
            phases=[
                eq.Phase("L", kind="liquid", support=[PZ]),
                eq.Phase("V", kind="vapor", support=[PZ], amount=eq.Pinned(0.0)),
            ],
            row_tolerance=1e-10,
        )
        result = eq.solve_equilibrium(pure, problem)
        if not result.requested_tolerance_met:
            raise ValueError(f"Pure PZ saturation at {t}: {result.message}")
        rho.append(result.molar_densities[0] / 1000)  # mol/L
    target = 4.25 + 1532 * (1 / T - 1 / 298.15)
    rho = np.array(rho)
    dv, product = np.linalg.lstsq(
        np.column_stack((-rho, rho / T)), target - 1, rcond=None
    )[0]
    return dict(
        dielectric_volume_L_mol=float(dv),
        dielectric_temperature_K=float(product / dv),
        T_K=T.tolist(),
        saturated_density_mol_L=rho.tolist(),
        target=target.tolist(),
        predicted=(1 + rho * (product / T - dv)).tolist(),
    )


class PZRoute(Route):
    def __init__(self, *args, vapor=VAPOR, **kwargs):
        super().__init__(*args, **kwargs)
        if vapor is not None:
            self.config["vapor_species"] = list(vapor)
        self.use_historical_vapor = vapor is None

    def bind(self, point):
        spec = super().bind(point)
        if self.use_historical_vapor:
            return spec
        vapor = spec.spec["templates"]["bubble"]["phases"][1]
        vapor.update(
            support=VAPOR.copy(),
            composition_guess={"water": 0.5, "carbon-dioxide": 0.4999, PZ: 0.0001},
        )
        for problem in spec.problems.values():
            if len(problem.phases) == 2:
                problem.phases = [
                    problem.phases[0],
                    eq.Phase(
                        "V",
                        kind="vapor",
                        support=VAPOR.copy(),
                        amount=eq.Pinned(0.0),
                        composition_guess=vapor["composition_guess"].copy(),
                    ),
                ]
        return spec

    def historical_point(self):
        ref = self.config["reference"]
        return dict(
            parameters=self.load(ref),
            reactions=self.load(ref["reactions"]),
            coordinates=self.load(ref["coordinates"]),
        )

    def endpoint_mapping(self, start, report, declared):
        endpoint = super().endpoint_mapping(start, report, declared)
        # Route.bind extends law evaluation intervals for each study. Preserve
        # the source declarations for the five frozen laws in published points.
        endpoint["reactions"]["aqueous"][:5] = start["reactions"]["aqueous"][:5]
        return endpoint

    def start(self, arm):
        if arm not in ARMS:
            raise ValueError(arm)
        ref = self.config["reference"]
        mapping, reactions, coordinates = (
            self.load(ref),
            self.load(ref["reactions"]),
            load(self.path.parent / "endpoint-coordinates.json"),
        )
        common = load(checked(DONOR, DONOR_HASH))["endpoint"]
        frozen = common["parameters"]
        for field in ("model_families", "model_coefficients"):
            mapping[field] = frozen[field]
        comps = {c["component_id"]: c for c in frozen["components"]}
        mapping["components"] = [
            comps[c["component_id"]] if c["component_id"] in SHARED else c
            for c in mapping["components"]
        ]

        def pair(p):
            return frozenset((p["component_id_a"], p["component_id_b"]))

        mapping["pairs"] = [p for p in mapping["pairs"] if not pair(p) <= SHARED] + [
            p for p in frozen["pairs"] if pair(p) <= SHARED
        ]
        inorganic = {
            r["name"]: r
            for r in common["reactions"]["aqueous"]
            if r["name"] in ("R1", "R2", "R3")
        }
        reactions["aqueous"] = [
            inorganic.get(r["name"], r) for r in reactions["aqueous"]
        ]
        updates = {}
        for q in coordinates:
            for family, target, factor in q.get("targets", []):
                if family == "born_diameter":
                    updates[target_identity(mapping, family, target)] = (
                        factor * q["origin"]
                    )
        if arm != "a12-control-12":
            k = next(
                q for q in coordinates if q["name"] == "piperazinium/bicarbonate-k"
            )
            for family, target, _ in k["targets"]:
                updates[target_identity(mapping, family, target)] = 0.0
            coordinates.remove(k)
        if arm == "piperidine-permittivity":
            upstream = load(RESULTS / "upstream.json.gz")
            if upstream["wheel"] != WHEEL or upstream["donor_sha256"] != DONOR_HASH:
                raise ValueError("Piperidine proxy requires the Stage 1 upstream fit")
            dv, dt = (
                upstream["proxy"][k]
                for k in ("dielectric_volume_L_mol", "dielectric_temperature_K")
            )
            for species in (PZ, HPZCOO):
                updates.update(
                    {
                        f"component/{species}/dielectric_volume": dv,
                        f"component/{species}/dielectric_temperature": dt,
                    }
                )
        return dict(
            parameters=with_parameter_values(mapping, updates),
            reactions=reactions,
            coordinates=coordinates,
        )


def seed(point, label):
    if label == "A12":
        return [0.0] * len(point["coordinates"])
    if label != "neutral":
        raise ValueError(label)
    values = {"sigma": 5.0, "u": 274.1, "water-k": 0.0, "bicarbonate-k": 0.0}
    u = []
    for q in point["coordinates"]:
        if q.get("kind") == "reaction_coordinate":
            x = sum(q["bounds"]) / 2  # published Ermatchkov law, zero offset
        else:
            group, quantity = q["name"].split("/")
            x = 3.7136 if (group, quantity) == (HPZCOO, "sigma") else values[quantity]
        u.append((x - q["origin"]) / q["scale"])
    return u


def target_rows():
    """Yield source observables, including extrapolation splits and duplicate measurements."""
    for name, file in (
        ("Hilliard D.5", "hilliard-d5.csv"),
        ("Hilliard D.2", "hilliard-d2.csv"),
        ("Hartono 2021", "hartono_2021_pz.csv"),
        ("Ermatchkov 2006", "ermatchkov2006.csv"),
        ("Derks 2005", "derks_2005.csv"),
        ("Xu 2011", "xu_2011.csv"),
        ("Kamps 2003", "kamps2003-table3.csv"),
        ("Bishnoi 2000", "bishnoi_2000.csv"),
        ("Dugas 2011", "dugas_2011.csv"),
    ):
        for idx, raw in enumerate(csv_rows(file), 1):
            if raw.get("decision", "").startswith("exclude"):
                continue
            t = float(raw["T_K"]) if "T_K" in raw else 273.15 + float(raw["T_C"])
            alpha = (
                float(raw["alpha_per_PZ"])
                if "alpha_per_PZ" in raw
                else 2 * float(raw.get("alpha_per_alkalinity", 0.0))
            )
            if "mPZ" in raw or "m_PZ" in raw:
                m = float(raw.get("mPZ") or raw["m_PZ"])
            elif "PZ_M" in raw:
                M = float(raw["PZ_M"])
                m = M / (1.0 - 0.086136 * M)
            else:
                w = float(raw["PZ_mass_percent"]) / 100
                m = w / (0.086136 * (1 - w))
            label = "Prediction"
            if name.startswith(("Xu", "Kamps", "Derks", "Bishnoi", "Dugas")) or (
                name == "Ermatchkov 2006" and t > 380
            ):
                label = "Extrapolation"
            if name == "Dugas 2011" and float(raw["T_C"]) < 80:
                continue
            if name == "Hartono 2021":
                obs = {raw["quantity"]: 1000 * float(raw["pressure_kPa"])}
            else:
                obs = {
                    q: float(raw[k]) * factor
                    for k, q, factor in (
                        ("pCO2_kPa", "P_CO2", 1000),
                        ("pCO2_Pa", "P_CO2", 1),
                        ("pPZ_kPa", "P_PZ", 1000),
                        ("pPZ_Pa", "P_PZ", 1),
                        ("pH2O_Pa", "P_H2O", 1),
                        ("p_MPa", "P_tot", 1e6),
                        ("pTot_kPa", "P_tot", 1000),
                    )
                    if k in raw
                }
            for q, P in obs.items():
                role = (
                    "Correlation" if name == "Hilliard D.5" and q == "P_CO2" else label
                )
                yield dict(
                    campaign=name,
                    file=file,
                    row=idx,
                    quantity=q,
                    observed=P,
                    unit="Pa",
                    T_K=t,
                    mPZ=m,
                    alpha_per_PZ=alpha,
                    role=role,
                    locator={
                        k: raw[k]
                        for k in ("table", "page", "block", "row", "column")
                        if k in raw
                    },
                )


def bubble(spec, t, m, alpha, guess):
    # Enlarge only the numerical evaluation interval for Xu's high-temperature
    # hold-out. Source validity limits and calibration declarations remain fixed.
    for group in spec.spec["chemistry"]["reactions"].values():
        for reaction in group:
            law = reaction["correlation"]
            law["temperature_max"] = max(law["temperature_max"], t)
    opts = dict(T=t, P=guess, water=1 / WATER_MOLAR_MASS, amine=m, co2=m * alpha)
    problem = spec.problem("bubble", opts)
    if not alpha:
        support = [
            "water",
            PZ,
            "hydronium-cation",
            "hydroxide-anion",
            "piperazinium",
            "piperazinediium",
        ]
        problem.feed = eq.Amounts({"water": opts["water"], PZ: m})
        problem.phases = [
            eq.Phase("L", kind="liquid", support=support),
            eq.Phase("V", kind="vapor", support=["water", PZ], amount=eq.Pinned(0.0)),
        ]
        problem.reactions = [
            r for r in problem.reactions if r.name in ("R1", "P1", "P2")
        ]
    solved = eq.solve_equilibrium(spec.model, problem)
    values = {}
    n = len(spec.parameters.component_ids)
    if len(solved.mole_fractions) == 2 * n and math.isfinite(solved.pressure):
        fractions = dict(
            zip(spec.parameters.component_ids, solved.mole_fractions[n:], strict=True)
        )
        values = {
            "P_tot": solved.pressure,
            **{
                q: solved.pressure * fractions[k]
                for q, k in (
                    ("P_CO2", "carbon-dioxide"),
                    ("P_PZ", PZ),
                    ("P_H2O", "water"),
                )
            },
        }
    return dict(
        values=values,
        passed=bool(solved.requested_tolerance_met),
        message=solved.message,
        max_residual=max((abs(v) for v in solved.residuals), default=None),
    )


def calibration_replay(spec):
    rows = [spec.prediction(r) for r in spec.inputs["observations"]["fitted"]]
    if any(
        r["status"] != "Available" or not r["requested_tolerance_met"] for r in rows
    ):
        return dict(rows=rows, cost=None)
    weighted = spec.whiten([r["residual"] for r in rows])
    for r, residual in zip(rows, weighted, strict=True):
        r["weighted_residual"] = float(residual)
    return dict(rows=rows, cost=float(weighted @ weighted / 2))


def validation(route, point, fit_cost):
    from analyses.amines.fit import fingerprint

    spec = route.bind(point)
    replay = calibration_replay(spec)
    out, solved = [], {}
    for row in target_rows():
        key = (row["T_K"], row["mPZ"], row["alpha_per_PZ"])
        if key not in solved:
            try:
                solved[key] = bubble(spec, *key, max(1e4, row["observed"]))
            except (ValueError, RuntimeError, TypeError) as exc:
                solved[key] = dict(passed=False, values={}, message=str(exc))
        result = solved[key]
        out.append(
            dict(
                row,
                predicted=result["values"].get(row["quantity"]),
                passed=result["passed"],
                message=result["message"],
                max_residual=result.get("max_residual"),
            )
        )
    for row in replay["rows"]:
        if row["group"].startswith("NMR"):
            out.append(
                dict(
                    campaign="Ermatchkov 2003",
                    quantity=row["group"],
                    row=row["identity"],
                    observed=row["observed"],
                    predicted=row.get("value"),
                    unit="fraction",
                    role="Correlation",
                    passed=row["status"] == "Available"
                    and row["requested_tolerance_met"],
                )
            )
    return dict(
        endpoint_fingerprint=fingerprint(point),
        rows=out,
        replay=replay,
        fit_cost=fit_cost,
        replay_relative_difference=None
        if fit_cost is None or replay["cost"] is None
        else abs(replay["cost"] - fit_cost) / fit_cost,
        diagnostics=calibration_diagnostics(route, spec, point, replay),
    )


def calibration_diagnostics(route, spec, point, replay):
    from analyses.amines.properties import endpoint_diagnostics

    if replay["cost"] is None:
        return {}
    declared = dict(
        point, coordinates=[{"identity": q["name"], **q} for q in point["coordinates"]]
    )
    return endpoint_diagnostics(spec, replay, declared, route.config["optimizer"])


def freeman_check(route, point):
    from analyses.amines.fit import fingerprint
    from importlib import import_module
    from scipy.optimize import brentq

    benchmark = import_module("analyses.amines.results.prototype.pz-fosbol-sle.run")
    liquid = benchmark.from_spec(route.bind(point), point)
    records = benchmark.read_rows(
        benchmark.HERE / "fosbol_2011_sle.csv",
        "fa77edaa897fa640ba6d069bf68c627278471485f930281812b4643ea520b41e",
    )
    rows = [r for r in records if r["table"] == "1" and r["solid"] == benchmark.HEX]
    t = np.array([float(r["T_K"]) for r in rows])
    q = [
        liquid.lnq(T, float(r["w_PZ"]))[benchmark.HEX]
        for T, r in zip(t, rows, strict=True)
    ]
    a, b = np.linalg.lstsq(np.column_stack((np.ones_like(t), 1 / t)), q, rcond=None)[0]
    liquid.laws[benchmark.HEX] = (float(a), float(b), 0.0)
    curves, crossings = [], {}
    for m in (8, 10):
        w = m * liquid.masses[PZ] / (1 + m * liquid.masses[PZ])

        def residual(alpha):
            return liquid.affinity(293.15, w, alpha=alpha)[benchmark.HEX]

        at20 = []
        for alpha in np.linspace(0, 0.4, 17):
            try:
                T = benchmark.temperature(liquid, w, alpha=alpha, solid=benchmark.HEX)
                curves.append(dict(mPZ=m, alpha_per_alkalinity=alpha, T_K=T))
                at20.append((alpha, residual(alpha)))
            except (ValueError, RuntimeError) as exc:
                curves.append(dict(mPZ=m, alpha_per_alkalinity=alpha, error=str(exc)))
        crossings[str(m)] = [
            brentq(residual, x1, x2)
            for (x1, f1), (x2, f2) in zip(at20, at20[1:])
            if f1 * f2 < 0
        ]
    return dict(
        endpoint_fingerprint=fingerprint(point),
        fosbol_rows=len(rows),
        a=float(a),
        b_K=float(b),
        curves=curves,
        crossings_at_20C=crossings,
    )


def upstream_replay(route):
    from epcsaft import regression as reg

    point = route.start("reported")
    laws = {r["name"]: r["correlation"] for r in point["reactions"]["aqueous"]}
    protonation = {}
    for name in ("P1", "P2"):
        rows = [r for r in csv_rows("hamborg-table16.csv") if r["law"] == name]
        T = np.array([float(r["T_K"]) for r in rows])
        y = np.array([float(r["lnK"]) for r in rows])
        sigma = np.array([float(r["scale_lnK"]) for r in rows])
        X = np.column_stack((np.ones_like(T), 1 / T, np.log(T / 313.15)))
        abc = np.linalg.lstsq(X / sigma[:, None], y / sigma, rcond=None)[0]
        frozen = np.array([laws[name][k] for k in ("a", "b", "c")])
        protonation[name] = dict(
            rows=len(rows),
            refit_abc=abc.tolist(),
            frozen_abc=frozen.tolist(),
            max_lnK_difference=float(np.max(abs(X @ (abc - frozen)))),
            residuals=(X @ frozen - y).tolist(),
        )
    pars = epcsaft.Parameters.from_mapping(
        point["parameters"], components=[PZ, "water"]
    )
    ids = [f"pair/pz-water/k{i}" for i in range(2)]
    values = parameter_values(point["parameters"])
    coords = [
        reg.coordinate(
            pars,
            [("temperature_law_coefficient", ident, 1.0)],
            origin=values[ident],
            scale=scale,
            bounds=(-bound, bound),
        )
        for ident, scale, bound in zip(ids, (0.05, 0.001), (0.5, 0.005), strict=True)
    ]
    observations, raw = [], []
    for r in csv_rows("hartono-table6.csv"):
        x, y, t, p = (float(r[k]) for k in ("x", "y", "T_K", "P_kPa"))
        prob = eq.Problem(
            T=t,
            P=eq.Free(p * 1000),
            feed=eq.Amounts({PZ: x, "water": 1 - x}),
            phases=[
                eq.Phase(
                    "L",
                    kind="liquid",
                    support=[PZ, "water"],
                    composition_guess={PZ: x, "water": 1 - x},
                ),
                eq.Phase(
                    "V",
                    kind="vapor",
                    support=[PZ, "water"],
                    composition_guess={PZ: y, "water": 1 - y},
                    amount=eq.Pinned(0.0),
                ),
            ],
            row_tolerance=1e-10,
        )
        for kind, obs, scale, options in (
            ("pressure", p * 1000, 300, {}),
            (
                "mole_fraction",
                y,
                math.hypot(0.01 * y, 0.00005 / math.sqrt(3)),
                dict(phase="V", species=[PZ]),
            ),
        ):
            item = reg.observation(
                pars,
                kind,
                prob,
                observed=obs,
                form="difference",
                scale=scale,
                **options,
            )
            if r["role"] == "calibration":
                observations.append(item)
            prediction = reg.predict(epcsaft.Mixture(pars), item)
            raw.append(
                dict(
                    row=r["row"],
                    kind=kind,
                    observed=obs,
                    predicted=prediction.value,
                    role=r["role"],
                    status=prediction.status.name,
                )
            )
    controls = reg.FitControls(
        workers=3,
        maximum_iterations=100,
        function_tolerance=1e-10,
        parameter_tolerance=1e-10,
        gradient_tolerance=1e-8,
        maximum_elapsed_time_seconds=600,
    )
    result = reg.fit(pars, coords, observations, controls=controls)
    proxy = proxy_dielectric(point["parameters"])
    return dict(
        hamborg=protonation,
        hartono_2013=dict(
            rows=raw,
            calibration_rows=len(observations) // 2,
            final_cost=result.final_cost,
            status=result.status,
            refit_k=list(result.physical),
            frozen_k=[values[k] for k in ids],
        ),
        proxy=proxy,
        wheel=WHEEL,
        donor_sha256=DONOR_HASH,
    )

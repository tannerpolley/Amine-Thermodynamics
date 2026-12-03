"""Fosbøl Tables 1–3, Hilliard DSC comparison and Freeman lean hydrate boundary at 1 bar."""

from __future__ import annotations

import copy
import csv
import gzip
import json
import math
import os
import sys
import tempfile
import warnings
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import epcsaft  # noqa: E402
import numpy as np  # noqa: E402
from epcsaft import equilibrium as eq  # noqa: E402
from scipy.optimize import brentq, minimize_scalar  # noqa: E402

from analyses.amines import amp, fit  # noqa: E402
from analyses.amines.wheel import verify  # noqa: E402

stage0 = import_module("analyses.amines.results.prototype.pz-stage0.run")
blending = import_module("analyses.amines.results.prototype.low-hanging-checks.run")
PZ, WATER, AMP, CO2 = "piperazine", "water", "aminomethylpropanol", "carbon-dioxide"
ICE, HEX, HEMI, ANH = "ice", "PZ·6H2O", "PZ·½H2O", "PZ"
FORMULAS = {
    ICE: {WATER: 1},
    HEX: {PZ: 1, WATER: 6},
    HEMI: {PZ: 1, WATER: 0.5},
    ANH: {PZ: 1},
}
TREF, P = 313.15, 100_000.0
WINDOW = (210.0, 415.0)
STANDARD = "aqueous-mole-fraction-infinite-dilution-water-v1"


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected bytes in {path}")
    return data


def read_rows(path, digest):
    return list(csv.DictReader(checked(path, digest).decode().splitlines()))


def widened(reactions):
    result = []
    for reaction in reactions:
        r = copy.copy(reaction)
        c = r.correlation
        r.correlation = eq.ReactionLogPolynomial(
            c.a,
            c.b,
            c.c,
            c.d,
            c.reference_temperature,
            *WINDOW,
            c.standard_state_id,
            c.e,
            c.f,
        )
        result.append(r)
    return result


class Liquid:
    """One reactive liquid composition model. Pinned zero-amount solids probe its activities."""

    def __init__(self, model, ids, masses, reference, reactions):
        self.model = model
        self.ids = list(ids)
        self.masses = masses
        self.reference = reference
        self.reactions = widened(reactions)
        self.laws = {s: (0.0, 0.0, 0.0) for s in FORMULAS}

    def feed(self, w, amp_w, alpha):
        feed = {WATER: (1.0 - w - amp_w) / self.masses[WATER]}
        if PZ in self.masses:
            feed[PZ] = w / self.masses[PZ]
        if AMP in self.masses:
            feed[AMP] = amp_w / self.masses[AMP]
        if alpha:
            feed[CO2] = 2 * alpha * feed[PZ]
        return feed

    def solve(self, T, w, amp_w=0.0, alpha=0.0, *, free=False):
        feed = self.feed(w, amp_w, alpha)
        # A12 has eight aqueous reactions when loaded. At zero CO2 retain
        # water and amine protonation reactions, as at the Stage 0 endpoints.
        active = (
            set(self.ids)
            if alpha
            else set(stage0.SOLIDS["hydrate"])
            | {
                "hydronium-cation",
                "hydroxide-anion",
                "piperazinium",
                "piperazinediium",
                AMP,
                "protonated-aminomethylpropanol",
            }
        )
        support = [s for s in self.ids if s in active]
        reactions = [r for r in self.reactions if set(r.stoichiometry) <= active]
        solids = []
        for solid, formula in FORMULAS.items():
            if all(feed.get(s, 0.0) > 0 for s in formula):
                a, b, c = self.laws[solid] if free else (0.0, 0.0, 0.0)
                solids.append(
                    eq.Solid(
                        solid,
                        formula=formula,
                        correlation=eq.ReactionLogPolynomial(
                            a, b, c, 0.0, TREF, *WINDOW, STANDARD
                        ),
                        reference=eq.ReactionReference(
                            eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, P
                        ),
                        molar_volume_m3_per_mol=1e-4,
                        amount=eq.Free() if free else eq.Pinned(0.0),
                    )
                )
        problem = eq.Problem(
            T=float(T),
            P=P,
            feed=eq.Amounts(feed),
            phases=[eq.Phase("L", kind="liquid", support=support)],
            reactions=reactions,
            neutral_reference=self.reference,
            solids=solids,
            row_tolerance=1e-10,
        )
        result = eq.solve_equilibrium(self.model, problem)
        if not result.success:
            raise ValueError(
                f"{T=} {w=} {amp_w=} {alpha=} {free=}: {result.message}, "
                f"residuals={result.residuals}"
            )
        return result, dict(
            zip((s.name for s in solids), result.solid_affinity_decades, strict=True)
        )

    @lru_cache(maxsize=8192)
    def lnq(self, T, w, amp_w=0.0, alpha=0.0):
        _, si = self.solve(T, w, amp_w, alpha)
        return {s: v * math.log(10) for s, v in si.items()}

    def affinity(self, T, w, amp_w=0.0, alpha=0.0):
        return {
            s: q - log_k(self.laws[s], T)
            for s, q in self.lnq(T, w, amp_w, alpha).items()
        }


def log_k(law, T):
    a, b, c = law
    return a + b / T + c * math.log(T / TREF)


def from_spec(spec, point):
    template = max(spec.problems.values(), key=lambda p: len(p.reactions))
    masses = {
        c["component_id"]: c["fixed"]["molar_mass"]["value"]["magnitude"]
        for c in point["parameters"]["components"]
    }
    return Liquid(
        spec.model,
        spec.parameters.component_ids,
        masses,
        template.neutral_reference,
        template.reactions,
    )


def make_models(folder):
    archive = stage0.HERE / "a12_inputs.zip"
    checked(archive, "7285551c2f859ecb0e468e3404c328b668ce1d30f8789a9a3bd02483b04ccb39")
    with ZipFile(archive) as z:
        z.extractall(folder)
    route, _, point = stage0.endpoint(folder)
    pz_point = stage0.fixed_shared_point(point)
    pz = from_spec(route.bind(pz_point), pz_point)
    base = ROOT / "analyses/amines/results/move"
    amp_point = json.loads(
        gzip.decompress(
            checked(
                base / "amp/reported/fit/A.json.gz",
                "3cdbac1d2d36bee0651e564788b162cd1d35be38c9f575cf4a4166d7404e7ad6",
            )
        )
    )["endpoint"]
    amp_liquid = from_spec(
        fit.route_for(amp.FIT_SETS["reported"]).bind(amp_point), amp_point
    )
    # The published blend assembler uses MEA's generic pair and WS edge schemas.
    mea_point = json.loads(
        gzip.decompress((base / "mea/reported/fit/A.json.gz").read_bytes())
    )["endpoint"]
    blending.AMINE_IDS["pz"] = PZ
    blend = blending.assemble_blend(
        {
            "amp": {"point": amp_point},
            "pz": {"point": pz_point},
            "mea": {"point": mea_point},
        },
        "amp",
        "pz",
    )
    # The original charge-balancing helper only encountered monocations.
    # Preserve equal cation ratios, weighted by charge for the PZ dication.
    ratios = blend["neutral_ref"]["solute_molality_ratios"]
    charges = {
        c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
        for c in blend["mapping"]["components"]
    }
    cations = [c for c in ratios if charges[c] > 0 and c != "hydronium-cation"]
    required = -sum(charges[c] * r for c, r in ratios.items() if c not in cations)
    for c in cations:
        ratios[c] = required / sum(charges[s] for s in cations)
    assert abs(sum(charges[c] * r for c, r in ratios.items())) < 1e-12
    # Only the unloaded blend is requested.
    reactions = [
        r for r in amp_liquid.reactions if r.name in ("R1", "AMP-dissociation")
    ]
    reactions += [r for r in pz.reactions if r.name in ("P1", "P2")]
    blends = {}
    for k in (0.0, -0.05, 0.05):
        m = copy.deepcopy(blend["mapping"])
        (pair,) = (
            p
            for p in m["pairs"]
            if {p["component_id_a"], p["component_id_b"]} == {AMP, PZ}
        )
        (node,) = (n for n in pair["coefficients"] if n["family"] == "k_ij")
        assert node["value"]["magnitude"] == 0.0
        node["value"]["magnitude"] = k
        params = epcsaft.Parameters.from_mapping(m)
        blends[k] = Liquid(
            epcsaft.Mixture(params),
            params.component_ids,
            blend["masses"],
            eq.NeutralReference(**blend["neutral_ref"]),
            reactions,
        )
    return pz, amp_liquid, blends


def temperature(liquid, w, amp_w=0.0, alpha=0.0, solid=None):
    def residual(T):
        affinity = liquid.affinity(T, w, amp_w, alpha)
        return max(affinity.values()) if solid is None else affinity[solid]

    return brentq(residual, 232.0, 395.0, xtol=1e-6)


def fit_solids(pz, rows):
    ice_b = -6010.0 / epcsaft.GAS_CONSTANT_J_PER_MOL_K
    pz.laws[ICE] = (pz.lnq(273.15, 0.0)[ICE] - ice_b / 273.15, ice_b, 0.0)
    comparison = []
    for solid in (HEX, HEMI, ANH):
        subset = [r for r in rows if r["table"] == "1" and r["solid"] == solid]
        temps = np.array([float(r["T_K"]) for r in subset])
        weights = np.array([float(r["w_PZ"]) for r in subset])
        q = np.array([pz.lnq(T, w)[solid] for T, w in zip(temps, weights, strict=True)])
        design = np.column_stack(
            (np.ones_like(temps), 1.0 / temps, np.log(temps / TREF))
        )
        for n in (2, 3) if solid == HEX else (2,):

            def estimate(mask):
                values = np.linalg.lstsq(design[mask, :n], q[mask], rcond=None)[0]
                return tuple(values) if n == 3 else (*values, 0.0)

            law = estimate(slice(None))
            if n == 2:
                pz.laws[solid] = law
            for w, T, row in zip(weights, temps, subset, strict=True):
                held_out_law = estimate(weights != w)

                def onset(coefficients):
                    return brentq(
                        lambda t: pz.lnq(t, w)[solid] - log_k(coefficients, t),
                        T - 20,
                        T + 20,
                        xtol=1e-6,
                    )

                comparison.append(
                    dict(
                        solid=solid,
                        panel=row["panel"],
                        row=row["row"],
                        parameters=n,
                        a=law[0],
                        b=law[1],
                        c=law[2],
                        w_PZ=w,
                        observed_K=T,
                        fitted_K=onset(law),
                        leave_composition_out_K=onset(held_out_law),
                    )
                )
    return comparison


def row_result(liquid, w, wa, solid, observed, **identity):
    assigned = temperature(liquid, w, wa, solid=solid)
    envelope = temperature(liquid, w, wa)
    si = liquid.affinity(envelope, w, wa)
    return dict(
        **identity,
        w_PZ=w,
        w_AMP=wa,
        solid=solid,
        observed_K=observed,
        assigned_K=assigned,
        assigned_delta_K=assigned - observed,
        phase_at_onset=max(si, key=si.get),
        liquidus_K=envelope,
        delta_K=envelope - observed,
        absolute_delta_K=abs(envelope - observed),
    )


def scores(rows):
    result = {}
    for field in ("assigned_delta_K", "delta_K"):
        error = np.array([r[field] for r in rows])
        result[field] = dict(
            MAE_K=float(np.abs(error).mean()), bias_K=float(error.mean())
        )
    return dict(
        rows=len(rows),
        phase_matches=sum(r["solid"] == r["phase_at_onset"] for r in rows),
        **result,
    )


def compare(pz, amp_liquid, blends, observations):
    rows = []
    for r in observations:
        table = r["table"]
        cases = (
            blends.items()
            if table == "3"
            else [(None, pz if table == "1" else amp_liquid)]
        )
        for k, liquid in cases:
            role = "fit" if table == "1" and r["solid"] != ICE else "prediction"
            if k:
                role = "sensitivity"
            rows.append(
                row_result(
                    liquid,
                    float(r["w_PZ"]),
                    float(r["w_AMP"]),
                    r["solid"],
                    float(r["T_K"]),
                    source=f"Fosbol T{table}",
                    locator=f"{r['panel']}{r['row']}",
                    role=role,
                    k_AMP_PZ=k,
                    flag=r["flag"],
                )
            )
    hilliard = read_rows(
        stage0.DATA, "2a29cad04831fc81017f813211b834fa72bac8ff3a42cfb7bf896da021a4ea6d"
    )
    for r in hilliard:
        w = float(r["w_PZ"])
        # Four-phase regional comparison using Fosbøl §3.1 composition regions.
        # Hilliard did not identify a hemihydrate. Retain the Stage 0 grouping as well.
        solid = ICE if w <= 0.04 else HEX if w <= 0.61 else HEMI if w <= 0.71 else ANH
        rows.append(
            row_result(
                pz,
                w,
                0.0,
                solid,
                float(r["liquidus_C"]) + 273.15,
                source="Hilliard I.1",
                locator=r["solution"],
                role="held-out DSC",
                stage0_branch=stage0.source_branch(w),
            )
        )
    groups = {}
    for r in rows:
        key = (r["source"], r["solid"], r.get("k_AMP_PZ"))
        groups.setdefault(key, []).append(r)
        if r["source"] == "Fosbol T3":
            groups.setdefault((r["source"], "both phases", r["k_AMP_PZ"]), []).append(r)
    stats = []
    for (source, solid, k), group in groups.items():
        selections = [("all", group)]
        if source == "Fosbol T3" and solid in (ICE, "both phases"):
            selections.append(("omit flagged", [r for r in group if not r["flag"]]))
        for selection, subset in selections:
            stats.append(
                dict(
                    source=source,
                    solid=solid,
                    k=k,
                    selection=selection,
                    **scores(subset),
                )
            )
    return rows, stats


def invariant(pz, left, right, bracket):
    def other(w):
        t = temperature(pz, w, solid=left)
        return pz.affinity(t, w)[right]

    w = brentq(other, *bracket)
    t = temperature(pz, w, solid=left)
    return dict(
        left=left,
        right=right,
        w_PZ=w,
        T_K=t,
        mol_kg_water=w / ((1 - w) * pz.masses[PZ]),
        affinities_ln=pz.affinity(t, w),
    )


def free_checks(pz):
    checks = []
    for w, solid in ((0.02, ICE), (0.30, HEX), (0.67, HEMI), (0.82, ANH)):
        t = temperature(pz, w) - 0.5
        result, si = pz.solve(t, w, free=True)
        amounts = dict(zip(si, result.solid_amounts, strict=True))
        liquid = dict(zip(pz.ids, result.mole_fractions, strict=True))
        feed = pz.feed(w, 0.0, 0.0)
        errors = {}
        for component, carriers in [
            (PZ, (PZ, "piperazinium", "piperazinediium")),
            (WATER, (WATER, "hydronium-cation", "hydroxide-anion")),
        ]:
            dissolved = result.amounts[0] * sum(liquid[c] for c in carriers)
            precipitated = sum(
                n * FORMULAS[s].get(component, 0.0) for s, n in amounts.items()
            )
            errors[component] = dissolved + precipitated - feed[component]
        checks.append(
            dict(
                w_PZ=w,
                expected=solid,
                T_K=t,
                solid_mol=amounts,
                SI_decades=si,
                balance_error_mol=errors,
                passed=bool(
                    result.success
                    and amounts[solid] > 1e-6
                    and abs(si[solid]) < 1e-6
                    and max(abs(e) for e in errors.values()) < 1e-6
                    and all(
                        abs(n) < 1e-6 and si[s] <= 1e-6
                        for s, n in amounts.items()
                        if s != solid
                    )
                ),
            )
        )
    return checks


def run(folder):
    wheel = verify()
    assert wheel == stage0.WHEEL
    pz, amp_liquid, blends = make_models(folder)
    rows = read_rows(
        HERE / "fosbol_2011_sle.csv",
        "fa77edaa897fa640ba6d069bf68c627278471485f930281812b4643ea520b41e",
    )
    assert Counter(r["table"] for r in rows) == {"1": 48, "2": 14, "3": 24}
    comparison = fit_solids(pz, rows)
    for model in (amp_liquid, *blends.values()):
        model.laws.update(pz.laws)
    limits = {}
    for w, wa, model in ((0.20, 0.0, pz), (0.0, 0.20, amp_liquid)):
        q = model.lnq(293.15, w, wa)
        merged = blends[0.0].lnq(293.15, w, wa)
        limits[f"w_PZ={w},w_AMP={wa}"] = max(abs(v - merged[s]) for s, v in q.items())
    assert max(limits.values()) < 1e-8
    results, stats = compare(pz, amp_liquid, blends, rows)
    crossings = [
        invariant(pz, ICE, HEX, (0.02, 0.08)),
        invariant(pz, HEX, HEMI, (0.57, 0.65)),
        invariant(pz, HEMI, ANH, (0.64, 0.80)),
    ]
    peak = minimize_scalar(
        lambda w: -temperature(pz, w, solid=HEX), bounds=(0.35, 0.51), method="bounded"
    )
    curves = []
    for w in np.linspace(0, 1, 101):
        T = temperature(pz, w)
        affinities = pz.affinity(T, w)
        curves.append(
            dict(
                series="unloaded liquidus",
                w_PZ=w,
                alpha=0.0,
                solid=max(affinities, key=affinities.get),
                T_K=T,
            )
        )
    at_20 = {}
    for m in (8, 10):
        w = m * pz.masses[PZ] / (1.0 + m * pz.masses[PZ])
        loaded_rows = []
        for alpha in np.linspace(0, 0.4, 17):
            T = temperature(pz, w, alpha=alpha, solid=HEX)
            loaded_rows.append(
                dict(
                    series="loaded hexahydrate",
                    w_PZ=w,
                    alpha=alpha,
                    solid=HEX,
                    T_K=T,
                    PZ_mol_kg_water=m,
                    ln_a_water_at_293K=pz.lnq(293.15, w, alpha=alpha)[ICE],
                    ln_a_PZ_at_293K=pz.lnq(293.15, w, alpha=alpha)[ANH],
                    SI_at_293K_decades=pz.affinity(293.15, w, alpha=alpha)[HEX]
                    / math.log(10),
                )
            )
        curves.extend(loaded_rows)
        at_20[m] = [
            brentq(
                lambda a: pz.affinity(293.15, w, alpha=a)[HEX],
                lower["alpha"],
                upper["alpha"],
            )
            for lower, upper in zip(loaded_rows, loaded_rows[1:])
            if lower["SI_at_293K_decades"] * upper["SI_at_293K_decades"] < 0
        ]
    solubility = brentq(lambda w: pz.affinity(293.15, w)[HEX], 0.08, 0.22)
    gates = free_checks(pz)
    stage0.table(HERE / "results.csv", results)
    stage0.table(HERE / "sle_curves.csv", curves)
    summary = dict(
        wheel_sha256=wheel,
        lnK_reference_K=TREF,
        law_abc=pz.laws,
        hexahydrate_peak=dict(
            w_PZ=peak.x,
            T_K=-peak.fun,
            stoichiometric_w_PZ=pz.masses[PZ] / (pz.masses[PZ] + 6 * pz.masses[WATER]),
        ),
        invariants=crossings,
        pure_PZ_melting_K=temperature(pz, 1.0),
        free_checks=gates,
        binary_limit_max_abs_delta_lnQ=limits,
        freeman=dict(
            alpha_at_20C=at_20,
            w_PZ_at_20C=solubility,
            molality_at_20C=solubility / ((1 - solubility) * pz.masses[PZ]),
        ),
        scores=stats,
        fit_comparison=comparison,
    )
    stage0.save(HERE / "summary.json", summary)
    assert all(r["passed"] for r in gates), gates


if __name__ == "__main__":
    os.sched_setaffinity(
        0,
        sorted(os.sched_getaffinity(0))[
            : min(3, int(os.environ.get("AGENT_HEAVY_CORES", "3")))
        ],
    )
    warnings.filterwarnings("ignore", category=epcsaft.DomainWarning)
    with tempfile.TemporaryDirectory(prefix="fosbol-") as tmp:
        run(Path(tmp))

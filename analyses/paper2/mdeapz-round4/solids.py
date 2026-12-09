"""Fosbøl solid laws and fixed-1-bar blend saturation margins."""

import math
import warnings
from collections import Counter
from importlib import import_module

import numpy as np
from epcsaft import equilibrium as eq
from scipy.optimize import brentq

from calibration import PRIOR, PROTOTYPES, SUITE, endpoint, pz

FOSBOL = import_module(f"{PROTOTYPES}.pz-fosbol-sle.run")
STOCKS = {"45/5": {PRIOR.MDEA: 0.45, PRIOR.PZ: 0.05},
          "35/15": {PRIOR.MDEA: 0.35, PRIOR.PZ: 0.15}}
TEMPERATURES = tuple(t + 0.15 for t in range(263, 334, 5))
LOADINGS = tuple(i / 100 for i in range(0, 81, 5))


def laws():
    point = endpoint()
    with pz.route_context() as route:
        liquid = FOSBOL.from_spec(route.bind(point), point)
    rows = FOSBOL.read_rows(
        FOSBOL.HERE / "fosbol_2011_sle.csv",
        "fa77edaa897fa640ba6d069bf68c627278471485f930281812b4643ea520b41e",
    )
    assert Counter(r["solid"] for r in rows if r["table"] == "1") == {
        FOSBOL.ICE: 12, FOSBOL.HEX: 24, FOSBOL.HEMI: 7, FOSBOL.ANH: 5,
    }
    # The precursor emits a domain warning per withheld-composition root.
    # Preserve the extrapolation basis in the ledger without repeating it on stdout.
    with warnings.catch_warnings(record=True) as caught:
        comparison = [r for r in FOSBOL.fit_solids(liquid, rows) if r["parameters"] == 2]
        comparison.extend(ice_rows(liquid, rows))
    domains = sorted({clause.partition(": temperature=")[0]
                      for warning in caught for clause in str(warning.message).split("; ")})
    for row in comparison:
        row["fit_domain_warnings"] = " | ".join(domains)
    return liquid.laws, comparison


def ice_rows(liquid, rows):
    for r in rows:
        if r["table"] != "1" or r["solid"] != FOSBOL.ICE:
            continue
        w, t = float(r["w_PZ"]), float(r["T_K"])
        yield dict(
            solid=FOSBOL.ICE, panel=r["panel"], row=r["row"], parameters=0,
            a=liquid.laws[FOSBOL.ICE][0], b=liquid.laws[FOSBOL.ICE][1], c=0.0,
            w_PZ=w, observed_K=t, fitted_K=FOSBOL.temperature(liquid, w, solid=FOSBOL.ICE),
        )


class BlendSolidProbe:
    """Probe incipient solids on the reactive single-liquid branch at 100 kPa."""

    def __init__(self, model, stock, coefficients):
        self.model = model
        self.feed, self.amine_moles = SUITE["feed_wt"](model, STOCKS[stock])
        template = SUITE["bubble"](model, 313.15, dict(self.feed, **{PRIOR.CO2: 1.0}), 1e5)
        self.reference = template.neutral_reference
        self.support = list(template.phases[0].support)
        self.reactions = FOSBOL.widened(template.reactions)
        # With zero added CO2 retain only water and amine protonation laws.
        self.unloaded_reactions = [r for r in self.reactions if r.name in {
            "R1", "pz-P1", "pz-P2", "mdea-MDEA-dissociation",
        }]
        self.unloaded_support = [
            s for s in self.support
            if s in self.feed or any(s in r.stoichiometry for r in self.unloaded_reactions)
        ]
        assert len(self.unloaded_reactions) == 4
        self.solids = [
            eq.Solid(
                name, formula=formula,
                correlation=eq.ReactionLogPolynomial(*coefficients[name], 0.0, FOSBOL.TREF,
                                                     *FOSBOL.WINDOW, FOSBOL.STANDARD),
                reference=eq.ReactionReference(eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, FOSBOL.P),
                molar_volume_m3_per_mol=1e-4, amount=eq.Pinned(0.0),
            )
            for name, formula in FOSBOL.FORMULAS.items()
        ]

    def probe(self, t, alpha):
        source_domains = self.model["domains"]
        reactions = self.reactions if alpha else self.unloaded_reactions
        row = dict(T_K=t, alpha=alpha, P_kPa=FOSBOL.P / 1000,
                   outside_prior_reactions="|".join(r.name for r in reactions
                                                    if not source_domains[r.name][0] <= t <= source_domains[r.name][1]),
                   status="unavailable")
        feed = dict(self.feed)
        if alpha:
            feed[PRIOR.CO2] = alpha * self.amine_moles
        problem = eq.Problem(
            T=t, P=FOSBOL.P, feed=eq.Amounts(feed),
            phases=[eq.Phase("L", kind="liquid", support=self.support if alpha else self.unloaded_support)],
            reactions=reactions,
            neutral_reference=self.reference, solids=self.solids, row_tolerance=1e-10,
        )
        with warnings.catch_warnings(record=True) as caught:
            try:
                result = eq.solve_equilibrium(self.model["model"], problem)
                row.update(message=result.message, max_row_residual=SUITE["BASE"]["max_abs_residual"](result))
                affinities = dict(zip(FOSBOL.FORMULAS, result.solid_affinity_decades, strict=True))
                row.update({f"SI_{k}_decades": v if math.isfinite(v) else None
                            for k, v in affinities.items()})
                if (result.success and result.requested_tolerance_met
                        and all(math.isfinite(v) for v in affinities.values())):
                    limiting = max(affinities, key=affinities.get)
                    fractions = result.phase_mole_fractions(0)
                    ids = self.model["params"].component_ids
                    row.update(x_liquid_PZ=float(fractions[ids.index(PRIOR.PZ)]),
                               x_liquid_water=float(fractions[ids.index(PRIOR.WATER)]),
                               liquid_packing=float(result.packing_fractions[0]))
                    row.update(status="available", limiting_solid=limiting, max_SI_decades=affinities[limiting])
            except (ValueError, RuntimeError) as exc:
                row["message"] = f"{type(exc).__name__}: {exc}"
        row["warnings"] = SUITE["warning_text"](caught)
        return row


def sweep(model, arm, stock, coefficients):
    probe = BlendSolidProbe(model, stock, coefficients)
    grid, boundaries = [], []
    for alpha in LOADINGS:
        profile = [dict(arm=arm, stock=stock, **probe.probe(t, alpha)) for t in TEMPERATURES]
        grid.extend(profile)
        for solid in FOSBOL.FORMULAS:
            key = f"SI_{solid}_decades"
            samples = [r for r in profile if r["status"] == "available"]
            row = dict(arm=arm, stock=stock, alpha=alpha, solid=solid, requested=len(profile),
                       available=len(samples), status="unavailable")
            boundaries.append(row)
            if not samples:
                continue
            strongest = max(samples, key=lambda r: r[key])
            row.update(max_SI_decades=strongest[key], max_SI_T_K=strongest["T_K"],
                       min_SI_decades=min(r[key] for r in samples))
            brackets, roots = [], []
            for low, high in zip(profile[:-1], profile[1:], strict=True):
                if low["status"] != "available" or high["status"] != "available":
                    continue
                if low[key] * high[key] <= 0:
                    brackets.append([low["T_K"], high["T_K"]])
            for lo, hi in brackets:
                def crossing(t):
                    value = probe.probe(t, alpha)
                    if value["status"] != "available":
                        raise ValueError(value["message"])
                    return value[key]

                try:
                    root = brentq(crossing, lo, hi, xtol=1e-6)
                    row_at_root = probe.probe(root, alpha)
                    roots.append(dict(T_K=root, **{k: v for k, v in row_at_root.items() if k.startswith("SI_")}))
                except ValueError as exc:
                    roots.append(dict(message=str(exc), bracket_K=[lo, hi]))
            row.update(crossings=roots, status="partial grid" if len(samples) != len(profile)
                       else "bracket unresolved" if any("message" in r for r in roots)
                       else "crosses" if roots else "undersaturated throughout grid"
                       if strongest[key] < 0 else "supersaturated throughout grid")
    return grid, boundaries


def fit_summary(comparison):
    return {
        solid: {
            "rows": len(errors),
            "MAE_K": float(np.mean(abs(errors))),
            "bias_K": float(np.mean(errors)),
        }
        for solid in FOSBOL.FORMULAS
        if (errors := np.array([r["fitted_K"] - r["observed_K"]
                                for r in comparison if r["solid"] == solid])).size
    }

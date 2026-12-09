"""Screen CESAR1 states and reproduce the #464 duty calculation."""
# ruff: noqa: E402

import copy
import math
import runpy
import sys
import warnings
from functools import cache
from importlib import import_module
from unittest.mock import patch

import numpy as np

import calibration as cal
from calibration import AMP, PZ, W, CO2, STOCK, SLE
from calibration import GROUPS as GROUPS
from analyses.amines import amp, fit

HOT = import_module(
    "analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.study"
)
SUITE, BASE = HOT.SUITE, HOT.BASE
TRANSFER = cal.PRIOR.parent / "epcsaft-salting-out-co2-ion"
with patch.object(sys, "path", [str(TRANSFER), *sys.path]):
    # The earlier standalone transfer study uses a sibling module named study.
    with patch.dict(sys.modules) as modules:
        modules.pop("study")
        NATIVE = runpy.run_path(str(TRANSFER / "transfer.py"))["finite_screen"]


EQ = HOT.eq
TEMPERATURES = tuple(np.linspace(313.15, 403.15, 8))
LOADINGS = tuple(i / 100 for i in range(5, 81, 5))
FACTORS = (1.05, 3.0)
UNRESOLVED = {"unresolved", "indeterminate", "negative_plane_without_positive_donor"}


@cache
def amp_donor():
    declaration = amp.FIT_SETS["reported"]
    point, _ = fit.retained_endpoint(declaration)
    spec = fit.route_for(declaration).bind(point)
    template = next(
        p
        for p in spec.problems.values()
        if len(p.phases) == 2 and p.reactions and p.feed.values.get(CO2, 0) > 0
    )
    return dict(point=point, spec=spec, bubble_template=template)


def precursor_model(mixture):
    donors = {"amp": amp_donor(), "pz": {"point": cal.point()}}
    # #464 edits its model record in place, so give it an independent copy.
    bound = copy.copy(mixture)
    bound.b = dict(mixture.b)
    with patch.object(HOT.CESAR, "Model", lambda *_: bound):
        model = HOT.cesar_model(donors)
    assert list(model["template"].phases[1].support) == [CO2, W, AMP, PZ]
    return model


def feed_wt(model, wa, wp):
    return SUITE["feed_wt"](model, {AMP: wa, PZ: wp})[0]


def bubble(model, t, a, feed, *, start=None):
    if not ((293.15 if a else SLE.WINDOW[0]) <= t <= HOT.UPPER):
        return (
            dict(
                T_K=t, status="outside declaration", message="outside reaction window"
            ),
            None,
            None,
        )
    feed = dict(feed)
    guess = 1e4 * math.exp(0.036 * (t - 313))
    cold = t < max(lo for lo, _ in model["domains"].values())
    if a > 0:
        feed[CO2] = a * (feed[AMP] + feed[PZ])
        if not cold:
            return SUITE["solve"](model, t, feed, guess, start)
    pb = SUITE["bubble"](model, t, feed, guess)
    if cold:
        # The #465 comparison includes Li at 293.15 K. Use the same
        # unchanged coefficients in that low-temperature continuation.
        pb.reactions = SLE.widened(pb.reactions)
    if not a:
        active = {
            W,
            AMP,
            PZ,
            "hydronium-cation",
            "hydroxide-anion",
            "piperazinium",
            "piperazinediium",
            "protonated-aminomethylpropanol",
        }
        p_liq, p_vap = map(copy.copy, pb.phases)
        p_liq.support = [i for i in model["params"].component_ids if i in active]
        p_vap.support = [W, AMP, PZ]
        pb.phases = [p_liq, p_vap]
        pb.reactions = [r for r in pb.reactions if set(r.stoichiometry) <= active]
    with patch.dict(SUITE["solve"].__globals__, bubble=lambda *_: pb):
        return SUITE["solve"](model, t, feed, start=start)


def finite(value):
    if isinstance(value, dict):
        return {key: finite(v) for key, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [finite(v) for v in value]
    return None if isinstance(value, float) and not math.isfinite(value) else value


def outside_donor_reactions(model, temperature):
    return "|".join(
        k
        for k, (lo, hi) in model["donor_domains"].items()
        if not lo <= temperature <= hi
    )


def screen(model, solved, factor, **identity):
    row, problem, result = solved
    if row["status"] != "available":
        report = dict(
            status="BubbleUnavailable", message=row["message"], completed=False
        )
    else:
        with warnings.catch_warnings(record=True) as caught:
            try:
                params = model["params"]
                if CO2 not in problem.phases[1].support:
                    # Native compilation rejects carbon-bearing trial species
                    # for the zero-carbon parent. Keep the EOS component order.
                    params = HOT.epcsaft.Parameters.from_mapping(
                        model["mapping"], components=problem.phases[0].support
                    )
                report = NATIVE(model["model"], params, problem, result, factor)
            except (ValueError, RuntimeError) as exc:
                report = dict(
                    status=type(exc).__name__, message=str(exc), completed=False
                )
        report["warnings"] = SUITE["warning_text"](caught)
        for trial in report.get("trials", []):
            trial["x"] = dict(
                zip(model["params"].component_ids, trial["x"], strict=True)
            )
    return finite(
        dict(
            identity,
            T_K=row["T_K"],
            pressure_factor=factor,
            bubble_status=row["status"],
            bubble_P_kPa=row.get("P_total_kPa"),
            bubble_p_CO2_kPa=row.get("p_CO2_kPa"),
            bubble_residual=row.get("max_row_residual"),
            outside_donor_reactions=outside_donor_reactions(model, row["T_K"]),
            **report,
        )
    )


def experiments(model, m):
    stock = m.stock.copy()

    def load(name):
        return cal.read(cal.study.SRC / f"{name}.csv")

    for row in cal.study.prior.loaded:
        prop = row["property"]
        metric = {
            "P_kPa": "Hartono_CESAR_P",
            "pCO2_kPa": "Hartono_CO2",
            "minus_dH_kJ_mol_CO2": "Hartono_CESAR_heat",
        }[prop]
        yield (
            metric,
            float(row["T_K"]),
            float(row["alpha"]),
            stock,
            float(row["value"]),
            row,
        )

    for row in cal.study.prior.vle:
        a, p = float(row["x_AMP"]), float(row["x_PZ"])
        yield (
            "unloaded_P",
            float(row["T_C"]) + 273.15,
            0.0,
            {AMP: a, PZ: p, W: 1 - a - p},
            float(row["P_kPa"]),
            row,
        )

    for name, metric in (("bruder2011", "Bruder_CO2"), ("li2013", "Li_CO2_supported")):
        for row in load(name):
            feed = dict(stock)
            feed.update(
                {AMP: float(row.get("m_AMP", 5)), PZ: float(row.get("m_PZ", 2.5))}
            )
            yield (
                metric,
                float(row["T_C"]) + 273.15,
                float(row["alpha"]),
                feed,
                float(row["pCO2_kPa"]),
                row,
            )

    for name, metric in (
        ("tong2013", "Tong_P"),
        ("morlando2025_vle_heat", "Morlando_P_supported"),
    ):
        for row in load(name):
            feed = feed_wt(model, float(row["w_AMP"]), float(row["w_PZ"]))
            t, a = float(row["T_K"]), float(row["alpha"])
            yield metric, t, a, feed, float(row["P_kPa"]), row
            if row.get("minus_dH_kJ_mol_CO2", "-") not in ("", "-"):
                yield (
                    "Morlando_heat",
                    t,
                    a,
                    feed,
                    float(row["minus_dH_kJ_mol_CO2"]),
                    row,
                )


def fluid(model):
    grid, tpd = [], []
    stock = feed_wt(model, STOCK[AMP], STOCK[PZ])
    for t in TEMPERATURES:
        start = None
        for a in LOADINGS:
            solved = bubble(model, t, a, stock, start=start)
            if solved[0]["status"] == "available":
                start = solved[2]
            grid.append(dict(alpha=a, **solved[0]))
            for factor in FACTORS:
                tpd.append(screen(model, solved, factor, cohort="grid", alpha=a))
    return grid, tpd


def properties(model, m, *, tpd_enabled=True, partition=(0, 1)):
    rows, tpd, evaluated, identities = [], [], {}, {}
    for i, (name, t, a, feed, obs, source) in enumerate(experiments(model, m), 1):
        key = t, a, tuple(sorted(feed.items()))
        state = identities.setdefault(key, i)
        if state % partition[1] != partition[0]:
            continue
        if key not in evaluated:
            solved = bubble(model, t, a, feed)
            evaluated[key] = solved[0], i
            if tpd_enabled:
                for factor in FACTORS:
                    tpd.append(
                        screen(
                            model,
                            solved,
                            factor,
                            cohort="experiment",
                            source=name,
                            state=i,
                            alpha=a,
                            feed_mol=feed,
                        )
                    )
        v, state = evaluated[key]
        common = dict(
            metric=name,
            observation=i,
            state=state,
            table=source["table"],
            source_row=source.get("run"),
            T_K=t,
            alpha=a,
            observed=obs,
            status=v["status"],
            message=v["message"],
            bubble_residual=v.get("max_row_residual"),
            in_comparison=(
                a > 0 and t <= 403.15
                if name == "Morlando_P_supported"
                else t <= 403.15
                if name == "Li_CO2_supported"
                else True
            ),
        )
        if name.endswith("heat") and t <= 403.15:
            m.stock = feed
            try:
                common.update(
                    predicted=cal.joint.evaluate.heat(m, t, a), status="available"
                )
            except (ValueError, RuntimeError) as exc:
                common.update(status="missed", message=str(exc))
        else:
            common["predicted"] = v.get(
                "p_CO2_kPa"
                if name in {"Bruder_CO2", "Li_CO2_supported", "Hartono_CO2"}
                else "P_total_kPa"
            )
        rows.append(common)
    return rows, tpd


def fixed_observations(model, m):
    nmr, tpd = [], []
    feed = feed_wt(model, STOCK[AMP], STOCK[PZ])
    for i, row in enumerate(cal.read(cal.study.SRC / "morlando2025_nmr.csv"), 1):
        t, a = float(row["T_K"]), float(row["alpha_NMR"])
        # #465 NMR speciation is on the 1 bar liquid reference; atmosphere
        # (101325 Pa) is used for the corresponding experimental stability test.
        site_alpha = a * (feed[AMP] + feed[PZ]) / (2 * feed[PZ])
        out = dict(row, observation=i)
        try:
            r, _ = m.liquid.solve(t, STOCK[PZ], STOCK[AMP], site_alpha)
            x = dict(zip(m.ids, r.phase_mole_fractions(0), strict=True))
            out.update(
                status="available",
                **{f"pred_{g}": sum(x[k] for k in ids) for g, ids in GROUPS.items()},
            )
        except (ValueError, RuntimeError) as exc:
            out.update(status="missed", message=str(exc))
        nmr.append(out)
        solved = bubble(model, t, a, feed)
        p = solved[0].get("P_total_kPa")
        tpd.append(
            screen(
                model,
                solved,
                float(row["P_Pa"]) / (p * 1000) if p else None,
                cohort="fixed experiment",
                source="Morlando_NMR",
                state=i,
                alpha=a,
            )
        )
    for i, row in enumerate(cal.study.prior.solid, 1):
        t, a = float(row["T_K"]), 0.0
        feed = feed_wt(model, float(row["w_AMP"]), float(row["w_PZ"]))
        solved = bubble(model, t, a, feed)
        p = solved[0].get("P_total_kPa")
        tpd.append(
            screen(
                model,
                solved,
                100 / p if p else None,
                cohort="fixed experiment",
                source="Fosbol_T3",
                state=i,
                alpha=a,
            )
        )
    return nmr, tpd


def duty(model, arm):
    water = {
        float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
        for r in cal.read(HOT.HERE / "water_closure.csv")
    }
    duty_tpd = []

    # Keep #464's endpoint pressures and add both envelope multipliers
    # without re-solving each bubble.
    def at_endpoint(model, solved, **identity):
        p = solved[0].get("P_total_kPa")
        pressures = ((max(100, 1.05 * p) / p if p else None), *FACTORS)
        for label, factor in zip(("protocol", "1.05", "3.0"), pressures, strict=True):
            duty_tpd.append(
                screen(
                    model,
                    solved,
                    factor,
                    cohort="duty",
                    pressure_role=label,
                    **identity,
                )
            )

    SUITE["TPD"].clear()
    with patch.dict(HOT.SUITE, stability=at_endpoint):
        cases, states, caloric = HOT.screen(model, STOCK, arm, water)
    for row in SUITE["TPD"]:
        for p in ("protocol", "1.05", "3.0"):
            duty_tpd.append(dict(row, cohort="duty", pressure_role=p, trials=[]))
    feed = feed_wt(model, STOCK[AMP], STOCK[PZ])
    for cell in caloric:
        if cell["endpoint"] not in {"lean", "midpoint"}:
            continue
        solved = bubble(model, cell["T_K"], cell["alpha"], feed)
        p = solved[0].get("P_total_kPa")
        duty_tpd.append(
            screen(
                model,
                solved,
                cell["P_kPa"] / p if p else None,
                cohort="duty",
                endpoint=f"caloric {cell['endpoint']}",
                pressure_role="protocol",
                T_strip_K=cell["T_strip_K"],
                alpha=cell["alpha"],
            )
        )
    for case in cases:
        case["stripper_donor_reaction_extrapolation"] = outside_donor_reactions(
            model, case["T_strip_K"]
        )
    return cases, states, caloric, duty_tpd

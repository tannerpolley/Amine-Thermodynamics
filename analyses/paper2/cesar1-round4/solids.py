"""Count each four-solid cooling-boundary branch and retain scanned affinities."""

import numpy as np
from scipy.optimize import brentq

import calibration as cal
from calibration import AMP, PZ, SLE, STOCK


def branches(m, wa, wp, a, temperatures, **identity):
    liquid = m.liquid
    masses = liquid.masses
    # Liquid.feed takes mol CO2 per mol PZ alkalinity. All CESAR1
    # coordinates use mol CO2 per total analytical mole of amine.
    site_alpha = a * (wa / masses[AMP] + wp / masses[PZ]) / (2 * wp / masses[PZ])

    def probe(t):
        return liquid.affinity(t, wp, wa, site_alpha)

    curve, values = [], {}
    for t in temperatures:
        try:
            values[t] = probe(t)
            curve.append(
                dict(identity, T_K=t, status="available", affinities=values[t])
            )
        except (ValueError, RuntimeError) as exc:
            curve.append(dict(identity, T_K=t, status="missed", message=str(exc)))

    roots, failures = [], []
    for t1, t2 in zip(temperatures, temperatures[1:]):
        if t1 not in values or t2 not in values:
            continue
        for solid in SLE.FORMULAS:
            low, high = values[t1][solid], values[t2][solid]
            if low == 0 or low * high < 0 or (t2 == temperatures[-1] and high == 0):
                try:
                    t = brentq(lambda t: probe(t)[solid], t1, t2, xtol=1e-9)
                    at_root = probe(t)
                    roots.append(
                        dict(
                            identity,
                            solid=solid,
                            T_K=t,
                            crossing="saturation on cooling"
                            if low > high
                            else "saturation on heating",
                            affinity_ln=at_root[solid],
                            max_competing_ln=max(
                                v for s, v in at_root.items() if s != solid
                            ),
                        )
                    )
                except (ValueError, RuntimeError) as exc:
                    failures.append(
                        dict(solid=solid, bracket_K=[t1, t2], message=str(exc))
                    )
    lo, hi = temperatures[0], temperatures[-1]
    cooling = [
        r
        for r in roots
        if r["crossing"] == "saturation on cooling" and r["max_competing_ln"] < 1e-7
    ]
    out = dict(
        identity,
        w_AMP=wa,
        w_PZ=wp,
        alpha=a,
        search_lo_K=lo,
        search_hi_K=hi,
        available_samples=len(values),
        requested_samples=len(temperatures),
        root_failures=failures,
    )
    if len(values) < len(temperatures) or failures:
        out["status"] = "incomplete"
    elif max(values[hi].values()) > 0:
        out["status"] = "saturated at upper edge"
    elif cooling:
        point = max(cooling, key=lambda r: r["T_K"])
        out.update(
            status="available",
            first_solid=point["solid"],
            T_first_K=point["T_K"],
            affinity_ln=point["affinity_ln"],
            max_competing_ln=point["max_competing_ln"],
        )
    elif max(max(row.values()) for row in values.values()) < 0:
        out["status"] = "undersaturated over sampled interval"
    else:
        out["status"] = "no resolved first onset"
    return out, roots, curve


def calculate(m):
    onsets, all_roots, affinity = [], [], []
    cases = [
        (
            float(r["w_AMP"]),
            float(r["w_PZ"]),
            0.0,
            np.linspace(232, 395, 18).tolist(),
            dict(
                cohort="Fosbol_T3",
                observation=i,
                observed_K=float(r["T_K"]),
                observed_solid=r["solid"],
                panel=r["panel"],
                table_row=r["row"],
                flag=r["flag"],
            ),
        )
        for i, r in enumerate(cal.study.prior.solid, 1)
    ]
    cases.extend(
        (
            STOCK[AMP],
            STOCK[PZ],
            a / 100,
            list(range(263, 334, 5)),
            dict(cohort="loaded", observation=i),
        )
        for i, a in enumerate(range(0, 81, 5), 1)
    )
    for wa, wp, a, t, identity in cases:
        onset, roots, curve = branches(m, wa, wp, a, t, **identity)
        onsets.append(onset)
        all_roots.extend(roots)
        affinity.extend(curve)
    SLE.Liquid.lnq.cache_clear()
    return onsets, all_roots, affinity

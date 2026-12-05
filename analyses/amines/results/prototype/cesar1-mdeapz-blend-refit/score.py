"""Count first, then score every supported observation on its printed basis."""

import json
from collections import Counter
import numpy as np
from study import OUT, SRC, dump
from predict import read_result
from morlando import GROUPS


def score(arm):
    get = lambda n: read_result(f"{arm}_{n}.csv")
    load = get("loaded")
    sol = get("sle")
    mo = get("morlando")
    other = get("other_blends")
    by = lambda rows, k: [r for r in rows if r["property"] == k]
    pco = by(load, "pCO2_kPa")
    blocks = {
        "Hartono_CO2": (pco, "predicted", "value", 43),
        "Hartono_CESAR_P": (by(load, "P_kPa"), "predicted", "value", 79),
        "Hartono_all_P": (by(load + other, "P_kPa"), "predicted", "value", 276),
        "Hartono_CESAR_heat": (
            by(load, "minus_dH_kJ_mol_CO2"),
            "predicted",
            "value",
            44,
        ),
        "Bruder_CO2": (get("bruder2011"), "predicted", "pCO2_kPa", 49),
        "Tong_P": (get("tong"), "pred_P", "P_kPa", 99),
        "Li_CO2_supported": (
            [r for r in get("li2013") if float(r["T_C"]) <= 130],
            "predicted",
            "pCO2_kPa",
            58,
        ),
        "Morlando_P_supported": (
            [r for r in mo if float(r["T_K"]) <= 403.15 and float(r["alpha"]) > 0],
            "pred_P",
            "P_kPa",
            236,
        ),
        "Morlando_heat": (
            [r for r in mo if r["minus_dH_kJ_mol_CO2"] not in ("", "-")],
            "pred_heat",
            "minus_dH_kJ_mol_CO2",
            128,
        ),
        "unloaded_P": (get("unloaded"), "pred_P_kPa", "P_kPa", 36),
    }
    aard = {}
    for key, (rows, p, v, n) in blocks.items():
        assert len(rows) == n, (key, len(rows), n)
        aard[key] = float(
            np.mean([100 * abs(float(r[p]) / float(r[v]) - 1) for r in rows])
        )
    stats = {}
    for tc in (313, 333, 353):
        rr = [
            np.log(float(r["predicted"]) / float(r["value"]))
            for r in pco
            if int(r["T_K"]) == tc
        ]
        stats[tc] = dict(
            n=len(rr),
            mean_log_ratio=float(np.mean(rr)),
            aard=float(np.mean(np.abs(np.exp(rr) - 1)) * 100),
        )
    obs = [r for r in sol if r["T_K"]]
    assert (
        len(obs) == 24
        and len(sol) == 38
        and len(mo) == 300
        and len(get("li2013")) == 78
    )
    first = get("first_onsets")
    assert len(first) == 38
    for r in first:
        assert abs(float(r["residual"])) < 1e-6 and float(r["max_competing"]) < 1e-6, r
    spots = get("stability")
    assert len(spots) == 12
    stab = []
    for r in spots:
        trials = json.loads(r["trials"])
        stab.append(
            dict(
                T_C=r["T_C"],
                alpha=r["alpha"],
                completed=r["completed"],
                trials=len(trials),
                descents=int(r["descents"]),
                minimum=min(
                    (t["tpd"] for t in trials if t["tpd"] is not None), default=None
                ),
                evidence=dict(Counter(t["evidence"] for t in trials)),
            )
        )
    nmr = get("nmr")
    assert len(nmr) == 8
    return dict(
        aard_percent=aard,
        counts={k: b[-1] for k, b in blocks.items()},
        hartono_by_T=stats,
        SLE_first_solid_MAE_K=float(
            np.mean(
                [abs(float(f["T_K"]) - float(r["T_K"])) for f, r in zip(first, obs)]
            )
        ),
        SLE_assignments_correct=sum(
            f["solid"] == r["solid"] for f, r in zip(first, obs)
        ),
        SLE_endpoints_C=[float(first[i]["T_K"]) - 273.15 for i in (24, -1)],
        stability=stab,
        nmr_MAE_mole_fraction={
            g: float(np.mean([abs(float(r[g]) - float(r["pred_" + g])) for r in nmr]))
            for g in GROUPS
        },
        status_counts={
            k: dict(Counter(r["status"] for r in get(k)))
            for k in (
                "grid",
                "morlando",
                "li2013",
                "bruder2011",
                "sle",
                "unloaded",
                "loaded",
                "other_blends",
            )
        },
    )


if __name__ == "__main__":
    old = json.loads((SRC / "summary.json").read_text())
    dump(
        "summary.json",
        {
            **{a: old[a] for a in ("C0", "C2")},
            **{a: score(a) for a in ("C3", "C4") if (OUT / (a + ".json")).exists()},
        },
    )

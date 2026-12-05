"""Summarize retained rows. Figures are rendered separately from calculation."""

from collections import Counter
import json
import hashlib
import numpy as np
from fit_blend import read
from model import HERE, sle
from morlando import GROUPS


def aard(rows, p="predicted", v="value"):
    return float(np.mean([100 * abs(float(r[p]) / float(r[v]) - 1) for r in rows]))


def summarize(arm):
    def get(name):
        return read(f"{arm}_{name}.csv")

    load = get("loaded")
    un = get("unloaded")
    sol = get("sle")
    grid = get("grid")
    mo = get("morlando")
    br = get("bruder2011")
    li = get("li2013")
    oth = get("other_blends")
    nmr = get("nmr")

    def prop(rows, name):
        return [r for r in rows if r["property"] == name]

    co = prop(load, "pCO2_kPa")
    P = prop(load, "P_kPa")
    Q = prop(load, "minus_dH_kJ_mol_CO2")
    campaigns = dict(
        Hartono_CO2=aard(co),
        Hartono_CO2_train=aard([r for r in co if r["T_K"] != "353"]),
        Hartono_CO2_holdout=aard([r for r in co if r["T_K"] == "353"]),
        Hartono_CESAR_P=aard(P),
        Hartono_all_P=aard(P + prop(oth, "P_kPa")),
        Hartono_CESAR_heat=aard(Q),
        Hartono_two_blend_heat=aard(Q + prop(oth, "heat")),
        Tong_P=aard(get("tong"), "pred_P", "P_kPa"),
        Bruder_CO2=aard(br, "predicted", "pCO2_kPa"),
        Li_CO2_supported=aard(
            [r for r in li if r.get("predicted")], "predicted", "pCO2_kPa"
        ),
        Morlando_P_supported=aard(
            [r for r in mo if r.get("pred_P") and float(r["alpha"]) > 0],
            "pred_P",
            "P_kPa",
        ),
        Morlando_heat=aard(
            [r for r in mo if r.get("pred_heat")], "pred_heat", "minus_dH_kJ_mol_CO2"
        ),
        unloaded_P=aard(un, "pred_P_kPa", "P_kPa"),
    )
    spots = get("stability")
    desc = [(r, t) for r in spots for t in json.loads(r["trials"]) if t["descent"]]
    return dict(
        aard_percent=campaigns,
        states={
            n: dict(Counter(r["status"] for r in get(n)))
            for n in (
                "loaded",
                "other_blends",
                "unloaded",
                "grid",
                "sle",
                "morlando",
                "bruder2011",
                "li2013",
            )
        },
        tong_solved=len(get("tong")),
        nmr_states=len(nmr),
        nmr_MAE_mole_fraction={
            g: float(np.mean([abs(float(r[g]) - float(r["pred_" + g])) for r in nmr]))
            for g in GROUPS
        },
        SLE_first_solid_MAE_K=float(
            np.mean(
                [abs(float(r["T_first_K"]) - float(r["T_K"])) for r in sol if r["T_K"]]
            )
        ),
        SLE_assignments_correct=sum(
            r["first_solid"] == r["solid"] for r in sol if r["solid"]
        ),
        SLE_endpoints_C=[float(sol[i]["T_first_K"]) - 273.15 for i in (24, -1)],
        stability=dict(
            states=len(spots),
            completed=sum(r["completed"] == "True" for r in spots),
            trials=sum(int(r["trial_count"]) for r in spots),
            evidence=dict(
                Counter(t["evidence"] for r in spots for t in json.loads(r["trials"]))
            ),
            descending_states=sorted(set((r["T_C"], r["alpha"]) for r, t in desc)),
            minimum_descending_TPD_over_RT=min(t["tpd"] for r, t in desc),
        ),
        solved_grid_by_amp_temperature_status=dict(
            Counter(r["amp_temperature_status"] for r in grid if r["status"] == "solved")
        ),
        monotone_grid={
            t: all(
                np.all(np.diff([float(r[p]) for r in grid if r["T_C"] == t]) > 0)
                for p in ("pCO2_kPa", "P_kPa")
            )
            for t in sorted(set(r["T_C"] for r in grid if r["status"] == "solved"))
        },
    )


if __name__ == "__main__":
    s = {arm: summarize(arm) for arm in ("C0", "C1", "C2")}
    s.update(
        engine_sha256=sle.verify(),
        engine_commit="38fba6d496b64f932c3235359f86fc4ffa7393cf",
        fits=json.loads((HERE / "fits.json").read_text()),
        source_csv_sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in HERE.glob("*.csv")
            if not p.name.startswith(("C0", "C1", "C2"))
        },
    )
    (HERE / "summary.json").write_text(json.dumps(s, indent=2) + "\n")

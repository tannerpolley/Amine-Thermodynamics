"""Bounded least squares in log pressure and dissolution activity product."""

import csv
import json
import numpy as np
from scipy.optimize import least_squares
from model import HERE, Model


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


vle = read("hartono2013.csv")
solid = read("fosbol2011.csv")
loaded = read("hartono2021.csv")
train = [r for r in loaded if r["table"] == "5" and r["T_K"] in ("313", "333")]


def residual(x):
    m = Model(*x)
    blocks = []
    vals = []
    for row in vle:
        p = m.bubble(
            float(row["T_C"]) + 273.15, 0, float(row["x_AMP"]), float(row["x_PZ"])
        )[0]
        vals.append(np.log(p["P_kPa"] / float(row["P_kPa"])))
    blocks.append(vals)
    vals = []
    for r in solid:
        a = m.liquid.affinity(float(r["T_K"]), float(r["w_PZ"]), float(r["w_AMP"]))
        vals.append(a[r["solid"]])
    blocks.append(vals)
    if len(x) == 2:
        blocks.append(
            [
                np.log(
                    m.bubble(float(r["T_K"]), float(r["alpha"]))[0]["pCO2_kPa"]
                    / float(r["value"])
                )
                for r in train
            ]
        )
    m.liquid.lnq.cache_clear()
    return np.concatenate([np.array(b) / np.sqrt(len(b)) for b in blocks])


def fit(start):
    r = least_squares(
        residual, start, bounds=(-0.15, 0.15), diff_step=1e-4, ftol=1e-7, xtol=1e-7
    )
    se = np.sqrt(
        np.diag(np.linalg.pinv(r.jac.T @ r.jac)) * 2 * r.cost / (len(r.fun) - len(r.x))
    )
    free = r.active_mask == 0
    conditional = [None] * len(r.x)
    if free.any():
        jf = r.jac[:, free]
        for i, err in zip(
            np.flatnonzero(free),
            np.sqrt(
                np.diag(np.linalg.inv(jf.T @ jf))
                * 2
                * r.cost
                / (len(r.fun) - free.sum())
            ),
        ):
            conditional[i] = float(err)
    return dict(
        free_se_given_active_bounds=conditional,
        start=start,
        x=r.x.tolist(),
        cost=r.cost,
        formal_conditional_se=se.tolist(),
        active_bounds=r.active_mask.tolist(),
        optimality=r.optimality,
        message=r.message,
        calls=r.nfev,
    )


if __name__ == "__main__":
    results = {}
    for arm, start in [("C1", [0.01]), ("C2a", [-0.03, -0.04]), ("C2b", [0.04, 0.08])]:
        results[arm] = fit(start)
        (HERE / "fits.json").write_text(json.dumps(results, indent=2) + "\n")

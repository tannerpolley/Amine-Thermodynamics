"""Equal-block calibration on Hartono pressure and unloaded VLE/SLE only."""

from concurrent.futures import ProcessPoolExecutor
import sys
import json
import numpy as np
from scipy.optimize import least_squares
from study import OUT, PRESS, prior, mixture, dump


def residual(keys, x):
    m = mixture(dict(zip(keys, x)))
    blocks = [
        [
            np.log(
                m.bubble(float(r["T_K"]), float(r["alpha"]))[0]["pCO2_kPa"]
                / float(r["value"])
            )
            for r in PRESS
        ],
        [
            np.log(
                m.bubble(
                    float(r["T_C"]) + 273.15, 0, float(r["x_AMP"]), float(r["x_PZ"])
                )[0]["P_kPa"]
                / float(r["P_kPa"])
            )
            for r in prior.vle
        ],
        [
            m.liquid.affinity(float(r["T_K"]), float(r["w_PZ"]), float(r["w_AMP"]))[
                r["solid"]
            ]
            for r in prior.solid
        ],
    ]
    m.liquid.lnq.cache_clear()
    return np.concatenate([np.asarray(b) / np.sqrt(len(b)) for b in blocks])


def fit(args):
    arm, i, keys, x, lo, hi = args

    def fun(x):
        return residual(keys, x)

    # Use an absolute difference to avoid differencing the native solver at machine epsilon.
    def jac(x):
        f = fun(x)
        cols = []
        for j, k in enumerate(keys):
            h = 0.01 if k.endswith(":s") else 1e-4
            if x[j] + h > hi[j]:
                h = -h
            y = x.copy()
            y[j] += h
            cols.append((fun(y) - f) / h)
        return np.stack(cols, axis=1)

    r = least_squares(fun, x, jac=jac, bounds=(lo, hi), ftol=2e-6, xtol=1e-6, gtol=1e-6)
    free = r.active_mask == 0
    se = [None] * len(keys)
    if any(free):
        jf = r.jac[:, free]
        for j, s in zip(
            np.flatnonzero(free),
            np.sqrt(
                np.diag(np.linalg.inv(jf.T @ jf))
                * 2
                * r.cost
                / (len(r.fun) - sum(free))
            ),
        ):
            se[j] = float(s)
    replay = fun(r.x)
    result = dict(
        arm=arm,
        start=x,
        keys=keys,
        x=r.x.tolist(),
        lower=lo,
        upper=hi,
        active=r.active_mask.tolist(),
        se=se,
        cost=r.cost,
        nfev=r.nfev,
        optimality=r.optimality,
        message=r.message,
        replay_max_abs=float(max(abs(replay - r.fun))),
    )
    dump(f"{arm}_start{i}.json", result)
    return result


def run(arm):
    keys = json.loads((OUT / "directions.json").read_text())["order"][:4]
    x = [0.0] * len(keys)
    lo = [-1.0] * len(x)
    hi = [1.0] * len(x)
    if arm == "C4":
        c3 = json.loads((OUT / "C3.json").read_text())
        x = c3["x"].copy()
        # One slope on the leading ion-bearing cross-pair. +/-150 K is comparable
        # to Paper 1 magnitudes and changes k by 0.20 over 293–403 K.
        keys.append(next(k for k in keys if k != "A-P") + ":s")
        x.append(0.0)
        lo.append(-150.0)
        hi.append(150.0)
    alternate = np.clip(
        np.asarray(x)
        + [
            0.08 * (-1) ** j if not k.endswith(":s") else 35.0
            for j, k in enumerate(keys)
        ],
        np.array(lo) + 0.02,
        np.array(hi) - 0.02,
    ).tolist()
    with ProcessPoolExecutor(2) as pool:
        results = list(
            pool.map(
                fit, [(arm, i, keys, z, lo, hi) for i, z in enumerate([x, alternate])]
            )
        )
    dump(arm + ".json", min(results, key=lambda r: r["cost"]))


if __name__ == "__main__":
    run(sys.argv[1])

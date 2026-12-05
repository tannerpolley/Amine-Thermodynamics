"""Resolve each solid's saturation temperature over the prototype search window."""

import sys
import json
import numpy as np
from scipy.optimize import brentq
from fit_blend import read
from model import Model, HERE, AMP, PZ, sle
from evaluate import save


def calculate(arm):
    fits = json.loads((HERE / "fits.json").read_text())
    m = Model(*{"C0": [], "C1": fits["C1"]["x"], "C2": fits["C2a"]["x"]}[arm])
    rows = []
    for i, r in enumerate(read(arm + "_sle.csv")):
        w, wa = float(r["w_PZ"]), float(r["w_AMP"])
        a = (
            float(r["alpha"] or 0)
            * (w / m.b["masses"][PZ] + wa / m.b["masses"][AMP])
            / (2 * w / m.b["masses"][PZ])
        )
        temps = np.linspace(232.0, 395.0, 18)
        for phase in sle.FORMULAS:

            def affinity(T):
                return m.liquid.affinity(T, w, wa, a)[phase]

            v = [affinity(t) for t in temps]
            roots = [
                brentq(affinity, low, h)
                for low, h, x, y in zip(temps[:-1], temps[1:], v[:-1], v[1:])
                if x * y < 0
            ]
            rows.append(
                dict(
                    state=i + 1,
                    w_PZ=w,
                    w_AMP=wa,
                    alpha=r["alpha"] or 0,
                    solid=phase,
                    T_roots_K=json.dumps(roots),
                    min_lnQ_minus_lnK=min(v),
                    max_lnQ_minus_lnK=max(v),
                    status="crossing" if roots else "no crossing on sampled interval",
                )
            )
    save(arm + "_solid_branches.csv", rows)


if __name__ == "__main__":
    calculate(sys.argv[1])

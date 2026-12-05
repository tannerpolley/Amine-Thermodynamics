"""Check saturation at each reported crossing and rank the verified roots."""

import json
import sys
from study import OUT, mixture, model, save
from predict import read_result


def verify(arm):
    fit = json.loads((OUT / (arm + ".json")).read_text())
    m = mixture(dict(zip(fit["keys"], fit["x"])))
    rows = read_result(arm + "_solid_branches.csv")
    checks = []
    for r in rows:
        wa, w, a = map(float, [r["w_AMP"], r["w_PZ"], r["alpha"]])
        loading = (
            a
            * (w / m.b["masses"][model.PZ] + wa / m.b["masses"][model.AMP])
            / (2 * w / m.b["masses"][model.PZ])
        )
        for t in json.loads(r["T_roots_K"]):
            aff = m.liquid.affinity(t, w, wa, loading)
            checks.append(
                dict(
                    state=int(r["state"]),
                    alpha=a,
                    solid=r["solid"],
                    T_K=t,
                    residual=aff[r["solid"]],
                    max_competing=max(v for k, v in aff.items() if k != r["solid"]),
                )
            )
    save(arm + "_root_checks.csv", checks)
    first = []
    for state in range(1, 39):
        candidates = [r for r in checks if r["state"] == state]
        best = max(candidates, key=lambda r: r["T_K"])
        first.append(best)
    save(arm + "_first_onsets.csv", first)


if __name__ == "__main__":
    verify(sys.argv[1])

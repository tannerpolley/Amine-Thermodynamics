"""Conditional C5 sensitivity test with frozen C4 blend coordinates."""

import json
import numpy as np
from scipy.optimize import least_squares
from study import OUT, PRESS, prior, mixture, dump, save, model


def run():
    c4 = json.loads((OUT / "C4.json").read_text())
    fixed = dict(zip(c4["keys"], c4["x"]))
    keys = ["HPC-W", "PC-W"]
    base = np.array([0.0, 0.074070235199767])

    def get(x):
        return mixture({**fixed, **dict(zip(keys, x - base))})

    def fun(x):
        m = get(x)
        return np.array(
            [
                np.log(
                    m.bubble(float(r["T_K"]), float(r["alpha"]))[0]["pCO2_kPa"]
                    / float(r["value"])
                )
                for r in PRESS
            ]
        )

    def jac(x):
        h = 1e-4
        return np.column_stack(
            [(fun(x + step) - fun(x - step)) / (2 * h) for step in np.eye(2) * h]
        )

    r = least_squares(fun, base, jac=jac, bounds=(-1.0, 1.0), ftol=2e-6)
    m = get(r.x)
    log_ratio = fun(r.x)
    save(
        "C5_loaded.csv",
        [
            dict(row, predicted=float(row["value"]) * np.exp(e), status="solved")
            for row, e in zip(PRESS, log_ratio)
        ],
    )
    scores = {"Hartono_CO2": 100 * np.mean(abs(np.exp(log_ratio) - 1))}
    for source in ("bruder2011", "morlando2025_vle_heat"):
        rows = prior.read(source + ".csv")
        errors = []
        for row in rows:
            if source == "bruder2011":
                tc = float(row["T_C"])
                goal = "pCO2_kPa"
            else:
                tc = float(row["T_K"]) - 273.15
                goal = "P_kPa"
                wa, wp = float(row["w_AMP"]), float(row["w_PZ"])
            # Brúder's source composition is set exactly as in the prior scorer.
            if source == "bruder2011":
                m.stock = {model.W: 1000 / 18.01528, model.AMP: 5.0, model.PZ: 2.5}
            else:
                m.stock = {
                    s: w / m.b["masses"][s]
                    for s, w in [
                        (model.W, 1 - wa - wp),
                        (model.AMP, wa),
                        (model.PZ, wp),
                    ]
                }
            try:
                row["prediction"] = m.bubble(tc + 273.15, float(row["alpha"]))[0][goal]
                row["status"] = "solved"
                if float(row["alpha"]) > 0:
                    errors.append(abs(row["prediction"] / float(row[goal]) - 1))
            except ValueError as exc:
                row["status"] = str(exc)
        assert len(errors) == (49 if source == "bruder2011" else 236)
        scores[source] = np.mean(errors) * 100
        save("C5_" + source + ".csv", rows)
    dump(
        "C5.json",
        dict(
            keys=keys,
            start=base.tolist(),
            x=r.x.tolist(),
            bounds=[-1, 1],
            base_arm="C4",
            aard=scores,
            active=r.active_mask.tolist(),
            nfev=r.nfev,
            cost=r.cost,
        ),
    )


if __name__ == "__main__":
    run()

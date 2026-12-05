"""Report rank and pressure-error projection at the frozen model."""

import numpy as np
from study import OUT, prior, CROSS, CONTROL, DIEL, dump, save, screen_pair
from predict import read_result

if __name__ == "__main__":
    extra = screen_pair("ionic_permittivity")
    save("ionic_permittivity.csv", extra)
    rows = read_result("screen.csv") + extra
    keys = CROSS + CONTROL + DIEL + ["ionic_permittivity"]
    cols = []
    for key in keys:
        rr = [r for r in rows if r["parameter"] == key]
        a, b = [
            np.array([float(r["pressure_kPa"]) for r in rr if float(r["step"]) == s])
            for s in (-0.01, 0.01)
        ]
        cols.append(np.log(b / a) / 0.02)
    J = np.asarray(cols).T
    old = [r for r in prior.read("C0_loaded.csv") if r["table"] == "5"]
    y = np.log([float(r["predicted"]) / float(r["value"]) for r in old])
    chosen = __import__("json").loads((OUT / "directions.json").read_text())["order"][
        :4
    ]
    sub = J[:, [keys.index(k) for k in chosen]]
    err = y - sub @ np.linalg.lstsq(sub, y, rcond=None)[0]
    dump(
        "pressure_diagnosis.json",
        dict(
            parameters=keys,
            all_singular_values=np.linalg.svd(J, compute_uv=False).tolist(),
            rms_C0_log_offset=np.sqrt(np.mean(y * y)),
            rms_after_unbounded_local_projection=np.sqrt(np.mean(err * err)),
            rms_dlnp=dict(zip(keys, np.sqrt(np.mean(J * J, axis=0)))),
            C0_by_T={
                str(t): float(np.mean(y[[int(r["T_K"]) == t for r in old]]))
                for t in (313, 333, 353)
            },
        ),
    )

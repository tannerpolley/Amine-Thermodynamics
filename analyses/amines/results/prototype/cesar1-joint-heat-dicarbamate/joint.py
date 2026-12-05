"""Joint calibration and replay on the four specified Hartono/Fosbøl blocks."""
# ruff: noqa: E402 -- predecessor modules use sibling imports.

from pathlib import Path
import csv
import json
import sys
import numpy as np

OUT = Path(__file__).resolve().parent
PREV = OUT.parent / "cesar1-mdeapz-blend-refit"
sys.path.insert(0, str(PREV))
import fit
import study
import evaluate
from analyses.amines.wheel import verify

assert verify() == "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
heat_rows = [r for r in study.prior.loaded if r["property"] == "minus_dH_kJ_mol_CO2"]
assert list(map(len, (study.PRESS, study.prior.vle, study.prior.solid, heat_rows))) == [
    43,
    36,
    24,
    44,
]
pressure_sle = fit.residual


def residual(keys, x):
    other = pressure_sle(keys, x)
    model = study.mixture(dict(zip(keys, x)))
    heat = [
        evaluate.heat(model, float(r["T_K"]), float(r["alpha"])) / float(r["value"]) - 1
        for r in heat_rows
    ]
    return np.r_[other, np.array(heat) / np.sqrt(len(heat))]


def run(arm, i):
    base = json.loads((PREV / "C4.json").read_text())
    keys, x = base["keys"], base["x"]
    if arm == "C5-dicarb":
        keys.append("A-PDC")
        x.append(0.0)
    hi = np.array([300.0 if k.endswith(":s") else 1.0 for k in keys])
    if i:
        x = (
            np.asarray(x)
            + [
                35.0 if k.endswith(":s") else 0.08 * (-1) ** j
                for j, k in enumerate(keys)
            ]
        ).tolist()
    fit.residual = residual
    study.OUT = OUT
    r = fit.fit((arm, i, keys, x, (-hi).tolist(), hi.tolist()))
    with (OUT / f"{arm}_start{i}_replay.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["block", "source_row", "weighted_residual"])
        values = iter(residual(keys, r["x"]))
        for name, rows in (
            ("hartono_partial", study.PRESS),
            ("hartono_unloaded", study.prior.vle),
            ("fosbol", study.prior.solid),
            ("hartono_heat", heat_rows),
        ):
            for n in range(len(rows)):
                w.writerow([name, n + 1, next(values)])


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))

"""CESAR1 pressure screen and calibration, with fixed single-solvent endpoints."""

import copy
import csv
import json
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import qr

OUT = Path(__file__).resolve().parent
SRC = OUT.parent / "cesar1-epcsaft-vs-enrtl"
sys.path.insert(0, str(SRC))
import model
import fit_blend as prior
import epcsaft

IDS = {
    "C": "carbon-dioxide",
    "A": "aminomethylpropanol",
    "W": "water",
    "AH": "protonated-aminomethylpropanol",
    "AC": "amp-carbamate-anion",
    "B": "bicarbonate-anion",
    "CO": "carbonate-anion",
    "H": "hydronium-cation",
    "OH": "hydroxide-anion",
    "P": "piperazine",
    "PH": "piperazinium",
    "PH2": "piperazinediium",
    "PC": "piperazine-carbamate",
    "PDC": "piperazine-dicarbamate",
    "HPC": "protonated-piperazine-carbamate",
}
CROSS = "A-P A-PH A-PC A-PDC A-HPC P-AH P-AC AH-PC AH-PDC AH-HPC PH-AC".split()
CONTROL = "PH-B PH2-B PH-W PH2-W PC-W PDC-W HPC-W A-W AH-W AC-W".split()
DIEL = [
    s + "/" + f
    for s in ("P", "HPC")
    for f in ("dielectric_volume", "dielectric_temperature")
]
PRESS = [r for r in prior.loaded if r["table"] == "5"]


def save(name, rows):
    with (OUT / name).open("w") as f:
        writer = csv.DictWriter(
            f, dict.fromkeys(k for row in rows for k in row), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def dump(name, data):
    (OUT / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def mixture(changes):
    m = model.Model()
    mapping = copy.deepcopy(m.b["mapping"])
    for key, delta in changes.items():
        if key == "ionic_permittivity":
            c = next(
                c
                for c in mapping["model_coefficients"]
                if c["family"] == "ionic_region_relative_permittivity"
            )
            c["value"]["magnitude"] *= 1 + delta
            continue
        if "/" in key:
            s, family = key.split("/")
            comp = next(c for c in mapping["components"] if c["component_id"] == IDS[s])
            c = next(c for c in comp["coefficients"] if c["family"] == family)
            c["value"]["magnitude"] *= 1 + delta
            continue
        pair = key.removesuffix(":s").split("-")
        p = next(
            p
            for p in mapping["pairs"]
            if {p["component_id_a"], p["component_id_b"]} == {IDS[s] for s in pair}
        )
        c = next(c for c in p["coefficients"] if c["family"] == "k_ij")
        if key.endswith(":s"):
            p["coefficients"].append(
                dict(
                    identity=c["identity"] + "/reciprocal_temperature_slope",
                    family="k_ij_reciprocal_temperature_slope",
                    reference_temperature=dict(magnitude=333.0, unit="kelvin"),
                    value=dict(magnitude=delta, unit="kelvin"),
                )
            )
        else:
            c["value"]["magnitude"] += delta
    m.b["params"] = epcsaft.Parameters.from_mapping(mapping)
    m.liquid.model = m.b["model"] = epcsaft.Mixture(m.b["params"])
    return m


def screen_pair(k):
    rows = []
    for step in [-0.01, 0.01, -1.0, 1.0] if k in CROSS else [-0.01, 0.01]:
        m = mixture({k: step})
        for i, r in enumerate(PRESS):
            row = dict(parameter=k, step=step, row=i, T_K=r["T_K"], alpha=r["alpha"])
            try:
                row["pressure_kPa"] = m.bubble(float(r["T_K"]), float(r["alpha"]))[0][
                    "pCO2_kPa"
                ]
            except ValueError as exc:
                row["error"] = str(exc)
            rows.append(row)
    return rows


def screen():
    keys = CROSS + CONTROL + DIEL
    base = [
        float(r["predicted"]) for r in prior.read("C0_loaded.csv") if r["table"] == "5"
    ]
    with ProcessPoolExecutor(3) as pool:
        blocks = list(pool.map(screen_pair, keys))
    save("screen.csv", sum(blocks, []))
    stats, cols = [], []
    for k, rows in zip(keys, blocks):
        series = lambda s: np.array(
            [r.get("pressure_kPa", np.nan) for r in rows if r["step"] == s]
        )
        j = np.log(series(0.01) / series(-0.01)) / 0.02
        cols.append(j)
        stats.append(
            dict(
                parameter=k,
                rms_dlnp=float(np.sqrt(np.mean(j * j))),
                max_decades_full=max(
                    (
                        abs(np.log10(r["pressure_kPa"] / base[r["row"]]))
                        for r in rows
                        if abs(r["step"]) == 1 and "pressure_kPa" in r
                    ),
                    default=None,
                ),
                failed=sum("error" in r for r in rows),
            )
        )
    save("sensitivity.csv", stats)
    mat = np.stack(cols[: len(CROSS)], axis=1)
    _, R, pivot = qr(mat, pivoting=True, mode="economic")
    dump(
        "directions.json",
        dict(
            order=[CROSS[i] for i in pivot],
            R_diagonal=np.diag(R).tolist(),
            singular_values=np.linalg.svd(mat, compute_uv=False).tolist(),
        ),
    )


if __name__ == "__main__":
    screen()

"""Calibration and sensitivity for issue #466 on the locked Engine."""

import copy
import csv
import gzip
import json
import os
import runpy
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import epcsaft
import numpy as np
from scipy.linalg import qr
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from analyses.amines import salt, wheel  # noqa: E402

PREVIOUS = HERE.parent / "amine-suite-stripper-blends"
HOT = HERE.parent / "epcsaft-high-t-caloric-reaction-unlock"
SUITE = runpy.run_path(str(PREVIOUS / "run.py"))
MDEA, PZ, WATER, CO2 = (SUITE[k] for k in ("MDEA", "PZ", "WATER", "CO2"))
NAMES = ("mdea", "pz")
IDS = dict(
    MDEA=MDEA,
    MDEAH="protonated-" + MDEA,
    PZ=PZ,
    HPZCOO="protonated-piperazine-carbamate",
    PZCOO="piperazine-carbamate",
    PZDC="piperazine-dicarbamate",
    PZH="piperazinium",
    PZH2="piperazinediium",
    HCO3="bicarbonate-anion",
)
CROSS = (
    "MDEA-PZ MDEA-HPZCOO MDEA-PZCOO MDEA-PZDC MDEA-PZH MDEA-PZH2 "
    "MDEAH-PZ MDEAH-HPZCOO MDEAH-PZCOO MDEAH-PZDC MDEAH-PZH MDEAH-PZH2"
).split()
CONTROL = ["PZH-HCO3", "PZH2-HCO3"]
EXCLUDED = {"MDEAH-PZH", "MDEAH-PZH2"}
CALIBRATION = {"M1": ("Kamps",), "M2": ("Kamps", "Bishnoi"), "M3": ("Kamps", "Bishnoi")}
DATA = {
    "Kamps": "kamps_table4.csv",
    "Bishnoi": "bishnoi_table57.csv",
    "Derks": "derks_vle.csv",
}
WORKERS = min(3, int(os.environ.get("AGENT_HEAVY_CORES", "3")))


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, dict.fromkeys(k for row in rows for k in row), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def dump(name, value):
    content = json.dumps(value, indent=2, allow_nan=False) + "\n"
    if name.endswith(".gz"):
        (HERE / name).write_bytes(gzip.compress(content.encode(), mtime=0))
    else:
        (HERE / name).write_text(content)


def load(name):
    return json.loads((HERE / name).read_text())


@cache
def base_model():
    return SUITE["prepared_blend"](SUITE["load_models"](), NAMES)[0]


def pair_ids(key):
    return sorted(IDS[name] for name in key.removesuffix(":s").split("-"))


def pair_record(mapping, a, b):
    return next(
        (
            p
            for p in mapping["pairs"]
            if {p["component_id_a"], p["component_id_b"]} == {a, b}
        ),
        None,
    )


def baseline_k(key):
    pair = pair_record(base_model()["mapping"], *pair_ids(key))
    if pair is None:
        return 0.0
    coefficients = [c for c in pair["coefficients"] if c["family"] == "k_ij"]
    assert len(coefficients) <= 1
    return coefficients[0]["value"]["magnitude"] if coefficients else 0.0


def model(changes):
    base = base_model()
    if not changes:
        return copy.copy(base)
    mapping = copy.deepcopy(base["mapping"])
    for key, value in changes.items():
        a, b = pair_ids(key)
        identity = f"pair/{a}/{b}/k_ij"
        if key.endswith(":s"):
            pair_record(mapping, a, b)["coefficients"].append(
                dict(
                    identity=identity + "/reciprocal_temperature_slope",
                    family="k_ij_reciprocal_temperature_slope",
                    reference_temperature=dict(magnitude=333.0, unit="kelvin"),
                    value=dict(magnitude=float(value), unit="kelvin"),
                )
            )
        else:
            salt.set_pair(
                mapping,
                a,
                b,
                salt.k_node(
                    mapping,
                    identity,
                    float(value),
                    dict(source_id="issue-466", locator="MDEA+PZ blend screen"),
                ),
            )
    params = epcsaft.Parameters.from_mapping(mapping)
    return dict(base, mapping=mapping, params=params, model=epcsaft.Mixture(params))


@cache
def molar_stock(mdea, pz):
    return SUITE["molar_inputs"](base_model(), (mdea, pz))


@cache
def cohort(name):
    rows = []
    for line, r in enumerate(read(PREVIOUS / DATA[name]), 2):
        if name == "Kamps":
            mdea, pz, carbon = (
                float(r[k])
                for k in (
                    "MDEA_mol_per_kg_water",
                    "PZ_mol_per_kg_water",
                    "CO2_mol_per_kg_water",
                )
            )
            feed = {
                MDEA: mdea,
                PZ: pz,
                WATER: 1 / SUITE["BASE"]["M_WATER"],
                CO2: carbon,
            }
            alpha = carbon / (mdea + pz)
            observed = 1000 * float(r["total_pressure_MPa"])
            basis = "total"
        else:
            mdea, pz, alpha = (float(r[k]) for k in ("MDEA_mol_L", "PZ_mol_L", "alpha"))
            feed = dict(molar_stock(mdea, pz), **{CO2: alpha * (mdea + pz)})
            observed = (
                float(r["p_CO2_Pa"]) / 1000
                if name == "Bishnoi"
                else float(r["p_CO2_kPa"])
                if r["p_CO2_kPa"]
                else None
            )
            basis = "partial"
        rows.append(
            dict(
                campaign=name,
                source=r["source"],
                table=r["table"],
                csv_line=line,
                source_row=int(r["row"]),
                T_K=float(r["T_K"]),
                alpha=alpha,
                source_mdea=mdea,
                source_pz=pz,
                basis=basis,
                observed_kPa=observed,
                feed=feed,
            )
        )
    assert len(rows) == {"Kamps": 10, "Bishnoi": 13, "Derks": 100}[name]
    assert (
        sum(r["observed_kPa"] is not None for r in rows)
        == {"Kamps": 10, "Bishnoi": 13, "Derks": 84}[name]
    )
    assert len({(r["table"], r["T_K"], r["source_row"]) for r in rows}) == len(rows)
    return rows


def pressure(candidate, row):
    # Initial pressures depend only on the campaign and feed, including for Derks.
    guess = 2e5 if row["basis"] == "total" else 1e4
    out, _, _ = SUITE["solve"](candidate, row["T_K"], row["feed"], guess)
    value = out.get("P_total_kPa" if row["basis"] == "total" else "p_CO2_kPa")
    return dict(
        row, **{k: v for k, v in out.items() if k != "T_K"}, predicted_kPa=value
    )


def accepted(row):
    value = row["predicted_kPa"]
    return (
        row["status"] == "available"
        and value is not None
        and np.isfinite(value)
        and value > 0
    )


def screen_pair(key):
    steps = (
        (-1.0, -0.01, -0.005, 0.005, 0.01, 1.0)
        if key in CROSS
        else (-0.01, -0.005, 0.005, 0.01)
    )
    rows = cohort("Kamps") + cohort("Bishnoi")
    k0 = baseline_k(key)
    result = []
    for step in steps:
        try:
            candidate = model({key: k0 + step})
        except epcsaft.ParameterError as exc:
            if key not in EXCLUDED or "exclude-same-sign-ion-pairs" not in str(exc):
                raise
            result.extend(
                dict(
                    r,
                    pair=key,
                    delta_k=step,
                    baseline_k=k0,
                    status="excluded same-sign pair",
                    message=str(exc),
                    predicted_kPa=None,
                )
                for r in rows
            )
        else:
            assert key not in EXCLUDED, key
            result.extend(
                dict(pressure(candidate, r), pair=key, delta_k=step, baseline_k=k0)
                for r in rows
            )
    return result


def screen():
    keys = CROSS + CONTROL
    base = [
        pressure(base_model(), r) for name in CALIBRATION["M2"] for r in cohort(name)
    ]
    with ProcessPoolExecutor(WORKERS) as pool:
        blocks = list(pool.map(screen_pair, keys))
    save("screen.csv", [dict(r, pair="M0", delta_k=0) for r in base] + sum(blocks, []))
    sensitivity, directions = [], {}
    eligible = [key for key in CROSS if key not in EXCLUDED]
    baseline = np.array([r["predicted_kPa"] if accepted(r) else np.nan for r in base])
    for arm in ("M1", "M2"):
        use = np.array([r["campaign"] in CALIBRATION[arm] for r in base])
        weights = np.array([1 / np.sqrt(len(cohort(r["campaign"]))) for r in base])[use]
        cols, half_cols = [], []
        for key, rows in zip(keys, blocks, strict=True):
            by_step = {
                step: np.array(
                    [
                        r["predicted_kPa"] if accepted(r) else np.nan
                        for r in rows
                        if r["delta_k"] == step
                    ]
                )[use]
                for step in {r["delta_k"] for r in rows}
            }
            j = np.log(by_step[0.01] / by_step[-0.01]) / 0.02
            half = np.log(by_step[0.005] / by_step[-0.005]) / 0.01
            full = (
                np.concatenate(
                    [
                        np.abs(np.log10(v / baseline[use]))
                        for step, v in by_step.items()
                        if abs(step) == 1
                    ]
                )
                if key in CROSS
                else []
            )
            numerical = np.all(np.isfinite(j)) and np.all(np.isfinite(half))
            sensitivity.append(
                dict(
                    arm=arm,
                    pair=key,
                    fit_eligible=key in eligible,
                    baseline_k=baseline_k(key),
                    status="excluded by Engine"
                    if key in EXCLUDED
                    else "available"
                    if numerical
                    else "missing centered pressure",
                    rms_dlnp=float(np.sqrt(np.mean(j * j))) if numerical else None,
                    max_half_step_difference=float(max(abs(j - half)))
                    if numerical
                    else None,
                    max_decades_full=float(max(full[np.isfinite(full)]))
                    if np.any(np.isfinite(full))
                    else None,
                    failed=sum(
                        np.count_nonzero(~np.isfinite(v)) for v in by_step.values()
                    ),
                )
            )
            if key in eligible:
                cols.append(j)
                half_cols.append(half)
        for suffix, columns in (("", cols), ("_half_step", half_cols)):
            # Control columns perturb the fixed PZ endpoint, so they never enter selection.
            mat = np.stack(columns, axis=1) * weights[:, None]
            if not np.all(np.isfinite(mat)):
                save("sensitivity.csv", sensitivity)
                raise ValueError(
                    f"{arm}: nonfinite centered sensitivity; see screen.csv"
                )
            _, r, order = qr(mat, mode="economic", pivoting=True)
            directions[arm + suffix] = dict(
                order=[eligible[i] for i in order],
                R_diagonal=np.diag(r).tolist(),
                singular_values=np.linalg.svd(mat, compute_uv=False).tolist(),
            )
    save("sensitivity.csv", sensitivity)
    dump("directions.json", directions)


def fit_start(job):
    arm, index, keys, origin, lower, upper = job
    history = []

    def residual(x):
        candidate = model(dict(zip(keys, x, strict=True)))
        out = []
        for name in CALIBRATION[arm]:
            block = [pressure(candidate, r) for r in cohort(name)]
            out.extend(dict(r, weight=1 / np.sqrt(len(block))) for r in block)
        history.append(dict(x=x.tolist(), rows=out))
        if not all(accepted(r) for r in out):
            raise ValueError("Calibration bubble unavailable")
        return np.array(
            [r["weight"] * np.log(r["predicted_kPa"] / r["observed_kPa"]) for r in out]
        )

    def jac(x):
        f = residual(x)
        cols = []
        for j, key in enumerate(keys):
            h = 0.01 if key.endswith(":s") else 0.0001
            h = -h if x[j] + h > upper[j] else h
            point = x.copy()
            point[j] += h
            cols.append((residual(point) - f) / h)
        return np.stack(cols, axis=1)

    try:
        fit = least_squares(
            residual,
            origin,
            jac=jac,
            bounds=(lower, upper),
            ftol=2e-6,
            xtol=1e-6,
            gtol=1e-6,
        )
        replay = residual(fit.x)
        free = fit.active_mask == 0
        jf = fit.jac[:, free]
        _, singular, vt = np.linalg.svd(jf, full_matrices=False)
        df = int(len(replay) - sum(free))
        se = [None] * len(keys)
        rank = int(np.linalg.matrix_rank(jf)) if any(free) else 0
        if rank == sum(free) and any(free):
            covariance = (vt.T / singular**2) @ vt * (2 * fit.cost / df)
            for j, s in zip(
                np.flatnonzero(free), np.sqrt(np.diag(covariance)), strict=True
            ):
                se[j] = float(s)
        result = dict(
            arm=arm,
            index=index,
            start=origin,
            keys=keys,
            x=fit.x.tolist(),
            lower=lower,
            upper=upper,
            active=fit.active_mask.tolist(),
            se=se,
            free_rank=rank,
            df=df,
            free_singular_values=singular.tolist(),
            cost=fit.cost,
            nfev=fit.nfev,
            njev=fit.njev,
            optimality=fit.optimality,
            success=bool(fit.success),
            message=fit.message,
            replay_max_abs=float(max(abs(replay - fit.fun))),
            replay_cost=float(replay @ replay / 2),
            fitted_data=list(CALIBRATION[arm]),
            replay_rows=history[-1]["rows"],
        )
    except ValueError as exc:
        result = dict(
            arm=arm,
            index=index,
            start=origin,
            keys=keys,
            success=False,
            message=str(exc),
        )
    dump(f"{arm}_start{index}_evaluations.json.gz", history)
    dump(f"{arm}_start{index}.json", result)
    return result


def fit(arm):
    direction = load("directions.json")
    keys = direction[arm if arm != "M3" else "M2"]["order"][: 3 if arm == "M1" else 4]
    assert all(baseline_k(key) == 0 for key in keys)
    x, lower, upper = [0.0] * len(keys), [-1.0] * len(keys), [1.0] * len(keys)
    if arm == "M3":
        x = load("M2.json")["x"] + [0.0]
        keys.append(keys[0] + ":s")
        lower.append(-150.0)
        upper.append(150.0)
    alt = np.clip(
        np.array(x)
        + [
            35.0 if key.endswith(":s") else 0.08 * (-1) ** j
            for j, key in enumerate(keys)
        ],
        np.array(lower) + 0.02,
        np.array(upper) - 0.02,
    ).tolist()
    with ProcessPoolExecutor(min(WORKERS, 2)) as pool:
        results = list(
            pool.map(
                fit_start,
                [
                    (arm, i, keys, start, lower, upper)
                    for i, start in enumerate((x, alt))
                ],
            )
        )
    assert all(r["success"] and r["replay_max_abs"] < 1e-9 for r in results), results
    dump(f"{arm}.json", min(results, key=lambda r: r["cost"]))


if __name__ == "__main__":
    wheel.verify()
    if sys.argv[1] == "screen":
        screen()
    else:
        fit(sys.argv[1])

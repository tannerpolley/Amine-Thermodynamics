"""Apply the #466 calibration protocol to the approved PZ round-4 endpoint."""

import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from importlib import import_module
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from epcsaft import regression as reg  # noqa: E402

from analyses.pz import pz  # noqa: E402

PROTOTYPES = "analyses.amines.results.prototype"
PRIOR = import_module(f"{PROTOTYPES}.mdeapz-zwitterion-blend-refit.study")
HOT = import_module(f"{PROTOTYPES}.epcsaft-high-t-caloric-reaction-unlock.study")
SUITE = PRIOR.SUITE
ROUND4 = pz.RESULTS / "reported/extension-4/fit.json.gz"
PROTOTYPE_ROOT = ROOT / "analyses/amines/results/prototype"
OLD = PROTOTYPE_ROOT / "mdeapz-zwitterion-blend-refit"


@cache
def endpoint():
    record = pz.load(ROUND4)
    assert record["wheel"] == pz.WHEEL == PRIOR.wheel.verify()
    assert len(record["endpoint"]["coordinates"]) == 11
    return record["endpoint"]


@cache
def base_model():
    donors = SUITE["BASE"]["load_reported_models"]()
    assert donors["mdea"]["point"] == pz.load(pz.DONOR)["endpoint"]
    donors["pz"] = {"point": endpoint()}
    SUITE["BASE"]["AMINE_IDS"]["pz"] = PRIOR.PZ
    return SUITE["blend_base"](donors, *PRIOR.NAMES)


def bind_protocol():
    # The previous prototype owns the objective, QR screen, starts and scoring.
    # Bind its base and output seams before its cached cohorts are first read.
    PRIOR.base_model = base_model
    PRIOR.HERE = HERE
    PRIOR.CALIBRATION["M2-reduced"] = PRIOR.CALIBRATION["M2"]


def exact_se(fit):
    """Exact derivatives of the campaign-balanced pressure residuals."""
    values = dict(zip(fit["keys"], fit["x"], strict=True))
    model = PRIOR.model(values)
    parameters = model["params"]
    rows = fit["replay_rows"]
    coordinates = [
        reg.coordinate(parameters, [("k_ij", tuple(PRIOR.pair_ids(k)), 1.0)],
                       origin=value, scale=1.0, bounds=(-1.0, 1.0))
        for k, value in values.items()
    ]
    observations = []
    for row in rows:
        total = row["basis"] == "total"
        problem = SUITE["bubble"](model, row["T_K"], row["feed"], row["P_total_kPa"] * 1000)
        observations.append(
            reg.observation(
                parameters, "pressure" if total else "partial_pressure", problem,
                observed=row["observed_kPa"] * 1000, form="log_ratio",
                **({} if total else dict(phase="V", species=[PRIOR.CO2])),
            )
        )
    result = reg.differentiate(parameters, coordinates, observations, optimizer=[0.0] * len(values))
    expected = [r["predicted_kPa"] * 1000 for r in rows]
    replay = float(max(abs(np.log(np.array(result.predictions) / expected))))
    assert replay < 1e-9, replay
    weights = np.array([r["weight"] for r in rows])
    full = weights[:, None] * np.array(result.residual_optimizer_gradient).reshape(len(rows), len(values))
    residual = weights * np.log(np.array(result.predictions) / [r["observed_kPa"] * 1000 for r in rows])
    # Active box constraints are held fixed in the conditional covariance.
    free = np.flatnonzero(np.array(fit["active"]) == 0)
    matrix = full[:, free]
    _, singular, vh = np.linalg.svd(matrix, full_matrices=False)
    df = len(rows) - len(free)
    rank = int(np.linalg.matrix_rank(matrix)) if len(free) else 0
    assert rank == len(free), (fit["arm"], singular)
    cov = (vh.T / singular**2) @ vh * (residual @ residual / df)
    se = np.sqrt(np.diag(cov))
    return dict(
        method="native exact implicit derivatives; campaign-balanced log pressure",
        free_keys=[fit["keys"][i] for i in free],
        standard_errors=dict(zip((fit["keys"][i] for i in free), se.tolist(), strict=True)),
        covariance=cov.tolist(),
        correlation=(cov / np.outer(se, se)).tolist(),
        free_singular_values=singular.tolist(),
        condition_number=float(singular[0] / singular[-1]) if len(free) else None,
        full_singular_values=np.linalg.svd(full, compute_uv=False).tolist(),
        df=df,
        max_log_pressure_replay_delta=replay,
        exact_gradient=(full.T @ residual).tolist(),
    )


def fit_all():
    directions = PRIOR.load("directions.json")
    # Retain the four published #466 M2 coordinates for a matched cascade.
    # The new QR screen is reported independently of this frozen chart.
    m2 = json.loads((OLD / "M2.json").read_text())["keys"]
    charts = {
        "M1": directions["M1"]["order"][:3],
        "M2": m2,
        "M2-reduced": [k for k in m2 if k != "MDEA-PZCOO"],
    }
    jobs = []
    for arm, keys in charts.items():
        assert all(PRIOR.baseline_k(key) == 0 for key in keys)
        for i in range(2):
            start = [0.08 * (-1)**j if i else 0.0 for j in range(len(keys))]
            jobs.append((arm, i, keys, start, [-1.0] * len(keys), [1.0] * len(keys)))
    with ProcessPoolExecutor(PRIOR.WORKERS) as pool:
        results = list(pool.map(PRIOR.fit_start, jobs))
    for arm in charts:
        fits = [r for r in results if r["arm"] == arm]
        available = [r for r in fits if r["success"] and r["replay_max_abs"] < 1e-9]
        if not available:
            raise ValueError(f"No admitted fit for {arm}: {fits}")
        selected = min(available, key=lambda r: r["cost"])
        PRIOR.dump(f"{arm}.json", dict(selected, exact=exact_se(selected)))


def screen():
    PRIOR.screen()
    csv_path = HERE / "screen.csv"
    (HERE / "screen.csv.gz").write_bytes(gzip.compress(csv_path.read_bytes(), mtime=0))
    csv_path.unlink()


if __name__ == "__main__":
    bind_protocol()
    PRIOR.wheel.verify()
    {"screen": screen, "fit": fit_all}[sys.argv[1]]()

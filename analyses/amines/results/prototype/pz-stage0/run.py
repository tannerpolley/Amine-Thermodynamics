"""Bounded issue 454 probe on the byte-verified 38fba6d4 wheel (Linux)."""

import copy
import csv
import gzip
from hashlib import sha256
from collections import Counter
from contextlib import suppress
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import tempfile
from time import monotonic, sleep
import warnings
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np  # noqa: E402
from scipy.optimize import brentq, minimize_scalar  # noqa: E402

from analyses.amines import phase  # noqa: E402
from analyses.amines.model import Route  # noqa: E402
from analyses.amines.wheel import verify  # noqa: E402
from epcsaft import DomainWarning, equilibrium as eq, regression as reg  # noqa: E402
from MEA.solvent_specification import output_uncertainty  # noqa: E402

WHEEL = "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
SOURCE = "728f506faaca36a0f5b3ec4162c1aa6f8ffc49af98871bb2da2fe573fc39df61"
DATA = HERE / "hilliard_2008_pz_sle.csv"


def read(path):
    return json.loads(path.read_text())


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def table(path, rows):
    with path.open("w") as out:
        writer = csv.DictWriter(out, list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def endpoint(folder):
    route = Route(folder / "previous.json", reference_pressure_pa=None)
    ref = route.config["reference"]
    point = dict(
        parameters=route.load(ref),
        reactions=route.load(ref["reactions"]),
        coordinates=route.load(ref["coordinates"]),
    )
    return route, route.bind(point), point


def replay(route, spec):
    expected = route.load(route.config["reference_predictions"])
    out = []
    for row, old in zip(spec.inputs["observations"]["fitted"], expected, strict=True):
        pred = spec.prediction(row)
        delta = None if pred["value"] is None else pred["value"] - old["value"]
        # Resolution of the reported pressures (Pa) and normalized NMR groups.
        tol = 0.05 if row["group"] == "Hilliard" else 0.00005
        out.append(
            dict(
                identity=row["identity"],
                group=row["group"],
                unit=row["unit"],
                archived=old["value"],
                current=pred["value"],
                delta=delta,
                passed=delta is not None and abs(delta) < tol,
                status=pred["status"],
            )
        )
    return out


class TimedTrials(phase.SuppliedTrials):
    """Time the identical supplied-trial path including native evaluation and reduction."""

    def evaluate(self, item, prediction, key):
        start = monotonic()
        result = super().evaluate(item, prediction, key)
        self.seconds = monotonic() - start
        return result


def init_search(folder, model_endpoint):
    global search_route, search_spec, trial_bank
    search_route = Route(folder / "previous.json", reference_pressure_pa=None)
    search_spec = (
        search_route.bind(read(folder / "penalty-start.json"))
        if model_endpoint == "historical-search"
        else endpoint(folder)[1]
    )
    bank = read(folder / "search-bank.json")
    trials = bank["trials"] + bank["supplied_trials"]
    assert len(trials) == 3614
    trial_bank = TimedTrials(search_spec, sorted(trials, key=lambda x: not x["resolved_descent"]))


def timed_search(state):
    trial_bank.seconds = 0
    start = monotonic()
    result = phase.native_search(search_route, search_spec, state, supplied=trial_bank, conditions=True)[
        "search"
    ]
    elapsed = monotonic() - start
    info = result.get("conditions", {})
    feed = info.get("feed_mol", [])
    if feed:
        names = search_spec.parameters.component_ids
        pz, water, co2 = (feed[names.index(n)] for n in ("piperazine", "water", "carbon-dioxide"))
    else:
        pz = water = co2 = math.nan
    witnesses = result.get("witnesses", [])
    return dict(
        key=state["key"],
        T_K=state.get("T", info.get("T_K")),
        mol_PZ_per_kg_water=pz / (0.01801528 * water),
        loading=co2 / pz,
        pressure_ratio=state.get("c", 1.05 if result.get("pressure_Pa") else None),
        P_Pa=result.get("supplied_parent_pressure_Pa") or info.get("P_Pa"),
        elapsed_s=elapsed,
        supplied_path_s=trial_bank.seconds,
        remainder_s=elapsed - trial_bank.seconds,
        worker_peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        classification=phase.search_class(result),
        full_available=result.get("optimized_available"),
        signed_full_measure=result.get("value"),
        native_witness_count=len(witnesses),
        native_density_branch=phase.density_branch(witnesses),
        supplied_min_tpd=result.get("supplied_minimum_tpd"),
        negative_supplied=any(phase.supplied_negative(t) for t in result.get("supplied_trial_evidence", [])),
        message=result.get("message"),
        **result.get("supplied_trial_counts", {}),
    )


def timing(folder, route, spec, model_endpoint):
    stocks = sorted(route.config["stocks"], key=lambda s: 1 / s["water"])
    loadings = route.config["loadings"]
    grid = phase.grid_states(stocks, loadings)
    measured = [
        dict(key=r["problem"], problem=r["problem"])
        for group in ("fitted", "comparisons")
        for r in spec.inputs["observations"][group]
    ]
    assert (len(grid), len(measured)) == (8640, 440)
    # Stratify across each independent grid axis, with alternate compression ratios.
    sample = [
        grid[((round(i * 47 / 11) * 9 + (i * 5) % 9) * 10 + (i * 7) % 10) * 2 + i % 2] for i in range(12)
    ]
    for name in ("Ermatchkov2003-T1-1-group1", "Hilliard-55", "Hilliard-56", "Kamps--46"):
        sample.append(next(s for s in measured if s["key"] == name + ":problem"))
    with mp.get_context("fork").Pool(3, init_search, (folder, model_endpoint)) as pool:
        start = monotonic()
        rows = pool.map(timed_search, sample, chunksize=1)
        wall = monotonic() - start
        projection = (
            8640 * np.mean([r["elapsed_s"] for r in rows[:12]])
            + 440 * np.mean([r["elapsed_s"] for r in rows[12:]])
        ) / 3
        full = model_endpoint == "historical-search" and projection <= 600
        if full:
            remaining = {r["key"] for r in rows}
            rows.extend(pool.imap(timed_search, (s for s in measured + grid if s["key"] not in remaining)))
    return [dict(model_endpoint=model_endpoint, **r) for r in rows], dict(
        sample_states=len(sample),
        sample_wall_s=wall,
        projected_3core_s=float(projection),
        full_grid_run=bool(full),
        full_entries=9080,
        supplied_trials=3614,
    )


def fit_worker(folder):
    route = Route(folder / "previous.json", reference_pressure_pa=None)
    spec = route.bind(read(folder / "penalty-start.json"))
    records = spec.inputs["observations"]["fitted"]
    penalty = [phase.stability_row(route, spec, s, 0.01) for s in read(folder / "penalty-states.json")]
    obs = [spec.observation(r) for r in records] + penalty
    controls = reg.FitControls(workers=3, maximum_iterations=10, maximum_elapsed_time_seconds=125)
    result = reg.fit(
        spec.parameters,
        spec.coordinates(),
        obs,
        weights=[1.0] * len(obs),
        thermochemistry=spec.thermal,
        controls=controls,
        uncertainty=output_uncertainty(spec.spec["measurement_covariance"], len(penalty)),
    )
    save(
        folder / "fit.json",
        dict(
            iteration_costs=result.iteration_costs,
            optimizer=result.optimizer,
            iterations=result.iterations,
            status=result.status,
            message=result.message,
            data_rows=len(records),
            penalty_rows=len(penalty),
            trial_failures=result.trial_failures,
            initial_cost=result.initial_cost,
            data_cost=result.data_cost,
            stability_cost=result.stability_cost,
            final_cost=result.final_cost,
            residual_evaluations=result.residual_evaluations,
            jacobian_evaluations=result.jacobian_evaluations,
        ),
    )


def memory(folder):
    profile = folder / "telemetry"
    profile.mkdir()
    proc = subprocess.Popen(
        [sys.executable, __file__, "--fit", str(folder)],
        env={**os.environ, "EPCSAFT_FIT_CPU_PROFILE": str(profile)},
    )
    events, peak, last = [], 0, {}
    start = monotonic()
    try:
        while proc.poll() is None:
            aggregate = 0
            for path in sorted(profile.glob("*.csv")):
                pid = int(path.stem)
                try:
                    status = Path(f"/proc/{pid}/status").read_text()
                except FileNotFoundError:
                    continue
                fields = {
                    line.split(":")[0]: int(line.split()[1])
                    for line in status.splitlines()
                    if line.startswith(("VmRSS:", "VmHWM:"))
                }
                if "VmRSS" not in fields:
                    continue
                aggregate += fields["VmRSS"]
                lines = path.read_text().splitlines()
                for line in lines[last.get(pid, 0) :]:
                    n, role, jacobian, cpu = line.split(",")
                    events.append(
                        dict(
                            evaluation=int(n),
                            role=int(role),
                            jacobian=bool(int(jacobian)),
                            elapsed_s=monotonic() - start,
                            compute_cpu_s=float(cpu),
                            VmRSS_KiB=fields["VmRSS"],
                            VmHWM_KiB=fields["VmHWM"],
                        )
                    )
                last[pid] = len(lines)
            peak = max(peak, aggregate)
            if peak > 8 * 1024**2 or monotonic() - start > 170:
                raise RuntimeError("Penalty probe reached 8 GiB or 170 s guard")
            sleep(0.025)
    finally:
        if proc.poll() is None:
            proc.kill()
        proc.wait()
    if proc.returncode:
        raise RuntimeError(f"penalty worker exit {proc.returncode}")
    totals = {}
    for ev in events:
        totals.setdefault(ev["evaluation"], []).append(ev["VmRSS_KiB"])
    fit = read(folder / "fit.json")
    fit.update(
        max_sampled_aggregate_KiB=peak,
        aligned_RSS_KiB={str(i): sum(v) for i, v in totals.items() if len(v) == 3},
        elapsed_s=monotonic() - start,
    )
    fit["sampled_evaluations_per_role"] = dict(Counter(e["role"] for e in events))
    # A native child can exit between its final flush and the next /proc poll.
    for path in profile.glob("*.csv"):
        for line in path.read_text().splitlines()[last.get(int(path.stem), 0) :]:
            n, role, jacobian, cpu = line.split(",")
            events.append(
                dict(
                    evaluation=int(n),
                    role=int(role),
                    jacobian=bool(int(jacobian)),
                    elapsed_s=None,
                    compute_cpu_s=float(cpu),
                    VmRSS_KiB=None,
                    VmHWM_KiB=None,
                )
            )
    events.sort(key=lambda row: (row["evaluation"], row["role"]))
    return events, fit


SOLIDS = {"ice": {"water": 1}, "hydrate": {"water": 6, "piperazine": 1}, "anhydrous": {"piperazine": 1}}
T_RANGE = (250.0, 395.0)
P_REF = 100_000.0


class SolidBoundary:
    """Native zero-solid-amount affinities at a fixed analytical PZ mass fraction."""

    def __init__(self, spec, point):
        self.model = spec.model
        template = next(iter(spec.problems.values()))
        self.reference = template.neutral_reference
        self.support = [
            "water",
            "piperazine",
            "hydronium-cation",
            "hydroxide-anion",
            "piperazinium",
            "piperazinediium",
        ]
        self.masses = {
            c["component_id"]: c["fixed"]["molar_mass"]["value"]["magnitude"]
            for c in point["parameters"]["components"]
        }
        self.reactions = []
        for rx in template.reactions:
            if rx.name in ("R1", "P1", "P2"):
                # Extrapolate the same unloaded A12 laws into the ice region.
                record = next(r for r in point["reactions"]["aqueous"] if r["name"] == rx.name)
                rx = copy.copy(rx)
                rx.correlation = eq.ReactionLogPolynomial(
                    **(record["correlation"] | {"temperature_min": T_RANGE[0], "temperature_max": T_RANGE[1]})
                )
                self.reactions.append(rx)
        self.laws = {s: (0.0, 0.0) for s in SOLIDS}

    def solve(self, w, T, *, free=False):
        feed = {"water": (1.0 - w) / self.masses["water"], "piperazine": w / self.masses["piperazine"]}
        solids = []
        for name, formula in SOLIDS.items():
            if any(feed[c] == 0 for c in formula):
                continue
            a, b = self.laws[name]
            law = eq.ReactionLogPolynomial(
                a, b, 0.0, 0.0, 313.15, *T_RANGE, "aqueous-mole-fraction-infinite-dilution-water-v1"
            )
            solids.append(
                eq.Solid(
                    name,
                    formula=formula,
                    correlation=law,
                    reference=eq.ReactionReference(
                        eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, P_REF
                    ),
                    molar_volume_m3_per_mol=1e-4,
                    amount=eq.Free() if free else eq.Pinned(0.0),
                )
            )
        p = eq.Problem(
            T=T,
            P=P_REF,
            feed=eq.Amounts(feed),
            phases=[eq.Phase("L", kind="liquid", support=self.support)],
            reactions=self.reactions,
            neutral_reference=self.reference,
            solids=solids,
            row_tolerance=1e-10,
        )
        result = eq.solve_equilibrium(self.model, p)
        if len(result.solid_affinity_decades) != len(solids):
            raise ValueError(f"w={w:g}, T={T:g}: {result.message}")
        indices = dict(zip((s.name for s in solids), result.solid_affinity_decades, strict=True))
        return result, indices

    def indices(self, w, T):
        result, indices = self.solve(w, T)
        if not result.success:
            raise ValueError(f"w={w:g}, T={T:g}: {result.message}")
        return indices

    def liquidus(self, w, branch=None):
        def affinity(T):
            values = self.indices(w, T)
            return max(values.values()) if branch is None else values[branch]

        return brentq(affinity, *T_RANGE, xtol=0.0001)


def fixed_shared_point(point):
    """Use the common Paper 1 species and pair values; retain every PZ-specific parameter."""
    donor = ROOT / "analyses/amines/results/move/mdea/reported/fit/A.json.gz"
    data = donor.read_bytes()
    if sha256(data).hexdigest() != "e955c252bc664459fbf03cf9e27050b1ef4f5b86be3bc7d792949e8fcbcf2bc0":
        raise ValueError("Paper 1 fixed/shared endpoint hash mismatch")
    common = json.loads(gzip.decompress(data))["endpoint"]
    result = copy.deepcopy(point)
    mapping, frozen = result["parameters"], common["parameters"]
    shared = {c["component_id"] for c in mapping["components"]} & {
        c["component_id"] for c in frozen["components"]
    }
    assert len(shared) == 6
    assert all(c in frozen["components"] for c in mapping["components"] if c["component_id"] in shared)
    assert all(mapping[k] == frozen[k] for k in ("model_families", "model_coefficients"))

    def pair_key(pair):
        return frozenset((pair["component_id_a"], pair["component_id_b"]))

    pairs = {pair_key(pair): pair for pair in frozen["pairs"] if pair_key(pair) <= shared}
    mapping["pairs"] = [
        pairs[pair_key(pair)] if pair_key(pair) <= shared else pair for pair in mapping["pairs"]
    ]
    reactions = {r["name"]: r for r in common["reactions"]["aqueous"] if r["name"] in ("R1", "R2", "R3")}
    result["reactions"]["aqueous"] = [reactions.get(r["name"], r) for r in result["reactions"]["aqueous"]]
    return result


def source_branch(w):
    # Fig. 5.3-3 E1 and E2, including the sampled near-eutectic points.
    return "ice" if w <= 0.0789 else "hydrate" if w <= 0.5952 else "anhydrous"


def sle(spec, point):
    from scipy.optimize import root

    if (
        sha256(DATA.read_bytes()).hexdigest()
        != "2a29cad04831fc81017f813211b834fa72bac8ff3a42cfb7bf896da021a4ea6d"
    ):
        raise ValueError("Hilliard I.1 table differs from the PDF-checked transcription")
    with DATA.open() as f:
        observations = list(csv.DictReader(f))
    assert len(observations) == 45 and all(r["pdf_sha256"] == SOURCE for r in observations)
    boundary = SolidBoundary(spec, point)
    targets = {s: [] for s in SOLIDS}
    for row in observations:
        w = float(row["w_PZ"])
        T = 273.15 + float(row["liquidus_C"])
        branch = source_branch(w)
        # With lnK=0 the native saturation index times ln(10) is ln Q.
        lnq = boundary.indices(w, T)[branch] * math.log(10)
        targets[branch].append((T, lnq))
    for name in ("hydrate", "anhydrous"):
        T, lnq = np.array(targets[name]).T
        a, b = np.linalg.lstsq(np.column_stack((np.ones_like(T), 1 / T)), lnq, rcond=None)[0]
        boundary.laws[name] = (float(a), float(b))
    # Constant fusion enthalpy (6.01 kJ/mol). Enforce SI=0 in reacting pure water at 273.15 K.
    b_ice = -6010.0 / 8.31446261815324
    lnq_ice = boundary.indices(0.0, 273.15)["ice"] * math.log(10)
    boundary.laws["ice"] = (lnq_ice - b_ice / 273.15, b_ice)
    ratio = boundary.masses["piperazine"] / (boundary.masses["piperazine"] + 6 * boundary.masses["water"])
    max_fit = minimize_scalar(
        lambda w: -boundary.liquidus(w, "hydrate"),
        method="bounded",
        bounds=(0.30, 0.53),
        options={"xatol": 1e-7},
    )
    eutectics = []
    for phases, start in ((("ice", "hydrate"), (0.07, 270.0)), (("hydrate", "anhydrous"), (0.62, 311.0))):

        def both(z):
            values = boundary.indices(*z)
            return [values[name] for name in phases]

        eut = root(both, start)
        w, T = map(float, eut.x)
        eutectics.append(
            dict(
                branches=list(phases),
                w_PZ=w,
                T_K=T,
                SI=boundary.indices(w, T),
                passed=max(abs(x) for x in both(eut.x)) < 1e-6,
            )
        )
    weights = {float(r["w_PZ"]) for r in observations} | set(np.linspace(0, 1, 51))
    weights.update([ratio, max_fit.x, *(e["w_PZ"] for e in eutectics)])
    curve = {}
    for w in sorted(weights):
        T = boundary.liquidus(w)
        si = boundary.indices(w, T)
        branch = max(si, key=si.get)
        curve[w] = dict(w_PZ=w, predicted_K=T, active=branch, SI_decades=si[branch])
    rows, stats = [], {}
    for row in observations:
        w = float(row["w_PZ"])
        source = source_branch(w)
        obs = float(row["liquidus_C"]) + 273.15
        current = curve[w]
        # Retain both the envelope and the source-assigned branch where the fitted crossing moved.
        assigned = current["predicted_K"] if source == current["active"] else boundary.liquidus(w, source)
        rows.append(
            dict(
                solution=row["solution"],
                **current,
                source_branch=source,
                observed_K=obs,
                delta_K=current["predicted_K"] - obs,
                assigned_branch_K=assigned,
                assigned_delta_K=assigned - obs,
            )
        )
    for name in SOLIDS:
        subset = [r for r in rows if r["source_branch"] == name]
        diff = np.array([r["delta_K"] for r in subset])
        stats[name] = dict(
            rows=len(diff),
            envelope_MAE_K=float(np.abs(diff).mean()),
            RMS_K=float(np.sqrt((diff**2).mean())),
            bias_K=float(diff.mean()),
            assigned_MAE_K=float(np.mean([abs(r["assigned_delta_K"]) for r in subset])),
        )
    free = []
    for w, name in ((0.04, "ice"), (0.30, "hydrate"), (0.75, "anhydrous")):
        T = boundary.liquidus(w) - 0.5
        result, si = boundary.solve(w, T, free=True)
        amounts = dict(zip(si, result.solid_amounts, strict=True))
        liquid = dict(zip(spec.parameters.component_ids, result.mole_fractions, strict=True))
        liquid_PZ = result.amounts[0] * sum(
            liquid[c] for c in ("piperazine", "piperazinium", "piperazinediium")
        )
        liquid_O = result.amounts[0] * sum(
            liquid[c] for c in ("water", "hydronium-cation", "hydroxide-anion")
        )
        dz = liquid_PZ + amounts["hydrate"] + amounts["anhydrous"] - w / boundary.masses["piperazine"]
        dw = liquid_O + 6 * amounts["hydrate"] + amounts["ice"] - (1 - w) / boundary.masses["water"]
        free.append(
            dict(
                w_PZ=w,
                T_K=T,
                expected=name,
                solid_amount_mol=amounts,
                PZ_balance_error_mol=dz,
                water_balance_error_mol=dw,
                SI_decades=si,
                message=result.message,
                passed=result.success
                and amounts[name] > 0
                and abs(si[name]) < 1e-6
                and max(abs(dz), abs(dw)) < 1e-6,
            )
        )
    rows += [dict(solution="grid", **r) for r in curve.values()]
    return rows, dict(
        lnK_a_b=boundary.laws,
        n_source=len(observations),
        curve_points=len(curve),
        source_branch_errors=stats,
        hydrate_max_w=float(max_fit.x),
        congruent_w=ratio,
        hydrate_max_K=-float(max_fit.fun),
        maximum_passed=round(float(max_fit.x), 4) == round(ratio, 4),
        pure_PZ_K=curve[1.0]["predicted_K"],
        source_hydrate_max_K=max(r["observed_K"] for r in rows if r.get("source_branch") == "hydrate"),
        eutectics=eutectics,
        free_solids=free,
    )


def study(folder):
    warnings.filterwarnings("ignore", category=DomainWarning)
    if verify() != WHEEL:
        raise ValueError("The Stage 0 reference wheel is 38fba6d4")
    with ZipFile(HERE / "a12_inputs.zip") as archive:
        archive.extractall(folder)
    route, spec, point = endpoint(folder)
    residuals = replay(route, spec)
    table(HERE / "a12_replay.csv", residuals)
    rows, search = timing(folder, route, spec, "historical-search")
    original, a12_timing = timing(folder, route, spec, "A12")
    table(HERE / "stability_timing.csv", rows + original)
    a12_timing["descents"] = sum(r["classification"] == "descent" for r in original)
    search["a12_comparison"] = a12_timing
    search.update(
        descents=sum(r["classification"] == "descent" for r in rows),
        full_available=sum(bool(r["full_available"]) for r in rows),
        supplied_path_seconds=sum(r["supplied_path_s"] for r in rows),
        summed_state_seconds=sum(r["elapsed_s"] for r in rows),
    )
    events, fit = memory(folder)
    table(HERE / "memory_profile.csv", events)
    fixed = fixed_shared_point(point)
    curve, solids = sle(route.bind(fixed), fixed)
    table(HERE / "sle_results.csv", curve)
    dielectric = {
        c["component_id"]: {
            q["family"]: q["value"] for q in c["coefficients"] if q["family"].startswith("dielectric")
        }
        for c in point["parameters"]["components"]
        if c["component_id"] in ("piperazine", "protonated-piperazine-carbamate")
    }
    summary = dict(
        wheel=WHEEL,
        verdict="No-Go for full Stage 0 qualification"
        if not search["full_grid_run"]
        else "Inspect search and fit evidence before promotion",
        a12_replay={"passed": sum(r["passed"] for r in residuals), "rows": len(residuals)},
        stability=search,
        penalty=fit,
        solids=solids,
        dielectric=dielectric,
    )
    summary["gates"] = {
        "1_search": "full historical grid completed"
        if search["full_grid_run"]
        else "full grid above 600 s projection guard",
        "2_penalty": (
            "bounded fit completed, full penalty RSS unverified"
            if fit["iterations"] >= 10 and fit["trial_failures"] == 0
            else "inspect bounded fit diagnostics"
        ),
        "3_solids": "passed"
        if (solids["maximum_passed"] and all(r["passed"] for r in solids["free_solids"]))
        else "missed",
        "4_dielectric": "transferred neutral MEA coefficients; independent PZ measurement coverage remains open",
    }
    save(HERE / "summary.json", summary)


def main():
    # A new process group owns only this run and its descendants. Bound the entire study even inside native calls.
    if os.environ.get("AGENT_HEAVY_CORES", "3") != "3":
        raise ValueError("Run with AGENT_HEAVY_CORES=3")
    if len(sys.argv) > 1:
        os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:3])
        folder = Path(sys.argv[2])
        if sys.argv[1] == "--fit":
            fit_worker(folder)
        else:
            study(folder)
        return
    with tempfile.TemporaryDirectory(prefix="pz454-") as temporary:
        worker = subprocess.Popen([sys.executable, __file__, "--study", temporary], start_new_session=True)
        try:
            code = worker.wait(timeout=540)
            if code:
                raise SystemExit(code)
        finally:
            with suppress(ProcessLookupError):
                os.killpg(worker.pid, signal.SIGKILL)
            worker.wait()


if __name__ == "__main__":
    main()

"""Compressed-liquid stability searches on the #337 grid and projected Stage 0 bank."""

import math
import multiprocessing as mp
from collections import defaultdict
from resource import RUSAGE_SELF, getrusage
from time import monotonic

import numpy as np
from epcsaft import equilibrium as eq, regression as reg
from scipy.spatial import cKDTree

from analyses.amines import phase
from MEA.solvent_specification import stability_payload
from .pz import PZ, VAPOR, load


def identity(w):
    return w["kind"], tuple(w["support"]), tuple(w["composition"]), w["packing"]


def banks(route):
    archive = load(route.path.parent / "search-bank.json")
    original = archive["trials"] + archive["supplied_trials"]
    groups = defaultdict(list)
    for w in original:
        groups[(w["kind"], tuple(w["support"]))].append(w)
    # Within each kind and support, take the first actual witness covering a
    # neighbourhood. Select on the historical bank, then project BOTH tiers.
    selected = []
    for group in groups.values():
        features = [w["composition"] + [math.log(w["packing"])] for w in group]
        tree = cKDTree(features)
        covered = set()
        for i, w in enumerate(group):
            if i not in covered:
                selected.append(w)
                covered.update(tree.query_ball_point(features[i], 1e-3, p=np.inf))
    vapor = sorted(
        route.config["species"].index(k) for k in route.config["vapor_species"]
    )

    def project(w):
        if w["kind"] != "Vapor" or route.use_historical_vapor:
            return w
        x = w["composition"]
        total = math.fsum(x[i] for i in vapor)
        return dict(
            w,
            support=vapor,
            composition=[v / total if i in vapor else 0.0 for i, v in enumerate(x)],
        )

    unpruned = [project(w) for w in original]
    unique = list({identity(w): w for w in unpruned}.values())
    return [project(w) for w in selected], unique, unpruned


def stability_item(route, spec, state, scale):
    item = phase.stability_row(route, spec, state, scale)
    ids = spec.parameters.component_ids
    removed = set(eq.compile_problem(spec.model, item.problem).removed_species)
    support = sorted(set(range(len(ids))) - removed)
    neutral = [
        i for i in support if ids[i] in (*VAPOR, "protonated-piperazine-carbamate")
    ]
    vapor = [i for i in neutral if ids[i] in route.config["vapor_species"]]
    trials = []
    for kind, active in (("Liquid", support), ("Liquid", neutral), ("Vapor", vapor)):
        trial = type(item.problem.phases[0])()
        trial.name, trial.kind = "search", getattr(type(trial.kind), kind)
        trial.support, trial.support_declared = active, True
        trials.append(trial)
    witness = state.get("admitted_witness")
    if witness is not None and set(witness["support"]) <= set(support):
        trial = type(item.problem.phases[0])()
        trial.name = "admitted liquid descent"
        trial.kind = getattr(type(trial.kind), witness["kind"])
        trial.support, trial.support_declared = witness["support"], True
        trial.composition_guess, trial.packing_guess = (
            witness["composition"],
            witness["packing"],
        )
        trials.append(trial)
    item.stability_options.trials = trials
    return item, set(support)


class PreparedBank(phase.SuppliedTrials):
    def __init__(self, spec, witnesses):
        super().__init__(spec, witnesses)
        self.cache = {}

    def minimum(self, item, parent, solved, support):
        mask = frozenset(support)
        if mask not in self.by_support:
            self.by_support[mask] = self.applicable(item, self.witnesses, support)
        phases, repeats, identities = self.by_support[mask]
        if not phases:
            return dict(
                minimum=None,
                liquid=None,
                vapor=None,
                evaluated=0,
                applicable=0,
                total=len(self.witnesses),
            )
        # Work is sorted by temperature. Keep entries for each support at the
        # current temperature, releasing old native workspaces as T advances.
        key = (parent.temperature.value, identities)
        if key not in self.cache:
            self.cache = {k: v for k, v in self.cache.items() if k[0] == key[0]}
            self.cache[key] = eq.prepare_supplied_trials(
                self.spec.model, key[0], phases
            )
        options = eq.StabilityOptions()
        options.prepared_trials = self.cache[key]
        report = eq.stability_test(
            eq.compile_problem(self.spec.model, parent), solved, options
        )
        values = []
        for trial in report.trials:
            quantities = trial.quantities
            values.append(
                (quantities["tpd_over_rt"], quantities.get("density_side"))
                if trial.evidence == "evaluated"
                else None
            )
        minima = {
            s: min((t[0] for t in values if t and t[1] == s), default=None)
            for s in (1, 2)
        }
        liquid_index = min(
            (i for i, t in enumerate(values) if t and t[1] == 2 and t[0] < 0),
            key=lambda i: values[i][0],
            default=None,
        )
        liquid_witness = None
        if liquid_index is not None and len(values) == len(phases):
            kind, support, composition, packing = identities[liquid_index]
            liquid_witness = dict(
                kind=kind, support=list(support), composition=list(composition),
                packing=packing, tpd=minima[2],
            )
        return dict(
            minimum=min((t[0] for t in values if t), default=None),
            liquid=minima[2],
            vapor=minima[1],
            evaluated=sum(values[i] is not None for i, _ in repeats)
            if len(values) == len(phases)
            else 0,
            applicable=len(repeats),
            total=len(self.witnesses),
            liquid_witness=liquid_witness,
        )


def init_worker(route, point, witnesses):
    global worker_route, spec, bank
    worker_route, spec = route, route.bind(point)
    bank = [PreparedBank(spec, w) for w in witnesses]


def evaluate(task):
    if getrusage(RUSAGE_SELF).ru_maxrss >= 1024**2:
        raise MemoryError("PZ stability worker exceeded 1 GiB RSS")
    state, audit = task
    row = dict(key=state["key"], state=state)
    try:
        item, support = stability_item(worker_route, spec, state, 1.0)
        pred = reg.predict(spec.model, item)
        row["optimized"] = stability_payload(pred)
        if pred.stability is None or pred.solved is None:
            return row | dict(classification="unavailable")
        solved = pred.solved
        parent = item.problem
        parent.pressure = type(parent.pressure).fixed(solved.pressure)
        row.update(
            pressure_Pa=solved.pressure,
            T_K=parent.temperature.value,
            feed=list(parent.feed.values),
            parent_max_residual=max(map(abs, solved.residuals), default=None),
            parent_density_mol_m3=solved.molar_densities[0],
        )
        native = [
            dict(
                tpd=t.quantities.get("tpd_over_rt"),
                side=t.quantities.get("density_side"),
                kind=t.phase.kind.name,
            )
            for t in pred.stability.report.trials
            if t.resolved_descent
        ]
        liquid_trials = [
            t
            for t in pred.stability.report.trials
            if t.resolved_descent
            and t.quantities.get("density_side") == 2
            and t.split_coordinates
        ]
        if liquid_trials:
            deep = min(liquid_trials, key=lambda t: t.quantities["tpd_over_rt"])
            row["deepest_liquid_witness"] = dict(
                kind=deep.phase.kind.name,
                support=list(deep.phase.support),
                composition=list(deep.composition),
                packing=math.exp(deep.split_coordinates[-1]),
                tpd=deep.quantities["tpd_over_rt"],
            )
        near = any(
            0 < t.quantities.get("tpd_over_rt", math.inf) < 0.01
            and (
                t.quantities.get("density_side") == 1
                or any(
                    abs(x - y) > phase.COINCIDENCE
                    for x, y in zip(t.composition, solved.mole_fractions, strict=True)
                )
            )
            for t in pred.stability.report.trials
        )
        coarse = bank[0].minimum(item, parent, solved, support)
        row.update(optimized_descents=native, coarse=coarse)
        fallback = (
            coarse["minimum"] is None
            or coarse["minimum"] < 0.01
            or native
            or near
            or not pred.stability.available
            or coarse["evaluated"] < coarse["applicable"]
        )
        final = bank[1].minimum(item, parent, solved, support) if fallback else coarse
        row.update(supplied=final, fallback=bool(fallback))
        liquid = [t["tpd"] for t in native if t["side"] == 2 and t["tpd"] is not None]
        if final["liquid"] is not None and final["liquid"] < 0:
            liquid.append(final["liquid"])
        row["liquid_descent"] = min(liquid, default=None)
        if final.get("liquid_witness") and final["liquid"] == row["liquid_descent"]:
            row["deepest_liquid_witness"] = final["liquid_witness"]
        descent = bool(
            native or (final["minimum"] is not None and final["minimum"] < 0)
        )
        complete = (
            pred.stability.available
            and solved.requested_tolerance_met
            and final["evaluated"] == final["applicable"]
        )
        row["classification"] = (
            "descent" if descent else ("passed" if complete else "unavailable")
        )
        if audit:
            full = bank[2].minimum(item, parent, solved, support)
            row["unpruned"] = full
            row["supplied_minimum_difference"] = (
                final["minimum"] - full["minimum"]
                if None not in (final["minimum"], full["minimum"])
                else None
            )
            minima = [
                q
                for q in (pred.stability.raw_minimum, final["minimum"])
                if q is not None
            ]
            unpruned = [
                q
                for q in (pred.stability.raw_minimum, full["minimum"])
                if q is not None
            ]
            row["minimum"] = min(minima, default=None)
            row["unpruned_minimum"] = min(unpruned, default=None)
            complete = (
                full["evaluated"] == full["applicable"]
                and final["evaluated"] == final["applicable"]
            )
            row["descent_parity"] = complete and descent == bool(
                native or (full["minimum"] is not None and full["minimum"] < 0)
            )
            row["minimum_parity"] = (
                complete
                and bool(minima and unpruned)
                and abs(row["minimum"] - row["unpruned_minimum"]) <= 1e-10
            )
        return row
    except (ValueError, RuntimeError, TypeError) as exc:
        return row | dict(classification="unavailable", error=str(exc))


def enumerate_states(route, point, spec):
    states = phase.states(route, spec)
    aliases = phase.same_calculations(route, point, states)
    states = [s for s in states if s["key"] not in aliases]
    for s in states:
        if "problem" in s:
            s["T"] = spec.problems[s["problem"]].T
    return sorted(states, key=lambda s: s["T"]), aliases


def audit_states(states):
    grid = [s for s in states if "stock" in s]
    data = [s for s in states if "problem" in s]
    # Equal coverage across stock, temperature, loading and compression axes.
    out = []
    for c in (1.05, 3.0):
        group = sorted(
            [s for s in grid if s["c"] == c],
            key=lambda s: (s["T"], s["stock"][PZ] / s["stock"]["water"], s["a"]),
        )
        out.extend(group[i] for i in np.linspace(0, len(group) - 1, 12, dtype=int))
    out.extend(data[i] for i in np.linspace(0, len(data) - 1, 8, dtype=int))
    return sorted(out, key=lambda s: s["T"])


def search(route, point, *, audit=False):
    tick = monotonic()
    spec = route.bind(point)
    states, aliases = enumerate_states(route, point, spec)
    if audit:
        states = audit_states(states)
    witnesses = banks(route)
    rows = []
    error = None
    with mp.get_context("fork").Pool(3, init_worker, (route, point, witnesses)) as pool:
        stream = pool.imap_unordered(
            evaluate, ((s, audit) for s in states), chunksize=1
        )
        try:
            for row in stream:
                rows.append(row)
                if not audit and len(rows) % 500 == 0:
                    print(
                        f"{len(rows)}/{len(states)} states in {monotonic() - tick:.1f} s",
                        flush=True,
                    )
        except MemoryError as refusal:
            error = str(refusal)
    finished = {row["key"] for row in rows}
    missing = [s["key"] for s in states if s["key"] not in finished]
    rows.sort(key=lambda r: r["key"])
    return dict(
        elapsed_s=monotonic() - tick,
        bank_sizes=list(map(len, witnesses)),
        aliases=aliases,
        expected=len(states),
        unsearched=missing,
        error=error,
        rows=rows,
    )

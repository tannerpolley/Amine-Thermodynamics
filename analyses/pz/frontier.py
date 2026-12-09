"""Reinspect the non-passing states and test reduced-attraction directions."""

from copy import deepcopy
from math import exp

from epcsaft import regression as reg
from MEA.solvent_specification import jsonable

from . import phase_pz
from .pz import HPZCOO, RESULTS, calibration_replay, load, route_context, save
from .run import (
    TRACE_MOLE_FRACTION,
    TRACE_TPD_MATCH,
    interpolate,
    screened,
    witness_cut,
)


def trace_repair(route, directory, result):
    """Prove trace-face equivalence at admission and at the refused iterate."""
    job = load(directory / "job.json.gz")
    point = job["point"]
    report = result["report"]
    if len(report["optimizer"]) != len(point["coordinates"]):
        return None
    trial = deepcopy(point)
    for q, v in zip(trial["coordinates"], report["optimizer"], strict=True):
        q["origin"] += q["scale"] * v
    checkpoint = interpolate(trial, point, 0.0)
    admitted, refused = route.bind(point), route.bind(checkpoint)
    n_data = len(admitted.inputs["observations"]["fitted"])
    failed = {f["observation"] - n_data for f in report["failures"]}
    active = job["active"]
    if not failed or any(i < 0 or i >= len(active) for i in failed):
        return None

    def measure(spec, state, omitted=None):
        item = witness_cut(route, spec, state, job["scale"], omitted)
        return reg.predict(spec.model, item).stability

    checks = []
    for index in sorted(failed):
        state = active[index]
        original = [measure(spec, state) for spec in (admitted, refused)]
        x = state["admitted_witness"]["composition"]
        support = state["admitted_witness"]["support"]
        for omitted in sorted(
            (j for j in support if x[j] < TRACE_MOLE_FRACTION), key=x.__getitem__
        ):
            face = [measure(spec, state, omitted) for spec in (admitted, refused)]
            matched = (
                original[0].available
                and not original[1].available
                and all(
                    a.raw_minimum is not None
                    and b.available
                    and abs(a.raw_minimum - b.raw_minimum) <= TRACE_TPD_MATCH
                    for a, b in zip(original, face, strict=True)
                )
            )
            checks.append(
                dict(
                    key=state["key"],
                    omitted=admitted.parameters.component_ids[omitted],
                    omitted_x=x[omitted],
                    matched=matched,
                    original=[
                        dict(tpd=v.raw_minimum, available=v.available, cause=v.cause)
                        for v in original
                    ],
                    unresolved=[
                        dict(
                            evidence=t.evidence,
                            diagnostic_cause=t.diagnostic_cause,
                            quantities=dict(t.quantities),
                        )
                        for t in original[1].report.trials
                        if t.evidence == "indeterminate"
                    ],
                    face=[
                        dict(tpd=v.raw_minimum, available=v.available, cause=v.cause)
                        for v in face
                    ],
                )
            )
            if matched:
                active[index]["verified_omit_trace"] = omitted
                break
    save(
        directory / "trace-repair.json.gz",
        jsonable(
            dict(
                checkpoint=checkpoint,
                checks=checks,
            )
        ),
    )
    if all("verified_omit_trace" in active[i] for i in failed):
        return active
    return None


def parent_detail(route, spec, row):
    state = row["state"]
    item, _ = phase_pz.stability_item(route, spec, state, 1.0)
    pred = reg.predict(spec.model, item)
    evidence = dict(
        key=state["key"],
        status=pred.status.name,
        cause=None if pred.stability is None else pred.stability.cause,
    )
    if pred.solved is None or pred.stability is None:
        return evidence
    solved = pred.solved
    evidence.update(
        T_K=row["T_K"],
        pressure_Pa=solved.pressure,
        feed=row["feed"],
        species=list(spec.parameters.component_ids),
        parent_density_mol_m3=solved.molar_densities[0],
        parent_packing=solved.packing_fractions[0],
        parent_composition=list(solved.mole_fractions),
        parent_residual=max(map(abs, solved.residuals)),
        trials=[
            dict(
                kind=t.phase.kind.name,
                support=list(t.phase.support),
                seed=t.seed,
                composition=list(t.composition),
                message=t.message,
                resolved_descent=t.resolved_descent,
                packing=exp(t.split_coordinates[-1]) if t.split_coordinates else None,
                quantities=dict(t.quantities),
                split_checks=[dict(s) for s in t.split_checks],
                stationary_residual=max(map(abs, t.raw_residuals), default=None),
            )
            for t in pred.stability.report.trials
            if t.resolved_descent
            or t.evidence not in ("no_resolved_descent", "coincident")
        ],
    )
    if "problem" in state and item.pressure_reference is None:
        # The census keeps the NMR cell pressure. This parallel calculation
        # quantifies the vapor driving force at the same liquid composition.
        bubble_state = dict(state, c=1.0, compressed=True)
        bubble, _ = phase_pz.stability_item(route, spec, bubble_state, 1.0)
        pressure = reg.predict(spec.model, bubble).pressure_reference
        evidence["parent_bubble_pressure_Pa"] = (
            None if pressure is None else pressure.value
        )
        vapor = [
            t
            for t in pred.stability.report.trials
            if t.resolved_descent
            and t.split_coordinates
            and t.quantities.get("density_side") == 1
        ]
        if vapor:
            deepest = min(vapor, key=lambda t: t.quantities["tpd_over_rt"])
            ids = spec.parameters.component_ids
            support = sorted(ids.index(s) for s in route.config["vapor_species"])
            x = [v if i in support else 0.0 for i, v in enumerate(deepest.composition)]
            total = sum(x)
            witness = dict(
                kind="Vapor",
                support=support,
                composition=[v / total for v in x],
                packing=exp(deepest.split_coordinates[-1]),
            )
            # Evaluate the projected vapor directly at the solved liquid
            # parent. This excludes trace HPZCOO from every vapor calculation.
            bank = phase_pz.PreparedBank(spec, [witness])
            item.problem.pressure = type(item.problem.pressure).fixed(solved.pressure)
            evidence["liquid_only_vapor_witness"] = dict(
                removed_mole_fraction=1.0 - total,
                **bank.minimum(item, item.problem, solved, set(range(len(ids)))),
            )
    return evidence


def reduced_attraction(point, factor, steps):
    target = deepcopy(point)
    for coordinate in target["coordinates"]:
        coordinate["origin"] += factor * steps.get(coordinate["name"], 0.0)
        if (
            not coordinate["bounds"][0]
            <= coordinate["origin"]
            <= coordinate["bounds"][1]
        ):
            raise ValueError(
                f"Reduced-attraction probe exceeds {coordinate['name']} bounds"
            )
    return interpolate(target, point, 0.0)


def diagnose(arm, label, *, anchor=False):
    folder = RESULTS / arm
    source = folder / label / "fit.json.gz"
    record = load(source)
    screen = load(folder / f"search-{label}.json.gz")
    point = record["endpoint"]
    challenges = [r for r in screen["rows"] if r["classification"] != "passed"]
    with route_context() as route:
        spec = route.bind(point)
        receipts = [
            parent_detail(route, spec, row) for row in challenges if "feed" in row
        ]
        save(
            folder / f"diagnose-{label}.json.gz",
            jsonable(
                dict(
                    endpoint_fingerprint=screen["endpoint_fingerprint"],
                    rows=receipts,
                    exceptions_without_parent=[
                        r for r in challenges if "feed" not in r
                    ],
                )
            ),
        )
        if not anchor:
            return
        # Reuse the direction that cleared the previous rich-stock liquid
        # witnesses. Keep the fixed-pressure NMR exceptions in the same test.
        archived = load(folder / "search-3.json.gz") if arm == "reported" else screen
        states = {
            r["key"]: r["state"]
            for r in archived["rows"] + challenges
            if r["classification"] != "passed"
        }
        witnesses = phase_pz.banks(route)
        history = load(RESULTS / "diagnosis/round-2-sized-anchor-pilots.json.gz")
        steps = next(
            r["updates"] for r in history if r["group"] == "liquid" and r["factor"] == 1
        )
        if set(steps) != {f"{HPZCOO}/sigma", f"{HPZCOO}/u"}:
            raise ValueError("The historical reduced-attraction probe changed families")
        pilots = []
        plans = [(f, 0.0) for f in (0.0, 0.5, 1.0, 1.5, 2.0)]
        # The archived exact Jacobian gave d(TPD/RT)/d(P4) of -0.585
        # and -0.309 for the two vapor descents at 333.15 K.
        plans += [(f, offset) for f in (1.0, 1.5, 2.0) for offset in (-0.25, -0.5)]
        for factor, p4 in plans:
            candidate = reduced_attraction(
                point,
                1.0,
                {
                    **{k: factor * v for k, v in steps.items()},
                    "P4": p4,
                },
            )
            phase_pz.init_worker(route, candidate, witnesses)
            rows = [phase_pz.evaluate((state, False)) for state in states.values()]
            cost = calibration_replay(route.bind(candidate))["cost"]
            pilots.append(
                dict(factor=factor, P4_delta=p4, point=candidate, rows=rows, cost=cost)
            )
            print(
                "anchor",
                factor,
                "P4",
                p4,
                "cost",
                cost,
                "liquid",
                sum(r.get("liquid_descent") is not None for r in rows),
                "remaining",
                sum(r["classification"] != "passed" for r in rows),
                flush=True,
            )
        save(folder / f"anchor-probes-{label}.json.gz", dict(pilots=pilots))
        # A full grid tells whether clearing the identified dense-liquid
        # witnesses exposes a new one. Keep any remaining vapor descents.
        choices = [
            p
            for p in pilots
            if p["cost"] is not None
            and p["factor"]
            and all(
                r["classification"] != "unavailable" and r.get("liquid_descent") is None
                for r in p["rows"]
            )
        ]
        if choices:
            best = min(
                choices,
                key=lambda p: (
                    sum(r["classification"] == "descent" for r in p["rows"]),
                    p["cost"],
                ),
            )
            anchor_label = f"anchor-{label}"
            point_record = dict(
                endpoint=best["point"], report=dict(data_cost=best["cost"])
            )
            save(folder / anchor_label / "fit.json.gz", point_record)
            screened(route, point_record, folder / f"search-{anchor_label}.json.gz")

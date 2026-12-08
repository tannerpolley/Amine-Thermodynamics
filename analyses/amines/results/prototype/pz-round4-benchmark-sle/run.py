"""Reproduce the Round 4 pressure benchmark and PZ solid-liquid assessment."""

import argparse
import csv
import gzip
import json
import math
import warnings
from collections import Counter, defaultdict
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import epcsaft
import numpy as np
from scipy.optimize import brentq, minimize_scalar

from analyses.amines.fit import fingerprint
from analyses.amines.wheel import engine_commit, verify
from analyses.pz.evidence import stability_metrics

benchmark = import_module(
    "analyses.amines.results.prototype.pz-heldout-benchmark.evaluate"
)
fosbol = benchmark.FOSBOL
stage0 = benchmark.STAGE0
ROOT = benchmark.ROOT
HERE = Path(__file__).resolve().parent
PZ_RESULTS = ROOT / "analyses/pz/results"
ROUND4 = PZ_RESULTS / "reported/extension-4/fit.json.gz"
ANCHOR = PZ_RESULTS / "wave2-candidate.json"
CENSUS = PZ_RESULTS / "reported/search-extension-4.json.gz"
SE = PZ_RESULTS / "stage1-conditional-se.csv"
COMPARISON = PZ_RESULTS / "stage1-comparison.json"
RECEIPTS = benchmark.HERE / "source_receipts.json"
A12_SOLIDS = fosbol.HERE / "summary.json"
FOSBOL_DATA = fosbol.HERE / "fosbol_2011_sle.csv"
AMP_FIT = ROOT / "analyses/amines/results/move/amp/reported/fit/A.json.gz"
MODELS = ("a12-liquid-only", "round4", "anchor")
KAMPS = "Kamps 2003"
A12_VLE = benchmark.HERE / "vle_a12-liquid-only.csv"
A12_UNLOADED = fosbol.HERE / "results.csv"
A12_FREEMAN = benchmark.HERE / "freeman_sle_results.csv"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows_at(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_gzip(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def build_vle(output, cases, sources):
    scores = {}
    for label, (spec, point) in cases.items():
        template = benchmark.template_for(spec, False)
        masses = fosbol.from_spec(spec, point).masses
        rows = benchmark.vle_results(label, spec, template, masses, point, sources)
        source_keys = {(r["dataset"], r["source_row"]) for r in rows}
        assert len(source_keys) == 452 and len(rows) == 611
        exclusions = [(r["dataset"], r["source_row"]) for r in rows if r["excluded"]]
        assert exclusions == [(KAMPS, 8)], exclusions
        groups = benchmark.summarize_vle(rows, sources)
        log_errors = defaultdict(list)
        for row in rows:
            if row["status"] == "scored":
                error = math.log10(row["predicted_Pa"] / row["observed_Pa"])
                row["error_log10"] = error
                log_errors[row["dataset"], row["quantity"]].append(error)
        for campaign, quantities in groups.items():
            for quantity, stats in quantities.items():
                errors = log_errors[campaign, quantity]
                stats["rmse_log10"] = math.sqrt(
                    math.fsum(e * e for e in errors) / len(errors)
                )
        stage0.table(output / f"vle_{label}.csv", rows)
        scores[label] = dict(
            source_rows=len(source_keys),
            pressure_entries=len(rows),
            status_counts=dict(Counter(row["status"] for row in rows)),
            max_scored_equilibrium_residual=max(
                row["solver_max_residual"] for row in rows if row["status"] == "scored"
            ),
            campaigns=groups,
        )
        print(label, "pressure", scores[label]["status_counts"], flush=True)
    return scores


def solid_fit(pz, observations, output, ice_law):
    comparison = fosbol.fit_solids(pz, observations)
    pz.laws[fosbol.ICE] = ice_law
    stage0.table(output / "solid_fit_cross_validation.csv", comparison)
    laws = {}
    for solid, formula in fosbol.FORMULAS.items():
        a, b, _ = pz.laws[solid]
        subset = [r for r in comparison if r["solid"] == solid and r["parameters"] == 2]
        errors = None
        if subset:
            temps = np.array([r["observed_K"] for r in subset])
            design = np.column_stack((np.ones_like(temps), 1.0 / temps))
            q = np.array([pz.lnq(r["observed_K"], r["w_PZ"])[solid] for r in subset])
            residual = q - design @ [a, b]
            variance = (residual @ residual) / (len(temps) - 2)
            _, singular, vectors = np.linalg.svd(design, full_matrices=False)
            errors = np.sqrt(
                variance * np.sum((vectors.T / singular) ** 2, axis=1)
            ).tolist()
        laws[solid] = dict(
            formula=formula,
            fit_rows=len(subset),
            conditional_standard_error=None
            if errors is None
            else dict(zip(("a", "b_K"), errors, strict=True)),
        )
    return laws


def sle_scores(rows):
    out = {}
    for source in sorted({r["source"] for r in rows}):
        series = [r for r in rows if r["source"] == source]
        out[source] = {}
        for solid in sorted({r["solid"] for r in series} | {"all"}):
            group = [r for r in series if solid == "all" or r["solid"] == solid]
            stats = dict(
                phase_matches=sum(r["phase_at_onset"] == r["solid"] for r in group),
                rows=len(group),
            )
            for label, field in (
                ("assigned", "assigned_delta_K"),
                ("liquidus", "delta_K"),
            ):
                values = [{"status": "scored", field: float(r[field])} for r in group]
                stats[label] = benchmark.metrics(values, field, "K")
            out[source][solid] = stats
    return out


def unloaded(pz, observations, hilliard, output, a12):
    # Only the frozen AMP binary is needed for Table 2.
    amp_point = read_gzip(AMP_FIT)["endpoint"]
    amp_route = fosbol.fit.route_for(fosbol.amp.FIT_SETS["reported"])
    amp_liquid = fosbol.from_spec(amp_route.bind(amp_point), amp_point)
    amp_liquid.laws[fosbol.ICE] = pz.laws[fosbol.ICE]
    results, _ = fosbol.compare(
        pz, amp_liquid, {}, [r for r in observations if r["table"] != "3"]
    )
    sources = Counter(r["source"] for r in results)
    assert sources == {"Fosbol T1": 48, "Fosbol T2": 14, "Hilliard I.1": len(hilliard)}
    stage0.table(output / "unloaded_sle.csv", results)
    baseline = [r for r in rows_at(A12_UNLOADED) if r["source"] in sources]
    assert [(r["source"], r["locator"]) for r in baseline] == [
        (r["source"], r["locator"]) for r in results
    ]
    peak = minimize_scalar(
        lambda w: -fosbol.temperature(pz, w, solid=fosbol.HEX),
        bounds=(0.35, 0.51),
        method="bounded",
    )
    assert peak.success
    w_stoich = pz.masses[fosbol.PZ] / (
        pz.masses[fosbol.PZ] + 6 * pz.masses[fosbol.WATER]
    )
    assert abs(peak.x - w_stoich) < 1e-5, peak
    crossings = [
        fosbol.invariant(pz, fosbol.ICE, fosbol.HEX, (0.02, 0.08)),
        fosbol.invariant(pz, fosbol.HEX, fosbol.HEMI, (0.57, 0.65)),
        fosbol.invariant(pz, fosbol.HEMI, fosbol.ANH, (0.64, 0.80)),
    ]
    for crossing in crossings:
        assert all(
            abs(value) < 1e-6
            if solid in (crossing["left"], crossing["right"])
            else value < 0
            for solid, value in crossing["affinities_ln"].items()
        ), crossing
    w_20 = brentq(lambda w: pz.affinity(293.15, w)[fosbol.HEX], 0.08, 0.22)
    at_20 = dict(w_PZ=w_20, mol_kg_water=w_20 / ((1 - w_20) * pz.masses[fosbol.PZ]))
    checks = fosbol.free_checks(pz)
    maximum = max(
        abs(error) for r in checks for error in r["balance_error_mol"].values()
    )
    print("Unloaded SLE", dict(sources), "free solid closure", maximum, flush=True)
    return dict(
        scores={"round4": sle_scores(results), "a12": sle_scores(baseline)},
        phase_invariants={
            "round4": dict(
                at_20C=at_20,
                crossings=dict(zip(("E1", "E2", "P1"), crossings, strict=True)),
                hexahydrate_peak=dict(
                    w_PZ=float(peak.x),
                    T_K=float(-peak.fun),
                    stoichiometric_w_PZ=w_stoich,
                ),
            ),
            "a12": dict(
                at_20C=dict(
                    w_PZ=a12["freeman"]["w_PZ_at_20C"],
                    mol_kg_water=a12["freeman"]["molality_at_20C"],
                ),
                crossings=dict(zip(("E1", "E2", "P1"), a12["invariants"], strict=True)),
                hexahydrate_peak=a12["hexahydrate_peak"],
            ),
            "published": {
                "at_20C": dict(w_PZ=0.14, mol_kg_water=1.9, source="Freeman §3.1"),
                "E1": dict(w_PZ=0.042, T_K=272.15, source="Fosbøl §3.1"),
                "hexahydrate_peak": dict(
                    w_PZ=0.4356,
                    T_K=318.75,
                    source="Fosbøl Table 1, highest measured hexahydrate point",
                ),
                "E2": dict(
                    w_PZ_fosbol_approx=0.61,
                    T_K_earlier_approx=306.15,
                    w_PZ_freeman_approx=0.60,
                    mol_kg_water_freeman_approx=19,
                    source="Fosbøl §3.1 and Fig. 1; Freeman §3.1",
                ),
                "P1": dict(
                    w_PZ_fosbol_approx=0.71,
                    T_K_earlier_approx=331.15,
                    source="Fosbøl §3.1 and Fig. 1",
                ),
            },
        },
        free_solids=checks,
        max_abs_balance_error_mol_per_kg_initial_mixture=maximum,
    )


def loaded(output, liquids, receipt):
    scores = {}
    for model, liquid in liquids.items():
        points, curves = benchmark.sle_results(liquid, receipt)
        assert len(points) == 20 and len(curves) == 240
        stage0.table(output / f"freeman_points_{model}.csv", points)
        stage0.table(output / f"freeman_curves_{model}.csv", curves)
        rich = sum(r["status"] == "rich_monohydrate_law_undeclared" for r in points)
        assert rich == 4
        by_m = {}
        for m in (8, 10):
            lean = [
                r
                for r in points
                if r["branch"] == "lean_hexahydrate"
                and int(r["mPZ_mol_per_kg_water"]) == m
            ]
            assert len(lean) == 8
            last = max(lean, key=lambda r: float(r["alpha_mol_CO2_per_mol_alkalinity"]))
            by_m[m] = dict(
                **benchmark.metrics(lean, "error_K", "K"),
                last_lean_loading=float(last["alpha_mol_CO2_per_mol_alkalinity"]),
                last_lean_error_K=last["error_K"],
            )
        scores[model] = dict(
            law_source="refitted Round 4" if model == "round4" else "frozen Fosbøl A12",
            lean=by_m,
            rich_limits=rich,
            curve_status_counts=dict(Counter(r["status"] for r in curves)),
            curve_equivalent_roots=sum("equivalent_root" in r for r in curves),
        )
        print(
            model, "loaded SLE", by_m, scores[model]["curve_status_counts"], flush=True
        )
    return scores


def run(output):
    wheel = verify()
    assert wheel == stage0.WHEEL
    output.mkdir(parents=True, exist_ok=True)
    sources = stage0.read(RECEIPTS)["datasets"]
    a12_laws = stage0.read(A12_SOLIDS)
    record = read_gzip(ROUND4)
    anchor_record = stage0.read(ANCHOR)
    assert record["wheel"] == anchor_record["wheel"] == wheel
    endpoint = record["endpoint"]
    screen = read_gzip(CENSUS)
    assert fingerprint(endpoint) == screen["endpoint_fingerprint"]
    tpd = stability_metrics(screen)
    assert (
        tpd["counts"] == {"passed": 3888, "descent": 5} and tpd["liquid_descents"] == 3
    )
    comparison = next(
        r for r in stage0.read(COMPARISON)["rows"] if r.get("census") == "extension-4"
    )
    assert comparison["endpoint_fingerprint"] == screen["endpoint_fingerprint"]
    uncertainties = {
        r["coordinate"]: r for r in rows_at(SE) if r["endpoint"] == "reported"
    }
    coordinates = []
    for coordinate in endpoint["coordinates"]:
        error = uncertainties.pop(coordinate["identity"])
        coordinates.append(
            dict(
                **coordinate,
                value=coordinate["origin"],
                conditional_SE=float(error["conditional_SE"])
                if error["conditional_SE"]
                else None,
                active_bound=error["active_bound"] or None,
            )
        )
    assert len(coordinates) == 11 and not uncertainties
    inputs = [
        ROUND4,
        ANCHOR,
        CENSUS,
        SE,
        COMPARISON,
        RECEIPTS,
        A12_SOLIDS,
        FOSBOL_DATA,
        stage0.DATA,
        AMP_FIT,
        stage0.HERE / "a12_inputs.zip",
        A12_VLE,
        A12_UNLOADED,
        A12_FREEMAN,
        Path(benchmark.__file__),
        Path(fosbol.__file__),
        *(benchmark.HERE / receipt["file"] for receipt in sources.values()),
    ]
    digests = {path.relative_to(ROOT).as_posix(): digest(path) for path in inputs}
    observations = fosbol.read_rows(
        FOSBOL_DATA, "fa77edaa897fa640ba6d069bf68c627278471485f930281812b4643ea520b41e"
    )
    assert Counter(r["table"] for r in observations) == {"1": 48, "2": 14, "3": 24}
    hilliard = fosbol.read_rows(
        stage0.DATA, "2a29cad04831fc81017f813211b834fa72bac8ff3a42cfb7bf896da021a4ea6d"
    )
    assert len(hilliard) == 45
    with TemporaryDirectory(prefix="pz-round4-") as tmp:
        path = Path(tmp)
        archive = stage0.HERE / "a12_inputs.zip"
        fosbol.checked(archive, benchmark.ARCHIVE_HASH)
        with ZipFile(archive) as zin:
            zin.extractall(path)
        route, a12_spec, a12_point = stage0.endpoint(path)
        cases = dict(
            zip(
                MODELS,
                (
                    (a12_spec, a12_point),
                    (route.bind(endpoint), endpoint),
                    (route.bind(anchor_record), anchor_record),
                ),
                strict=True,
            )
        )
        vle = build_vle(output, cases, sources)
        liquids = {model: fosbol.from_spec(*case) for model, case in cases.items()}
        for model in ("a12-liquid-only", "anchor"):
            liquids[model].laws.update(a12_laws["law_abc"])
        pz = liquids["round4"]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=epcsaft.DomainWarning)
            laws = solid_fit(pz, observations, output, a12_laws["law_abc"][fosbol.ICE])
            law_record = dict(
                wheel_sha256=wheel,
                engine_commit=engine_commit(),
                liquid_endpoint_sha256=digest(ROUND4),
                fosbol_table_sha256=digest(FOSBOL_DATA),
                pressure_Pa=fosbol.P,
                standard_state=fosbol.STANDARD,
                law="ln K = a + b_K / T; T in kelvin",
                lnK_reference_K=fosbol.TREF,
                law_abc=pz.laws,
                ice_basis="IAPWS-06 ice Ih fusion approximation, pure-water 273.15 K anchor and constant 6010 J/mol fusion enthalpy",
                uncertainty_basis="OLS residual variance in ln Q, conditional on the liquid endpoint and equal-weight independent rows",
                solids=laws,
            )
            stage0.save(output / "round4_solid_laws.json", law_record)
            unloaded_results = unloaded(pz, observations, hilliard, output, a12_laws)
            loaded_results = loaded(output, liquids, sources["Freeman 2010 Fig. 1"])
    packet = dict(
        wheel_sha256=wheel,
        engine_commit=engine_commit(),
        input_sha256=digests,
        round4=dict(
            liquid_endpoint=dict(
                path=ROUND4.relative_to(ROOT).as_posix(),
                sha256=digest(ROUND4),
            ),
            endpoint_fingerprint=screen["endpoint_fingerprint"],
            coordinates=coordinates,
            solid_laws=law_record,
            solid_laws_sha256=digest(output / "round4_solid_laws.json"),
            data_cost=comparison["data_cost"],
            Hilliard_D5_CO2_AARD_percent=comparison["Hilliard_D5_CO2_AARD_percent"],
            tpd_census=tpd,
        ),
        anchor=dict(
            endpoint_fingerprint=anchor_record["endpoint_fingerprint"],
            tpd_census=anchor_record["stability"],
        ),
        december_kamps_stock_lineage=dict(
            source_row=68,
            number_of_cuts=2,
            pressure_residuals_in_objective=0,
            added_kamps_cuts_in_round4=0,
            relation="Round 4 and the anchor inherit December's two stability cuts at the Kamps row 68 stock from their starting lineage. Cut pressure was determined by the model. Kamps pressure scores have stability-condition exposure.",
        ),
        vapor_species=["water", "carbon-dioxide", "piperazine"],
        pressure=vle,
        unloaded_sle=unloaded_results,
        loaded_sle=loaded_results,
    )
    raw = (
        json.dumps(packet, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        + "\n"
    )
    size = len(raw.encode("utf-8"))
    if size > 100 * 1024:
        raise ValueError(f"Round 4 packet is {size} bytes, above the 100 KiB limit")
    (output / "packet_pz_round4.json").write_text(raw)
    assert all(r["passed"] for r in unloaded_results["free_solids"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)

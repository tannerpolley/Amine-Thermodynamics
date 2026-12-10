"""Export and replay the four-file standalone MEA column input contract."""

import argparse
from importlib import import_module
import json
from math import isclose, isfinite
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import warnings

from analyses.amines import fit, phase, properties
from analyses.amines.model import calculation_declaration
from analyses.amines.records import ROOT, read

from . import qualify as q

epcsaft, eq = q.study.epcsaft, q.study.eq
STUDY = "mea-salting-out-slopes"
ISSUE = "https://github.com/tannerpolley/Amine-Thermodynamics/issues/482"
PAYLOADS = ("parameters.json", "engine-reactions.json", "ideal-gas-thermochemistry.json")
PROVENANCE = "provenance.json"
HEADERS = ("epcsaft.parameters", "absorber-engine-reactions-v1", "mea-physical-ideal-gas-calorics-v1")
SPECIES = tuple(q.mea.COMPONENT_IDS)
CONTRACT = q.stripper.HERE / "column-inputs/PAS-prime"
TARGET = (373.15, .25, .30)
COLUMN_REVISION = "bec1ca88f7af87866e7a500a88a73a6af1ddc12f"
READBACK_RTOL = 1e-8


def payload_hashes(folder):
    return {name: q.digest(folder / name) for name in PAYLOADS}


def json_payload(path):
    def reject(value):
        raise ValueError(f"{path.name} contains nonfinite {value}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def check_documents(parameters, reaction, caloric):
    if tuple(doc.get("schema") for doc in (parameters, reaction, caloric)) != HEADERS:
        raise ValueError("Unexpected parameter, reaction or caloric schema")
    if parameters["schema_version"] != 1 or tuple(c["component_id"] for c in parameters["components"]) != SPECIES:
        raise ValueError("Unexpected ePC-SAFT schema version or component order")
    reference = read(CONTRACT / PAYLOADS[1])
    if (reaction["neutral_reference"], reaction["reactions"]) != (reference["neutral_reference"], reference["reactions"]):
        raise ValueError("R1–R5 declarations or neutral reference differ from the qualified column chemistry")
    if caloric != read(CONTRACT / PAYLOADS[2]):
        raise ValueError("Ideal-gas source declaration differs from the qualified column record")


def write_payloads(folder, arm, point, sources):
    spec = q.study.ROUTE.bind(point)
    bubble = q.stripper.bubble(spec, *TARGET)
    neutral_reference = calculation_declaration(bubble.neutral_reference)
    if neutral_reference.pop("species_reference"):
        raise ValueError("The column contract cannot carry species-specific neutral references")
    laws = []
    for native in bubble.reactions:
        law = calculation_declaration(native)
        if law.pop("equilibrium_constant") is not None or law.pop("affinity_j_per_mol") is not None:
            raise ValueError(f"{law['name']} must use a declared temperature-dependent correlation")
        laws.append(law)
    mapping = point["parameters"]
    folder.mkdir(parents=True, exist_ok=False)
    parameter_path = folder / PAYLOADS[0]
    parameter_path.write_text(json.dumps(mapping, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n",
                              encoding="utf-8")
    reaction = dict(schema=HEADERS[1], parameter_sha256=q.digest(parameter_path),
                    provenance=dict(label=arm, endpoint_fingerprint=fit.fingerprint(point), sources=sources),
                    neutral_reference=neutral_reference, reactions=laws)
    caloric = spec.inputs["caloric"]
    check_documents(mapping, reaction, caloric)
    fit.save(folder / PAYLOADS[1], reaction)
    fit.save(folder / PAYLOADS[2], caloric)


def verified_payloads(folder, provenance, *, expected_point=None):
    hashes = payload_hashes(folder)
    declared = provenance["reactive_inputs_sha256"]
    for name, digest in hashes.items():
        if declared.get(name) != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
    if hashes.keys() != declared.keys():
        raise ValueError("Unexpected payload hashes in provenance")
    parameters, reaction, caloric = (json_payload(folder / name) for name in PAYLOADS)
    if hashes[PAYLOADS[0]] != reaction["parameter_sha256"]:
        raise ValueError("Reaction record is bound to a different parameter file")
    if (reaction["provenance"]["label"], reaction["provenance"]["endpoint_fingerprint"]) != (
            provenance["arm"], provenance["endpoint_fingerprint"]):
        raise ValueError("Mixed-arm provenance")
    if expected_point is not None and (
            provenance["endpoint_fingerprint"] != fit.fingerprint(expected_point)
            or parameters != expected_point["parameters"]):
        raise ValueError("Payload differs from the selected endpoint")
    check_documents(parameters, reaction, caloric)
    return parameters, reaction, caloric


def native_inputs(mapping, reaction, caloric):
    parameters = epcsaft.Parameters.from_mapping(mapping)
    pressure = caloric["reference_pressure_pa"]
    intervals = []
    for species in parameters.component_ids:
        row = caloric["components"].get(species)
        if row is None:
            intervals.append([])
            continue
        if row["representation"] == "shomate":
            form = epcsaft.IdealShomate(row["coefficients"], row["formation_enthalpy_j_per_mol"])
        elif row["representation"] == "cp_polynomial":
            form = epcsaft.IdealPolynomial(row["coefficients"], row["enthalpy_entropy_anchor_k"],
                                           row["enthalpy_anchor_j_per_mol"], row["entropy_anchor_j_per_mol_k"])
        else:
            raise ValueError(f"Unsupported caloric representation for {species}")
        intervals.append([epcsaft.IdealInterval(
            *row["range_k"], True, True, epcsaft.IdealCorrelation(form, pressure))])
    thermal = epcsaft.ThermochemistryRecord(pressure, intervals)
    reactions = [eq.Reaction(r["stoichiometry"], name=r["name"], correlation=eq.ReactionLogPolynomial(**r["correlation"]),
                             reference=eq.ReactionReference(
                                 getattr(eq.ReferenceSourceBasis, r["reference"]["source_basis"]),
                                 reference_pressure_pa=r["reference"]["reference_pressure_pa"]))
                 for r in reaction["reactions"]]
    return epcsaft.Mixture(parameters, thermochemistry=thermal), reactions, eq.NeutralReference(
        **reaction["neutral_reference"])


def feed_from_document(mapping):
    _, alpha, weight = TARGET
    masses = {r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"] for r in mapping["components"]}
    return (alpha, 1., masses[q.study.MEA] * (1 - weight) / (weight * masses[q.study.WATER]))


def set_bubble_phases(problem):
    problem.row_tolerance = q.ROW_TOLERANCE
    problem.phases = [
        eq.Phase("L", kind="liquid", support=SPECIES),
        eq.Phase("V", kind="vapor", support=SPECIES[:3], amount=eq.Pinned(0.)),
    ]


def bubble_readback(model, problem, expected, formulas):
    result = eq.solve_equilibrium(model, problem)
    if not result.success or not result.requested_tolerance_met:
        raise ValueError(result.message)
    holder = SimpleNamespace(model=model, parameters=model.parameters, spec={"element_formulas": formulas})
    closure = phase.physical(holder, problem._native(model.parameters), result)
    residual = max(map(abs, result.residuals))
    rho_l, rho_v = result.molar_densities
    x, y = (result.phase_mole_fractions(i) for i in range(2))
    slopes = [model.state(problem.T, rho=rho, x=fractions).pressure_density_derivative
              for rho, fractions in ((rho_l, x), (rho_v, y))]
    observable = properties.observable("SystemEnthalpy", 0)
    (enthalpy, _), = properties.first_actions(model, problem, result, [observable],
                                              [(0., 0., [0.] * len(SPECIES))])[0]
    actual = dict(bubble_Pa=result.pressure, pCO2_Pa=result.pressure * y[0], system_enthalpy_J_per_mol_MEA=enthalpy)
    if (not closure["physical_checks_pass"] or residual > q.ROW_TOLERANCE
            or not rho_l > rho_v > 0 or not min(slopes) > 0 or not min(x) > 0
            or not min(y[:3]) > 0 or any(y[3:]) or not isfinite(enthalpy)):
        raise ValueError("Bundle bubble readback failed physical or numerical closure")
    if any(not isclose(value, expected[key], rel_tol=READBACK_RTOL) for key, value in actual.items()):
        raise ValueError(f"Bundle bubble readback drifted from the qualified process row: {actual}")
    return dict(maximum_residual=residual, physical_checks_pass=True, comparisons={
        key: q.comparison(value, expected[key]) for key, value in actual.items()},
        liquid_density_mol_m3=rho_l, vapor_density_mol_m3=rho_v, pressure_density_derivatives=slopes,
        feed_mol=problem.feed.values, temperature_K=problem.T)


def producer_readback(documents, expected, formulas):
    mapping, reaction, caloric = documents
    model, reactions, neutral_ref = native_inputs(mapping, reaction, caloric)
    problem = eq.Problem(T=TARGET[0], P=eq.Free(2e4), feed=eq.Amounts(
        dict(zip(SPECIES[:3], feed_from_document(mapping), strict=True))),
                         reactions=reactions, neutral_reference=neutral_ref)
    set_bubble_phases(problem)
    result = bubble_readback(model, problem, expected, formulas)
    result["reciprocal_temperature_slopes"] = [
        {key: coefficient[key] for key in ("identity", "value", "reference_temperature")}
        for pair in mapping["pairs"] for coefficient in pair["coefficients"]
        if coefficient["family"] == "k_ij_reciprocal_temperature_slope"]
    return result


def column_result(folder, documents, expected, column):
    def git(*args):
        return subprocess.check_output(["git", "-C", column, *args], text=True).strip()

    commit = git("rev-parse", "HEAD")
    if commit != COLUMN_REVISION or git("status", "--porcelain", "--", "src", "uv.lock", "pyproject.toml"):
        raise ValueError("Column consumer requires the reviewed source revision and loader files")
    sys.path.insert(0, str(column / "src"))
    try:
        loader = import_module("mea_absorption_column.Thermodynamics.reactive_bundle")
        casadi = import_module("casadi")
    finally:
        sys.path.remove(str(column / "src"))
    if not Path(loader.__file__).resolve().is_relative_to(column / "src"):
        raise ValueError("Column readback did not import the requested checkout")

    mapping, reaction, _ = documents
    engine_liquid = loader.engine_liquid(folder, folder / PAYLOADS[2], row_tolerance=q.ROW_TOLERANCE)
    liquid = loader.ReactiveLiquid(folder)
    if (tuple(liquid.model.component_ids) != SPECIES or engine_liquid.component_ids != SPECIES
            or engine_liquid.support != SPECIES or engine_liquid.feed_ids != SPECIES[:3]
            or loader.parameter_document(folder) != mapping):
        raise ValueError("Column loader changed the selected parameter or species ordering")
    column_reactions = []
    for r in engine_liquid.reactions:
        law = calculation_declaration(r)
        law.pop("equilibrium_constant")
        law.pop("affinity_j_per_mol")
        column_reactions.append(law)
    neutral = calculation_declaration(engine_liquid.neutral_reference)
    if neutral.pop("species_reference") or (column_reactions, neutral) != (
            reaction["reactions"], reaction["neutral_reference"]):
        raise ValueError("Column loader changed the reaction or neutral reference")

    problem = liquid._problem(TARGET[0], eq.Free(2e4), feed_from_document(mapping))
    set_bubble_phases(problem)
    formulas = {species: dict(engine_liquid.formulas[species], charge=charge)
                for species, charge in zip(SPECIES, engine_liquid.charges, strict=True)}
    bubble = bubble_readback(liquid.model, problem, expected, formulas)
    m = liquid.molar_masses
    feed = (.25, 1., m[1] * .70 / (m[2] * .30))
    ceiling = liquid.solve(q.R2_LIMIT, 180000., feed, caloric=True)
    evidence = ceiling["evidence"]
    if (not evidence["maximum_residual"] <= q.ROW_TOLERANCE or not isfinite(ceiling["enthalpy"])
            or not ceiling["density_mol_m3"] > 0 or not all(x > 0 for x in ceiling["composition"])):
        raise ValueError("Column reacting-liquid readback failed at the R2 ceiling")
    refusal = None
    try:
        liquid.solve(393.150001, 180000., feed)
    except ValueError as error:
        if q.r2_refusal(393.150001, str(error)):
            refusal = str(error)
        else:
            raise
    if refusal is None:
        raise ValueError("Column did not refuse the first out-of-domain R2 request")
    loader_path = Path(loader.__file__).resolve()
    return dict(
        commit=commit, loader=str(loader_path.relative_to(column)), loader_sha256=q.digest(loader_path),
        consumer_lock_sha256=q.digest(column / "uv.lock"), scratch_evaluator=q.engine(), casadi_version=casadi.__version__,
        load_errors=0, ordered_species=SPECIES, liquid_support=SPECIES, incipient_vapor_support=SPECIES[:3],
        reactions=[r["name"] for r in column_reactions], neutral_reference_verified=True, calorics_verified=True,
        bubble=bubble, ceiling=dict(T_K=q.R2_LIMIT, P_Pa=180000., formula_mass_feed_mol=feed,
                                   normalized_apparent_feed_mol=list(ceiling["feed_amounts_mol"][:3]),
                                   enthalpy_J_per_mol_apparent_feed=ceiling["enthalpy"],
                                   density_mol_m3=ceiling["density_mol_m3"], residual=evidence["maximum_residual"],
                                   refusal_temperature_K=393.150001, refusal=refusal))


def qualifications(arm, point, results):
    proc_path = results / f"process-{arm}.json.gz"
    replay_path = results / f"replay-{arm}.json.gz"
    jou_paths = [results / f"jou-{arm}-{index}.json.gz" for index in range(1, 7)]
    process, replay = read(proc_path), read(replay_path)
    jou = [read(p) for p in jou_paths]
    for record in (process, replay, *jou):
        if (record["arm"], record["engine"], record["endpoint_fingerprint"]) != (
                arm, q.engine(), fit.fingerprint(point)):
            raise ValueError("Qualification evidence belongs to another arm or evaluator")
    tpd = q.stability_summary(arm, point, results)
    if {(r["comparison"]["T_K"], r["comparison"]["alpha"]) for r in jou} != set(q.JOU_CASES):
        raise ValueError("Handoff evidence does not cover the six Jou challenges")
    process_summary = q.process_summary(process["rows"])
    summary = dict(process=process_summary, replay=replay["summary"], finite_TPD=tpd,
                   ultra_rich_Jou=[r["comparison"] for r in jou])
    summary["passed"] = (process_summary["passed"] and tpd["passed"] and replay["summary"]["passed"]
                         and all(r["comparison"]["resolved"] for r in jou))
    evidence = {k: v for p in (proc_path, replay_path, *jou_paths) for k, v in q.receipt(p).items()}
    for stage in q.PROTOCOLS:
        path = results / f"phase-{arm}-{stage}.json.gz"
        evidence.update(q.receipt(path))
        for name in read(path).get("chunks", {}):
            evidence.update(q.receipt(path.parent / name))
    source = replay["source_sha256"].copy()
    for record in jou:
        source.update(record["source_sha256"])
    for path in (q.study.ROUTE.path, q.screens.REQUESTS / "measured.json.gz", q.screens.REQUESTS / "census.json.gz",
                 ROOT / "analyses/mea_parameter_bundle/results/reduced-refit/split-registry.json",
                 ROOT / "analyses/mea_parameter_bundle/results/reduced-refit/split-trials.json",
                 *(CONTRACT / name for name in PAYLOADS[1:])):
        source.update(q.receipt(path))
    target = next(r for r in process["rows"] if (r["T_K"], r["alpha"], r["unloaded_MEA_mass_fraction"]) == TARGET)
    return summary, evidence, source, target


def checked_sizes(paths):
    for path in paths:
        if path.suffix == ".gz":
            limit = q.MAX_GZIP_BYTES
        elif path.suffix == ".json":
            limit = 100 * 1024
            if len(path.read_bytes().splitlines()) > 3000:
                raise ValueError(f"{path.name} exceeds the tracked JSON line cap")
        else:
            limit = 1024**2
        if path.stat().st_size > limit:
            raise ValueError(f"{path.name} exceeds its tracked size cap")


def domain():
    return dict(
        tested_bubble_temperature_K=[303.15, q.R2_LIMIT], unloaded_MEA_mass_fractions=list(q.STOCKS),
        loading_mol_CO2_per_mol_MEA=[q.LOADINGS[0], q.LOADINGS[-1]], analytical_MEA_feed_mol=1,
        R2_temperature_max_K=q.R2_LIMIT, first_R2_refused_grid_temperature_K=403.15,
        R4_R5_source_characterization_max_K=323.15, candidate_pressure_ceiling_Pa=1e7,
        reaction_standard_pressure_Pa=100000, liquid_species=SPECIES, incipient_vapor_species=SPECIES[:3],
        intended_use="Comparative standalone aqueous MEA inputs for finite-rate film and B31B column tests",
        phase_claim="Finite native and supplied trials at the retained requests",
        Jou_claim="Ultra-rich diagnostic branches outside the column envelope, with some pressures above 10 MPa",
    )


def export(arm, point, results, column):
    summary, evidence, sources, expected = qualifications(arm, point, results)
    verification = dict(study_id=STUDY, study=ISSUE, arm=arm, engine=q.engine(),
                        endpoint_fingerprint=fit.fingerprint(point), qualification=summary, evidence_sha256=evidence)
    if not summary["passed"]:
        fit.save(results / "verification.json", verification)
        raise ValueError("Qualification gates did not pass. See verification.json and the full ledgers")
    final = results / "column-inputs"
    if final.exists():
        raise FileExistsError(final)
    scratch = ROOT / ".pse-runs" / STUDY
    scratch.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=scratch) as tmp:
        folder = Path(tmp) / "column-inputs"
        write_payloads(folder, arm, point, sources)
        hashes = payload_hashes(folder)
        provenance = dict(schema="mea-column-input-provenance-v1", study_id=STUDY, study=ISSUE, arm=arm,
                          endpoint_fingerprint=fit.fingerprint(point), engine=q.engine(),
                          reactive_inputs_sha256=hashes, source_sha256=sources, evidence_sha256=evidence,
                          sources={
                              "S2-B": {
                                  "issue": q.study.ISSUE, "endpoint_fingerprint": q.BASELINE_FINGERPRINT,
                                  "point": q.receipt(q.BASELINE_POINT), "fit": q.receipt(q.BASELINE_FIT),
                              },
                              "Jou_ultra_rich": {
                                  "literature": "Jou et al. (1995), Table 2 and pp. 140–142, doi:10.1002/cjce.5450730116",
                                  "diagnostic_csv": q.receipt(q.JOU_CSV), "diagnostic_details": q.receipt(q.JOU_GZIP),
                              },
                          },
                          domain=domain(), qualification={
                              "process": summary["process"], "finite_TPD": summary["finite_TPD"],
                              "ultra_rich_Jou": summary["ultra_rich_Jou"],
                              "native_replay_rows": summary["replay"]["native_available"],
                              "physical_replay_rows": summary["replay"]["physical_available"]})
        documents = verified_payloads(folder, provenance, expected_point=point)
        receipt_path = results / "column-readback.json"
        spec = q.study.ROUTE.bind(point)
        native = None
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", epcsaft.DomainWarning)
                native = producer_readback(documents, expected, spec.spec["element_formulas"])
                consumer = column_result(folder, documents, expected, column)
        except (ValueError, RuntimeError, ImportError, AttributeError, TypeError, KeyError, OSError) as error:
            verification["producer_readback"] = native
            verification["column_readback_error"] = f"{type(error).__name__}: {error}"
            fit.save(results / "verification.json", verification)
            raise
        fit.save(receipt_path, dict(engine=q.engine(), producer=native, consumer=consumer,
                                    domain_warnings=sorted({str(w.message) for w in caught})))
        provenance["evidence_sha256"] |= q.receipt(receipt_path)
        provenance["verification"] = dict(
            consumer_commit=consumer["commit"], consumer_readback=q.receipt(receipt_path),
            gate_evidence_sha256=evidence)
        fit.save(folder / PROVENANCE, provenance)
        verification.update(column_inputs_sha256=hashes | {PROVENANCE: q.digest(folder / PROVENANCE)},
                            column_readback=q.receipt(receipt_path))
        staged_receipt = Path(tmp) / "verification.json"
        fit.save(staged_receipt, verification)
        checked_sizes([*(p for p in results.iterdir() if p.is_file()), *folder.iterdir(), staged_receipt])
        shutil.move(folder, final)
        staged_receipt.replace(results / "verification.json")
    print("exported", arm, verification["column_inputs_sha256"], flush=True)


def verify(arm, point, results):
    folder = results / "column-inputs"
    verification = read(results / "verification.json")
    provenance = json_payload(folder / PROVENANCE)
    if (provenance["schema"] != "mea-column-input-provenance-v1" or provenance["arm"] != arm
            or provenance["engine"] != q.engine()
            or verification["column_inputs_sha256"] != (
                provenance["reactive_inputs_sha256"] | {PROVENANCE: q.digest(folder / PROVENANCE)})):
        raise ValueError("Column receipt or evaluator identity differs from the qualification")
    for path, checksum in (provenance["source_sha256"] | provenance["evidence_sha256"]).items():
        if not (ROOT / path).resolve().is_relative_to(ROOT) or q.digest(ROOT / path) != checksum:
            raise ValueError(f"Evidence SHA-256 mismatch: {path}")
    documents = verified_payloads(folder, provenance, expected_point=point)
    record = read(results / f"process-{arm}.json.gz")
    expected = next(r for r in record["rows"] if (r["T_K"], r["alpha"], r["unloaded_MEA_mass_fraction"]) == TARGET)
    spec = q.study.ROUTE.bind(point)
    return producer_readback(documents, expected, spec.spec["element_formulas"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("export", "verify"))
    parser.add_argument("--arm", default=q.BASELINE_ARM)
    parser.add_argument("--point", type=Path, default=q.BASELINE_POINT)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--column", type=Path)
    args = parser.parse_args()
    point = q.endpoint(args.arm, args.point)
    results = args.results.resolve()
    if args.action == "export":
        if args.column is None:
            parser.error("Export requires --column for consumer readback")
        if not any(results.is_relative_to(root) for root in (q.HERE / "results", ROOT / ".pse-runs")):
            parser.error("--results requires the study results or repository scratch directory")
        export(args.arm, point, results, args.column.resolve())
    else:
        print(verify(args.arm, point, results), flush=True)


if __name__ == "__main__":
    main()

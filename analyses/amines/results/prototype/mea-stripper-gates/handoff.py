"""Materialize and verify the tested MEA declarations for the column input loader."""

from collections import Counter, defaultdict
from hashlib import sha256
import argparse
import json
import math
import tomllib

from analyses.amines import amp, dea, fit, mea, phase
from analyses.amines.model import calculation_declaration, parameter_values
from analyses.amines.records import RESULTS, ROOT, read
from analyses.amines.wheel import engine_commit, locked_archive, verify
import epcsaft
from epcsaft import equilibrium as eq

from .evaluate import LABELS, bubble
from .qualify import DECLARATION, HERE, PROTOTYPES, REQUESTS, endpoint, phase_rows

PHASE = RESULTS / "move/mea/reported/phase"
OLD_ENGINE = "c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3"
OLD_WHEEL = "48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c"
PACKET = HERE / "handoff_parameters.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipt(path):
    return {str(path.relative_to(ROOT)): digest(path)}


def selected_sources(declaration):
    fit_dir = declaration["retained"]
    selection = fit_dir / "selection.json"
    attempt = fit_dir / (read(selection)["selected"] + ".json.gz")
    return receipt(selection) | receipt(attempt)


def declaration_sources():
    path = DECLARATION["declaration"]
    spec = tomllib.loads(path.read_text())
    hashes = receipt(path)
    for declaration in spec.values():
        if isinstance(declaration, dict) and "sha256" in declaration:
            child = (path.parent / declaration["path"]).resolve()
            assert digest(child) == declaration["sha256"], child
            hashes.update(receipt(child))
    return hashes


def phase_evidence(label):
    screens = {}
    for protocol in ("grid", "measured", "census", "extension"):
        if label == "P0" and protocol != "extension":
            paper = RESULTS / "shared/wheel-qualification-38fba6d4/mea.json.gz"
            qualified = read(paper)
            control = qualified["phase"][protocol]
            assert qualified["wheel"] == verify() and not control["changed"]
            counts = dict(Counter(control["replayed"]))
            expected = {"grid": 2484, "measured": 321, "census": 162}[protocol]
            assert sum(counts.values()) == expected
            source = PHASE / (protocol + ("-completion" if protocol != "census" else "") + ".json.gz")
            record = read(source)
            assert len(record["rows"]) == expected
            if protocol != "census":
                assert record["outcomes"] == {phase.FINITE_NEGATIVE: expected}
            screens[protocol] = dict(counts={"no descent": expected}, engine_replay=receipt(paper), ledger=receipt(source))
        else:
            path = HERE / f"phase-{label}-{protocol}.json.gz"
            data = read(path)
            assert data["wheel"] == verify() and data["endpoint_fingerprint"] == fit.fingerprint(endpoint(label))
            rows = phase_rows(data)
            counts = dict(Counter(r["classification"] for r in rows))
            expected = {"grid": 2484, "measured": 321, "census": 162, "extension": 432}[protocol]
            assert counts == data["counts"] and sum(counts.values()) == expected
            identities = [r.get("key", r.get("identity", r.get("index"))) for r in rows]
            assert len(set(identities)) == expected
            screens[protocol] = dict(counts=counts, seconds=data["seconds"], ledger=receipt(path))
            if "chunks" in data:
                screens[protocol]["ledger_parts"] = {}
                for part in data["chunks"]:
                    screens[protocol]["ledger_parts"].update(receipt(HERE / part))
            if protocol == "measured":
                completion = HERE / f"phase-{label}-measured-completion.json.gz"
                detail = read(completion)
                assert detail["wheel"] == verify() and detail["endpoint_fingerprint"] == data["endpoint_fingerprint"]
                assert {r["key"] for r in detail["rows"]} == set(identities)
                screens[protocol].update(counts=detail["counts"], completion=receipt(completion),
                                         completion_seconds=detail["seconds"])
            diagnosis = HERE / f"phase-{label}-{protocol}-diagnosis.json.gz"
            if diagnosis.is_file():
                screens[protocol]["diagnosis"] = receipt(diagnosis)
    return screens


def ranges(rows):
    fields = ("T_K", "alpha", "bubble_Pa", "pCO2_Pa", "liquid_density_kg_m3", "system_enthalpy_J_per_mol_MEA")
    return {field: [min(r[field] for r in rows), max(r[field] for r in rows)] for field in fields}


def column_inputs(label, spec, point, sources):
    mapping = point["parameters"]
    folder = HERE / "column-inputs" / label
    parameters = folder / "parameters.json"
    reactions = folder / "engine-reactions.json"
    caloric = folder / "ideal-gas-thermochemistry.json"
    template = bubble(spec, 373.15, .25, .30)
    neutral = calculation_declaration(template.neutral_reference)
    # The column loader accepts the three shared neutral-reference fields.
    assert not neutral.pop("species_reference")
    laws = []
    for reaction in template.reactions:
        entry = calculation_declaration(reaction)
        assert entry.pop("equilibrium_constant") is None and entry.pop("affinity_j_per_mol") is None
        # The column loader uses the inherited a+b/T+c ln(T/Tref)+dT form.
        assert entry["correlation"]["e"] == entry["correlation"]["f"] == 0
        laws.append(entry)
    folder.mkdir(parents=True, exist_ok=True)
    parameters.write_text(json.dumps(mapping, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8")
    fit.save(reactions, dict(schema="absorber-engine-reactions-v1", parameter_sha256=digest(parameters),
                             provenance=dict(label=label, endpoint_fingerprint=fit.fingerprint(point), sources=sources),
                             neutral_reference=neutral, reactions=laws))
    fit.save(caloric, spec.inputs["caloric"])
    return receipt(parameters) | receipt(reactions) | receipt(caloric)


def transfer_summary(path):
    output = {}
    cases = read(path)["cases"]
    baseline = {r["identity"]: r for r in cases["P0"]["rows"]}
    for name, case in cases.items():
        comparisons = [(r, baseline[r["identity"]]) for r in case["rows"] if r["kind"] in ("pressure", "partial_pressure")
                       and r["cohort"] == "fitted"]
        assert comparisons
        usable = [(r, b) for r, b in comparisons if r["accepted"] and b["accepted"]]
        shifts = [r["prediction"] / b["prediction"] for r, b in usable]
        costs = defaultdict(list)
        for row in case["rows"]:
            if row["cohort"] == "fitted" and row["accepted"]:
                costs[row["kind"]].append(row["cost"])
        output[name] = {k: v for k, v in case.items() if k != "rows"} | dict(
            fitted_pressure_rows=len(comparisons), paired_pressure_rows=len(usable),
            fitted_pressure_AARD_percent=100 * math.fsum(abs(r["prediction"] / r["observed"] - 1)
                                                          for r, _ in usable) / len(usable),
            fitted_pressure_ratio_to_P0=[min(shifts), max(shifts)],
            fitted_cost_by_observable={kind: math.fsum(values) for kind, values in costs.items()},
            all_rows=len(case["rows"]), all_refusals=sum(not r["accepted"] for r in case["rows"]),
        )
    return dict(ledger=receipt(path), cases=output)


def assemble():
    wheel, lock_hash = locked_archive()
    sources = (selected_sources(DECLARATION) | declaration_sources() | receipt(ROOT / "uv.lock")
               | receipt(ROOT / "pyproject.toml") | receipt(mea.REACTION_CONTRACT_PATH) | receipt(mea.STATE_PACKET)
               | receipt(mea.PRESSURE_INPUTS["canonical"])
               | receipt(HERE.parent / "mea-rich-stripper/inventory.csv")
               | receipt(HERE.parent / "mea-loading-error/jou-dual-loadings.csv")
               | receipt(HERE.parent / "mea-loading-error/pressure-scales.csv")
               | receipt(REQUESTS / "measured.json.gz") | receipt(REQUESTS / "census.json.gz")
               | receipt(ROOT / "analyses/mea_parameter_bundle/results/reduced-refit/split-trials.json")
               | receipt(ROOT / "analyses/mea_parameter_bundle/results/reduced-refit/split-registry.json"))
    for script in ("qualify.py", "evaluate.py", "handoff.py"):
        sources.update(receipt(HERE / script))
    assert lock_hash == "sha256:" + verify()
    (old_wheel,) = (wheel.parent.parent / f"main-{OLD_ENGINE}").glob("*.whl")
    assert digest(old_wheel) == OLD_WHEEL
    record = dict(schema="mea-process-qualification-v1", decision="Prototype evaluation pending selection",
                  engine=dict(commit=engine_commit(), wheel=receipt(wheel), source_fit_commit=OLD_ENGINE,
                              source_fit_wheel=receipt(old_wheel)),
                  sources=sources, species=list(mea.COMPONENT_IDS), reference_pressure_Pa=mea.P_REF,
                  feed_basis="Unloaded MEA mass fraction, mol CO2 per mol analytical MEA",
                  phase_domains=dict(
                      grid=dict(T_K=[313.15, 393.15], alpha=[1e-5, .60], pressure_over_bubble=[1.05, 1.5, 3.]),
                      measured=dict(T_K=[293.15, 393.15], alpha=[.00333, .6965], P_Pa=[6612.28, 3000000.]),
                      census=dict(T_K=[313.15, 393.15], alpha=[1e-5, .60], P_Pa=[3206.1542913259077, 1680500.677693759]),
                      extension=dict(T_K=[353.15, 403.15], alpha=[.05, .60], pressure_over_bubble=[1.05, 3.]),
                  ),
                  limits=["Tested discrete reactive bubble states for aqueous MEA and neutral CO2/MEA/H2O vapor.",
                          "403.15 K lies above the adopted reaction range. The locked Engine refuses these states.",
                          "Historical EOS coefficients warn outside 313.15–353.15 K. Successful results elsewhere are numerical evaluations.",
                          "Finite phase searches cover their stated trials and pressures. Process prediction, equipment duties, and transport need separate validation.",
                          "Standalone model dossiers leave the paper donor chain on Fit A pending a separate adoption decision."],
                  sets={}, transfer={})
    for label in LABELS:
        point = endpoint(label)
        spec = fit.route_for(DECLARATION).bind(point)
        values = parameter_values(point["parameters"])
        path = HERE / f"process-{label}.json.gz"
        operating = read(path)
        passed = [r for r in operating["rows"] if r["status"] == "passed"]
        assert operating["wheel"] == verify() and len(operating["rows"]) == 396
        assert len({(r["T_K"], r["alpha"], r["unloaded_MEA_mass_fraction"]) for r in operating["rows"]}) == 396
        provenance = selected_sources(DECLARATION)
        if label in PROTOTYPES:
            folder = HERE.parent / PROTOTYPES[label][0]
            provenance |= receipt(folder / "parameters.csv")
            for name in ("objective-residuals", "pressure", "starts"):
                sources.update(receipt(folder / f"{name}.csv"))
        column = column_inputs(label, spec, point, provenance)
        record["sets"][label] = dict(
            endpoint_fingerprint=fit.fingerprint(point), source=provenance, column_inputs=column,
            fitted_coordinates={q["identity"]: values[q["identity"]] for q in point["coordinates"]},
            process=dict(ledger=receipt(path), counts=operating["counts"], sampled=sorted({r["T_K"] for r in operating["rows"]}),
                         ranges_by_unloaded_MEA_mass_fraction={str(w): ranges([r for r in passed if r["unloaded_MEA_mass_fraction"] == w])
                                                               for w in (.25, .30, .35)},
                         max_row_residual=operating["max_equilibrium_residual"],
                         loading_reversals=operating["loading_reversals"], temperature_reversals=operating["temperature_reversals"],
                         enthalpy_reversals=operating["enthalpy_reversals"]),
            phase=phase_evidence(label),
        )
        if label in PROTOTYPES:
            replay_path = HERE / f"replay-{label}.json.gz"
            replayed = read(replay_path)
            assert replayed["wheel"] == verify()
            assert len(replayed["pressure_rows"]) == (202 if label == "PAS" else 404)
            assert len(replayed["objective_rows"]) == 417
            record["sets"][label]["replay"] = dict(ledger=receipt(replay_path), **{
                k: v for k, v in replayed.items() if k not in ("wheel", "label", "objective_rows", "pressure_rows")})
    for name, module in (("dea", dea), ("amp", amp)):
        sources.update(selected_sources(module.FIT_SETS["reported"]))
        transfer = HERE / f"transfer-{name}.json.gz"
        assert read(transfer)["wheel"] == verify()
        record["transfer"][name] = transfer_summary(transfer)
    fit.save(PACKET, record)


def verify_packet():
    record = read(PACKET)
    assert record["engine"]["commit"] == engine_commit()
    assert record["engine"]["wheel"] == receipt(locked_archive()[0])
    verified = set()

    def verify_hashes(node):
        if not isinstance(node, dict):
            return
        for key, value in node.items():
            if isinstance(value, str) and "/" in key:
                assert digest(ROOT / key) == value, key
                verified.add(key)
            else:
                verify_hashes(value)

    verify_hashes(record)
    for label in LABELS:
        item = record["sets"][label]
        folder = HERE / "column-inputs" / label
        mapping = read(folder / "parameters.json")
        reactions = read(folder / "engine-reactions.json")
        assert reactions["parameter_sha256"] == digest(folder / "parameters.json")
        assert mapping == endpoint(label)["parameters"]
        assert item["endpoint_fingerprint"] == fit.fingerprint(endpoint(label))
        assert item["fitted_coordinates"] == {k: parameter_values(mapping)[k] for k in item["fitted_coordinates"]}
        spec = fit.route_for(DECLARATION).bind(endpoint(label))
        assert read(folder / "ideal-gas-thermochemistry.json") == spec.inputs["caloric"]
        problem = bubble(spec, 373.15, .25, .30)
        problem.neutral_reference = eq.NeutralReference(**reactions["neutral_reference"])
        problem.reactions = [eq.Reaction(r["stoichiometry"], name=r["name"],
                                         correlation=eq.ReactionLogPolynomial(**r["correlation"]),
                                         reference=eq.ReactionReference(getattr(eq.ReferenceSourceBasis, r["reference"]["source_basis"]),
                                                                        reference_pressure_pa=r["reference"]["reference_pressure_pa"]))
                             for r in reactions["reactions"]]
        model = epcsaft.Mixture(epcsaft.Parameters.from_mapping(mapping), thermochemistry=spec.thermal)
        result = eq.solve_equilibrium(model, problem)
        rows = read(HERE / f"process-{label}.json.gz")["rows"]
        expected = next(r for r in rows if (r["T_K"], r["alpha"], r["unloaded_MEA_mass_fraction"]) == (373.15, .25, .30))
        assert result.requested_tolerance_met
        assert result.pressure == expected["bubble_Pa"]
        assert result.pressure * result.phase_mole_fractions(1)[0] == expected["pCO2_Pa"]
        print(label, "readback at 373.15 K, 30 wt%, loading 0.25:", result.pressure, "Pa")
    print("Verified", len(verified), "unique source, wheel, ledger and export SHA-256 hashes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not args.verify:
        assemble()
    verify_packet()

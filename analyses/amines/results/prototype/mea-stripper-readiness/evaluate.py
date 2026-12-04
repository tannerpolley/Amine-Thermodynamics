"""Evaluate fixed MEA endpoints on retained observations using the pinned Engine."""

from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics

from analyses.amines import mea, properties
from analyses.amines.fit import retained_endpoint, route_for
from analyses.amines.model import parameter_values
from analyses.amines.records import RESULTS, input_path, read
from analyses.amines.wheel import engine_commit, verify

OUT = Path(__file__).resolve().parent
PROTOTYPES = RESULTS / "prototype"
REPORTED = RESULTS / "move/mea/reported"
VLE = mea.PRESSURE_INPUTS["canonical"].parent
OBSERVATIONS = VLE.parent
VINJARAPU = OBSERVATIONS / "calorimetry/Vinjarapu_2024_calorimetry_30wt.csv"
SPECIATION = OBSERVATIONS / "liquid_speciation/Canonical_Combined_ChEq.csv"
CP = mea.FIT_SETS["published-properties"]["cp_source"]
KIM = mea.FIT_SETS["published-properties"]
ARCIS = mea.BUNDLE / "results/salt-anchored-435/MEA/evidence/F4/heat.csv"
NOMINAL = (313.15, 333.15, 353.15, 373.15, 393.15)
LOAD_BANDS = ("Lean", "Mid", "Rich absorber", "Over-rich")
FILES = {}


def csv_rows(path):
    path = input_path(path)
    FILES[path.relative_to(mea.ROOT).as_posix()] = hashlib.sha256(
        path.read_bytes()
    ).hexdigest()
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def document(path):
    path = input_path(path)
    FILES[path.relative_to(mea.ROOT).as_posix()] = hashlib.sha256(
        path.read_bytes()
    ).hexdigest()
    return read(path)


def write_csv(name, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def endpoints():
    fit_set = mea.FIT_SETS["reported"]
    reported, selection = retained_endpoint(fit_set)
    document(REPORTED / "fit/selection.json")
    document(REPORTED / f"fit/{selection['selected']}.json.gz")
    yield "P0", reported
    original = parameter_values(reported["parameters"])
    route = route_for(fit_set)
    spec = route.bind(reported)
    chart = reported["coordinates"]
    for folder, arm in (
        ("mea-rich-stripper", "PAS"),
        ("mea-loading-error", "PAS-prime"),
    ):
        selected = [
            row
            for row in csv_rows(PROTOTYPES / folder / "parameters.csv")
            if row["arm"] == arm and row["selected"] == "True"
        ]
        updates = {row["parameter"]: float(row["value"]) for row in selected}
        assert len(selected) == len(updates) == 11
        assert all(
            original[row["parameter"]] == float(row["reported_value"])
            for row in selected
        )
        # The 11 published coordinates move six dependent ionic diameters.
        optimizer = [
            (updates[coordinate["identity"]] - coordinate["origin"])
            / coordinate["scale"]
            for coordinate in chart
        ]
        completed = mea.reg.evaluate_coordinates(
            spec.parameters,
            spec.coordinates(),
            optimizer,
            [],
            thermochemistry=spec.thermal,
        )
        endpoint = route.endpoint_mapping(
            reported,
            dict(
                physical=completed.physical,
                optimizer=optimizer,
                reactions=spec.fitted_reactions(completed),
            ),
            chart,
        )
        physical = parameter_values(endpoint["parameters"])
        assert all(
            math.isclose(physical[k], v, rel_tol=1e-13) for k, v in updates.items()
        )
        yield arm, endpoint


def temperature_band(T):
    if T <= 313.15 + 1e-8:
        return "≤313.15"
    for nominal in NOMINAL[1:]:
        if abs(T - nominal) <= 2:
            return f"{nominal:.2f}"
    return f"{T:.2f}"


def loading_band(a):
    if a < 0.25:
        return LOAD_BANDS[0]
    if a < 0.35:
        return LOAD_BANDS[1]
    return LOAD_BANDS[2] if a <= 0.50 else LOAD_BANDS[3]


def pressure_inventory(fitted_ids):
    inventory = csv_rows(PROTOTYPES / "mea-rich-stripper/inventory.csv")
    pilot = {row["identity"]: row for row in inventory}
    scales = csv_rows(PROTOTYPES / "mea-loading-error/pressure-scales.csv")
    revised_absorber = {
        row["identity"] for row in scales if row.get("group") == "absorber"
    }
    canonical = csv_rows(mea.PRESSURE_INPUTS["canonical"])
    jou_gc = {
        row["identity"]: float(row["alpha_gc"])
        for row in csv_rows(PROTOTYPES / "mea-loading-error/jou-dual-loadings.csv")
    }
    raw_solvents = {}
    targets = {}

    def add(
        identity,
        coords,
        observed,
        locator,
        *,
        quantity="CO2 partial pressure",
        lifecycle="retained source transcription",
        alpha_gc=None,
        excluded="",
    ):
        source = coords["source_key"]
        T = float(coords["temperature_reported_C"]) + 273.15
        a, w = float(coords["CO2_loading"]), float(coords["MEA_weight_fraction"])
        if identity in fitted_ids:
            role = "Original fitted"
        elif (
            pilot.get(identity, {}).get("use") == "used" or identity in revised_absorber
        ):
            role = f"Added {pilot.get(identity, {}).get('window', 'absorber')}"
        else:
            role = "Held out"
        assert identity not in targets, identity
        targets[identity] = dict(
            identity=identity,
            source=source,
            locator=locator,
            quantity=quantity,
            T_K=T,
            loading=a,
            MEA_mass_fraction=w,
            observed=observed,
            unit="Pa",
            temperature_band=temperature_band(T),
            loading_band=loading_band(a),
            role=role,
            lifecycle=lifecycle,
            coordinates=coords,
            alpha_gc=alpha_gc,
            prototype_disposition=pilot.get(identity, {}).get("use", ""),
            prototype_reason=pilot.get(identity, {}).get("reason", ""),
            excluded=excluded,
        )

    def source_coordinates(source, T, loading, fraction, **fields):
        return dict(
            source_key=source,
            temperature_reported_C=T - 273.15,
            CO2_loading=loading,
            MEA_weight_fraction=fraction,
            **fields,
        )

    for row in canonical:
        identity = f"{row['observation_id']}-pco2"
        locator = f"{row['source_file']} data row {row['source_row']}"
        add(
            identity,
            row,
            1000 * float(row["CO2_pressure"]),
            locator,
            lifecycle=row["lifecycle_status"],
            alpha_gc=jou_gc.get(identity),
        )
        for field, quantity in (
            ("total_pressure", "Loaded total pressure"),
            ("MEA_pressure", "MEA partial pressure"),
            ("H2O_pressure", "Water partial pressure"),
            ("pressure_MEA_raoult", "Jou Raoult solvent pressure"),
        ):
            if row[field]:
                excluded = ""
                if row["source_key"] == "Jou1995":
                    excluded = "Jou cell total includes N2 or solvent pressure is a Raoult estimate"
                add(
                    f"{identity}:{field}",
                    row,
                    1000 * float(row[field]),
                    locator,
                    quantity=quantity,
                    lifecycle=row["lifecycle_status"],
                    excluded=excluded,
                )

    source = "Jou1995"
    canonical_jou = {
        (float(row["temperature_reported_C"]), float(row["CO2_pressure"])): row
        for row in canonical
        if row["source_key"] == source
    }
    for index, row in enumerate(
        csv_rows(VLE / "Jou_1995_VLE_additional_states.csv"), 1
    ):
        C, pressure = (
            float(row["temperature_C"]),
            float(row["source_calculated_pCO2_kPa"]),
        )
        gc, ba = (
            row["CO2_loading_GC_molCO2_per_molMEA"],
            row["CO2_loading_BaCO3_molCO2_per_molMEA"],
        )
        if (C, pressure) in canonical_jou:
            match = canonical_jou[C, pressure]
            original = targets[f"{match['observation_id']}-pco2"]
            assert any(
                abs(float(a) - original["loading"]) <= 0.03 for a in (gc, ba) if a
            )
            if gc:
                original["alpha_gc"] = float(gc)
            continue
        # The #450 transcription assigns GC first to its additional source rows.
        a = float(gc or ba)
        coords = source_coordinates(
            source, C + 273.15, a, float(row["reported_MEA_mass_percent"]) / 100
        )
        add(
            f"{source}:additional-csv-row-{index}-pco2",
            coords,
            1000 * pressure,
            row["source_row_locator"],
            alpha_gc=float(gc) if gc else None,
        )
        for field, quantity in (
            ("source_P_total_kPa", "Loaded total pressure"),
            ("source_solution_vapor_pressure_Pf_kPa", "Jou Raoult solvent pressure"),
        ):
            if row[field]:
                add(
                    f"{source}:additional-csv-row-{index}:{field}",
                    coords,
                    1000 * float(row[field]),
                    row["source_row_locator"],
                    quantity=quantity,
                    excluded="Jou cell total includes N2 or solvent pressure is a Raoult estimate",
                )

    # Use the same frozen molar masses that source_feed_request uses to construct feed.
    M_CO2, M_MEA, M_WATER, *_ = mea.load_state_packet()["observations"][0]["request"][
        "reaction_system"
    ]["molar_masses_kg_per_mol"]
    assert M_CO2 > M_WATER
    for source, filename in (
        ("Wagner2013", "Wagner_2013_VLE.csv"),
        ("Tong2012", "Tong_2012_VLE.csv"),
        ("Dugas2011", "Dugas_2011_VLE.csv"),
    ):
        for index, row in enumerate(csv_rows(VLE / filename), 1):
            a, T = (
                float(row["CO2_loading_reported"]),
                float(row["temperature_reported"]),
            )
            w = float(row["nominal_MEA_mass_fraction_reported"] or 0)
            if source != "Tong2012":
                molality = float(row["MEA_concentration_reported"])
                w = molality * M_MEA / (1 + molality * M_MEA)
            if source == "Wagner2013":
                a /= molality
            if row["temperature_unit"] == "°C":
                T += 273.15
            is_total = row["CO2_pressure_quantity"].startswith("total pressure")
            identity = f"{source}:csv-row-{index}-{'ptotal' if is_total else 'pco2'}"
            if source == "Dugas2011":
                identity = f"{source}:{row['source_row']}"
            p = (
                float(row["CO2_pressure_reported"])
                * {"Pa": 1, "kPa": 1000, "MPa": 1e6}[row["CO2_pressure_unit"]]
            )
            coords = source_coordinates(source, T, a, w)
            add(
                identity,
                coords,
                p,
                f"{filename} data row {index} ({row['source_row']})",
                quantity="Loaded total pressure"
                if is_total
                else "CO2 partial pressure",
            )
            if source == "Tong2012" and row["solvent_vapor_pressure_reported"]:
                solvent = float(row["solvent_vapor_pressure_reported"]) * 1000
                add(
                    f"{identity}:total",
                    coords,
                    p + solvent,
                    targets[identity]["locator"],
                    quantity="Loaded total pressure",
                )
                raw_solvents[identity] = solvent

    for row in csv_rows(VLE / "Kim_2014_VLE.csv"):
        identity = row["record_id"]
        observed = float(row["pCO2_kPa_reported"]) * 1000
        reason = (
            "Negative calorimeter subtraction result is nonphysical"
            if observed < 0
            else "Calorimeter subtraction assumes constant solvent partial pressure"
        )
        add(
            identity,
            source_coordinates(
                "Kim2014",
                float(row["temperature_degC"]) + 273.15,
                float(row["CO2_loading_mol_per_mol_MEA"]),
                float(row["MEA_mass_fraction"]),
            ),
            observed,
            f"Kim_2014_VLE.csv ({row['source_row']})",
            quantity="CO2 partial pressure from calorimeter subtraction",
            lifecycle=row["pCO2_physical_status"],
            excluded=reason,
        )

    for row in inventory:
        identity, quantity = row["identity"], row["quantity"]
        if identity not in targets:
            coords = source_coordinates(
                row["source"], float(row["T"]), float(row["loading"]), float(row["wt"])
            )
            if quantity == "total pressure":
                add(
                    identity,
                    coords,
                    float(row["observed"]),
                    row["locator"],
                    quantity="Loaded total pressure",
                )
            else:
                raise ValueError(f"Unmapped #450 observation {identity}")
        else:
            item = targets[identity]
            assert math.isclose(
                item["observed"], float(row["observed"]), rel_tol=1e-12
            ), (item, row)
            assert abs(item["loading"] - float(row["loading"])) <= 0.03, (item, row)
    for identity, solvent in raw_solvents.items():
        row = targets[identity]
        add(
            f"{identity}:solvent",
            row["coordinates"],
            solvent,
            row["locator"],
            quantity="Tong solvent pressure",
            excluded="Source solvent pressure correction, not an independent observation",
        )
    assert fitted_ids.keys() <= targets.keys()
    return list(targets.values())


def result(metadata, prediction, scale=1):
    value = prediction.get("value")
    available = prediction["status"] == "Available" and prediction.get(
        "requested_tolerance_met", False
    )
    return dict(
        metadata,
        predicted=None if value is None else value * scale,
        status=prediction["status"],
        converged=available,
        equilibrium_residual=(prediction.get("convergence") or {}).get("residual"),
        message=prediction.get("message", ""),
        tolerance_met=bool(prediction.get("requested_tolerance_met", False)),
    )


def refusal(status, message):
    return dict(status=status, message=message)


def pressure_prediction(spec, pressure_template, templates, row, fitted=None):
    T, quantity = row["T_K"], row["quantity"]
    if row.get("excluded"):
        return refusal("SourceExcluded", row["excluded"])
    if not 293.15 - 1e-9 <= T <= 393.15 + 1e-9:
        return refusal(
            "OutsideDeclaredDomain", "Reactive comparison interval 293.15–393.15 K"
        )
    if fitted is not None:
        pred = spec.prediction(fitted)
        assert math.isclose(pred["observed"], row["observed"], rel_tol=1e-12)
        return pred
    C = min(templates, key=lambda C: abs(C + 273.15 - T))
    template = min(templates[C], key=lambda item: abs(item[0] - row["loading"]))[1]
    request = mea.source_feed_request(template, row["coordinates"])
    record = mea.pressure_record(
        spec,
        pressure_template,
        row["identity"],
        request,
        row["observed"],
        row["source"],
        quantity,
    )
    if quantity == "Loaded total pressure":
        record["kind"] = "pressure"
        record["arguments"]["species"] = []
    elif quantity == "Water partial pressure":
        record["arguments"]["species"] = ["water"]
    elif quantity == "MEA partial pressure":
        record["arguments"]["species"] = ["monoethanolamine"]
    return spec.prediction(record)


def pressure_rows(spec, rows, templates, fitted):
    template = next(iter(fitted.values()))
    for row in rows:
        metadata = {
            k: v for k, v in row.items() if k not in ("coordinates", "excluded")
        }
        pred = pressure_prediction(
            spec, template, templates, row, fitted.get(row["identity"])
        )
        yield result(dict(metadata, loading_rule="canonical"), pred)
        if row["quantity"] != "CO2 partial pressure" or row["source"] != "Jou1995":
            continue
        if row["alpha_gc"] is None or math.isclose(
            row["alpha_gc"], row["loading"], abs_tol=1e-12
        ):
            yield result(dict(metadata, loading_rule="GC first"), pred)
        else:
            a = row["alpha_gc"]
            gc = dict(
                row,
                identity=f"{row['identity']}:GC",
                loading=a,
                coordinates=dict(row["coordinates"], CO2_loading=a),
            )
            yield result(
                dict(
                    metadata,
                    loading=a,
                    loading_band=loading_band(a),
                    loading_rule="GC first",
                ),
                pressure_prediction(spec, template, templates, gc),
            )


def curve_rows(spec, templates, fitted):
    for T in NOMINAL:
        for i in range(1, 101):
            a = i / 100
            identity = f"curve:{T}:{a}"
            coords = dict(
                source_key="model-curve",
                CO2_loading=a,
                MEA_weight_fraction=0.30,
                temperature_reported_C=T - 273.15,
            )
            row = dict(
                identity=identity,
                coordinates=coords,
                source="model-curve",
                quantity="CO2 partial pressure",
                observed=1000.0,
                T_K=T,
                loading=a,
            )
            pred = pressure_prediction(
                spec, next(iter(fitted.values())), templates, row
            )
            yield result(dict(identity=identity, T_K=T, loading=a), pred)


def speciation_property(source):
    return {
        "Bottinger2008": "NMR speciation",
        "Jakobsen2005": "NMR speciation",
        "Matin2012": "Titration-derived speciation",
    }[source]


def speciation_disposition(canonical, properties):
    scored_targets = {
        r["identity"]: r
        for r in properties
        if r["arm"] == "P0"
        and r["property"] in ("NMR speciation", "Titration-derived speciation")
    }
    linked = set()
    for row in canonical:
        source = row["source_key"]
        state = f"{source}_state_{int(row['source_row_index']):03d}"
        species = row["species"]
        direct = f"{state}::{species}"
        aggregate = f"{state}::HCO3- + CO3^2-"
        basis = ""
        if direct in scored_targets:
            identity = direct
            if source != "Jakobsen2005":
                assert math.isclose(
                    float(row["reported_value"]),
                    scored_targets[identity]["observed"],
                    abs_tol=1e-12,
                ), row
            basis = (
                "Amount ratio to analytical MEA"
                if source == "Jakobsen2005"
                else "Retained packet mole fraction"
            )
        elif (
            source == "Jakobsen2005"
            and species in {"HCO3-", "CO3^2-"}
            and aggregate in scored_targets
        ):
            identity = aggregate
            basis = "Component of combined bicarbonate and carbonate amount ratio to analytical MEA"
        else:
            identity = ""
        if identity:
            linked.add(identity)
            disposition, reason = "Evaluated", basis
        else:
            disposition = "Excluded"
            reason = {
                "active_v1": "No direct comparison target for this source state and species in the reported MEA route",
                "transferability_candidate": "Reserved composition or temperature transfer candidate outside the retained comparison declarations",
                "source_context_only": "Source context, including species outside the declared reaction model",
                "diagnostic_only_basis_unverified": "Raman denominator or source basis remains unverified",
            }[row["target_membership"]]
        yield dict(
            row, disposition=disposition, reason=reason, comparison_identity=identity
        )
    assert linked == scored_targets.keys(), scored_targets.keys() - linked


def property_rows(
    spec, point, props, templates, native_rows, packet, cp_rows, kim, arcis, vinjarapu
):
    mapping = point["parameters"]
    finished = set()
    for row in native_rows:
        if row["kind"] == "partial_pressure":
            continue
        group, identity = row["group"], row["identity"]
        source = identity.split("::")[0].split("_")[0]
        scale = 1
        if row["constructor"] == "addition_enthalpy":
            prop, unit, source, scale = (
                "Absorption enthalpy",
                "kJ/mol CO2",
                "Vinjarapu2024",
                -0.001,
            )
        elif group in ("common149", "restored species", "Jakobsen"):
            prop, unit = speciation_property(source), "mol/mol"
        elif group == "Cp":
            prop, unit, source = "Liquid Cp", "kJ/(kg K)", "Hilliard2008"
            scale = row["row"]["feed_amount_mol"] / (1000 * row["row"]["feed_mass_kg"])
        elif group in ("loaded density", "CO2-free density"):
            prop, unit = "Liquid density", "kg/m³"
            if group == "CO2-free density":
                source = "Amundsen2009"
                finished.add(identity.replace("AMU-DENS-", "Amundsen2009_state_"))
        elif group == "Kiepe":
            prop, unit, source = "CO2–water total pressure", "Pa", "Kiepe"
        elif group == "Cai":
            unit = "K" if row["kind"] == "temperature" else "mol/mol"
            prop, source = f"Cai {row['kind']}", "Cai"
        else:
            raise ValueError(f"Unclassified fitted property {group}")
        # properties.property_rows supplies solved Cai boiling temperatures to paired vapor rows.
        pred = props[identity]
        T = pred["T_K"]
        meta = dict(
            identity=identity,
            property=prop,
            subset=group,
            source=source,
            T_K=T,
            unit=unit,
            role="Original fitted",
            observed=pred["observed"] * scale,
        )
        if identity in vinjarapu:
            meta["locator"] = vinjarapu[identity]["source_row"]
        item = result(meta, pred)
        if item["predicted"] is not None:
            item["predicted"] *= scale
        if group == "Cp":
            finished.add((source, float(T), float(row["row"]["source_loading"]), "7.0"))
        finished.add(identity)
        yield item

    def retained(stem):
        return document(REPORTED / f"properties/{stem}.json.gz")

    display = retained("mea-comparisons")
    for old in display["density"]:
        if old["identity"] in finished:
            continue
        row = old["row"]
        (record,) = mea.density_records(spec, [row])
        pred = spec.prediction(record)
        yield result(
            dict(
                identity=row["id"],
                property="Liquid density",
                subset="Broad density",
                source=row["source"],
                T_K=float(row["T_K"]),
                unit="kg/m³",
                role="Held out",
                observed=float(row["observed_kg_m3"]),
            ),
            pred,
        )

    cp_used = {
        (
            old["row"]["source"],
            float(old["row"]["T_K"]),
            float(old["row"]["loading"]),
            old["row"]["MEA_molality"],
        )
        for old in display["heat_capacity"]
    }
    cp_seen = set()
    for row in cp_rows + [old["row"] for old in display["heat_capacity"]]:
        T, a = float(row["T_K"]), float(row["loading"])
        source, m, w = (
            row["source"],
            row["MEA_molality"],
            row["MEA_unloaded_mass_fraction"],
        )
        key = source, T, a, m
        if key in finished or (key, w) in cp_seen:
            continue
        cp_seen.add((key, w))
        records = list(mea.heat_capacity_records(spec, [row]))
        pred = refusal(
            "OutsideDeclaredDomain", "Source row flagged outside loading domain"
        )
        if records:
            pred = spec.prediction(records[0])
            if pred.get("value") is not None:
                pred["value"] /= records[0]["mass_to_mol"]
        yield result(
            dict(
                identity=f"{source}:{T:g}:{a:g}:{m or w}",
                property="Liquid Cp",
                subset="Broad Cp",
                source=source,
                T_K=T,
                loading=a,
                role="Held out",
                unit="kJ/(kg K)",
                observed=float(row["cp_kJ_kg_K"]),
                source_role=row["role"],
                display_population=key in cp_used,
            ),
            pred,
        )

    caloric = retained("caloric-and-species")
    species = {
        r["identity"]: r for r in caloric["species"] if r["identity"] not in finished
    }
    for observation in packet:
        targets = [q for q in observation["targets"] if q["identity"] in species]
        if not targets:
            continue
        references = [
            dict(
                target=q["identity"],
                kind="packet",
                quantity="species",
                observed=species[q["identity"]]["observed"],
                predicted=species[q["identity"]]["predicted"],
            )
            for q in targets
        ]
        for row, target in zip(
            mea.retained_state_targets(
                mapping,
                spec.model,
                dict(observation, targets=targets),
                references,
                reference_pressure_pa=mea.P_REF,
            ),
            targets,
            strict=True,
        ):
            source = target["source_identity"]
            yield result(
                dict(
                    identity=row["identity"],
                    property=speciation_property(source),
                    subset="Broad speciation",
                    source=source,
                    T_K=observation["request"]["temperature"]["value"],
                    role="Held out",
                    unit="mol/mol",
                    observed=row["observed"],
                ),
                dict(
                    row,
                    value=row["predicted"],
                    requested_tolerance_met=row["status"] == "Available",
                ),
            )
            del species[row["identity"]]
    assert not species, species

    for row in mea.reported_carbonate_shares(spec, display["carbonate_share"]):
        yield result(
            dict(
                identity=row["identity"],
                property="Carbonate carbon share",
                subset="Derived speciation diagnostic",
                source="Jakobsen2005",
                unit="mol/mol",
                role="Held out",
                observed=row["observed"],
            ),
            dict(
                row,
                requested_tolerance_met=row["status"] == "Available",
                message=row.get("cause"),
            ),
        )

    heat = retained("heat-comparison")["rows"]
    series = [
        ("Kim2007", kim),
        (
            "Arcis2011",
            [
                dict(
                    identity=r["id"],
                    T_K=float(r["T_K"]),
                    pressure=float(r["P_Pa"]),
                    previous_loading=0.0,
                    loading=float(r["loading"]),
                    observed=-float(r["observed_kJ_mol"]),
                )
                for r in arcis
                if r["source"] == "Arcis2011"
            ],
        ),
    ]
    retained_heat = [
        {
            "identity": row["record_id"],
            "source": row["source"],
            "T_K": row["T_K"],
            "pressure": heat["system_pressure_Pa"],
            "previous_loading": row["previous_loading"],
            "loading": row["loading"],
            "observed": row["observed_kJ_mol"],
            "loading_ceiling": heat["loading_ceiling"],
            "locator": vinjarapu[row["record_id"]]["source_row"]
            if row["source"] == "Vinjarapu2024"
            else row["record_id"],
        }
        for row in heat["rows"]
    ]
    covered = finished | {row["identity"] for row in retained_heat}
    table4 = [row for row in vinjarapu.values() if row["source_table"] == "Table 4"]
    # Admit the full source loading span to the existing bubble-pressure check.
    ceiling = max(float(row["CO2_loading_mol_per_mol_MEA"]) for row in table4)
    supplemental_heat = [
        dict(
            identity=row["record_id"],
            source="Vinjarapu2024",
            T_K=float(row["temperature_degC"]) + 273.15,
            pressure=float(row["system_pressure_bar"]) * 1e5,
            previous_loading=0.0,
            loading=float(row["CO2_loading_mol_per_mol_MEA"]),
            observed=float(row["dHint_kJ_per_mol_CO2_reported"]),
            loading_ceiling=ceiling,
            locator=row["source_row"],
        )
        for row in table4
        if row["record_id"] not in covered
    ]
    for source in ("Kim2014", "Vinjarapu2024"):
        series.append(
            (
                source,
                [
                    row
                    for row in retained_heat + supplemental_heat
                    if row["source"] == source
                ],
            )
        )
    for source, intervals in series:
        for row in mea.heat_intervals(spec, mapping, templates, intervals):
            available = row["status"] == "available"
            yield result(
                dict(
                    identity=row["identity"],
                    property="Absorption enthalpy",
                    subset=source,
                    source=source,
                    T_K=row["T_K"],
                    loading=row["loading"],
                    previous_loading=row["previous_loading"],
                    system_pressure_Pa=row["pressure"],
                    locator=row.get("locator", row["identity"]),
                    bubble_pressure_Pa=row["diagnostic"]
                    if row["status"] == "bubble_pressure_exceeded"
                    else None,
                    unit="kJ/mol CO2",
                    role="Held out",
                    observed=row["observed"],
                ),
                dict(
                    status="Available" if available else row["status"],
                    value=row["predicted"],
                    requested_tolerance_met=available,
                    message="Bubble pressure exceeds the experimental pressure"
                    if row["status"] == "bubble_pressure_exceeded"
                    else row["diagnostic"],
                ),
            )


def scored(row):
    return (
        row["status"] == "Available"
        and row["tolerance_met"]
        and row["predicted"] is not None
    )


def score(rows, matched):
    valid = [row for row in rows if scored(row)]
    comparable = [
        row for row in valid if (row["identity"], row.get("loading_rule")) in matched
    ]
    delta = [row["predicted"] - row["observed"] for row in comparable]
    errors = [
        100 * diff / row["observed"]
        for row, diff in zip(comparable, delta, strict=True)
        if row["observed"] != 0
    ]
    return dict(
        N=len(rows),
        converged=len(valid),
        matched=len(comparable),
        relative_N=len(errors),
        refusals=len(rows) - len(valid),
        status_counts=json.dumps(
            Counter(row["status"] for row in rows), sort_keys=True
        ),
        AARD_percent=statistics.fmean(map(abs, errors)) if errors else None,
        median_absolute_relative_error_percent=statistics.median(map(abs, errors))
        if errors
        else None,
        bias_percent=statistics.fmean(errors) if errors else None,
        MAE=statistics.fmean(map(abs, delta)) if delta else None,
        signed_error=statistics.fmean(delta) if delta else None,
    )


def summaries(rows, groupings):
    n = len({r["arm"] for r in rows})
    matched = {
        key
        for key, count in Counter(
            (r["identity"], r.get("loading_rule")) for r in rows if scored(r)
        ).items()
        if count == n
    }
    for dimension, labels in groupings.items():
        groups = defaultdict(list)
        for row in rows:
            label = labels(row)
            if label is not None:
                groups[row["arm"], label, row["unit"]].append(row)
        for (arm, label, unit), group in sorted(groups.items()):
            yield dict(
                arm=arm,
                dimension=dimension,
                band=label,
                unit=unit,
                **score(group, matched),
            )


def property_summaries(prop, supplemental):
    property_summary = list(
        summaries(
            prop,
            {
                "Property": lambda r: r["property"],
                "Subset": lambda r: f"{r['property']} | {r['subset']}",
                "Source": lambda r: f"{r['property']} | {r['source']}",
                "Source and temperature (K)": lambda r: (
                    f"{r['property']} | {r['source']} | {r['T_K']:.2f}"
                    if r["property"]
                    in ("Absorption enthalpy", "Liquid Cp", "Liquid density")
                    and r["T_K"] is not None
                    else None
                ),
            },
        )
    )
    property_summary += list(
        summaries(
            supplemental,
            {
                "Property": lambda r: r["quantity"],
                "Source": lambda r: f"{r['quantity']} | {r['source']}",
            },
        )
    )
    return property_summary


def hot_heat_summary(property_summary):
    bands = {
        "Absorption enthalpy | Kim2014 | 393.15",
        "Absorption enthalpy | Vinjarapu2024 | 393.15",
    }
    return [
        row
        for row in property_summary
        if row["dimension"] == "Source and temperature (K)" and row["band"] in bands
    ]


def main():
    wheel = verify()
    commit = engine_commit()
    assert commit.startswith("38fba6d4")
    route = route_for(mea.FIT_SETS["reported"])
    templates, expanded = mea.pressure_inputs(mea.PRESSURE_INPUTS)
    for path in mea.PRESSURE_INPUTS.values():
        resolved = input_path(path)
        FILES[resolved.relative_to(mea.ROOT).as_posix()] = hashlib.sha256(
            resolved.read_bytes()
        ).hexdigest()
    packet = mea.load_state_packet()["observations"]
    cp = csv_rows(CP)
    arcis = csv_rows(ARCIS)
    vinjarapu = {r["record_id"]: r for r in csv_rows(VINJARAPU)}
    canonical_species = csv_rows(SPECIATION)
    csv_rows(KIM["kim"])
    kim = list(
        mea.kim_intervals(KIM["kim"], KIM["heat_pressure"], KIM["loading_ceiling"])
    )
    pressure, prop, curves, total_checks = [], [], [], []
    coordinate_changes = {}
    anchor_ids = {"vle_obs_0119-pco2", "vle_obs_0038-pco2"}
    replay = {
        (row["arm"], row["identity"]): float(row["predicted_Pa"])
        for row in csv_rows(PROTOTYPES / "mea-loading-error/pressure.csv")
        if row["selected"] == "True" and row["identity"] in anchor_ids
    }
    anchor_checks = []
    for arm, point in endpoints():
        print(arm, flush=True)
        spec = route.bind(point)
        native = spec.inputs["observations"]["fitted"]
        fitted = {r["identity"]: r for r in native if r["kind"] == "partial_pressure"}
        if arm == "P0":
            inventory = pressure_inventory(fitted)
            targets = {r["identity"] for r in inventory}
            assert set(expanded) <= targets and set(fitted) <= targets
            prior_ids = set(expanded) | set(fitted)
            prior_ids |= {
                r["identity"]
                for r in inventory
                if r["prototype_disposition"] in ("used", "comparison only")
            }
            for name in ("off-window", "wagner", "expanded-pressure"):
                doc = document(REPORTED / f"properties/{name}.json.gz")
                for r in doc["rows"] + doc.get("hot_wagner", []):
                    identity = r["identity"]
                    if identity.startswith("off-window:"):
                        prior_ids.add(f"{identity.removeprefix('off-window:')}-pco2")
                    elif identity.startswith("Wagner2013:"):
                        prior_ids.add(identity)
            assert prior_ids <= targets, prior_ids - targets
            for row in inventory:
                row["prior_evaluation"] = row["identity"] in prior_ids
            original = parameter_values(point["parameters"])
        else:
            coordinate_changes[arm] = {
                key: value
                for key, value in parameter_values(point["parameters"]).items()
                if value != original[key]
            }

        first = next(iter(fitted.values()))
        for row in inventory:
            identity = row["identity"]
            if identity in anchor_ids:
                actual = pressure_prediction(
                    spec, first, templates, row, fitted.get(identity)
                )
                expected = replay[arm, identity]
                assert actual["requested_tolerance_met"] and math.isclose(
                    actual["value"], expected, rel_tol=1e-9
                ), (arm, identity, actual["value"], expected)
                anchor_checks.append(
                    dict(
                        arm=arm,
                        identity=identity,
                        expected_Pa=expected,
                        pinned_Pa=actual["value"],
                    )
                )
        pressure.extend(
            dict(arm=arm, **r)
            for r in pressure_rows(spec, inventory, templates, fitted)
        )
        print(f"{arm} pressure rows complete", flush=True)
        # Use the reported property dispatcher for fitted states and their paired temperatures.
        fitted_predictions = {
            r["identity"]: r for r in properties.property_rows(route, point)["rows"]
        }
        prop.extend(
            dict(arm=arm, **r)
            for r in property_rows(
                spec,
                point,
                fitted_predictions,
                templates,
                native,
                packet,
                cp,
                kim,
                arcis,
                vinjarapu,
            )
        )
        checks = document(REPORTED / "properties/bubble-checks.json.gz")["rows"]
        for row in mea.reference_bubbles(spec, checks):
            total_checks.append(dict(arm=arm, **row))
        curves.extend(dict(arm=arm, **r) for r in curve_rows(spec, templates, fitted))

    assert len(pressure) == len(
        {(r["arm"], r["identity"], r["loading_rule"]) for r in pressure}
    )
    assert len(prop) == len({(r["arm"], r["identity"]) for r in prop})
    for row in pressure + prop + curves:
        if row["status"] == "Available" and not row["tolerance_met"]:
            row["status"] = "ToleranceNotMet"
        if row.get("observed") and scored(row):
            row["signed_relative_error_percent"] = 100 * (
                row["predicted"] / row["observed"] - 1
            )
    primary = [
        r
        for r in pressure
        if r["quantity"] == "CO2 partial pressure" and r["loading_rule"] == "canonical"
    ]
    supplemental = [r for r in pressure if r["quantity"] != "CO2 partial pressure"]
    jou = [
        r
        for r in pressure
        if r["quantity"] == "CO2 partial pressure" and r["source"] == "Jou1995"
    ]
    different_jou = {
        r["identity"]
        for r in jou
        if r["loading_rule"] == "canonical"
        and r["alpha_gc"] is not None
        and not math.isclose(r["alpha_gc"], r["loading"], abs_tol=1e-12)
    }
    pressure_groups = {
        "Overall": lambda r: "All loaded MEA CO2 partial pressure",
        "Temperature (K)": lambda r: r["temperature_band"],
        "Temperature summary": lambda r: (
            "Other temperatures"
            if r["temperature_band"]
            not in {"≤313.15", "333.15", "353.15", "373.15", "393.15"}
            else None
        ),
        "Loading": lambda r: r["loading_band"],
        "Source": lambda r: r["source"],
        "Calibration role": lambda r: r["role"],
        "Source and role": lambda r: f"{r['source']} | {r['role']}",
        "Lifecycle": lambda r: r["lifecycle"],
        "Scope": lambda r: "Prior evaluated union" if r["prior_evaluation"] else None,
        "#450 window": lambda r: r["role"] if r["role"].startswith("Added") else None,
        "Process window": lambda r: (
            "Absorber"
            if (abs(r["T_K"] - 313.15) <= 2 or r["temperature_band"] == "333.15")
            and 0.20 <= r["loading"] <= 0.50
            else "Stripper"
            if r["temperature_band"] in ("373.15", "393.15")
            and 0.15 <= r["loading"] <= 0.45
            else None
        ),
    }
    mle = list(summaries(primary, pressure_groups))
    sensitivity = []
    for label in ("canonical", "GC first"):
        scope = [r for r in jou if r["loading_rule"] == label]
        pool = scope + [r for r in primary if r["source"] != "Jou1995"]
        grouped = list(
            summaries(
                scope,
                {
                    "Jou": lambda r: "All Jou",
                    "Dual-loading Jou": lambda r: (
                        "Changed loading"
                        if (
                            r["alpha_gc"] is not None
                            and (r["identity"] in different_jou)
                        )
                        else None
                    ),
                    "Jou temperature (K)": lambda r: r["temperature_band"],
                },
            )
        )
        grouped += list(
            summaries(
                pool, {"Overall": lambda r: "All loaded MEA CO2 partial pressure"}
            )
        )
        sensitivity.extend(dict(loading_rule=label, **r) for r in grouped)

    property_summary = property_summaries(prop, supplemental)
    species_disposition = list(speciation_disposition(canonical_species, prop))
    for name, rows in (
        ("pressure-rows.csv", pressure),
        ("pressure-summary.csv", mle),
        ("jou-sensitivity.csv", sensitivity),
        ("property-rows.csv", prop),
        ("property-summary.csv", property_summary),
        ("speciation-disposition.csv", species_disposition),
        ("isotherm-rows.csv", curves),
    ):
        write_csv(name, rows)
    (OUT / "summary.json").write_text(
        json.dumps(
            dict(
                engine_commit=commit,
                engine_sha256=wheel,
                input_sha256=FILES,
                coordinate_changes=coordinate_changes,
                inventories={
                    name: dict(Counter(r["arm"] for r in rows))
                    for name, rows in (
                        ("primary_pressure", primary),
                        ("auxiliary_pressure", supplemental),
                        ("properties", prop),
                        ("isotherms", curves),
                    )
                },
                speciation_source_dispositions=dict(
                    Counter(row["disposition"] for row in species_disposition)
                ),
                observation_status_counts={
                    arm: {
                        label: dict(
                            Counter(r["status"] for r in rows if r["arm"] == arm)
                        )
                        for label, rows in (
                            ("primary_pressure", primary),
                            ("auxiliary_pressure", supplemental),
                            ("properties", prop),
                            ("isotherms", curves),
                        )
                    }
                    for arm in ("P0", "PAS", "PAS-prime")
                },
                hot_heat=hot_heat_summary(property_summary),
                overall=[r for r in mle if r["dimension"] == "Overall"],
                bubble_checks=total_checks,
                prototype_pressure_checks=anchor_checks,
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()

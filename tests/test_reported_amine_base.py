"""The reported calibrations use the same fixed base at 100 kPa."""

import pytest

from analyses.amines import amp, dea, mdea, mea
from analyses.amines.fit import route_for
from analyses.amines.wheel import ROOT
from MEA.common.retained_results import read

MOVE = ROOT / "analyses/amines/results/move"
COMPONENTS = {"water", "carbon-dioxide", "bicarbonate-anion", "carbonate-anion", "hydronium-cation", "hydroxide-anion"}
WATER_PAIRS = {
    frozenset((other, "water")) for other in ("carbon-dioxide", "bicarbonate-anion", "carbonate-anion")
}
REACTIONS = {"R1", "R2", "R3"}


def coefficients(rows):
    return {row["identity"]: {field: row[field] for field in ("value", "reference_temperature", "temperature_law")
                              if field in row} for row in rows}


def shared_base(declaration):
    parameters = declaration["parameters"]
    species = {row["component_id"]: coefficients(row["coefficients"]) for row in parameters["components"]
               if row["component_id"] in COMPONENTS}
    pairs = {key: coefficients(row["coefficients"]) for row in parameters["pairs"]
             if (key := frozenset((row["component_id_a"], row["component_id_b"]))) in WATER_PAIRS}
    diameter_laws = {row["correlation_id"]: (row["form"], row["constant"], row["terms"])
                     for row in parameters["correlations"] if row["component_id"] == "water"}
    association = {}
    for edge in parameters["topology"]["edges"]:
        a, b = (edge[f"endpoint_{side}"] for side in ("a", "b"))
        if a["component_id"] in COMPONENTS and b["component_id"] in COMPONENTS:
            key = frozenset((site["component_id"], site["site_id"]) for site in (a, b))
            association[key] = {field: edge[field]["value"] for field in ("energy_over_k", "volume")}
    reactions = {row["name"]: {
        "correlation": {name: value for name, value in row["correlation"].items()
                        if name not in {"temperature_min", "temperature_max"}},
        "reference": row["reference"],
        "stoichiometry": {name: value for name, value in row["stoichiometry"].items() if value},
    } for row in declaration["reactions"]["aqueous"] if row["name"] in REACTIONS}
    assert species.keys() == COMPONENTS
    assert pairs.keys() == WATER_PAIRS
    assert reactions.keys() == REACTIONS
    assert diameter_laws and association
    assert all(row["reference"]["reference_pressure_pa"] == 100_000
               for row in declaration["reactions"]["aqueous"])
    return species, pairs, diameter_laws, association, reactions


@pytest.mark.parametrize("amine,module", [("mea", mea), ("dea", dea), ("mdea", mdea), ("amp", amp)])
def test_reported_fit_shares_exact_fixed_base(amine, module):
    fit = MOVE / amine / "reported/fit"
    selected = read(fit / "selection.json")["selected"]
    endpoint = read(fit / f"{selected}.json.gz")["endpoint"]
    base = shared_base(read(MOVE / "mea/reported/fit/A.json.gz")["endpoint"])
    assert shared_base(endpoint) == base
    assert shared_base(read(fit / "manifest.json.gz")["start_A_declaration"]) == base
    assert route_for(module.FIT_SETS["reported"]).fixed_reference_pressure_pa == 100_000

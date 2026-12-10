"""Standalone PZ duty and four-solid absorber checks for issue 454."""

import math
from importlib import import_module

from analyses.amines import fit, mdea
from analyses.amines.wheel import verify
from analyses.pz import pz

PROTOTYPES = "analyses.amines.results.prototype"


def evaluate(packet, solid_laws, water):
    hot = import_module(f"{PROTOTYPES}.epcsaft-high-t-caloric-reaction-unlock.study")
    benchmark = import_module("analyses.paper2.pz-heldout-benchmark.evaluate")
    fosbol = benchmark.FOSBOL
    pz_path = pz.ROOT / packet["round4"]["liquid_endpoint"]["path"]
    point = pz.load(pz_path)["endpoint"]
    declaration = mdea.FIT_SETS["reported"]
    donor, _ = fit.retained_endpoint(declaration)
    donor_spec = fit.route_for(declaration).bind(donor)
    with pz.route_context(retained_evaluation=True) as route:
        spec = route.bind(point)
        template = benchmark.template_for(spec, False)
        liquid = fosbol.from_spec(spec, point)
        liquid.laws.update(solid_laws["law_abc"])
        model = hot.SUITE["single"](dict(
            point=point, spec=spec, bubble_template=template,
            masses=liquid.masses, amine_id=pz.PZ,
        ))
        # PZ's retained declaration has no ideal-gas thermal record. Use the
        # shared donor's water and CO2 reference and #464's Joback PZ record.
        model["thermal_refs"] = [{"spec": donor_spec}]
        model["domains"] = {
            row["name"]: (row["correlation"]["temperature_min"], row["correlation"]["temperature_max"])
            for row in point["reactions"]["aqueous"]
        }
        hot.widen_model(model)
        pz_per_kg_water = 5.0 * liquid.masses[pz.PZ]
        weight = pz_per_kg_water / (1.0 + pz_per_kg_water)
        hot.SUITE["TPD"].clear()
        duties, bubbles, calorics = hot.screen(model, {pz.PZ: weight}, "PZ Round 4", water)
        tpd = list(hot.SUITE["TPD"])
        if len(tpd) != 7 or len(duties) != 3:
            raise ValueError("PZ duty endpoint census changed")

        # Retain the rich and three solvent feeds after cooling the stripper
        # lean compositions. Fosbøl uses mol CO2/mol alkalinity, half the
        # loading in the duty calculation (mol CO2/mol PZ).
        conditions = [("rich", None, duties[0]["alpha_rich"])]
        conditions.extend(("lean", row["T_strip_K"], row["alpha_lean"]) for row in duties)
        saturation = []
        for label, strip_t, alpha in conditions:
            row = dict(endpoint=label, T_strip_K=strip_t, T_K=hot.ABS, P_Pa=fosbol.P, alpha=alpha)
            if alpha is None:
                saturation.append(dict(row, status="no pressure root"))
                continue
            result, logq_decades = liquid.solve(hot.ABS, weight, alpha=alpha / 2)
            si = {name: value - fosbol.log_k(liquid.laws[name], hot.ABS) / math.log(10)
                  for name, value in logq_decades.items()}
            limiting = max(si, key=si.get)
            saturation.append(dict(
                row, SI_decades=si, limiting_solid=limiting, max_SI_decades=si[limiting],
                saturated=[name for name, value in si.items() if value >= 0.0],
                max_row_residual=hot.BASE["max_abs_residual"](result),
                status="available" if result.requested_tolerance_met else result.message,
            ))
    return dict(
        wheel_sha256=verify(), mol_PZ_per_kg_water=5.0, PZ_unloaded_mass_fraction=weight,
        loading_basis="mol CO2/mol PZ",
        duty=duties, solid_saturation=saturation, tpd=tpd, bubbles=bubbles, calorics=calorics,
    )

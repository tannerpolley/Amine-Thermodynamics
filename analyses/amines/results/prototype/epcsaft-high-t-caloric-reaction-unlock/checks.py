"""Property and admission checks independent of duty and observation runs."""

import math
import warnings

import epcsaft

from study import BASE, CO2, HERE, PZ, SUITE, W, write_csv, cesar_model, pure, thermal_record


def check_pz(models):
    donor = cesar_model(models)
    components = [c for c in donor["params"].component_ids if not
                  ("aminomethylpropanol" in c or c.startswith("amp-"))]
    params = epcsaft.Parameters.from_mapping(donor["mapping"], components=components)
    pz = dict(params=params, mapping=donor["mapping"], thermal_refs=donor["thermal_refs"])
    thermal = thermal_record(pz)
    mixture = epcsaft.Mixture(params, thermochemistry=thermal)
    pure_pz = pure(pz, PZ, thermal)
    with warnings.catch_warnings(record=True) as caught:
        gas = pure_pz.state(500, P=1000, phase="vapor", derived_properties=True)
    assert gas.total_enthalpy is not None and gas.total_isobaric_heat_capacity > 0
    SUITE["dump"](HERE / "pz_gas_500K.json", dict(
        T_K=500., P_Pa=1000., total_H_J_mol=gas.total_enthalpy,
        ideal_Cp_J_mol_K=gas.total_isobaric_heat_capacity-gas.residual_isobaric_heat_capacity,
        warnings=SUITE["warning_text"](caught)))

    # Concepción et al. (2023) Table 8, 10.01 wt % PZ at 0.100 MPa.
    # Use the neutral liquid branch for this bulk comparison.
    fractions = {PZ: .1001, W: .8999}
    feed = {cid: fraction/donor["masses"][cid] for cid, fraction in fractions.items()}
    binary = epcsaft.Parameters.from_mapping(donor["mapping"], components=[W, PZ])
    neutral = dict(pz, params=binary)
    neutral_liquid = epcsaft.Mixture(binary, thermochemistry=thermal_record(neutral))
    rows = []
    for t, observed in ((313.15, 4.066), (333.15, 4.167), (353.15, 4.205)):
        with warnings.catch_warnings(record=True) as caught:
            state = neutral_liquid.state(t, P=1e5, x={k: n/sum(feed.values()) for k, n in feed.items()},
                                         phase="liquid", derived_properties=True)
        cp = state.total_isobaric_heat_capacity*sum(feed.values())/1000
        rows.append(dict(T_K=t, P_MPa=.1, w_PZ=.1001, observed_kJ_kg_K=observed,
                         predicted_kJ_kg_K=cp, relative_error=cp/observed-1,
                         warnings=SUITE["warning_text"](caught)))
    write_csv(HERE / "pz_aqueous_cp.csv", rows)

    # Keep only the water/CO2/PZ support, preserving the adopted PZ equations.
    active = set(components)
    donor["reactions"] = [r for r in donor["reactions"] if set(r["stoichiometry"]) <= active]
    ref = donor["neutral_ref"]
    ratios = {k: v for k, v in ref["solute_molality_ratios"].items() if k in active}
    z = {c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
         for c in donor["mapping"]["components"]}
    cats = [k for k in ratios if k != "hydronium-cation" and z[k] > 0]
    cation_ratio = -sum(z[k]*v for k, v in ratios.items() if k not in cats)/sum(z[k] for k in cats)
    ratios.update(dict.fromkeys(cats, cation_ratio))
    assert abs(sum(z[k]*v for k, v in ratios.items())) < 1e-14
    donor.update(params=params, neutral_ref=dict(ref, solute_molality_ratios=ratios), a1=PZ, a2=W)
    SUITE["dump"](HERE / "pz_reaction_declarations.json", donor["reactions"])
    rows = []
    for t in (303.15, 423.15):
        with warnings.catch_warnings(record=True) as caught:
            problem = BASE["make_blend_bubble"](donor, t, {W: 50., PZ: 1., CO2: .25}, 1e4)
            problem.phases[1].support = [W, CO2, PZ]
            result = BASE["solve_with_fallback"](mixture, problem)
        rows.append(dict(T_K=t, requested_tolerance_met=result.requested_tolerance_met,
                         P_kPa=result.pressure/1000 if math.isfinite(result.pressure) else None,
                         message=result.message, max_row_residual=BASE["max_abs_residual"](result),
                         warnings=SUITE["warning_text"](caught)))
    write_csv(HERE / "pz_reaction_probe.csv", rows)


if __name__ == "__main__":
    print(SUITE["verify"](), flush=True)
    check_pz(SUITE["load_models"]())

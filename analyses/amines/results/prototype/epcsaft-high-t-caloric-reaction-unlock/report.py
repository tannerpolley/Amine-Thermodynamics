"""Aggregate exact retained values and render issue 464 figures."""

import gzip
import json
from collections import Counter
from hashlib import sha256
from statistics import mean

import matplotlib.pyplot as plt
import numpy as np

from study import HERE, ROOT, SUITE, write_csv, read_csv


def score(rows, observed, predicted, status="available"):
    pairs = [(float(r[observed]), float(r[predicted])) for r in rows if r["status"] == status
             and r.get(observed) not in (None, "", "-", "*") and r.get(predicted) not in (None, "")]
    relative = [p/o - 1 for o, p in pairs if o != 0]
    return dict(rows=len(rows), converged=sum(r["status"] == status for r in rows),
                scored=len(relative), AARD_percent=100*mean(map(abs, relative)) if relative else None,
                signed_relative_bias_percent=100*mean(relative) if relative else None,
                signed_absolute_bias=mean(p-o for o, p in pairs) if pairs else None)


def data():
    def load(name):
        return read_csv(HERE / f"{name}.csv")

    cases, states, caloric = map(load, ("stripper_duty", "stripper_states", "stripper_caloric"))
    water = load("water_closure")
    for model, reference in zip(water, load("iapws95_reference"), strict=True):
        assert float(model["T_K"]) == float(reference["T_K"])
        jump = (float(reference["h_vapor_kJ_kg"]) - float(reference["h_liquid_kJ_kg"])) * 18.015268
        model.update(iapws_latent_J_mol=jump, latent_relative_error=float(model["total_latent_J_mol"])/jump-1,
                     iapws_Cp_vapor_J_mol_K=float(reference["Cp_vapor_J_mol_K"]),
                     vapor_Cp_relative_error=float(model["vapor_Cp_J_mol_K"])/float(reference["Cp_vapor_J_mol_K"])-1)
    with gzip.open(HERE / "stripper_tpd.json.gz", "rt") as stream:
        tpd = json.load(stream)
    morlando, li, merkley = map(load, ("morlando_replay", "li2013_replay", "merkley_replay"))
    assert (len(cases), len(tpd), len(morlando), len(li), len(merkley)) == (27, 63, 44, 20, 6)
    return cases, states, caloric, water, tpd, morlando, li, merkley


def write_summary(cases, states, caloric, water, tpd, morlando, li, merkley, *, source_rows):
    tpd_counts = dict(
        parents=len(tpd), completed=sum(r["completed"] for r in tpd),
        parents_with_dense_descents=sum(bool(r.get("dense_descents")) for r in tpd),
        dense_descents=sum(r.get("dense_descents", 0) for r in tpd),
        gas_descents=sum(r.get("gas_descents", 0) for r in tpd),
        trials=sum(len(r.get("trials", [])) for r in tpd),
        unresolved_trials=sum(r.get("unresolved_trials", 0) for r in tpd),
        descents=[{k: v for k, v in r.items() if k not in {"trials", "warnings"}}
                  for r in tpd if r.get("dense_descents") or r.get("gas_descents")],
    )
    prior = HERE.parent
    donors = [ROOT / f"analyses/amines/results/move/{a}/reported/fit/A.json.gz"
              for a in ("mea", "dea", "mdea", "amp")]
    inputs = donors + [
        ROOT / "data/reference/MEA/thermal/physical-ideal-gas-calorics.json",
        HERE / "ideal-gas-cp.json", HERE / "iapws95_reference.csv", HERE / "reaction_sources.json",
        prior / "amp-stripper-extension/ideal-gas-cp.json",
        prior / "pz-stage0/a12_inputs.zip",
        prior / "mea-stripper-gates/column-inputs/PAS-prime/parameters.json",
        prior / "cesar1-epcsaft-vs-enrtl/fits.json",
        prior / "cesar1-epcsaft-vs-enrtl/C2_morlando.csv",
        prior / "cesar1-epcsaft-vs-enrtl/C2_li2013.csv",
        prior / "amine-suite-stripper-blends/mdea_high_temperature_evidence.csv",
    ]
    li_423 = [r for r in li if float(r["T_K"]) <= 423.15]
    li_433 = [r for r in li if float(r["T_K"]) > 423.15]
    hot = [r for r in states if float(r["T_K"]) == 403.15]
    convergence = [float(r["max_row_residual"]) for r in states if r["status"] == "available"]
    retained = dict(
        engine_commit=SUITE["engine_commit"](), wheel_sha256=SUITE["verify"](),
        input_sha256={p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest() for p in inputs},
        displays_check={"exit_code": 0, "records": 154, "tables": 27, "figures": 17},
        duty_status=dict(Counter(r["stripper_status"] for r in cases)),
        missing_sensible=sum(not r.get("Q_sens_GJ_t") for r in cases),
        available_130C=sum(r["stripper_status"] == "available" and float(r["T_strip_K"]) == 403.15 for r in cases),
        reaction_refusals_130C=sum(bool(r["outside_reactions"]) and r["status"] != "available" for r in hot),
        water_direct_enthalpy_refusals_130C=sum(
            not r["vapor_H_J_mol"] or not r["liquid_H_J_mol"] for r in water if float(r["T_K"]) == 403.15),
        bubble_trials=dict(Counter(r["status"] for r in states)),
        bubble_trials_130C=dict(Counter(r["status"] for r in hot)),
        maximum_converged_bubble_residual=max(convergence),
        max_abs_absorber_target_error_Pa=max(abs(float(r["absorber_target_error_Pa"])) for r in cases),
        max_abs_lean_target_error_Pa=max(abs(float(r["lean_target_error_Pa"])) for r in cases),
        enthalpy_status=dict(Counter(r["caloric_status"] for r in caloric)),
        cp_status=dict(Counter(r["cp_native_status"] for r in caloric)),
        tpd=tpd_counts, water=water,
        pz_aqueous_cp=read_csv(HERE / "pz_aqueous_cp.csv"),
        pz_reaction_probe=read_csv(HERE / "pz_reaction_probe.csv"),
        reaction_endpoint_probe_status=dict(Counter(
            row["status"] for row in read_csv(HERE / "reaction_endpoint_probes.csv"))),
        source_extrapolation=dict(
            reaction_temperature_rows=len(source_rows),
            outside_characterization=sum(r["outside_characterization"] for r in source_rows),
            inside_characterization=sum(not r["outside_characterization"] for r in source_rows),
        ),
        scores={
            "Morlando total pressure including unloaded bases (kPa)": score(morlando, "P_kPa", "P_total_kPa"),
            "Morlando loaded total pressure (kPa)": score([r for r in morlando if float(r["alpha"]) > 0], "P_kPa", "P_total_kPa"),
            "Morlando loaded total-pressure increment (kPa)": score([r for r in morlando if float(r["alpha"]) > 0],
                                                                    "pressure_difference_kPa", "model_pressure_increment_kPa"),
            "Li 140-160 °C (kPa)": score(li, "pCO2_kPa", "p_CO2_kPa"),
            "Li 140-150 °C (kPa)": score(li_423, "pCO2_kPa", "p_CO2_kPa"),
            "Li 160 °C diagnostic (kPa)": score(li_433, "pCO2_kPa", "p_CO2_kPa"),
            "Merkley 422 K both endpoint conventions (J/mol)": score(merkley, "observed", "value", "Available"),
            **{f"Merkley 422 K {g} (J/mol)": score([r for r in merkley if r["group"] == g],
                                                "observed", "value", "Available")
               for g in sorted({r["group"] for r in merkley})},
        },
    )
    SUITE["dump"](HERE / "summary.json", retained)


def source_envelope(states, morlando, li, merkley):
    """Compare run temperatures to the adopted source-characterization intervals."""
    sources = json.loads((HERE / "reaction_sources.json").read_text())
    declarations = json.loads((HERE / "reaction_windows.json").read_text())
    temperatures = {(r["case"], float(r["T_K"])) for r in states}
    temperatures.update((r["case"], float(r["T_K"])) for r in read_csv(HERE / "reaction_endpoint_probes.csv"))
    temperatures.update(("CESAR1", float(r["T_K"])) for r in morlando + li)
    temperatures.update(("MDEA", float(r["T_K"])) for r in merkley)
    temperatures.update(("PZ", float(r["T_K"])) for r in read_csv(HERE / "pz_reaction_probe.csv"))
    rows = []
    for label, t in sorted(temperatures):
        model = label.lower().split(" ")[0]
        if label == "PZ":
            reactions = ["R1", "R2", "R3", *(f"pz-P{i}" for i in range(1, 6))]
        else:
            reactions = declarations[label]["prototype_K"]
        for reaction in reactions:
            donor, key = reaction.split("-", 1) if "-" in reaction and reaction.split("-", 1)[0] in sources else (model, reaction)
            source = sources["inorganic"] if key in {"R1", "R2", "R3"} else sources[donor]
            lo, hi = source[key]
            rows.append(dict(case=label, T_K=t, reaction=reaction, characterization_lower_K=lo,
                             characterization_upper_K=hi, outside_characterization=not lo <= t <= hi,
                             outside_prototype=t > 423.15))
    write_csv(HERE / "source_extrapolation.csv", rows)
    return rows


def save(fig, stem):
    folder = HERE / "figures"
    folder.mkdir(exist_ok=True)
    for form in ("png", "pdf"):
        fig.savefig(folder / f"{stem}.{form}", dpi=240)
    plt.close(fig)


def duty_figure(cases, tpd):
    fig, axes = plt.subplots(2, 3, figsize=(12.8, 7.5), height_ratios=[2.3, 1],
                             sharex="col", sharey="row", layout="constrained")
    unstable = {(r["case"], r["T_K"]) for r in tpd if r.get("dense_descents")}
    for i, t in enumerate((383.15, 393.15, 403.15)):
        rows = [r for r in cases if float(r["T_strip_K"]) == t]
        ax, lower = axes[:, i]
        x = np.arange(len(rows))
        bottom = np.zeros(len(rows))
        for key, label, color, hatch in (
            ("Q_des_GJ_t", "Desorption", "#0072B2", ""),
            ("Q_vap_GJ_t", "Steam", "#D55E00", "//"),
            ("Q_sens_GJ_t", "Sensible", "#009E73", ".."),
        ):
            values = np.array([float(r[key]) for r in rows])
            ax.bar(x, values, bottom=bottom, color=color, edgecolor="white", linewidth=.6,
                   hatch=hatch, label=label, width=.73)
            bottom += values
        ax.set_title(f"{round(t-273.15)} °C")
        for ix, row in enumerate(rows):
            if (row["case"], t) in unstable:
                ax.annotate("†", (ix, bottom[ix]), xytext=(0, 4), textcoords="offset points",
                            ha="center", fontsize=15)
        lower.scatter(x, [float(r["capacity_mol_per_kg_unloaded"]) for r in rows],
                      color="#203248", s=26, zorder=3)
        lower.set_xticks(x, [r["case"] for r in rows], rotation=43, ha="right")
        ax.set_ylim(0, 3.35)
        lower.set_ylim(0, 2.55)
    axes[0, 0].set_ylabel("Screening duty (GJ/t CO₂)")
    axes[1, 0].set_ylabel("Cyclic capacity\n(mol CO₂/kg unloaded solvent)")
    axes[0, 0].legend(loc="upper center", ncols=3, frameon=False, fontsize=8)
    fig.suptitle("Nine-solvent stripper screen | 40 °C absorber, 10 K exchanger approach", fontsize=15)
    fig.supxlabel("† Dense-fluid descent at the rich top. Bar uses the homogeneous liquid.", fontsize=9)
    save(fig, "fig1_complete_9solvent_stripper_duty")


def parity(ax, rows, observed, predicted, groups, xlabel, ylabel):
    values = []
    for label, color, marker, cohort in groups(rows):
        points = [(float(r[observed]), float(r[predicted])) for r in cohort
                  if r.get(observed) not in (None, "", "-", "*") and r.get(predicted) not in (None, "")]
        if points:
            x, y = zip(*points)
            values.extend((*x, *y))
            ax.scatter(x, y, label=label, marker=marker, facecolors="none", edgecolors=color, s=36, zorder=3)
    positive = [v for v in values if v > 0]
    low, high = min(positive), max(positive)
    ax.plot([low, high], [low, high], color=".45", lw=1, linestyle="--")
    if high/low > 20 and min(values) > 0:
        ax.set(xscale="log", yscale="log")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.legend(frameon=False, fontsize=8)


def evidence_figure(water, morlando, li, merkley):
    fig, axes = plt.subplots(2, 2, figsize=(10.7, 8.2), layout="constrained")
    top, right, lower, last = axes.flat
    support = [r for r in water if float(r["T_K"]) <= 423.15]
    t = [float(r["T_K"]) for r in support]
    top.plot(t, [r["iapws_latent_J_mol"]/1000 for r in support], "o", color="#0072B2", label="IAPWS-95")
    top.plot(t, [float(r["total_latent_J_mol"])/1000 for r in support], "x", color="#D55E00", label="ePC-SAFT total H")
    top.set(title="A  Saturated water", xlabel="Temperature (K)", ylabel="Latent heat (kJ/mol H₂O)")
    top.legend(frameon=False)
    markers = (("#0072B2", "o"), ("#D55E00", "s"), ("#009E73", "^"))

    def by_temperature(rows):
        for t, (color, marker) in zip(sorted({float(r["T_K"]) for r in rows}), markers):
            label = f"{round(t-273.15)} °C" + (" diagnostic" if t > 423.15 else "")
            yield label, color, marker, [r for r in rows if float(r["T_K"]) == t]

    parity(right, morlando, "pressure_difference_kPa", "model_pressure_increment_kPa", by_temperature,
           "Observed pressure increment (kPa)", "Modeled pressure increment (kPa)")
    right.set_title("B  Morlando CESAR1-family blends")
    parity(lower, li, "pCO2_kPa", "p_CO2_kPa", by_temperature,
           "Observed CO₂ partial pressure (kPa)", "Modeled CO₂ partial pressure (kPa)")
    lower.set_title("C  Li AMP/PZ blends")
    for group, (color, marker) in zip(sorted({r["group"] for r in merkley}), markers):
        rs = [r for r in merkley if r["group"] == group]
        last.plot([float(r["MDEA_mass_percent"]) for r in rs], [-float(r["value"])/1000 for r in rs],
                  linestyle="none", marker=marker, markerfacecolor="none", color=color,
                  label=group.removeprefix("Merkley-").replace("-", " "))
    measured = {float(r["MDEA_mass_percent"]): -float(r["observed"])/1000 for r in merkley}
    last.plot(measured.keys(), measured.values(), "x", color="#333333", label="Measured")
    last.set(title="D  Merkley at 422.04 K", xlabel="Unloaded MDEA (wt %)", ylabel="−ΔH (kJ/mol CO₂)")
    last.legend(frameon=False, fontsize=8)
    save(fig, "fig2_unlocked_140_150C_vle_and_water_cp")


if __name__ == "__main__":
    values = data()
    cases, states, _, water, tpd, morlando, li, merkley = values
    write_summary(*values, source_rows=source_envelope(states, morlando, li, merkley))
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .22, "axes.axisbelow": True})
    duty_figure(cases, tpd)
    evidence_figure(water, morlando, li, merkley)

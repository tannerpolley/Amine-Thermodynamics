"""Make matched-campaign scores and retain all calculation dispositions."""

from collections import Counter
from hashlib import sha256

from study import HERE, fit, rows, verify
from analyses.amines.wheel import engine_commit


def score(data, observed, predicted):
    errors, relative = [], []
    for row in data:
        actual, model = observed(row), predicted(row)
        if actual is not None and model is not None:
            errors.append(model-actual)
            if actual:
                relative.append(abs((model-actual)/actual))
    return dict(attempted=len(data), scored=len(errors), unscored=len(data)-len(errors),
                aard_pct=100*sum(relative)/len(relative) if relative else None,
                mae=sum(map(abs,errors))/len(errors) if errors else None,
                bias=sum(errors)/len(errors) if errors else None)


def number(row, key, scale=1):
    value = row.get(key)
    return float(value)*scale if value not in (None,"") else None


def by_field(data, observation, prediction, *, observed_scale=1, prediction_scale=1):
    return score(data, lambda r: number(r,observation,observed_scale), lambda r: number(r,prediction,prediction_scale))


def evaluate_arm(arm):
    native = fit.read(HERE / f"{arm}-fit-replay.json.gz")
    select = lambda groups: [r for r in native if r["group"] in groups]
    hot = rows(f"{arm}-hot-vle.csv")
    partial = rows(f"{arm}-partial-vle.csv")
    morlando = rows(f"{arm}-morlando.csv")
    heat = rows(f"{arm}-digitized-heat.csv")
    cp = rows(f"{arm}-liquid-cp.csv")
    envelope = rows(f"{arm}-envelope.csv")
    ice = rows(f"{arm}-ice.csv")
    phases = fit.read(HERE/f"{arm}-phase.json.gz")
    duty = rows(f"{arm}-duty.csv")
    phase_trials = [t for r in phases for t in r.get("trials",[])]
    descents = []
    for row in phases:
        resolved = [t for t in row.get("trials",[]) if t["descent"]]
        if resolved:
            strongest = min(resolved,key=lambda t: t["quantities"]["split_delta_g_over_rt"])
            q = strongest["quantities"]
            descents.append(dict(T_K=row["T_K"], w_AMP=row["w_AMP"], alpha=row["alpha"],
                                 pressure_Pa=row["P_Pa"], trials=len(resolved),
                                 tpd_over_rt=q["tpd_over_rt"], split_delta_g_over_rt=q["split_delta_g_over_rt"],
                                 split_error_estimate_over_rt=q["split_error_estimate_over_rt"]))
    a1_heat_fit_ids = {r["identity"] for r in fit.read(HERE/"A1-fit-replay.json.gz")
                       if r["group"]=="hartono-2021-incremental-heat" and r["role"]=="fitted"}
    benchmark = {
        "hartono_2021_total": by_field(select({"loaded-pressure","hartono-2021-supplemental"}),"observed","value"),
        "hartono_2021_hot_total": dict(by_field(select({"hartono-2021-supplemental"}),"observed","value"),
                                       role="fitted" if arm=="A0" else "hot-holdout"),
        "hartono_2020_total": by_field(hot,"P_total_kPa","P_Pa",prediction_scale=.001),
        "hartono_2020_total_373_393": by_field([r for r in hot if float(r["T_K"])>=373],"P_total_kPa","P_Pa",prediction_scale=.001),
        "hartono_2020_pCO2": by_field(partial,"p_CO2_kPa","p_CO2_Pa",prediction_scale=.001),
        "tong_2012_total": by_field(select({"tong","tong-baseline"}),"observed","value"),
        "kundu_pCO2": by_field(select({"kundu"}),"observed","value"),
        "ciftja_nmr_carbamate": by_field(select({"nmr"}),"observed","value"),
        "hartono_2021_heat": by_field(select({"hartono-2021-incremental-heat"}),"observed","value",observed_scale=.001,prediction_scale=.001),
        "hartono_2021_heat_a1_fit_cohort": dict(by_field(
            [r for r in select({"hartono-2021-incremental-heat"}) if r["identity"] in a1_heat_fit_ids],
            "observed","value",observed_scale=.001,prediction_scale=.001),
            role="comparison" if arm=="A0" else "fitted"),
        "morlando_2025_total": by_field([r for r in morlando if float(r["alpha"])>0],"P_total_kPa","P_Pa",prediction_scale=.001),
        "morlando_2025_delta_P": by_field(morlando,"p_CO2_kPa","predicted_delta_P_Pa",prediction_scale=.001),
        "morlando_2025_heat": by_field([r for r in morlando if r["minus_dH_kJ_mol"]],"minus_dH_kJ_mol","predicted_minus_dH_kJ_mol"),
        "mehdizadeh_differential_heat": by_field([r for r in heat if r["id"].startswith("mehdizadeh")],"minus_dH_kJ_mol","dH_abs_kJ_mol",prediction_scale=-1),
        "cp_loaded": by_field([r for r in cp if float(r["alpha"])>0],"cp_kJ_kg_K","Cp_eq_kJ_kg_K"),
        "cp_unloaded": by_field([r for r in cp if float(r["alpha"])==0],"cp_kJ_kg_K","Cp_eq_kJ_kg_K"),
        "ice": by_field(ice,"T_K","predicted_K"),
    }
    return dict(benchmark=benchmark, duty=duty, phase=dict(
        parents=len(phases), completed=sum(r["status"]=="completed" for r in phases),
        no_resolved_descent=sum(r.get("no_descent")==True for r in phases),
        unresolved_parents=sum(r["status"]!="completed" for r in phases),
        trial_evidence=Counter(t["evidence"] for t in phase_trials), descents=descents),
        envelope=dict(rows=len(envelope), bubble=Counter(r["status"] for r in envelope),
                      cp=Counter(r.get("liquid_Cp_status","unavailable") for r in envelope),
                      h=Counter(r.get("liquid_H_status","unavailable") for r in envelope)),
        cp_original=Counter(r["original_caloric_status"] for r in cp),
        native_records=len(native), native_available=sum(r["status"]=="Available" and r["requested_tolerance_met"] for r in native))


def main():
    source_files = ["hartono-2020-hot-vle.csv","hartono-2020-partial-vle.csv","hartono-2021-heats.csv",
                    "morlando-2025-table2.csv","mehdizadeh-2013-figure6.csv","liquid-cp.csv",
                    "kim-2011-pka.csv","loaded-solid-observations.csv","ideal-gas-cp.json"]
    sources = {name: dict(sha256=sha256((HERE/name).read_bytes()).hexdigest(),
                          rows=len(rows(name)) if name.endswith(".csv") else None) for name in source_files}
    starts = []
    for i in (1,2,3):
        start = fit.read(HERE/f"A1-start-{i}.json.gz")
        run = start["report"]
        starts.append(dict(start=i, initialization=start.get("initialization", ["reported A0", "perturbed A0"][i-1] if i<3 else None),
                           status=run["status"], initial_cost=run["initial_cost"],
                           final_cost=run["final_cost"], replay_cost=start["replay"]["cost"],
                           retained_rows=start["replay"]["attempted"], refused_rows=start["replay"]["refused"],
                           iterations=run["iterations"], fingerprint=fit.fingerprint(start["endpoint"])))
    report = dict(engine_commit=engine_commit(), engine_sha256=verify(), sources=sources, starts=starts,
                  selected_start=fit.read(HERE/"selection.json")["start"],
                  arms={arm:evaluate_arm(arm) for arm in ("A0","A1")})
    report["enrtl_AARD_percent"] = {
        "Hartono 2020": {"hartono_2020_total": 14.5, "hartono_2020_pCO2": 27.1},
        "Yi 2024": {"hartono_2020_total":16.1,"hartono_2020_pCO2":23.7,"tong_2012_total":8.0,
                    "total_pressure_published_pool":12.1,"pCO2_published_pool":18.9,"heat_published_pool":6.5},
        "Morlando 2025": {"hartono_2021_total":10.0,"hartono_2020_total":12.9,"hartono_2020_pCO2":20.7,
                          "tong_2012_total":8.4,"morlando_2025_total":12.1,"morlando_2025_heat":11.5,
                          "total_pressure_published_pool":10.4,"pCO2_published_pool":20.7},
    }
    fit.save(HERE/"summary.json",report)


if __name__ == "__main__":
    main()

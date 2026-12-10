from analyses.amines import dea, mdea
from analyses.amines.fit import retained_endpoint, route_for
from analyses.amines.phase import SuppliedTrials, measured_search_class, native_search, search_class, states
from analyses.amines.phase_completion import FINITE_NEGATIVE, bind_worker, replay_search, trial_bank
from analyses.amines.wheel import ROOT, evaluates
from analyses.amines.records import RESULTS, read

MOVE = RESULTS / "move"


def selected(design, amine):
    return retained_endpoint(design | {"retained": MOVE / amine / "reported/fit"})


def test_classify_held_mea_measured_searches_without_solving():
    measured = RESULTS / "mea/reported/phase/measured"
    rows = [row for path in sorted(measured.glob("*.json.gz")) for row in read(path)]
    assert rows
    for row in rows:
        expected = "descent" if row["witnesses"] else "searched, no instability" if row["available"] else "unavailable"
        assert measured_search_class(row) == expected, row["identity"]


def test_supplied_mdea_trial_detects_descent_when_optimized_search_is_unavailable():
    design = mdea.FIT_SETS["reported"]
    point, _ = selected(design, "mdea")
    route = route_for(design)
    spec = route.bind(point)
    key = "comparison:157:problem"
    (state,) = (q for q in states(route, spec) if q["key"] == key)
    retained = read(MOVE / "mdea/reported/phase/declared.json.gz")
    assert evaluates(retained["wheel"])
    (row,) = (q for q in retained["rows"] if q["key"] == key)
    bank = read(ROOT / "analyses/mdea_mea_workflow/results/retransfer-343/binary-penalty/split-record.json")
    supplied = SuppliedTrials(spec, bank["trials"] + bank["supplied_trials"])
    result = native_search(route, spec, state, supplied=supplied)["search"]
    assert result["status"] == row["status"]
    assert result["optimized_available"] == row["optimized_available"] is False
    error = min(t["quantities"]["arithmetic_error_estimate_over_rt"] for t in row["supplied_trial_evidence"])
    assert abs(result["supplied_minimum_tpd"] - row["supplied_minimum_tpd"]) <= error
    assert search_class(result) == "descent"


def test_mdea_carbon_free_parent_excludes_carbon_bearing_supplied_trials():
    design = mdea.FIT_SETS["reported"]
    point, _ = selected(design, "mdea")
    route = route_for(design)
    spec = route.bind(point)
    key = "fit:85:initial"
    (state,) = (row for row in states(route, spec) if row["key"] == key)
    retained = read(RESULTS / "mdea/reported/phase/MDEA/screen/selected/declared/summary.json.gz")
    (row,) = (row for row in retained["rows"] if row["key"] == key)
    bank = read(ROOT / "analyses/mdea_mea_workflow/results/retransfer-343/binary-penalty/split-record.json")
    from analyses.amines.phase import _bind_search, _search

    _bind_search(route, point, bank["trials"] + bank["supplied_trials"])
    result = _search(state)["search"]
    assert result["optimized_available"]
    assert result["supplied_trial_counts"] == {
        "available": row["supplied_trial_counts"]["available"],
        "unavailable": 0,
        "not_applicable": row["supplied_trial_counts"]["unavailable"],
    }
    assert search_class(result) == "searched, no instability"


def test_mdea_capped_phase_search_completes_outside_caloric_range():
    design = mdea.FIT_SETS["reported"]
    point, _ = selected(design, "mdea")
    route = route_for(design)
    key = "comparison:362:cap"
    (state,) = (row for row in states(route, route.bind(point)) if row["key"] == key)
    submitted = read(MOVE / "mdea/reported/phase/declared.json.gz")
    (prior,) = (row for row in submitted["rows"] if row["key"] == key)
    bind_worker(design, point, trial_bank("mdea", route, "declared"))
    result = replay_search((state, prior, None))
    assert round(result["capped_feed"]["loading"], 6) == 1.147771  # #441 delivered review on W
    assert result["outcome"] == FINITE_NEGATIVE


def test_mea_measured_parent_uses_density_scaled_pressure_closure():
    from analyses.amines import mea
    from analyses.amines.phase import measured_search, scaled_pressure_error

    design = mea.FIT_SETS["reported"]
    point, _ = selected(design, "mea")
    spec = route_for(design).bind(point)
    measured = RESULTS / "mea/reported/phase/measured"
    key = "vle_obs_0034-pco2"
    (row,) = (row for path in measured.glob("*.json.gz") for row in read(path) if row["identity"] == key)
    assert row["available"] is False
    bank = read(ROOT / "analyses/mea_parameter_bundle/results/reduced-refit/split-registry.json")["trials"]
    result = measured_search(spec, row, [dict(trial, kind=trial["kind"].capitalize()) for trial in bank])
    (liquid,) = result["parent"]["phases"]
    tol = row["row_tolerance"]
    assert abs(liquid["relative_pressure_residual"]) > tol
    assert scaled_pressure_error(liquid["pressure_residual_Pa"], liquid["density_mol_m3"], liquid["T_K"]) <= tol
    assert result["available"] and not result["descent"]


def test_dea_lawson_trace_species_reconstruction():
    design = dea.FIT_SETS["reported"]
    point = read(design["retained"] / "A.json.gz")["endpoint"]
    route = route_for(design | {"route": dea.ExpandedDEA})
    spec = route.bind(point)
    key = "lawson-1976-viii:1:problem"
    (state,) = (row for row in states(route, spec) if row["key"] == key)
    result = native_search(route, spec, state)["search"]
    assert result["completed"] and result["available"]
    assert "reconstruction destroys support" not in (result.get("cause") or "")


def test_mdea_pair_dispatch_preserves_qualified_second_liquid_without_vapor():
    from analyses.amines.phase_pairs import bind, recover_descent

    design = mdea.FIT_SETS["without-binary-gap-bound"]
    point, selection = retained_endpoint(design)
    evidence = read(design["retained"].parent / "phase/reactive-zero-loading-pairs.json.gz")
    assert evaluates(evidence["wheel"])
    assert evidence["endpoint_fingerprint"] == selection["endpoint_fingerprint"]
    row = next(r for r in evidence["rows"] if r["key"] == "binary:422.04:0.07")
    assert row["pair"]["Gibbs_decrease_over_RT_mol"] > row["pair"]["numerical_error_over_RT_mol"]
    source = read(design["retained"].parent / "phase/reactive-zero-loading.json.gz")
    observed = next(r for r in source["rows"] if r["key"] == row["key"])
    bind(design, point, {row["key"]: dict(T=observed["T_K"], P=observed["pressure_Pa"],
                                         binary_x=observed["x_MDEA"])}, [])
    result = recover_descent(observed)
    recovered = [p for trial in result["carved_starts"] for p in trial["pairs"] if p["confirmed"]]
    assert result["outcome"] == "two liquids"
    assert any(abs(pair["Gibbs_decrease_over_RT_mol"] - row["pair"]["Gibbs_decrease_over_RT_mol"])
               <= pair["numerical_error_over_RT_mol"] + row["pair"]["numerical_error_over_RT_mol"]
               for pair in recovered)
    preserved = recover_descent(dict(key=row["key"], attempts=[row["pair"]], parent=row["parent"]))
    assert preserved["pair"] == row["pair"]


def test_fixed_pressure_negative_accounts_for_full_declared_bank():
    from analyses.amines import amp
    from analyses.amines.phase import fixed_control

    design = amp.FIT_SETS["reported"]
    point, selection = retained_endpoint(design)
    route = route_for(design)
    spec = route.bind(point)
    completion = read(MOVE / "amp/reported/phase/supplied-completion.json.gz")
    assert completion["endpoint_fingerprint"] == selection["endpoint_fingerprint"]
    row = next(r for r in completion["rows"] if r["key"] == "kundu-2003:0:problem")
    state = next(s for s in states(route, spec) if s["key"] == row["key"])
    bank = trial_bank("amp", route, "supplied")
    pressure = row["P_Pa"]
    bubble = row["prediction"]["pressure_Pa"]
    result = fixed_control(route, spec, state, pressure, None,
                           bank=SuppliedTrials(spec, bank), bubble_pressure=bubble)
    assert result["outcome"] == FINITE_NEGATIVE
    assert result["supplied"]["declared"] == len(bank) > 1
    assert result["supplied"]["counts"] == row["supplied"]["counts"]
    assert result["supplied"]["excluded"] == row["supplied"]["excluded"]


def test_amp_third_liquid_at_hartono_observed_pressure():
    from analyses.amines.transfer_control import recover_amp_confirmations

    key = "hartono-2021:28:problem"
    recovery = recover_amp_confirmations("full-release", keys=[key])["rows"][key]["control"]
    assert recovery["pressure_Pa"] == 341600.0
    assert recovery["outcome"] == "two liquids"
    candidate = next(row for row in recovery["third_liquid"]["candidates"] if row["qualified"])
    assert candidate["pressure_Pa"] == recovery["pressure_Pa"]
    assert candidate["physical_checks_pass"] and candidate["distinct_liquids"]
    assert candidate["Gibbs_decrease_over_RT_mol"] > candidate["numerical_error_over_RT_mol"]


def test_amp_assigned_pressure_nmr_split_counts_toward_line_1():
    from analyses.amines.transfer_control import disposition, phase_status

    folder = MOVE / "amp/intercept-release/phase"
    states = read(folder / "state-comparison.json.gz")
    key = "ciftja-2014:2:problem"
    result = phase_status({key: states["control"][key]}, states["reported"], {})
    assert result["new_measured_splits"] == [key]
    assert result["model_splits"] == []
    assert disposition([], result)["line"] == 1


def test_mdea_open_total_pressure_search_counts_toward_line_0():
    from analyses.amines.transfer_control import disposition, phase_status

    folder = MOVE / "mdea/intercept-release/phase"
    states = read(folder / "state-comparison.json.gz")
    key = "comparison:113:problem"
    result = phase_status({key: states["control"][key]}, states["reported"],
                          read(folder / "measured-controls.json.gz")["rows"])
    assert result["pending"] == [key]
    assert disposition([], result)["line"] == 0


def test_amp_full_release_three_phases_coexist_at_the_observed_pressure():
    from epcsaft import equilibrium as eq

    from analyses.amines import amp
    from analyses.amines.fit import transfer_fit_set
    from analyses.amines.phase import assemblage_phase, stability_row

    design = transfer_fit_set("amp", "full-release", amp.FIT_SETS["reported"])
    point, _ = retained_endpoint(design)
    route = route_for(design)
    spec = route.bind(point)
    key = "hartono-2021:0:problem"
    state = read(MOVE / "amp/full-release/phase/open-searches-38fba6d4.json.gz")["rows"][key]["three_phases"]["state"]
    problem = stability_row(route, spec, dict(key=key, problem=key), 1.0).problem
    template = problem.phases[0]
    gas = [spec.parameters.component_ids.index(c) for c in route.config["vapor_species"]]
    guesses = [(p["x"], p["density_mol_m3"]*spec.model._model.packing_fraction_coefficient(p["T_K"], p["x"]))
               for p in state["phases"]]
    problem.phases = [assemblage_phase(template, "L1", "Liquid", template.support, guesses[0]),
                      assemblage_phase(template, "L2", "Liquid", template.support, guesses[1]),
                      assemblage_phase(template, "V", "Vapor", gas, guesses[2], pinned=True)]
    problem.feed.values = [n - state["amounts_mol"][2]*y
                           for n, y in zip(problem.feed.values, state["phases"][2]["x"], strict=True)]
    problem.pressure = type(problem.pressure).variable(7500.0)
    solved = eq.solve_equilibrium(spec.model, problem)
    assert solved.requested_tolerance_met
    assert abs(solved.pressure/6800.0 - 1) < 1e-8
    assert max(abs(a-b) for a, b in zip(solved.phase_mole_fractions(2), state["phases"][2]["x"], strict=True)) < 1e-8


def test_recovered_mdea_prediction_changes_only_its_own_comparison():
    from analyses.amines.transfer_control import with_predictions

    comparison = read(MOVE / "mdea/intercept-release/properties/summary.json.gz")
    searches = read(MOVE / "mdea/intercept-release/phase/open-searches-38fba6d4.json.gz")
    assert with_predictions(comparison, {}) == comparison
    changed = with_predictions(comparison, searches["predictions"])
    (group,) = [g for g, old in zip(changed["groups"], comparison["groups"], strict=True) if g != old]
    assert (group["group"], group["band"], group["counts"]) == ("corrected-Kamps", "absorber", {"paired": 13})
    assert group["accuracy"] == "no change" and 1 < group["R"] < 2 and group["A"] < 2


def test_wheel_evaluates_binds_replayed_wheels_to_qualified_evaluator(monkeypatch, tmp_path):
    import gzip
    import json
    import pytest
    from analyses.amines import transfer_control, wheel

    fit_w = "48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c"
    historical = "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1"
    candidate = "9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08"
    monkeypatch.setattr(wheel, "verify", lambda: candidate)
    assert wheel.evaluates(fit_w)
    assert wheel.evaluates(historical)
    assert wheel.evaluates(candidate)
    assert not wheel.evaluates("f" * 64)
    monkeypatch.setattr(wheel, "verify", lambda: "0" * 64)
    assert not wheel.evaluates(fit_w)
    assert wheel.evaluates("0" * 64)

    phase_dir = tmp_path / "phase"
    phase_dir.mkdir()
    bad_record = {"wheel": "f" * 64, "endpoint_fingerprint": "fp-1", "outcomes": {}}
    with gzip.open(phase_dir / "open-searches-38fba6d4.json.gz", "wt") as handle:
        json.dump(bad_record, handle)
    with pytest.raises(ValueError, match="wheel"):
        transfer_control.apply_open_searches(tmp_path, {"endpoint_fingerprint": "fp-1"}, {})

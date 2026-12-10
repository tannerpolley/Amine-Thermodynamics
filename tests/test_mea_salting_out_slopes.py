"""Live verification of reciprocal-temperature MEA interaction slopes."""

from importlib import import_module
from itertools import product

import pytest

probe = import_module("analyses.paper2.mea-salting-out-slopes.verify_slopes")


@pytest.fixture(scope="module", params=list(product(probe.TARGETS, probe.SLOPES)))
def slope_result(request):
    pair, slope = request.param
    return probe.check_pair(probe.verified_point(), pair, slope)


def test_isothermal_properties_phase_enthalpy_and_isobaric_heat_capacity(slope_result):
    for row in slope_result["states"]:
        if "2c.2_Cp" in row:
            assert row["N_feed_per_mol_MEA"] == pytest.approx(9.161062165006594, rel=1e-12)
            assert row["2c.2_Cp"]["actual"] == pytest.approx(
                row["N_feed_per_mol_MEA"] * row["Cp_J_mol_feed_K"], rel=1e-12)
    failures = [(name, value) for name, value in probe.checks(slope_result)
                if name != "2c.1" and not value["passed"]]
    assert not failures


def test_system_enthalpy_slope_delta(slope_result):
    rows = [row for row in slope_result["states"] if "2c.1" in row]
    assert [row["T_K"] for row in rows] == [313.15, 373.15]
    for row in rows:
        comparison = row["2c.1"]
        reference = row["reaction_reference_diagnostic"]
        active = row["system_enthalpy_J_per_mol_MEA"]
        static = row["static_system_enthalpy_J_per_mol_MEA"]
        expected = (reference["residual_enthalpy_delta_J_per_mol_MEA"]
                    + reference["reference_enthalpy_delta_J_per_mol_MEA"])
        assert comparison["actual"] == pytest.approx(active - static, rel=1e-12)
        assert comparison["expected"] == pytest.approx(expected, rel=1e-12)
        relative_error = abs(active - static - expected) / max(abs(active), abs(static))
        assert comparison["rel_error"] == pytest.approx(relative_error, rel=1e-12, abs=0)
        assert relative_error <= 1e-9
        assert comparison["passed"]

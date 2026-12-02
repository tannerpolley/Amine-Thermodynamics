"""Acceptance checks C1-C10 of the MEA-H2O-CO2 electrolyte NRTL evaluator."""

import copy
import json
import shutil
import statistics
import time

import casadi as ca
import numpy as np
import pytest

import mea_enrtl
from mea_enrtl import model as core

ZHANG, LOCAL = "zhang_que_chen_2011", "local_6param_packet_v1"
MODELS = {k: mea_enrtl.load(k) for k in (ZHANG, LOCAL)}
PARAMETERS = {k: json.loads((core._PARAMETERS / f"{k}.json").read_bytes()) for k in MODELS}
STATES = [(40, 0.1), (50, 0.2), (60, 0.3), (70, 0.4), (80, 0.5)]
BOTH = pytest.mark.parametrize("identity", MODELS)


def feed(loading, w_mea=0.30):
    n_mea = w_mea / 0.06108
    return {"CO2": loading * n_mea, "MEA": n_mea, "H2O": (1 - w_mea) / 0.01802}


def solve(identity, t_c, loading, w_mea=0.30):
    return MODELS[identity].solve(t_c + 273.15, feed(loading, w_mea))


def composition_derivatives(model, T, n):
    """d ln(gamma_i) / d n_j by automatic differentiation of the published activity coefficients."""
    symbol = ca.SX.sym("n", len(n))
    return ca.Function("H", [symbol], [ca.jacobian(model._ln_gamma(T, symbol), symbol)])(n).full()


# C1 ---------------------------------------------------------------------------------------
@BOTH
@pytest.mark.parametrize("t_c, loading", STATES)
def test_activity_coefficients_match_finite_differences_of_gibbs_energy(identity, t_c, loading):
    model, par, T = MODELS[identity], PARAMETERS[identity], t_c + 273.15
    amounts = solve(identity, t_c, loading).true_amounts
    n = np.array(list(amounts.values()))
    held = [*core.solvent_properties(par, ca.DM(n), T), core.charge_fractions(par, ca.DM(n))]

    def gibbs(values):
        values = ca.DM(values)
        if identity == ZHANG:
            properties = [*core.solvent_properties(par, values, T), core.charge_fractions(par, values)]
        else:
            properties = held
        return float(core.excess_gibbs_rt(par, values, T, *properties))

    assert gibbs(n) == pytest.approx(model.excess_gibbs_rt(T, amounts), abs=1e-14)
    for i, (name, value) in enumerate(model.activity_coefficients(T, amounts).items()):
        step = np.zeros(len(n))
        step[i] = 1e-5  # absolute, because traces of CO2 would leave a relative step in roundoff
        assert value == pytest.approx((gibbs(n + step) - gibbs(n - step)) / 2e-5, abs=1e-6), name


# C2 ---------------------------------------------------------------------------------------
@BOTH
@pytest.mark.parametrize("t_c, loading", STATES)
def test_euler_symmetry_and_gibbs_duhem(identity, t_c, loading):
    model, T = MODELS[identity], t_c + 273.15
    x = solve(identity, t_c, loading).true_mole_fractions
    fractions = np.array(list(x.values()))
    ln_gamma = np.array(list(model.activity_coefficients(T, x).values()))
    assert abs(fractions @ ln_gamma - model.excess_gibbs_rt(T, x)) < 1e-13

    H = composition_derivatives(model, T, fractions)
    gibbs_duhem = np.abs(fractions @ H).max()  # sum_i x_i d ln(gamma_i)/d n_j
    asymmetry = np.abs(H - H.T).max() / np.abs(H).max()
    if identity == ZHANG:
        assert gibbs_duhem < 1e-10
        assert asymmetry < 1e-12
    else:  # holding permittivity and volume constant breaks both relations, as the parameter file states
        assert gibbs_duhem > 1e-3
        assert asymmetry > 1e-3


def test_solutes_reach_infinite_dilution_in_water():
    # x -> 0 for every solute and for MEA, where each ln(gamma*) must vanish
    trace = {"H2O": 1.0, "MEA": 1e-12, "CO2": 1e-12, "MEAH+": 2e-12, "MEACOO-": 1e-12, "HCO3-": 1e-12}
    for model in MODELS.values():
        ln_gamma = model.activity_coefficients(313.15, trace)
        assert max(abs(v) for k, v in ln_gamma.items() if k != "MEA") < 2e-5  # Debye-Hueckel limit, 3.2 sqrt(I)


# C3 ---------------------------------------------------------------------------------------
def song_chen_closed_form(par, T, x):
    """Song and Chen (2009) Eqs. 25-27, 52-55, 69-70 and 81-82 for one cation and two 1:1 anions.

    Independent of the Gibbs-energy expression under test. Eq. 69 is printed with I^(2/3); the
    derivative of Eq. 60 has I^(3/2).
    """
    w, m, g, c, a, b = range(6)
    alpha, ab, names = 0.2, par["nrtl"]["tau_a_b"], ["H2O", "MEA", "CO2"]
    anions = {a: "MEAH+,MEACOO-", b: "MEAH+,HCO3-"}
    Y = {k: x[k] / (x[a] + x[b]) for k in anions}

    def tau(first, second, default):
        p = ab.get(f"{first}|{second}", default)
        return p[0] + p[1] / T

    t = np.zeros((6, 6))
    for i, p in enumerate(names):
        for j, q in enumerate(names):
            if i != j:
                t[i, j] = tau(p, q, [0, 0])
        into = {k: tau(pair, p, par["nrtl"]["default_electrolyte_molecule"]) for k, pair in anions.items()}
        out = {k: tau(p, pair, par["nrtl"]["default_molecule_electrolyte"]) for k, pair in anions.items()}
        for k in anions:
            t[k, i], t[i, k] = into[k], out[k]
        t[c, i] = -np.log(sum(Y[k] * np.exp(-alpha * into[k]) for k in anions)) / alpha
        t[i, c] = -np.log(sum(Y[k] * np.exp(-alpha * out[k]) for k in anions)) / alpha
    G = np.exp(-alpha * t)
    around = {w: range(6), m: range(6), g: range(6), c: (w, m, g, a, b), a: (w, m, g, c), b: (w, m, g, c)}
    D = {j: sum(x[i] * G[i, j] for i in around[j]) for j in range(6)}
    N = {j: sum(x[i] * G[i, j] * t[i, j] for i in around[j]) / D[j] for j in range(6)}
    ln_gamma = np.array([N[i] + sum(x[j] * G[i, j] / D[j] * (t[i, j] - N[j]) for j in range(6) if i in around[j]) for i in range(6)])
    for i in (g, c, a, b):
        ln_gamma[i] -= t[w, i] + G[i, w] * t[i, w]

    eps_s = [p[0] + p[1] * (1 / T - 1 / p[2]) for p in (par["solvents"][k]["permittivity"] for k in ("H2O", "MEA"))]
    M = np.array([0.01802, 0.06108])
    rho_s = np.array([np.polyval(par["solvents"][k]["density_g_mL"], T) * 1000 for k in ("H2O", "MEA")])
    xs = np.array(x[:2])
    eps, volume = xs * M @ eps_s / (xs @ M), xs @ (M / rho_s) / xs.sum()
    e2 = 1.602176634e-19**2 / (4 * np.pi * 8.8541878128e-12 * 1.380649e-23 * T)
    A = (2 * np.pi * 6.02214076e23 / volume) ** 0.5 * (e2 / eps) ** 1.5 / 3
    I, r = (x[c] + x[a] + x[b]) / 2, 14.9
    ln_gamma[:3] += 2 * A * I**1.5 / (1 + r * I**0.5)
    ln_gamma[3:] -= A * (2 / r * np.log(1 + r * I**0.5) + (I**0.5 - 2 * I**1.5) / (1 + r * I**0.5))
    radii = np.array([par["born_radius_angstrom"][k] for k in ("MEAH+", "MEACOO-", "HCO3-")]) * 1e-10
    ln_gamma[3:] += e2 / 2 * (1 / eps - 1 / eps_s[0]) / radii
    return ln_gamma


def closed_form_variant(zhang_ion_pairs):
    """Local packet parameters in the closed-form convention, optionally with the published ion-pair tau."""
    par = copy.deepcopy(PARAMETERS[LOCAL])
    if zhang_ion_pairs:
        par["nrtl"] = PARAMETERS[ZHANG]["nrtl"]
        par["born_radius_angstrom"] = PARAMETERS[ZHANG]["born_radius_angstrom"]
    return par


# ln(gamma) from the IDAES ENRTL property package at eNRTL_Fitting_Routine commit c2cbb79, evaluated at
# fixed true compositions in the order of `species`
IDAES_REFERENCE = [
    (False, 313.15, [0.82, 0.04, 0.001, 0.0695, 0.055, 0.0145],
     [0.013908485453177369, -0.9885208602089391, 0.06445889077788147, -0.7893869381832476, -0.7893869381832476, -0.6887963647830768]),
    (False, 353.15, [0.85, 0.09, 0.01, 0.025, 0.015, 0.01],
     [-0.0039841407253354555, -0.6055531391585727, 0.06608503660365964, -0.6933151049561083, -0.6933151049561083, -0.48009706896518356]),
    (True, 313.15, [0.82, 0.04, 0.001, 0.0695, 0.055, 0.0145],
     [0.04830901843559307, -0.9946428700071107, -0.13778946048971205, -1.178995257021328, -1.2215842033027144, -1.1490797708784581]),
    (True, 353.15, [0.85, 0.09, 0.01, 0.025, 0.015, 0.01],
     [0.004303376376270258, -0.6205692831995874, -0.0009675880287057185, -0.7360327358687984, -0.8405862529502655, -0.6314483919210537]),
]


@pytest.mark.parametrize("zhang_ion_pairs, T, x, reference", IDAES_REFERENCE)
def test_closed_form_convention_matches_idaes_and_song_chen(zhang_ion_pairs, T, x, reference):
    par = closed_form_variant(zhang_ion_pairs)
    model = core.MeaEnrtlModel(par, "variant")
    values = np.array(list(model.activity_coefficients(T, dict(zip(model.species, x))).values()))
    np.testing.assert_allclose(values, song_chen_closed_form(par, T, x), atol=1e-12)
    np.testing.assert_allclose(values, reference, atol=1e-8)


# C4 ---------------------------------------------------------------------------------------
@BOTH
@pytest.mark.parametrize("t_c", (40, 80, 120))
@pytest.mark.parametrize("loading", (1e-6, 0.05, 0.3, 0.5, 0.6, 1.1))
def test_balances_and_reaction_equilibria(identity, t_c, loading):
    state, par, T = solve(identity, t_c, loading), PARAMETERS[identity], t_c + 273.15
    n, x, ln_gamma = state.true_amounts, state.true_mole_fractions, state.ln_gamma
    total = sum(feed(loading).values())
    water, amine, co2 = (feed(loading)[k] / total for k in ("H2O", "MEA", "CO2"))
    assert n["H2O"] + n["HCO3-"] == pytest.approx(water, rel=2e-12)
    assert n["MEA"] + n["MEAH+"] + n["MEACOO-"] == pytest.approx(amine, rel=2e-12)
    assert n["CO2"] + n["MEACOO-"] + n["HCO3-"] == pytest.approx(co2, rel=2e-12)
    assert n["MEAH+"] - n["MEACOO-"] - n["HCO3-"] == pytest.approx(0, abs=2e-12 * co2)
    assert sum(x.values()) == pytest.approx(1, abs=1e-14)
    assert state.residual <= 1e-12

    activity = {k: np.log(x[k]) + ln_gamma[k] for k in x}
    carbamate = activity["MEAH+"] + activity["MEACOO-"] - 2 * activity["MEA"] - activity["CO2"]
    bicarbonate = activity["MEAH+"] + activity["HCO3-"] - activity["MEA"] - activity["CO2"] - activity["H2O"]
    if identity == LOCAL:
        ln_K = []
        for reaction in par["reactions"]:
            k, T0 = reaction["ln_K"], 353.15
            ln_K.append(k["ln_K_ref"] + k["dH_ref_J_mol"] / 8.31446261815324 * (1 / T0 - 1 / T)
                        + k["dCp_J_mol_K"] / 8.31446261815324 * (np.log(T / T0) + T0 / T - 1))
    else:
        mu = core.standard_gibbs_rt(par, T).full().ravel()
        ln_K = [2 * mu[1] + mu[2] - mu[3] - mu[4], mu[0] + mu[1] + mu[2] - mu[3] - mu[5]]
    assert [carbamate, bicarbonate] == pytest.approx(ln_K, abs=1e-11)


def test_load_rejects_changed_parameters(tmp_path, monkeypatch):
    shutil.copytree(core._PARAMETERS, tmp_path / "parameters")
    target = tmp_path / "parameters" / f"{ZHANG}.json"
    target.write_text(target.read_text().replace("6.7320", "6.7321"))
    monkeypatch.setattr(core, "_PARAMETERS", tmp_path / "parameters")
    with pytest.raises(ValueError, match="SHA-256"):
        mea_enrtl.load(ZHANG)
    assert mea_enrtl.load(LOCAL).fingerprint == MODELS[LOCAL].fingerprint


def test_model_rejects_reaction_that_does_not_conserve_atoms():
    par = copy.deepcopy(PARAMETERS[ZHANG])
    par["reactions"][1]["stoichiometry"]["H2O"] = 0
    with pytest.raises(ValueError, match="conserve"):
        core.MeaEnrtlModel(par, "variant")


# C5 ---------------------------------------------------------------------------------------
# p_CO2 in kPa at 30 wt% MEA for loadings 0.1 to 0.5, from the IDAES/IPOPT solves recorded in issue #452
ISSUE_452 = {
    40: (["0.00291", "0.00920", "0.03674", "0.2167", "3.620"], 1.60),
    60: (["0.01241", "0.06089", "0.2643", "1.462", "15.56"], 2.35),
    80: (["0.06990", "0.3821", "1.628", "8.055", "57.42"], 3.05),
}


@pytest.mark.parametrize("t_c", ISSUE_452)
def test_local_packet_reproduces_issue_452_states(t_c):
    """IDAES values exceed the log-variable solution by one constant pressure per temperature.

    The offset equals about 7e-9 in x_CO2, the size of IPOPT's default relaxation of the zero bound.
    It is 130% of p_CO2 at 40 C and loading 0.1, and below 0.05% at loading 0.5.
    """
    printed, offset = ISSUE_452[t_c]
    for loading, text in zip((0.1, 0.2, 0.3, 0.4, 0.5), printed):
        half_digit = 500 * 10.0 ** -len(text.split(".")[1])  # Pa
        difference = 1000 * float(text) - solve(LOCAL, t_c, loading).fugacity_CO2_Pa
        assert difference == pytest.approx(offset, abs=half_digit + 0.06 + 0.0001 * 1000 * float(text)), loading


# p_CO2 in kPa at loadings 0.1 to 0.55 from a separate NumPy complex-step implementation, which used MEA vapor
# pressure coefficients rounded to C1 = 172.78 and C3 = -21.9
COMPLEX_STEP = {
    40: (0.001541, 0.007504, 0.02811, 0.1405, 2.408, 13.26),
    60: (0.01175, 0.05805, 0.2177, 1.030, 11.10, 42.79),
    80: (0.07944, 0.3952, 1.464, 6.362, 45.32, 130.3),
    120: (2.563, 12.56, 43.09, 145.5, 523.7, 969.7),
}


def test_zhang_model_reproduces_independent_implementation():
    par = copy.deepcopy(PARAMETERS[ZHANG])
    par["standard_state_J_kmol"]["saturation"]["MEA"]["ln_P_Pa"][2] = -21.9
    model = core.MeaEnrtlModel(par, "variant")
    for t_c, expected in COMPLEX_STEP.items():
        values = [model.solve(t_c + 273.15, feed(a)).fugacity_CO2_Pa / 1000 for a in (0.1, 0.2, 0.3, 0.4, 0.5, 0.55)]
        assert values == pytest.approx(expected, rel=2e-3)


def test_zhang_solvent_standard_states():
    """Vapor pressures implied by the solvent departure functions, the term most exposed to rounding."""
    saturation = PARAMETERS[ZHANG]["standard_state_J_kmol"]["saturation"]

    def pressure(name, T):
        c1, c2, c3, c4 = saturation[name]["ln_P_Pa"]
        return np.exp(c1 + c2 / T + c3 * np.log(T) + c4 * T**2)

    # IAPWS-IF97 saturation pressures of water
    assert [pressure("H2O", T) for T in (313.15, 353.15, 393.15)] == pytest.approx([7384.9, 47415, 198670], rel=2.5e-3)
    assert pressure("MEA", 443.5) == pytest.approx(101325, rel=0.02)  # normal boiling point of MEA


# C6 ---------------------------------------------------------------------------------------
@BOTH
@pytest.mark.parametrize("t_c", (40, 60, 80, 120))
def test_co2_pressure_increases_with_loading(identity, t_c):
    pressures = [solve(identity, t_c, a).fugacity_CO2_Pa for a in np.linspace(0.05, 0.55, 51)]
    assert np.all(np.diff(pressures) > 0)


# C7 ---------------------------------------------------------------------------------------
def test_unsupported_properties_are_named_and_absent():
    for model in MODELS.values():
        assert set(model.unsupported) == {"density", "enthalpy", "heat_of_absorption", "heat_capacity"}
        assert all(model.unsupported.values())
        assert not any(hasattr(model, name) for name in model.unsupported)


@pytest.mark.parametrize(
    "T, amounts",
    [
        (float("nan"), feed(0.3)),
        (-1.0, feed(0.3)),
        (313.15, feed(0.3) | {"H2O": 0.0}),
        (313.15, feed(0.3) | {"MEA": 0.0}),
        (313.15, feed(0.3) | {"CO2": 0.0}),
        (313.15, feed(0.3) | {"CO2": -0.1}),
        (313.15, feed(0.3) | {"MEA": float("inf")}),
        (313.15, feed(0.3) | {"N2": 0.1}),
        (313.15, {"CO2": 0.1, "MEA": 1.0}),
    ],
)
def test_invalid_inputs_raise(T, amounts):
    with pytest.raises(ValueError):
        MODELS[ZHANG].solve(T, amounts)


def test_unknown_model_raises():
    with pytest.raises(ValueError, match="Unknown model"):
        mea_enrtl.load("akula_2023")


def test_unconverged_solve_raises_with_residual(monkeypatch):
    monkeypatch.setattr(core, "MAX_ITERATIONS", 1)
    with pytest.raises(mea_enrtl.ConvergenceError) as error:
        solve(ZHANG, 40, 0.5)
    assert error.value.residual > 1e-12


@BOTH
def test_domain_flag(identity):
    assert solve(identity, 40, 0.3).in_validated_domain
    assert solve(identity, 120, 0.6, 0.40).in_validated_domain  # the limits belong to the domain
    for t_c, loading, w_mea in [(10, 0.3, 0.3), (130, 0.3, 0.3), (40, 0.01, 0.3), (40, 0.8, 0.3), (40, 0.3, 0.5)]:
        assert not solve(identity, t_c, loading, w_mea).in_validated_domain


# C8 ---------------------------------------------------------------------------------------
@BOTH
def test_repeat_calls_are_bit_identical(identity):
    first = solve(identity, 40, 0.3)
    solve(identity, 110, 0.55, 0.4)
    solve(identity, 25, 0.02, 0.1)
    assert solve(identity, 40, 0.3) == first
    assert mea_enrtl.load(identity).solve(313.15, feed(0.3)) == first


@BOTH
@pytest.mark.parametrize("t_c, loading", STATES)
def test_scipy_sized_finite_differences(identity, t_c, loading):
    """solve_bvp perturbs each state by 1.5e-8 (1 + |y|), so solver noise must stay far below that step."""
    total = sum(feed(loading).values())
    base = {"T": t_c + 273.15} | {k: v / total for k, v in feed(loading).items()}

    def log_fugacity(values):
        return np.log(MODELS[identity].solve(values["T"], {k: values[k] for k in ("CO2", "MEA", "H2O")}).fugacity_CO2_Pa)

    for name, value in base.items():
        slopes = []
        for h in (1.5e-8 * (1 + value), 1e-5 * value):
            slopes.append((log_fugacity(base | {name: value + h}) - log_fugacity(base | {name: value - h})) / (2 * h))
        assert slopes[0] == pytest.approx(slopes[1], rel=1e-4), name


# C9 ---------------------------------------------------------------------------------------
@BOTH
def test_column_range_converges_quickly(identity):
    rng = np.random.default_rng(452)
    durations = []
    for t_c, w_mea, loading in rng.uniform([30, 0.2, 0.05], [90, 0.4, 0.55], (200, 3)):
        start = time.perf_counter()
        state = solve(identity, t_c, loading, w_mea)
        durations.append(time.perf_counter() - start)
        assert state.residual <= 1e-12 and state.in_validated_domain
    assert statistics.median(durations) <= 1e-3


# C10 --------------------------------------------------------------------------------------
@BOTH
def test_absorption_column_call(identity):
    """ABS_Column.py passes molar flows and expects this species order."""
    order = ("CO2", "MEA", "H2O", "MEAH+", "MEACOO-", "HCO3-")
    flows = {k: 37.0 * v for k, v in feed(0.30).items()}
    state = MODELS[identity].solve(313.15, flows)
    x_true = [state.true_mole_fractions[k] for k in order]
    assert set(order) == set(MODELS[identity].species)
    assert min(x_true) > 0 and sum(x_true) == pytest.approx(1, abs=1e-14)
    assert 10 < state.fugacity_CO2_Pa < 100
    assert 0.8 < state.activity_H2O < 1
    assert MODELS[identity].solve(313.15, flows) == state

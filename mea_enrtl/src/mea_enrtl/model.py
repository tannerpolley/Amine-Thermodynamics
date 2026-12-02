"""Symmetric electrolyte NRTL model of Song and Chen (2009) with reactive speciation.

The excess Gibbs energy n*Gex*/(RT) is written once, in `excess_gibbs_rt`. Activity
coefficients, their composition derivatives and the Newton Jacobian all follow from it by
automatic differentiation. Solvents use the pure-liquid reference state. CO2 and ions use
infinite dilution in pure water. Equation numbers refer to Song and Chen (2009) unless
another source is named.
"""

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass
from importlib.resources import files
from math import isfinite
from types import MappingProxyType

import casadi as ca
import numpy as np

R = 8.31446261815324  # J/mol/K
AVOGADRO = 6.02214076e23  # 1/mol
BOLTZMANN = 1.380649e-23  # J/K
ELEMENTARY_CHARGE = 1.602176634e-19  # C
VACUUM_PERMITTIVITY = 8.8541878128e-12  # F/m
T_REF = 298.15  # K

APPARENT = ("H2O", "MEA", "CO2")
RESIDUAL_TOLERANCE = 1e-12
MAX_ITERATIONS = 100
MAX_LOG_STEP = 3.0

_PARAMETERS = files("mea_enrtl") / "parameters"
_UNSUPPORTED = MappingProxyType(
    {
        "density": "The excess Gibbs energy at fixed pressure does not define a mixture density.",
        "enthalpy": "Absolute and excess enthalpies are not part of version 0.1.0.",
        "heat_of_absorption": "Needs the solution enthalpy, which is not part of version 0.1.0.",
        "heat_capacity": "Needs the temperature derivative of the equilibrated solution enthalpy, which is not part of version 0.1.0.",
    }
)


class ConvergenceError(RuntimeError):
    """The speciation solve did not reach the residual tolerance."""

    def __init__(self, message, residual):
        super().__init__(f"{message} (max scaled residual {residual:.3e})")
        self.residual = residual


@dataclass(frozen=True)
class EnrtlState:
    """Equilibrium liquid state at one temperature and apparent composition."""

    true_amounts: dict[str, float]  # mol per mol of apparent feed (CO2 + MEA + H2O)
    true_mole_fractions: dict[str, float]
    fugacity_CO2_Pa: float
    activity_H2O: float
    ln_gamma: dict[str, float]  # pure-liquid reference for H2O and MEA, aqueous infinite dilution for the rest
    residual: float
    iterations: int
    in_validated_domain: bool


def list_models() -> tuple[str, ...]:
    return tuple(json.loads((_PARAMETERS / "manifest.json").read_bytes()))


def load(identity: str = "zhang_que_chen_2011") -> "MeaEnrtlModel":
    """Build a model from a packaged parameter set after checking its SHA-256."""
    manifest = json.loads((_PARAMETERS / "manifest.json").read_bytes())
    if identity not in manifest:
        raise ValueError(f"Unknown model {identity!r}; available: {', '.join(manifest)}")
    content = (_PARAMETERS / f"{identity}.json").read_bytes()
    fingerprint = hashlib.sha256(content).hexdigest()
    if fingerprint != manifest[identity]:
        raise ValueError(f"Parameter file for {identity} has SHA-256 {fingerprint}, expected {manifest[identity]}")
    return MeaEnrtlModel(json.loads(content), fingerprint)


def _weighted(weights, values):
    return sum(w * v for w, v in zip(weights, values)) / sum(weights)


def solvent_properties(par, n, T):
    """Mixed-solvent permittivity (Eq. 78, mass basis) and molar volume in m3/mol (Eq. 77)."""
    names = [s["name"] for s in par["species"]]
    amounts, masses, permittivities, volumes = [], [], [], []
    for name, solvent in par["solvents"].items():
        a, b, c = solvent["permittivity"]
        d2, d1, d0 = solvent["density_g_mL"]
        amounts.append(n[names.index(name)])
        masses.append(solvent["molar_mass_kg_mol"])
        permittivities.append(a + b * (1 / T - 1 / c))
        volumes.append(solvent["molar_mass_kg_mol"] / (1000 * (d2 * T**2 + d1 * T + d0)))
    mass_amounts = [x * m for x, m in zip(amounts, masses)]
    return _weighted(mass_amounts, permittivities), _weighted(amounts, volumes)


def charge_fractions(par, n):
    """Share of each ion in the total charge of its sign (Eqs. 36-37); zero for molecules."""
    z = [s["charge"] for s in par["species"]]
    totals = {sign: sum(abs(q) * n[i] for i, q in enumerate(z) if q * sign > 0) for sign in (1, -1)}
    return ca.vertcat(*[abs(q) * n[i] / totals[1 if q > 0 else -1] if q else 0 for i, q in enumerate(z)])


def _local_interactions(par, T, Y):
    """Return pair(i, j) = (G_ij, tau_ij) for species i around central species j (Eqs. 23, 32-44)."""
    species = par["species"]
    nrtl = par["nrtl"]
    alpha = nrtl["alpha"]

    def tau(first, second, default):
        a, b = nrtl["tau_a_b"].get(f"{first}|{second}", default)
        return a + b / T

    def pair(i, j):
        zi, zj = species[i]["charge"], species[j]["charge"]
        if zi and zj:  # opposite charges; every electrolyte-electrolyte tau is zero
            return 1.0, 0.0
        if not zi and not zj:
            t = tau(species[i]["name"], species[j]["name"], [0.0, 0.0]) if i != j else 0.0
            return ca.exp(-alpha * t), t
        ion, molecule = (i, j) if zi else (j, i)
        m = species[molecule]["name"]
        G = 0
        for k, counter in enumerate(species):
            if counter["charge"] * species[ion]["charge"] < 0:
                ions = (ion, k) if species[ion]["charge"] > 0 else (k, ion)
                electrolyte = ",".join(species[q]["name"] for q in ions)
                if zi:
                    t = tau(electrolyte, m, nrtl["default_electrolyte_molecule"])
                else:
                    t = tau(m, electrolyte, nrtl["default_molecule_electrolyte"])
                G += Y[k] * ca.exp(-alpha * t)
        return G, -ca.log(G) / alpha

    return pair


def ln_gamma_infinite_dilution(par, T, Y, solute, solvent):
    """Local-composition ln(gamma) of a solute at infinite dilution in a pure solvent (Eqs. 54-55)."""
    pair = _local_interactions(par, T, Y)
    G, tau = pair(solute, solvent)
    return max(abs(par["species"][solute]["charge"]), 1) * (G * tau + pair(solvent, solute)[1])


def excess_gibbs_rt(par, n, T, eps, volume, Y):
    """n*Gex*/(RT) from local composition, Pitzer-Debye-Hueckel and Born terms.

    `eps`, `volume` and `Y` are arguments so that the caller decides whether they vary when
    the expression is differentiated with respect to `n`.
    """
    species = par["species"]
    z = [s["charge"] for s in species]
    water = [s["name"] for s in species].index("H2O")
    pair = _local_interactions(par, T, Y)
    n_total = ca.sum1(n)

    # Eq. 19 with like-ion repulsion, normalized to infinite dilution in water (Eqs. 52-55)
    local = 0
    for j, zj in enumerate(z):
        numerator = denominator = 0
        for i, zi in enumerate(z):
            if zi * zj > 0:
                continue
            G, tau = pair(i, j)
            effective = max(abs(zi), 1) * n[i]
            numerator += effective * G * tau
            denominator += effective * G
        local += max(abs(zj), 1) * n[j] * numerator / denominator
        if species[j]["kind"] != "solvent":
            local -= n[j] * ln_gamma_infinite_dilution(par, T, Y, j, water)

    # Eqs. 60-62 with the reference ionic strength at zero
    rho = par["closest_approach"]
    ionic_strength = sum(q**2 * n[i] for i, q in enumerate(z)) / (2 * n_total)
    bjerrum = ELEMENTARY_CHARGE**2 / (4 * ca.pi * VACUUM_PERMITTIVITY * BOLTZMANN * T)  # m, at eps = 1
    A = (2 * ca.pi * AVOGADRO / volume) ** 0.5 * (bjerrum / eps) ** 1.5 / 3
    long_range = -n_total * 4 * A * ionic_strength / rho * ca.log(1 + rho * ionic_strength**0.5)

    # Eq. 79 in SI units
    a, b, c = par["solvents"]["H2O"]["permittivity"]
    eps_water = a + b * (1 / T - 1 / c)
    radii = par["born_radius_angstrom"]
    born = bjerrum / 2 * (1 / eps - 1 / eps_water) * sum(
        n[i] * q**2 / (radii[species[i]["name"]] * 1e-10) for i, q in enumerate(z) if q
    )
    return local + long_range + born


def _activity_expressions(par, n, T):
    """n*Gex*/(RT) and ln(gamma*) for the derivative convention of the parameter set."""
    eps, volume, Y = ca.SX.sym("eps"), ca.SX.sym("volume"), ca.SX.sym("Y", n.numel())
    held = [eps, volume, Y]
    actual = [*solvent_properties(par, n, T), charge_fractions(par, n)]
    gibbs = excess_gibbs_rt(par, n, T, *held)
    gibbs_actual = ca.substitute([gibbs], held, actual)[0]
    if par["derivative_mode"] == "exact_gibbs_duhem":
        return gibbs_actual, ca.gradient(gibbs_actual, n)
    if par["derivative_mode"] == "frozen_solvent_props":
        # Closed-form convention of Eqs. 25-27, 69-70 and 81-82: eps, volume and Y are constants
        return gibbs_actual, ca.substitute([ca.gradient(gibbs, n)], held, actual)[0]
    raise ValueError(f"Unknown derivative_mode {par['derivative_mode']!r}")


def _ln_henry(coefficients, T):
    c = coefficients
    return np.log(c.get("prefactor_Pa", 1.0)) + c.get("a", 0) + c["b"] / T + c.get("c", 0) * ca.log(T) + c.get("d", 0) * T


def _brelvi_oconnell_volume(par, solvent, T):
    """Infinite-dilution partial molar volume of CO2 in a pure solvent, m3/mol (Brelvi and O'Connell 1972).

    The published density correlation ends at a reduced density of 3.2. Pure MEA is near 3.7
    and uses the high-density branch by extrapolation.
    """
    v_co2, v_solvent = (
        par["brelvi_oconnell_volume_m3_kmol"][k][0] + par["brelvi_oconnell_volume_m3_kmol"][k][1] * T
        for k in ("CO2", solvent)
    )
    d2, d1, d0 = par["solvents"][solvent]["density_g_mL"]
    density = 1000 * (d2 * T**2 + d1 * T + d0) / par["solvents"][solvent]["molar_mass_kg_mol"]  # mol/m3
    r = density * v_solvent / 1000
    ln_c = ca.if_else(r <= 2.785, -2.4467 + 2.12074 * r, 3.02214 - 1.87085 * r + 0.71955 * r**2)
    direct_correlation = -((v_co2 / v_solvent) ** 0.62) * ca.exp(ln_c)
    u = r - 1
    compressibility = ca.exp(-0.42704 * u + 2.089 * u**2 - 0.42367 * u**3) - 1
    return (1 - direct_correlation) / (density * compressibility)


def _ln_fugacity_co2(par, n, T, ln_gamma):
    """ln(f_CO2/Pa) from Henry constants; the mixed-solvent rule is Zhang, Que and Chen (2011) Eqs. 7-9."""
    names = [s["name"] for s in par["species"]]
    co2, water = names.index("CO2"), names.index("H2O")
    Y = charge_fractions(par, n)
    solvents = [s for s in par["henry_CO2"] if s in names]
    if len(solvents) == 1:
        weights = [1.0]
    else:
        weights = [n[names.index(s)] * _brelvi_oconnell_volume(par, s, T) ** (2 / 3) for s in solvents]
    reference = _weighted(
        weights,
        [
            _ln_henry(par["henry_CO2"][s], T)
            - ln_gamma_infinite_dilution(par, T, Y, co2, names.index(s))
            for s in solvents
        ],
    )
    symmetric = ln_gamma[co2] + ln_gamma_infinite_dilution(par, T, Y, co2, water)
    return ca.log(n[co2] / ca.sum1(n)) + symmetric + reference


def _formation_gibbs_rt(entry, T):
    """Gibbs energy of formation over RT from G298, H298 and a polynomial Cp, all in J/kmol."""
    enthalpy = entry["H298"]
    entropy = (entry["H298"] - entry["G298"]) / T_REF
    for k, c in enumerate(entry["cp"]):
        enthalpy += c * (T ** (k + 1) - T_REF ** (k + 1)) / (k + 1)
        entropy += c * (ca.log(T / T_REF) if k == 0 else (T**k - T_REF**k) / k)
    return (enthalpy - T * entropy) / (1000 * R * T)


def standard_gibbs_rt(par, T):
    """Standard-state chemical potentials over RT (Zhang and Chen 2011, Eqs. 15-18)."""
    data = par["standard_state_J_kmol"]
    ln_p_ref = np.log(data["reference_pressure_Pa"])
    result = []
    for s in par["species"]:
        name = s["name"]
        if s["kind"] == "ion":
            # Tabulated values are on the molality scale
            ln_scale = np.log(1 / par["solvents"]["H2O"]["molar_mass_kg_mol"])
            result.append(_formation_gibbs_rt(data["aqueous_infinite_dilution_molality"][name], T) + ln_scale)
            continue
        ideal_gas = _formation_gibbs_rt(data["ideal_gas"][name], T)
        if s["kind"] == "solute":
            result.append(ideal_gas + _ln_henry(par["henry_CO2"]["H2O"], T) - ln_p_ref)
            continue
        sat = data["saturation"][name]
        c1, c2, c3, c4 = sat["ln_P_Pa"]
        ln_p = c1 + c2 / T + c3 * ca.log(T) + c4 * T**2
        Tr = T / sat["Tc_K"]
        b0, b1 = 0.083 - 0.422 / Tr**1.6, 0.139 - 0.172 / Tr**4.2
        ln_phi = (b0 + sat["omega"] * b1) * ca.exp(ln_p) / sat["Pc_Pa"] / Tr
        result.append(ideal_gas + ln_p + ln_phi - ln_p_ref)
    return ca.vertcat(*result)


def _ln_equilibrium_constants(par, stoichiometry, T):
    """Mole-fraction activity equilibrium constants, fitted directly or from standard states."""
    if "standard_state_J_kmol" in par:
        return -ca.mtimes(ca.DM(stoichiometry), standard_gibbs_rt(par, T))
    result = []
    for reaction in par["reactions"]:
        k = reaction["ln_K"]
        T0 = k["T_ref_K"]
        result.append(
            k["ln_K_ref"]
            + k["dH_ref_J_mol"] / (R * T0) * (1 - T0 / T)
            + k["dCp_J_mol_K"] / R * (ca.log(T / T0) + T0 / T - 1)
        )
    return ca.vertcat(*result)


def _stoichiometry_and_balances(par):
    """Reaction matrix and the H2O, MEA, CO2 and charge balances implied by the atoms.

    Each species is written as a combination of H2O, MEA, CO2 and H+. The coefficients are the
    conservation matrix, with no cancellation between large terms at low loading.
    """
    species = par["species"]
    names = [s["name"] for s in species]
    elements = sorted({e for s in species for e in s["atoms"]})
    composition = np.array([[s["atoms"].get(e, 0) for s in species] for e in elements] + [[s["charge"] for s in species]], float)
    stoichiometry = np.zeros((len(par["reactions"]), len(names)))
    for row, reaction in zip(stoichiometry, par["reactions"]):
        for name, coefficient in reaction["stoichiometry"].items():
            row[names.index(name)] = coefficient
        if np.any(composition @ row):
            raise ValueError(f"Reaction {reaction['name']!r} does not conserve atoms and charge")
    proton = np.array([float(e == "H") for e in elements] + [1.0])
    basis = np.column_stack([composition[:, names.index(k)] for k in APPARENT] + [proton])
    balances = np.rint(np.linalg.lstsq(basis, composition, rcond=None)[0])
    if np.any(basis @ balances != composition) or len(names) != len(balances) + len(stoichiometry):
        raise ValueError("Species and reactions do not close the H2O, MEA, CO2 and charge balances")
    return stoichiometry, balances


class MeaEnrtlModel:
    """Compiled model for one immutable parameter set. Use `load` to create it.

    Solves keep no state between calls, so equal inputs give bit-identical results.
    """

    def __init__(self, parameters: Mapping, fingerprint: str):
        self.identity: str = parameters["identity"]
        self.species: tuple[str, ...] = tuple(s["name"] for s in parameters["species"])
        self.fingerprint = fingerprint
        self.unsupported = _UNSUPPORTED
        self._domain = parameters["validated_domain"]
        self._molar_mass = {k: v["molar_mass_kg_mol"] for k, v in parameters["solvents"].items()}
        self._stoichiometry, balances = _stoichiometry_and_balances(parameters)

        T, n = ca.SX.sym("T"), ca.SX.sym("n", len(self.species))
        gibbs, ln_gamma = _activity_expressions(parameters, n, T)
        ln_K = _ln_equilibrium_constants(parameters, self._stoichiometry, T)
        self._gibbs = ca.Function("gibbs", [T, n], [gibbs])
        self._ln_gamma = ca.Function("ln_gamma", [T, n], [ln_gamma])
        self._ln_K = ca.Function("ln_K", [T], [ln_K])
        self._fugacity = ca.Function("fugacity", [T, n], [ca.exp(_ln_fugacity_co2(parameters, n, T, ln_gamma)), ln_gamma])

        feed, ln_n = ca.SX.sym("feed", 3), ca.SX.sym("ln_n", len(self.species))
        reactions = ca.mtimes(ca.DM(self._stoichiometry), ca.log(n / ca.sum1(n)) + ln_gamma) - ln_K
        # Balances are scaled by their apparent amounts, and the charge balance by CO2
        conserved = ca.mtimes(ca.DM(balances), n) / ca.vertcat(feed, feed[2]) - ca.DM([1, 1, 1, 0])
        residual = ca.substitute(ca.vertcat(reactions, conserved), n, ca.exp(ln_n))
        self._system = ca.Function("system", [ln_n, T, feed], [residual, ca.densify(ca.jacobian(residual, ln_n))])

    def excess_gibbs_rt(self, T_K: float, true_amounts: Mapping[str, float]) -> float:
        """n*Gex*/(RT) in mol for positive true-species amounts in mol."""
        return float(self._gibbs(T_K, self._vector(true_amounts)))

    def activity_coefficients(self, T_K: float, true_amounts: Mapping[str, float]) -> dict[str, float]:
        """ln(gamma) at a given true composition, in the reference states of `EnrtlState.ln_gamma`."""
        return self._named(self._ln_gamma(T_K, self._vector(true_amounts)))

    def solve(self, T_K: float, apparent_amounts: Mapping[str, float]) -> EnrtlState:
        """Equilibrium speciation for apparent CO2, MEA and H2O amounts on any common molar scale.

        Every amount must be positive; a loading of 1e-6 mol CO2/mol MEA solves, zero does not.
        """
        if set(apparent_amounts) != set(APPARENT):
            raise ValueError(f"apparent_amounts needs exactly the keys {APPARENT}, got {tuple(apparent_amounts)}")
        T = float(T_K)
        feed = np.array([float(apparent_amounts[k]) for k in APPARENT])
        if not isfinite(T) or T <= 0:
            raise ValueError(f"T_K must be finite and positive, got {T_K}")
        if not np.all(np.isfinite(feed)) or np.any(feed <= 0):
            raise ValueError(f"Apparent amounts must be finite and positive, got {dict(apparent_amounts)}")
        feed /= feed.sum()

        ln_n, residual, iterations = self._newton(T, feed)
        n = np.exp(ln_n)
        fugacity, ln_gamma = self._fugacity(T, n)
        x = n / n.sum()
        ln_gamma = self._named(ln_gamma)
        return EnrtlState(
            true_amounts=self._named(n),
            true_mole_fractions=self._named(x),
            fugacity_CO2_Pa=float(fugacity),
            activity_H2O=float(x[self.species.index("H2O")] * np.exp(ln_gamma["H2O"])),
            ln_gamma=ln_gamma,
            residual=residual,
            iterations=iterations,
            in_validated_domain=self._in_domain(T, feed),
        )

    def _newton(self, T, feed):
        def evaluate(point):
            F, J = self._system(point, T, feed)
            F = F.full().ravel()
            return F, J, float(np.abs(F).max())

        ln_n = self._initial_guess(T, feed)
        F, J, residual = evaluate(ln_n)
        for iteration in range(MAX_ITERATIONS):
            if residual <= RESIDUAL_TOLERANCE:
                return ln_n, residual, iteration
            if not isfinite(residual):
                break
            try:
                step = np.linalg.solve(J.full(), -F)
            except np.linalg.LinAlgError:
                break
            step *= min(1.0, MAX_LOG_STEP / np.abs(step).max())
            for _ in range(30):
                trial = ln_n + step
                F, J, trial_residual = evaluate(trial)
                if trial_residual < residual:
                    break
                step /= 2
            else:
                break
            ln_n, residual = trial, trial_residual
        raise ConvergenceError(f"{self.identity}: speciation did not converge at T = {T} K, feed (H2O, MEA, CO2) = {feed}", residual)

    def _initial_guess(self, T, feed):
        """Ideal-solution estimate that assumes nearly all CO2 is bound.

        Per mole of MEA, carbamate c and bicarbonate a - c follow from MEA + HCO3- = MEACOO- + H2O.
        The remaining species follow from the other reactions at unit activity coefficients.
        """
        water, amine, co2 = feed
        ln_K = self._ln_K(T).full().ravel()
        loading = co2 / amine
        bound = 0.97 * min(loading, 1.0)
        k = np.exp(ln_K[0] - ln_K[1]) * amine / water
        product = bound * (1 - bound)
        c = 2 * k * product / (k + 1 + np.sqrt((k + 1) ** 2 - 4 * k * k * product))
        major = {
            "H2O": water,
            "MEA": amine * (1 - bound - c),
            "MEAH+": amine * bound,
            "MEACOO-": amine * c,
            "HCO3-": amine * (bound - c),
        }
        known = [self.species.index(k) for k in major]
        unknown = [i for i in range(len(self.species)) if i not in known]
        ln_n = np.zeros(len(self.species))
        ln_n[known] = np.log(np.maximum(list(major.values()), 1e-12 * co2))
        nu = self._stoichiometry[1:]
        ln_n[unknown] = np.linalg.solve(nu[:, unknown], ln_K[1:] - nu[:, known] @ ln_n[known])
        return ln_n

    def _in_domain(self, T, feed):
        water, amine, co2 = feed
        mass = amine * self._molar_mass["MEA"]
        values = {
            "T_K": T,
            "loading_mol_mol": co2 / amine,
            "unloaded_MEA_mass_fraction": mass / (mass + water * self._molar_mass["H2O"]),
        }
        return all(low * (1 - 1e-9) <= values[k] <= high * (1 + 1e-9) for k, (low, high) in self._domain.items())

    def _vector(self, true_amounts):
        if set(true_amounts) != set(self.species):
            raise ValueError(f"true_amounts needs exactly the keys {self.species}, got {tuple(true_amounts)}")
        n = np.array([float(true_amounts[k]) for k in self.species])
        if not np.all(np.isfinite(n)) or np.any(n <= 0):
            raise ValueError("True amounts must be finite and positive")
        return n

    def _named(self, values):
        return dict(zip(self.species, np.array(values).ravel().tolist()))

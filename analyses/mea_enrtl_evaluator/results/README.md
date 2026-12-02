# MEA eNRTL evaluator: comparison with measurements

`mea_enrtl` computes the liquid equilibrium of MEA-H2O-CO2 with two parameter sets. Both converge
from a cold start on all 10,000 sampled absorber states in about 0.4 ms each. Against 228 CO2
pressure measurements from five sources, the mean absolute error is 41 % for `zhang_que_chen_2011`
and 36 % for `local_6param_packet_v1`. All numerical checks passed.

`validate.py` generates this page and the CSV files beside it. Run it from the repository root with
`uv run --project mea_enrtl python analyses/mea_enrtl_evaluator/validate.py`.

## Parameter sets

| | `zhang_que_chen_2011` | `local_6param_packet_v1` |
|---|---|---|
| Origin | Zhang, Que and Chen (2011), reduced from nine to six true species | local fit of six reaction parameters |
| Equilibrium constants | standard-state Gibbs energies | fitted ln K, enthalpy and heat capacity change |
| Activity coefficients | exact derivatives of the excess Gibbs energy | permittivity, molar volume and ionic charge fractions held constant |
| CO2 reference | Henry constants in water and MEA, mixed-solvent rule | Henry constant in water |
| Gibbs-Duhem relation | satisfied to rounding error | not satisfied, residual up to 0.10 |
| SHA-256 of the parameter file | `d093e0e4582fecb2debd065a699fbf6a8267644723a08de0d9c284d8dd8b3316` | `273579e77c9ae990945e2056b4edce60026b121caf05693c65d441fd7b24e71b` |

The Gibbs-Duhem residual is the largest component of the sum of x_i d(ln gamma_i)/dn_j for one mole of
true species, over 20 states at 40-120 °C and loading 0.1-0.5. Euler's relation, which equates the sum of
x_i ln gamma_i with the molar excess Gibbs energy, holds to rounding error for both sets. The local set
inherits its residual from the derivative convention under which its parameters were fitted.

## CO2 pressure

Mean absolute percentage error, with the mean signed error in parentheses. Scored rows have
0.1 < loading < 0.6 and temperature up to 125 °C. The model value is the CO2 fugacity and is compared
directly with the reported partial pressure; no gas-phase correction is applied.

| Source | n | Zhang, six species | Local | Zhang, nine species | Role in Zhang fit | Role in local fit |
| --- | --- | --- | --- | --- | --- | --- |
| Jou 1995 | 41 | 49 (+48) | 65 (+62) | 49 (+48) | fitted | fitted |
| Hilliard 2008 | 55 | 35 (+12) | 43 (+23) | 34 (+11) | fitted | fitted |
| Aronu 2011 | 89 | 49 (+7) | 26 (+2) | 49 (+6) | not fitted | fitted |
| Xu 2011 | 24 | 31 (+16) | 23 (+2) | 31 (+16) | fitted | not fitted |
| Mamun 2005 | 19 | 10 (+10) | 18 (-18) | 10 (+10) | fitted | fitted |
| pooled | 228 | 41 (+17) | 36 (+16) | 40 (+16) | - | - |
| Dugas and Rochelle 2011 (7 m MEA, 40 and 60 °C) | 6 | 29 (-29) | 12 (-10) | 30 (-30) | not fitted | not fitted |

Zhang is closer for Jou 1995, Hilliard 2008, Mamun 2005; the local set is closer for Aronu 2011, Xu 2011 and for the six Dugas states.
Zhang is below 6 of the six Dugas pressures, by up to 46 % at 40 °C and loading 0.50. Most of the sources were used in one fit or the other, as the
last two columns show. Those rows measure how well each model correlates its data. Only the rows
marked "not fitted" test a prediction, and each is one laboratory's data set.

`vle_points.csv` holds every row, including those outside the scored range. `vle_summary.csv` adds the
error restricted to the declared domain of 20-120 °C, loading 0.05-0.60 and 15-40 wt% MEA.

CO2 pressure increases with loading at every step from 0.05 to 0.55 at 40, 60, 80 and 120 °C for all three
models (`grid_monotonicity.csv`).

## Liquid speciation

Mean absolute error in true mole fraction against NMR measurements. Böttinger reports MEA and MEAH+
as one sum.

| Source | Values | Zhang, six species | Local | Zhang, nine species | Role in Zhang fit | Role in local fit |
| --- | --- | --- | --- | --- | --- | --- |
| Bottinger 2007 | 204 | 0.0023 | 0.0023 | 0.0023 | not fitted | not fitted |
| Jakobsen 2005 | 96 | 0.0058 | 0.0058 | 0.0059 | fitted | fitted |
| Matin 2012 | 76 | 0.0034 | 0.0033 | 0.0034 | not fitted | fitted |

The errors of the three models are nearly equal, so these data do not distinguish them.

## Heat of absorption

The liquid enthalpy of the Zhang set is H = -R T² d/dT [sum n_i mu_i°/(RT) + nGex*/(RT)] at fixed true
amounts. The heat released between two successive loadings of a calorimeter run is the liquid enthalpy
change less that of the added ideal-gas CO2. This includes the reaction, dissolution and excess
contributions. Kim and Svendsen (2007) measured it at 30 wt% MEA, and Zhang used these data in the fit.
Values are mean absolute error in kJ/mol CO2, with the mean signed error in parentheses.

| T, °C | n | All points | n | Loading < 0.45 * | Mean measured * |
| --- | --- | --- | --- | --- | --- |
| 40 | 37 | 3.9 (+0.2) | 19 | 2.5 (+2.4) | 83 |
| 80 | 29 | 6.4 (-2.8) | 18 | 3.0 (+1.6) | 93 |
| 120 | 20 | 18.7 (-7.6) | 16 | 14.5 (-4.4) | 102 |

\* Also leaves out the first points that the source excluded from its own integration.

Agreement is close at 40 and 80 °C below loading 0.45. Above that loading the measured heat falls steeply, and a
small shift in loading produces a large error. At 120 °C the model is below 14 of the 16 points in the restricted
set, and one reading of 9.6 kJ/mol at loading 0.45 supplies 32 % of their total absolute error.
The local set is left out because its activity coefficients are not the derivatives of its excess Gibbs energy, so this
enthalpy expression does not describe it. `enthalpy_points.csv` lists each point.

## Six species compared with nine

The packaged Zhang set omits H3O+, OH- and CO3--. `nine_species_extension.json` restores them with the
published standard states. The largest change in CO2 pressure is 2.8 %, at 40 °C and loading 0.40.
The largest change in any mole fraction is 0.0009, which is the omitted carbonate. Both are small beside the errors above.
The nine-species standard states also give ln Ka of MEAH+ within 0.14 of Kim et al. (2011) from 25 to 90 °C
(`mea_dissociation.csv`).

## Speed and convergence

States were sampled uniformly over 30-90 °C, 20-40 wt% MEA and loading 0.05-0.55. Each solve starts from the
feed alone and ends at a scaled residual of 1e-12 or less. Times are for one thread on the development workstation.

| Parameter set | Converged | Median ms | 95th percentile ms | Maximum ms | Median (maximum) iterations |
| --- | --- | --- | --- | --- | --- |
| zhang_que_chen_2011 | 10000 of 10000 | 0.39 | 0.46 | 0.75 | 4 (5) |
| local_6param_packet_v1 | 10000 of 10000 | 0.36 | 0.41 | 0.79 | 4 (5) |

## Use in MEA-Absorption-Column#92

```python
import mea_enrtl

model = mea_enrtl.load("zhang_que_chen_2011")  # compile once, at import or model setup
state = model.solve(T_liquid, {"CO2": x_CO2, "MEA": x_MEA, "H2O": x_H2O})  # apparent mole fractions

f_CO2 = state.fugacity_CO2_Pa   # Pa, for the CO2 driving force
a_H2O = state.activity_H2O      # multiply by the water saturation pressure
C_true = {k: v * rho_mol_l for k, v in state.true_amounts.items()}  # rho_mol_l in apparent mol/m3
```

Pin the wheel by SHA-256 and record `model.identity` and `model.fingerprint` with each column result.
`solve` needs positive amounts of all three components; a loading of 1e-6 works and zero raises `ValueError`.
Handle `ConvergenceError` explicitly. Check `state.in_validated_domain`, which flags an extrapolation but does not stop it.

**True concentrations.** `ABS_Column.py:194` computes `Cl_true` as the true mole fraction times the apparent
molar density. Reaction reduces the number of moles, so this overstates every true concentration. At 40 °C,
30 wt% MEA and loading 0.5, one apparent mole becomes 0.947 true moles and the overstatement is 6 %.
`state.true_amounts` is per apparent mole, so multiplying it by the apparent density gives the correct value.

## Limits

- These comparisons are with literature measurements of equilibrium. They do not test the column model, kinetics or mass transfer.
- The CO2 fugacity of the Zhang set uses the mixed-solvent Henry rule, as published, while its reactions use
  the aqueous reference state. The two are not identical: at 40 °C, 30 wt% MEA and loading 0.3 the published rule gives
  0.90 times the fugacity implied by the aqueous reference state.
- Zhang and Chen (2011) print the last Henry coefficient for CO2 in water with two digits (-0.012). With the Yan and Chen (2010)
  coefficients listed by Akula et al. (2023), the free CO2 mole fraction rises by 17 % and the CO2
  pressure by 0.8 % at the same state. The free CO2 concentration is therefore the less certain output, and it enters any
  Henry constant the column derives as fugacity over concentration.
- The steam tables and PC-SAFT vapor corrections used by the authors are replaced by vapor-pressure correlations with a
  second virial coefficient. The reference pressure of 101325 Pa is not printed in the papers.
- The partial molar volume of CO2 in MEA extrapolates the Brelvi-O'Connell correlation beyond its density range.
- The local set keeps its 300 Å Born radius and zero ion-pair interaction parameters. These are fitted-model choices, not physical radii.
- The package gives no liquid density, viscosity, heat capacity or gas-phase properties (`model.unsupported`).

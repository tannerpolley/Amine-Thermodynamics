# DEA intercept-release

**Transfer holds at the reported model resolution**

Objective 2.6081229 → 2.5908757.
Selected start E.

Criterion applied after the result was seen.

Screened starts and their dispositions are E — Transfer holds at the reported model resolution, A — Transfer holds at the reported model resolution.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | 0.4395963 | 3.4143 | 0.09603 | — |
| pair/carbonate-anion/water/k_ij/a0 | -1 | -1 | — | — | lower |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.


| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.498564 | 3.4143 |
| bicarbonate-anion | 393.15 | 0.485188 | 0.813059 | 3.4143 |
| carbonate-anion | 313.15 | -0.970553 | -0.970553 | — |
| carbonate-anion | 393.15 | -0.813503 | -0.813503 | — |

1170 no descent in the finite search

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 2.60812 | 2.59088 | same minimum (converged) | 0 | 15 |
| A | 65.7489 | 2.59088 | near-equal (converged) | 0.000105958 | 19 |
| LHS-16-displaced | 4915.28 | 2.60668 | ineligible (limit_reached) | 0.784927 | 188 |
| LHS-23-displaced | 13145.1 | 2796.35 | distinct worse (converged) | 330.013 | 72 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| comparison only | Bottinger-HCO3 | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 25 / 25 | 0.017207 | 0.995 |
| comparison only | Bottinger-DEACOO | mole_fraction | carbamate-anion | absorber | 25 / 25 | 0.028575 | 0.97819 |
| comparison only | Bottinger-DEA_plus_DEAH | mole_fraction | diethanolamine, protonated-diethanolamine | absorber | 25 / 25 | 0.018658 | 1.0013 |
| comparison only | other sources | partial_pressure | carbon-dioxide | between | 4 / 4 | 0.091375 | 0.96111 |
| comparison only | Lawson-VIII | partial_pressure | carbon-dioxide | absorber | 6 / 6 | 0.0011039 | 0.9989 |
| comparison only | Weiland | phase_density |  | absorber | 44 / 44 | 0.0072985 | 0.9931 |
| comparison only | other sources | pressure |  | absorber | 2 / 2 | 0 | 1 |
| comparison only | other sources | pressure |  | between | 1 / 1 | 0 | 1 |
| comparison only | Cai | pressure |  | stripper | 6 / 6 | 0 | 1 |
| comparison only | Horstmann | residual_excess_enthalpy |  | between | 14 / 14 | 0 | 1 |
| fitted | Carson | heat |  | absorber | 50 / 50 | 0.030397 | 0.97348 |
| fitted | other sources | partial_pressure | carbon-dioxide | stripper | 3 / 3 | 0.029325 | 0.99484 |
| fitted | Lal | partial_pressure | carbon-dioxide | absorber | 7 / 7 | 0.0095963 | 1.0008 |
| fitted | Lawson | partial_pressure | carbon-dioxide | absorber | 19 / 19 | 0.01578 | 1.0036 |
| fitted | Lawson | partial_pressure | carbon-dioxide | between | 8 / 8 | 0.04507 | 0.99062 |
| fitted | Lal | partial_pressure | carbon-dioxide | stripper | 21 / 21 | 0.0077477 | 0.99829 |
| not fitted | Lal | partial_pressure | carbon-dioxide | absorber | 10 / 10 | 0.0089426 | 1.0089 |
| not fitted | SeoHong | partial_pressure | carbon-dioxide | absorber | 16 / 16 | 0.0029883 | 1.0027 |
| not fitted | Lal | partial_pressure | carbon-dioxide | stripper | 6 / 6 | 0.022094 | 0.97791 |
| not fitted | Lawson-394K | partial_pressure | carbon-dioxide | stripper | 7 / 7 | 0.040479 | 0.98318 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| comparison only | Bottinger-DEACOO | mol/mol | 25 / 25 | 23 | 14.057 | 13.735 |
| comparison only | Bottinger-DEA_plus_DEAH | mol/mol | 25 / 25 | 25 | 4.7357 | 4.7438 |
| comparison only | Bottinger-HCO3 | mol/mol | 25 / 25 | 19 | 13.816 | 13.661 |
| comparison only | Cai | Pa | 9 / 9 | 9 | 38.532 | 38.532 |
| comparison only | Horstmann | J/mol mixture | 14 / 14 | 14 | 17.136 | 17.136 |
| comparison only | Lawson-VIII | Pa | 10 / 10 | 10 | 45.024 | 44.815 |
| comparison only | Weiland | kg/m3 | 44 / 44 | 44 | 0.94441 | 0.9379 |
| fitted | Carson | J/mol CO2 | 50 / 50 | 50 | 1.2863 | 1.2522 |
| fitted | Lal | Pa | 28 / 28 | 28 | 18.669 | 18.656 |
| fitted | Lawson | Pa | 30 / 30 | 30 | 11.022 | 11.037 |
| not fitted | Lal | Pa | 16 / 16 | 16 | 72.114 | 71.036 |
| not fitted | Lawson-394K | Pa | 7 / 7 | 7 | 8.7427 | 8.5956 |
| not fitted | SeoHong | Pa | 16 / 16 | 16 | 92.235 | 92.485 |

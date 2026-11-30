# DEA full-release

**Transfer holds at the reported model resolution**

Objective 2.6081229 → 2.0241523.
Selected start E.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | 0.6191936 | 3.0088 | 0.1687 | — |
| pair/carbonate-anion/water/k_ij/a0 | -1 | -1 | — | — | lower |
| component/carbamate-anion/dispersion_energy_over_k | 203.871 | 119.6181 | 11.328 | -7.438 | — |
| pair/bicarbonate-anion/protonated-diethanolamine/k_ij | 1 | 1 | — | — | upper |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.


| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.678161 | 3.0088 |
| bicarbonate-anion | 393.15 | 0.485188 | 0.992656 | 3.0088 |
| carbonate-anion | 313.15 | -0.970553 | -0.970553 | — |
| carbonate-anion | 393.15 | -0.813503 | -0.813503 | — |

1170 no descent in the finite search

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 2.60812 | 2.02415 | same minimum (converged) | 0 | 21 |
| A | 65.7489 | 2.02512 | ineligible (limit_reached) | 0.218274 | 149 |
| LHS-16-displaced | 5069.43 | 2.02415 | same minimum (converged) | 5.94972e-05 | 85 |
| LHS-23-displaced | 14664.4 | 2707.72 | ineligible (limit_reached) | 365.61 | 183 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| comparison only | Bottinger-HCO3 | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 25 / 25 | 0.47226 | 0.92107 |
| comparison only | Bottinger-DEACOO | mole_fraction | carbamate-anion | absorber | 25 / 25 | 0.83754 | 0.96756 |
| comparison only | Bottinger-DEA_plus_DEAH | mole_fraction | diethanolamine, protonated-diethanolamine | absorber | 25 / 25 | 0.54522 | 0.90233 |
| comparison only | other sources | partial_pressure | carbon-dioxide | between | 4 / 4 | 0.59745 | 0.77819 |
| comparison only | Lawson-VIII | partial_pressure | carbon-dioxide | absorber | 6 / 6 | 0.054579 | 1.0546 |
| comparison only | Weiland | phase_density |  | absorber | 44 / 44 | 0.13683 | 0.87573 |
| comparison only | other sources | pressure |  | absorber | 2 / 2 | 0 | 1 |
| comparison only | other sources | pressure |  | between | 1 / 1 | 0 | 1 |
| comparison only | Cai | pressure |  | stripper | 6 / 6 | 0 | 1 |
| comparison only | Horstmann | residual_excess_enthalpy |  | between | 14 / 14 | 0 | 1 |
| fitted | Carson | heat |  | absorber | 50 / 50 | 0.35146 | 0.86627 |
| fitted | other sources | partial_pressure | carbon-dioxide | stripper | 3 / 3 | 0.19492 | 0.80508 |
| fitted | Lal | partial_pressure | carbon-dioxide | absorber | 7 / 7 | 0.75367 | 0.74164 |
| fitted | Lawson | partial_pressure | carbon-dioxide | absorber | 19 / 19 | 0.53292 | 0.73577 |
| fitted | Lawson | partial_pressure | carbon-dioxide | between | 8 / 8 | 0.76695 | 1.0528 |
| fitted | Lal | partial_pressure | carbon-dioxide | stripper | 21 / 21 | 0.46159 | 1.0361 |
| not fitted | Lal | partial_pressure | carbon-dioxide | absorber | 10 / 10 | 0.08162 | 0.98176 |
| not fitted | SeoHong | partial_pressure | carbon-dioxide | absorber | 16 / 16 | 0.059644 | 0.95674 |
| not fitted | Lal | partial_pressure | carbon-dioxide | stripper | 6 / 6 | 0.13815 | 1.1382 |
| not fitted | Lawson-394K | partial_pressure | carbon-dioxide | stripper | 7 / 7 | 0.19426 | 1.0297 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| comparison only | Bottinger-DEACOO | mol/mol | 25 / 25 | 23 | 14.057 | 14.882 |
| comparison only | Bottinger-DEA_plus_DEAH | mol/mol | 25 / 25 | 25 | 4.7357 | 4.3578 |
| comparison only | Bottinger-HCO3 | mol/mol | 25 / 25 | 19 | 13.816 | 13.174 |
| comparison only | Cai | Pa | 9 / 9 | 9 | 38.532 | 38.532 |
| comparison only | Horstmann | J/mol mixture | 14 / 14 | 14 | 17.136 | 17.136 |
| comparison only | Lawson-VIII | Pa | 10 / 10 | 10 | 45.024 | 46.317 |
| comparison only | Weiland | kg/m3 | 44 / 44 | 44 | 0.94441 | 0.82705 |
| fitted | Carson | J/mol CO2 | 50 / 50 | 50 | 1.2863 | 1.1129 |
| fitted | Lal | Pa | 28 / 28 | 28 | 18.669 | 17.135 |
| fitted | Lawson | Pa | 30 / 30 | 30 | 11.022 | 8.562 |
| not fitted | Lal | Pa | 16 / 16 | 16 | 72.114 | 79.484 |
| not fitted | Lawson-394K | Pa | 7 / 7 | 7 | 8.7427 | 9.0021 |
| not fitted | SeoHong | Pa | 16 / 16 | 16 | 92.235 | 88.245 |

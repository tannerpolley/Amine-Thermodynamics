# DEA mea-fitted-base

**Bases not discriminated**

Objective 2.6081229 → 2.2712158.
Selected start E.

This comparison changes the shared water–anion and carbamate parameters together.

| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.947083 | — |
| bicarbonate-anion | 393.15 | 0.485188 | 0.947083 | — |
| carbonate-anion | 313.15 | -0.970553 | -0.25 | — |
| carbonate-anion | 393.15 | -0.813503 | -0.25 | — |

1170 no descent in the finite search

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 66.4486 | 2.27122 | same minimum (converged) | 0 | 11 |
| A | 79.5316 | 2.27122 | same minimum (converged) | 7.98471e-05 | 10 |
| LHS-16-displaced | 5002.17 | 2.27122 | same minimum (converged) | 8.08242e-05 | 46 |
| LHS-23-displaced | 14087.3 | 12403.8 | ineligible (failed) | 746.293 | 133 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| comparison only | Bottinger-HCO3 | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 25 / 25 | 0.080278 | 0.97195 |
| comparison only | Bottinger-DEACOO | mole_fraction | carbamate-anion | absorber | 25 / 25 | 0.12788 | 1.0286 |
| comparison only | Bottinger-DEA_plus_DEAH | mole_fraction | diethanolamine, protonated-diethanolamine | absorber | 25 / 25 | 0.083699 | 0.94617 |
| comparison only | other sources | partial_pressure | carbon-dioxide | between | 4 / 4 | 0.32984 | 1.0728 |
| comparison only | Lawson-VIII | partial_pressure | carbon-dioxide | absorber | 6 / 6 | 0.031728 | 1.0203 |
| comparison only | Weiland | phase_density |  | absorber | 44 / 44 | 0.12072 | 0.88666 |
| comparison only | other sources | pressure |  | absorber | 2 / 2 | 0 | 1 |
| comparison only | other sources | pressure |  | between | 1 / 1 | 0 | 1 |
| comparison only | Cai | pressure |  | stripper | 6 / 6 | 0 | 1 |
| comparison only | Horstmann | residual_excess_enthalpy |  | between | 14 / 14 | 0 | 1 |
| fitted | Carson | heat |  | absorber | 50 / 50 | 0.24298 | 0.92615 |
| fitted | other sources | partial_pressure | carbon-dioxide | stripper | 3 / 3 | 0.24908 | 0.88706 |
| fitted | Lal | partial_pressure | carbon-dioxide | absorber | 7 / 7 | 0.13897 | 0.97985 |
| fitted | Lawson | partial_pressure | carbon-dioxide | absorber | 19 / 19 | 0.2599 | 0.86735 |
| fitted | Lawson | partial_pressure | carbon-dioxide | between | 8 / 8 | 0.53335 | 1.0171 |
| fitted | Lal | partial_pressure | carbon-dioxide | stripper | 21 / 21 | 0.097077 | 1.004 |
| not fitted | Lal | partial_pressure | carbon-dioxide | absorber | 10 / 10 | 0.15088 | 1.1509 |
| not fitted | SeoHong | partial_pressure | carbon-dioxide | absorber | 16 / 16 | 0.068459 | 0.95399 |
| not fitted | Lal | partial_pressure | carbon-dioxide | stripper | 6 / 6 | 0.021851 | 0.98141 |
| not fitted | Lawson-394K | partial_pressure | carbon-dioxide | stripper | 7 / 7 | 0.44339 | 0.97198 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| comparison only | Bottinger-DEACOO | mol/mol | 25 / 25 | 23 | 14.057 | 14.349 |
| comparison only | Bottinger-DEA_plus_DEAH | mol/mol | 25 / 25 | 25 | 4.7357 | 4.4872 |
| comparison only | Bottinger-HCO3 | mol/mol | 25 / 25 | 19 | 13.816 | 13.688 |
| comparison only | Cai | Pa | 9 / 9 | 9 | 38.532 | 38.532 |
| comparison only | Horstmann | J/mol mixture | 14 / 14 | 14 | 17.136 | 17.136 |
| comparison only | Lawson-VIII | Pa | 10 / 10 | 10 | 45.024 | 46.157 |
| comparison only | Weiland | kg/m3 | 44 / 44 | 44 | 0.94441 | 0.83738 |
| fitted | Carson | J/mol CO2 | 50 / 50 | 50 | 1.2863 | 1.1895 |
| fitted | Lal | Pa | 28 / 28 | 28 | 18.669 | 18.563 |
| fitted | Lawson | Pa | 30 / 30 | 30 | 11.022 | 9.7605 |
| not fitted | Lal | Pa | 16 / 16 | 16 | 72.114 | 73.585 |
| not fitted | Lawson-394K | Pa | 7 / 7 | 7 | 8.7427 | 8.4978 |
| not fitted | SeoHong | Pa | 16 / 16 | 16 | 92.235 | 87.991 |

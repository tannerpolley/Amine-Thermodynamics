# MDEA full-release

**Transfer fails**

Objective 17.465058 → 14.973637.
Selected start E.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | 0.7221081 | 0.1362 | 4.482 | — |
| pair/carbonate-anion/water/k_ij/a0 | -1 | 1 | — | — | upper |
| pair/bicarbonate-anion/water/k_ij/a1 | 0.003931188 | 0.007722231 | 0.0013048 | 2.906 | — |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.

The intercept–slope conditional correlation for water–bicarbonate-anion is 0.8066.

| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.837942 | 0.15242 |
| bicarbonate-anion | 393.15 | 0.485188 | 1.45572 | 0.24728 |
| carbonate-anion | 313.15 | -0.970553 | 1.02945 | — |
| carbonate-anion | 393.15 | -0.813503 | 1.1865 | — |

582 no descent in the finite search, 27 liquid plus vapor-connected phase, 918 searched, no instability

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 17.4651 | 14.9736 | same minimum (converged) | 0 | 67 |
| A | 18.8578 | 14.9736 | same minimum (converged) | 2.85475e-05 | 71 |
| LHS-28 | 54622 | 2058.54 | ineligible (limit_reached) | 190.891 | 82 |
| LHS-46-displaced | 24093.2 | 14.9736 | same minimum (converged) | 8.37463e-05 | 180 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | Jakobsen | amount_ratio | bicarbonate-anion, carbonate-anion | absorber | 8 / 8 | 0.00084032 | 0.99916 |
| fitted | Jakobsen | amount_ratio | protonated-methyldiethanolamine | absorber | 8 / 8 | 0.14017 | 1.1402 |
| fitted | Cp | equilibrium_isobaric_heat_capacity |  | absorber | 33 / 33 | 1.0587 | 0.84137 |
| fitted | Carson | heat |  | absorber | 40 / 40 | 0.43876 | 0.56208 |
| fitted | loaded-density | phase_density |  | absorber | 33 / 33 | 0.12133 | 0.97727 |
| fitted | unloaded-density | phase_density |  | absorber | 16 / 16 | 0.14263 | 0.96482 |
| fitted | unloaded-density | phase_density |  | stripper | 8 / 8 | 0.053689 | 0.94631 |
| fitted | Kim | pressure |  | absorber | 40 / 40 | 0.20452 | 1.1614 |
| fitted | Kuranov | pressure |  | absorber | 37 / 37 | 0.16396 | 1.0134 |
| fitted | Kim | pressure |  | stripper | 21 / 21 | 0.085269 | 1.0853 |
| fitted | Kuranov | pressure |  | stripper | 29 / 29 | 0.38085 | 0.87912 |
| fitted | other sources | pressure |  | stripper | 4 / 4 | 0.083396 | 1.0834 |
| not fitted | Cp-60wt | equilibrium_isobaric_heat_capacity |  | absorber | 6 / 6 | 0.54581 | 0.59733 |
| not fitted | Zheng | heat |  | absorber | 6 / 6 | 0.28707 | 1.0712 |
| not fitted | other sources | heat |  | absorber | 6 / 12 | 0.44086 | 0.9669 |
| not fitted | other sources | heat |  | stripper | 6 / 12 | 1.0948 | 0.49722 |
| not fitted | Bottinger-bicarbonate-25bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0048121 | 0.9985 |
| not fitted | Bottinger-bicarbonate-5bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0049455 | 0.99849 |
| not fitted | Bottinger-amine-sum-25bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00019846 | 0.99993 |
| not fitted | Bottinger-amine-sum-5bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00020303 | 0.99993 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | absorber | 69 / 69 | 0.4049 | 0.84449 |
| not fitted | Xiao | partial_pressure | carbon-dioxide | absorber | 20 / 20 | 0.24323 | 0.92527 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | stripper | 32 / 32 | 0.096551 | 0.90345 |
| not fitted | density-60wt | phase_density |  | absorber | 11 / 11 | 0.051695 | 1.0421 |
| not fitted | Sedighi | pressure |  | absorber | 15 / 15 | 0.034638 | 0.97367 |
| not fitted | corrected-Kamps | pressure |  | absorber | 13 / 13 | 0.84426 | 1.4124 |
| not fitted | corrected-Kamps | pressure |  | between | 8 / 8 | 0.50314 | 0.9341 |
| not fitted | Kuranov-413K | pressure |  | stripper | 11 / 11 | 0.35577 | 1.3558 |
| not fitted | corrected-Kamps | pressure |  | stripper | 7 / 7 | 0.065105 | 0.9349 |
| not fitted | other sources | pressure |  | stripper | 1 / 1 | 0.072401 | 1.0724 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | Carson | J/mol | 40 / 40 | 40 | 13.108 | 7.3377 |
| fitted | Cp | J/(mol-feed K) | 33 / 33 | 33 | 2.5408 | 2.1377 |
| fitted | Jakobsen | 1 | 16 / 16 | 16 | 13.542 | 15.334 |
| fitted | Kim | Pa | 61 / 61 | 61 | 1.3572 | 1.5288 |
| fitted | Kuranov | Pa | 66 / 66 | 66 | 4.2148 | 4.0336 |
| fitted | Kuranov-binary | Pa | 4 / 4 | 4 | 1.7141 | 1.8571 |
| fitted | loaded-density | kg/m^3 | 33 / 33 | 33 | 0.18208 | 0.17794 |
| fitted | unloaded-density | kg/m^3 | 24 / 24 | 24 | 0.10689 | 0.10204 |
| not fitted | Bottinger-amine-sum-25bar | 1 | 58 / 58 | 58 | 7.218 | 7.2177 |
| not fitted | Bottinger-amine-sum-5bar | 1 | 58 / 58 | 58 | 7.2168 | 7.2166 |
| not fitted | Bottinger-bicarbonate-25bar | 1 | 58 / 58 | 57 | 11.228 | 11.207 |
| not fitted | Bottinger-bicarbonate-5bar | 1 | 58 / 58 | 57 | 11.21 | 11.19 |
| not fitted | Cp-60wt | J/(mol-feed K) | 6 / 6 | 6 | 10.258 | 6.1274 |
| not fitted | Ermatchkov | Pa | 101 / 101 | 101 | 27.455 | 23.818 |
| not fitted | Kuranov-393K | Pa | 1 / 1 | 1 | 3.735 | 4.0054 |
| not fitted | Kuranov-413K | Pa | 11 / 11 | 11 | 4.7374 | 6.4229 |
| not fitted | Merkley | J/mol | 4 / 4 | 4 | 3.0953 | 5.3245 |
| not fitted | Merkley-half-loading | J/mol | 6 / 12 | 6 | 5.9069 | 3.0558 |
| not fitted | Merkley-outside | J/mol | 2 / 8 | 2 | 7.3955 | 3.6457 |
| not fitted | Sedighi | Pa | 15 / 15 | 15 | 78.134 | 76.077 |
| not fitted | Xiao | Pa | 20 / 20 | 20 | 17.584 | 16.27 |
| not fitted | Zheng | J/mol | 6 / 6 | 6 | 4.4461 | 4.7422 |
| not fitted | corrected-Kamps | Pa | 28 / 28 | 28 | 13.525 | 14.869 |
| not fitted | density-60wt | kg/m^3 | 11 / 11 | 11 | 1.2377 | 1.2898 |

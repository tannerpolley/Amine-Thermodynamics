# MDEA mea-fitted-base

**Bases not discriminated**

Objective 17.465058 → 21.128184.
Selected start E.

| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.947083 | — |
| bicarbonate-anion | 393.15 | 0.485188 | 0.947083 | — |
| carbonate-anion | 313.15 | -0.970553 | -0.25 | — |
| carbonate-anion | 393.15 | -0.813503 | -0.25 | — |

583 no descent in the finite search, 26 liquid plus vapor-connected phase, 918 searched, no instability
Active-bound changes on common coordinates include ['protonated-methyldiethanolamine', 'water'] / k_ij (interior → lower).

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 1848.28 | 21.1282 | same minimum (converged) | 0 | 25 |
| A | 1844.99 | 21.1282 | same minimum (converged) | 3.79356e-05 | 31 |
| LHS-28 | 55916.4 | 10120.1 | ineligible (converged) | 359.244 | 43 |
| LHS-46-displaced | 24108.2 | 10629.3 | ineligible (limit_reached) | 368.189 | 74 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | Jakobsen | amount_ratio | bicarbonate-anion, carbonate-anion | absorber | 8 / 8 | 0.0010289 | 0.99974 |
| fitted | Jakobsen | amount_ratio | protonated-methyldiethanolamine | absorber | 8 / 8 | 0.0048867 | 0.99511 |
| fitted | Cp | equilibrium_isobaric_heat_capacity |  | absorber | 33 / 33 | 0.71735 | 1.5861 |
| fitted | Carson | heat |  | absorber | 40 / 40 | 0.11553 | 1.1155 |
| fitted | loaded-density | phase_density |  | absorber | 33 / 33 | 0.10787 | 1.0158 |
| fitted | unloaded-density | phase_density |  | absorber | 16 / 16 | 0.11075 | 1.0387 |
| fitted | unloaded-density | phase_density |  | stripper | 8 / 8 | 0.041181 | 1.0412 |
| fitted | Kim | pressure |  | absorber | 40 / 40 | 0.15968 | 0.87555 |
| fitted | Kuranov | pressure |  | absorber | 37 / 37 | 0.14237 | 1.0285 |
| fitted | Kim | pressure |  | stripper | 21 / 21 | 0.065005 | 0.935 |
| fitted | Kuranov | pressure |  | stripper | 29 / 29 | 0.24291 | 1.0798 |
| fitted | other sources | pressure |  | stripper | 4 / 4 | 0.063924 | 0.93608 |
| not fitted | Cp-60wt | equilibrium_isobaric_heat_capacity |  | absorber | 6 / 6 | 0.5247 | 1.477 |
| not fitted | Zheng | heat |  | absorber | 6 / 6 | 0.069577 | 1.0136 |
| not fitted | other sources | heat |  | absorber | 6 / 12 | 0.17818 | 1.0074 |
| not fitted | other sources | heat |  | stripper | 6 / 12 | 0.88637 | 1.8811 |
| not fitted | Bottinger-bicarbonate-25bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0043683 | 1.001 |
| not fitted | Bottinger-bicarbonate-5bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0044894 | 1.001 |
| not fitted | Bottinger-amine-sum-25bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00017634 | 1 |
| not fitted | Bottinger-amine-sum-5bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00018054 | 1 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | absorber | 69 / 69 | 0.21741 | 1.1456 |
| not fitted | Xiao | partial_pressure | carbon-dioxide | absorber | 20 / 20 | 0.084939 | 0.99797 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | stripper | 32 / 32 | 0.038075 | 1.0381 |
| not fitted | density-60wt | phase_density |  | absorber | 11 / 11 | 0.072072 | 0.93565 |
| not fitted | Sedighi | pressure |  | absorber | 15 / 15 | 0.025906 | 1.0254 |
| not fitted | corrected-Kamps | pressure |  | absorber | 13 / 13 | 0.57085 | 0.85614 |
| not fitted | corrected-Kamps | pressure |  | between | 8 / 8 | 0.45425 | 1.1498 |
| not fitted | Kuranov-413K | pressure |  | stripper | 11 / 11 | 0.3776 | 0.72334 |
| not fitted | corrected-Kamps | pressure |  | stripper | 7 / 7 | 0.019477 | 1.0195 |
| not fitted | other sources | pressure |  | stripper | 1 / 1 | 0.18652 | 0.81348 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | Carson | J/mol | 40 / 40 | 40 | 13.108 | 14.63 |
| fitted | Cp | J/(mol-feed K) | 33 / 33 | 33 | 2.5408 | 4.0299 |
| fitted | Jakobsen | 1 | 16 / 16 | 16 | 13.542 | 13.478 |
| fitted | Kim | Pa | 61 / 61 | 61 | 1.3572 | 1.2254 |
| fitted | Kuranov | Pa | 66 / 66 | 66 | 4.2148 | 4.4259 |
| fitted | Kuranov-binary | Pa | 4 / 4 | 4 | 1.7141 | 1.6046 |
| fitted | loaded-density | kg/m^3 | 33 / 33 | 33 | 0.18208 | 0.18495 |
| fitted | unloaded-density | kg/m^3 | 24 / 24 | 24 | 0.10689 | 0.11117 |
| not fitted | Bottinger-amine-sum-25bar | 1 | 58 / 58 | 58 | 7.218 | 7.218 |
| not fitted | Bottinger-amine-sum-5bar | 1 | 58 / 58 | 58 | 7.2168 | 7.2169 |
| not fitted | Bottinger-bicarbonate-25bar | 1 | 58 / 58 | 57 | 11.228 | 11.24 |
| not fitted | Bottinger-bicarbonate-5bar | 1 | 58 / 58 | 57 | 11.21 | 11.222 |
| not fitted | Cp-60wt | J/(mol-feed K) | 6 / 6 | 6 | 10.258 | 15.151 |
| not fitted | Ermatchkov | Pa | 101 / 101 | 101 | 27.455 | 30.298 |
| not fitted | Kuranov-393K | Pa | 1 / 1 | 1 | 3.735 | 3.0384 |
| not fitted | Kuranov-413K | Pa | 11 / 11 | 11 | 4.7374 | 3.4268 |
| not fitted | Merkley | J/mol | 4 / 4 | 4 | 3.0953 | 4.3636 |
| not fitted | Merkley-half-loading | J/mol | 6 / 12 | 6 | 5.9069 | 8.1532 |
| not fitted | Merkley-outside | J/mol | 2 / 8 | 2 | 7.3955 | 11.402 |
| not fitted | Sedighi | Pa | 15 / 15 | 15 | 78.134 | 80.121 |
| not fitted | Xiao | Pa | 20 / 20 | 20 | 17.584 | 17.548 |
| not fitted | Zheng | J/mol | 6 / 6 | 6 | 4.4461 | 4.5036 |
| not fitted | corrected-Kamps | Pa | 28 / 28 | 28 | 13.525 | 13.483 |
| not fitted | density-60wt | kg/m^3 | 11 / 11 | 11 | 1.2377 | 1.158 |

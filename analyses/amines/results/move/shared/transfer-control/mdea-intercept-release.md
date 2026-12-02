# MDEA intercept-release

**Transfer holds at the reported model resolution**

Objective 17.465058 → 15.570088.
Selected start E.

Criterion applied after the result was seen.

Screened starts and their dispositions are E — Transfer holds at the reported model resolution, LHS-46-displaced — Transfer holds at the reported model resolution.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | 0.4641355 | 0.047219 | 7.463 | — |
| pair/carbonate-anion/water/k_ij/a0 | -1 | 1 | — | — | upper |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.


| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.523103 | 0.047219 |
| bicarbonate-anion | 393.15 | 0.485188 | 0.837598 | 0.047219 |
| carbonate-anion | 313.15 | -0.970553 | 1.02945 | — |
| carbonate-anion | 393.15 | -0.813503 | 1.1865 | — |

582 no descent in the finite search, 26 liquid plus vapor-connected phase, 1 open, 918 searched, no instability
Engine `c8867574` left 2 keys pending at line 0. [Repeated searches](../../mdea/intercept-release/phase/open-searches-38fba6d4.json.gz) on Engine `38fba6d4` settled 2 keys.

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 17.4651 | 15.5701 | same minimum (converged) | 0 | 87 |
| A | 18.8578 | 15.5701 | same minimum (converged) | 0.000120772 | 71 |
| LHS-28 | 56004 | 8591.16 | ineligible (converged) | 384.197 | 130 |
| LHS-46-displaced | 22900.6 | 15.5726 | near-equal (converged) | 0.209941 | 118 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | Jakobsen | amount_ratio | bicarbonate-anion, carbonate-anion | absorber | 8 / 8 | 0.001801 | 0.9982 |
| fitted | Jakobsen | amount_ratio | protonated-methyldiethanolamine | absorber | 8 / 8 | 0.37227 | 1.3723 |
| fitted | Cp | equilibrium_isobaric_heat_capacity |  | absorber | 33 / 33 | 0.78005 | 0.83539 |
| fitted | Carson | heat |  | absorber | 40 / 40 | 0.52771 | 0.49068 |
| fitted | loaded-density | phase_density |  | absorber | 33 / 33 | 0.1931 | 0.99741 |
| fitted | unloaded-density | phase_density |  | absorber | 16 / 16 | 0.096479 | 0.97372 |
| fitted | unloaded-density | phase_density |  | stripper | 8 / 8 | 0.035184 | 0.96482 |
| fitted | Kim | pressure |  | absorber | 40 / 40 | 0.13945 | 1.108 |
| fitted | Kuranov | pressure |  | absorber | 37 / 37 | 0.24309 | 0.96786 |
| fitted | Kim | pressure |  | stripper | 21 / 21 | 0.055039 | 1.055 |
| fitted | Kuranov | pressure |  | stripper | 29 / 29 | 0.27506 | 0.88569 |
| fitted | other sources | pressure |  | stripper | 4 / 4 | 0.055074 | 1.0551 |
| not fitted | Cp-60wt | equilibrium_isobaric_heat_capacity |  | absorber | 6 / 6 | 0.26251 | 0.8847 |
| not fitted | Zheng | heat |  | absorber | 6 / 6 | 0.7277 | 1.1868 |
| not fitted | other sources | heat |  | absorber | 6 / 12 | 0.52765 | 0.93124 |
| not fitted | other sources | heat |  | stripper | 6 / 12 | 0.42142 | 0.65799 |
| not fitted | Bottinger-bicarbonate-25bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0046673 | 0.99916 |
| not fitted | Bottinger-bicarbonate-5bar | mole_fraction | bicarbonate-anion, carbonate-anion | absorber | 58 / 58 | 0.0047721 | 0.99922 |
| not fitted | Bottinger-amine-sum-25bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00018243 | 0.99993 |
| not fitted | Bottinger-amine-sum-5bar | mole_fraction | methyldiethanolamine, protonated-methyldiethanolamine | absorber | 58 / 58 | 0.00018618 | 0.99993 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | absorber | 69 / 69 | 0.30457 | 0.88212 |
| not fitted | Xiao | partial_pressure | carbon-dioxide | absorber | 20 / 20 | 0.31383 | 0.85721 |
| not fitted | Ermatchkov | partial_pressure | carbon-dioxide | stripper | 32 / 32 | 0.096657 | 0.90334 |
| not fitted | density-60wt | phase_density |  | absorber | 11 / 11 | 0.14234 | 1.1314 |
| not fitted | Sedighi | pressure |  | absorber | 15 / 15 | 0.051947 | 0.98682 |
| not fitted | corrected-Kamps | pressure |  | absorber | 13 / 13 | 1.3355 | 1.7825 |
| not fitted | corrected-Kamps | pressure |  | between | 8 / 8 | 0.4734 | 1.0255 |
| not fitted | Kuranov-413K | pressure |  | stripper | 11 / 11 | 0.13164 | 0.97907 |
| not fitted | corrected-Kamps | pressure |  | stripper | 7 / 7 | 0.18441 | 0.81559 |
| not fitted | other sources | pressure |  | stripper | 1 / 1 | 0.21243 | 0.78757 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | Carson | J/mol | 40 / 40 | 40 | 13.108 | 6.3975 |
| fitted | Cp | J/(mol-feed K) | 33 / 33 | 33 | 2.5408 | 2.1225 |
| fitted | Jakobsen | 1 | 16 / 16 | 16 | 13.542 | 18.135 |
| fitted | Kim | Pa | 61 / 61 | 61 | 1.3572 | 1.4707 |
| fitted | Kuranov | Pa | 66 / 66 | 66 | 4.2148 | 3.9338 |
| fitted | Kuranov-binary | Pa | 4 / 4 | 4 | 1.7141 | 1.8085 |
| fitted | loaded-density | kg/m^3 | 33 / 33 | 33 | 0.18208 | 0.18161 |
| fitted | unloaded-density | kg/m^3 | 24 / 24 | 24 | 0.10689 | 0.10355 |
| not fitted | Bottinger-amine-sum-25bar | 1 | 58 / 58 | 58 | 7.218 | 7.2175 |
| not fitted | Bottinger-amine-sum-5bar | 1 | 58 / 58 | 58 | 7.2168 | 7.2164 |
| not fitted | Bottinger-bicarbonate-25bar | 1 | 58 / 58 | 57 | 11.228 | 11.216 |
| not fitted | Bottinger-bicarbonate-5bar | 1 | 58 / 58 | 57 | 11.21 | 11.199 |
| not fitted | Cp-60wt | J/(mol-feed K) | 6 / 6 | 6 | 10.258 | 9.0753 |
| not fitted | Ermatchkov | Pa | 101 / 101 | 101 | 27.455 | 24.446 |
| not fitted | Kuranov-393K | Pa | 1 / 1 | 1 | 3.735 | 2.9416 |
| not fitted | Kuranov-413K | Pa | 11 / 11 | 11 | 4.7374 | 4.6383 |
| not fitted | Merkley | J/mol | 4 / 4 | 4 | 3.0953 | 4.1735 |
| not fitted | Merkley-half-loading | J/mol | 6 / 12 | 6 | 5.9069 | 4.6042 |
| not fitted | Merkley-outside | J/mol | 2 / 8 | 2 | 7.3955 | 3.1203 |
| not fitted | Sedighi | Pa | 15 / 15 | 15 | 78.134 | 77.104 |
| not fitted | Xiao | Pa | 20 / 20 | 20 | 17.584 | 15.073 |
| not fitted | Zheng | J/mol | 6 / 6 | 6 | 4.4461 | 5.2323 |
| not fitted | corrected-Kamps | Pa | 28 / 28 | 28 | 13.525 | 16.278 |
| not fitted | density-60wt | kg/m^3 | 11 / 11 | 11 | 1.2377 | 1.4003 |

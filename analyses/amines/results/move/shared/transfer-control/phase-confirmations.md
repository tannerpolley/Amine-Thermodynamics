# Phase confirmations and open searches

Amendment B counts qualified splits from source-feed fixed-pressure searches at their measured or assigned pressure. For total-pressure observations, the split must be established at the observed pressure. The counts below distinguish distinct states from observation keys that share a search. All classifications use the retained searches and confirmations on wheel W.

## AMP full release

Of the 21 open confirmations, 19 now have resolved outcomes at both endpoints. The reported AMP endpoint and full-release endpoint were compared at the same source temperature, feed and total pressure. The recovery raises the new second-liquid count at observed pressures from 67 to 86. The Ciftja 2014 NMR records add 47 distinct fixed-pressure splits at the assigned 101.325 kPa, represented by 57 keys including aliases. The reported endpoint has a finite-search negative at each of those states. This gives 133 distinct splits at experiment-supported pressures across 143 keys. The two open confirmations give line 0, with line 1 provisional. The 1B fit releases both MEA-held AMP values as well as the water–anion intercepts and the water–carbonate slope.

The two open control rows come from Hartono 2021 at 313.0 K. The reported endpoint has a closed liquid plus vapor-connected phase and a finite negative additional-liquid search at both pressures. The control endpoint also has a closed L+V parent. Its native search finds a distinct liquid descent, and the attempted L+L+V solutions fail by phase disappearance or by exhausting the native work bound.

| Key | Observed P (kPa) | Control bubble P (kPa) | Max absolute L+V row residual | Liquid TPD/RT | Smallest max absolute three-phase residual from inventory-preserving starts |
| --- | ---: | ---: | ---: | ---: | ---: |
| `hartono-2021:0:problem` | 6.80 | 6.896 | 2.8 × 10⁻¹³ | −0.8233 | 10.3 |
| `hartono-2021:1:problem` | 6.90 | 6.978 | 2.3 × 10⁻¹³ | −0.0720 | 9.49 |

The declared row tolerance is 10⁻¹⁰. All four inventory-preserving starts per row lost a positive phase. The named blocker is **phase disappearance in the L+L+V solve despite a resolved liquid descent from the closed L+V parent**. The reported negative at each key and the control descent both remain in the record.

The recovery reused the closed, positive L+V solve for the third-liquid trials. In the separate reconstruction probe, seeding the previous phase amounts reproduced three of four failed L+V reconstructions within their paired Gibbs errors. Hartono 2021 row 0 still lost its vapor during reconstruction. Reusing its original closed parent allowed the third-liquid trials to run.

For candidates whose matched vapor root had returned branch `unspecified`, the dilute density trace checked positive pressure slope and monotonic pressure through the candidate density. Both liquids still required matched liquid roots, closure and distinct densities or compositions. The Gibbs decrease had to exceed the paired error. At Hartono 2021 row 28 and 341.6 kPa, the qualified L+L+V solution decreases G/RT by about 0.190 mol against a paired error of about 5 × 10⁻⁹ mol.

- [Original observed-pressure confirmations](../../amp/full-release/phase/measured-controls.json.gz)
- [Fixed-pressure state comparisons](../../amp/full-release/phase/state-comparison.json.gz)
- [Open-confirmation replay](../../amp/full-release/phase/measured-confirmation-recovery.json.gz)
- [L+V amount-seeded reconstruction probe](../../amp/full-release/phase/liquid-vapor-amount-seed-diagnosis.json.gz)
- [Three-phase inventory-preserving starts](../../amp/full-release/phase/three-phase-amount-starts.json.gz)

### Probe execution errors

- The `amines-424-amount-probe` public wrapper called `problem._native(model)` on the already-native problem returned by `phase.stability_row`. It raised `AttributeError` before solving. The retained amount-seeded reconstruction and the subsequent three-phase starts supply the intended diagnostics.
- The `amines-424-confirmation-probe` stopped before the pressure solve with `KeyError: 'observed_Pa'` on the total-pressure lookup. The current population records include the source pressure, and the retained recoveries preserve temperature, feed and observed pressure for every repeated confirmation. The focused test also replays Hartono 2021 row 28 at 341.6 kPa. Both exploratory probes have been superseded by those records.

## AMP intercept release

The repeated confirmations resolved all 12 open rows. Four further splits raised the count at observed pressures to six. The Ciftja 2014 NMR records add 26 distinct fixed-pressure splits at the assigned 101.325 kPa, represented by 35 keys including aliases. The reported endpoint has a finite-search negative at each of those states. This gives 32 distinct splits at experiment-supported pressures across 41 keys and line 1. Eight additional confirmations were at Kundu model bubble pressures. Kundu reports CO₂ partial pressures, so those model states contribute only to the phase findings. The criterion was applied after the result was seen.

- [Open-confirmation replay](../../amp/intercept-release/phase/measured-confirmation-recovery.json.gz)
- [Fixed-pressure state comparisons](../../amp/intercept-release/phase/state-comparison.json.gz)

## MDEA intercept release

The selected endpoint loses the corrected-Kamps bubble-pressure prediction `comparison:113`. The cold solve stalls at 0.110 against a scaled row tolerance of 10⁻¹⁰. Starts from the closed reported and near-equal endpoint calculations both stop at the same vapor-root admission check. The sole stable root returned is approximately 19,215 mol/m³, above the negative-pressure-slope sample at approximately 10,066 mol/m³. The open pressure search appears under `comparison:113:problem` and its alias `comparison:113:0:phase`. The two keys count as phase pending for one source observation at 313.73 K and 7.565 MPa observed total pressure. The selected endpoint stays at line 0 with line 6 provisional. The near-equal endpoint has no pending phase keys and remains at line 6.

- [Corrected-Kamps prediction diagnosis](../../mdea/intercept-release/properties/comparison-113-diagnosis.json.gz)
- [Open search and alias](../../mdea/intercept-release/phase/state-comparison.json.gz)

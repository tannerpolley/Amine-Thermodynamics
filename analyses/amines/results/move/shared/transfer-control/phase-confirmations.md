# Phase confirmations and repeated searches

Amendment B counts qualified splits from source-feed fixed-pressure searches at their measured or assigned pressure. For total-pressure observations, the split must be established at the observed pressure. The counts below distinguish distinct states from observation keys that share a search. The fits, searches and first confirmations are from Engine `c8867574` (wheel W). Three searches stayed open there. They were repeated at the same endpoints on Engine `38fba6d4`, and all three closed.

| Open search on `c8867574` | T (K) | Observed P | Result on `38fba6d4` | Effect on the arm |
| --- | ---: | ---: | --- | --- |
| AMP full release, `hartono-2021:0:problem` | 313.0 | 6.80 kPa | Two liquids and vapor | Line 0 (1 provisional) → 1 |
| AMP full release, `hartono-2021:1:problem` | 313.0 | 6.90 kPa | Two liquids and vapor | Line 0 (1 provisional) → 1 |
| MDEA intercept release, `comparison:113:problem` and alias `comparison:113:0:phase` | 313.73 | 7.565 MPa | Liquid and vapor, no second liquid | Line 0 (6 provisional) → 6 |

**The closures come from how the states were solved.** The same script run on wheel W gives the same three results, with pressures and amounts equal to at least nine digits. The Engine upgrade did not change the two native failures described below.

| AMP full release | Open | Second liquids at observed pressures | Distinct splits at experiment-supported pressures | Keys, aliases included |
| --- | ---: | ---: | ---: | ---: |
| Engine `c8867574` | 2 | 86 | 133 | 143 |
| With the repeated searches | 0 | 88 | 135 | 145 |

## AMP full release

### Status on Engine `c8867574`

Of the 21 open confirmations, 19 now have resolved outcomes at both endpoints. The reported AMP endpoint and full-release endpoint were compared at the same source temperature, feed and total pressure. The recovery raises the new second-liquid count at observed pressures from 67 to 86. The Ciftja 2014 NMR records add 47 distinct fixed-pressure splits at the assigned 101.325 kPa, represented by 57 keys including aliases. The reported endpoint has a finite-search negative at each of those states. This gives 133 distinct splits at experiment-supported pressures across 143 keys. The two open confirmations give line 0, with line 1 provisional. The 1B fit releases both MEA-held AMP values as well as the water–anion intercepts and the water–carbonate slope.

The two open control rows come from Hartono 2021 at 313.0 K. The reported endpoint has a closed liquid plus vapor-connected phase and a finite negative additional-liquid search at both pressures. The control endpoint also has a closed L+V parent. Its native search finds a distinct liquid descent, and the attempted L+L+V solutions fail by phase disappearance or by exhausting the native work bound.

| Key | Observed P (kPa) | Control bubble P (kPa) | Max absolute L+V row residual | Liquid TPD/RT | Smallest max absolute three-phase residual from inventory-preserving starts |
| --- | ---: | ---: | ---: | ---: | ---: |
| `hartono-2021:0:problem` | 6.80 | 6.896 | 2.8 × 10⁻¹³ | −0.8233 | 10.3 |
| `hartono-2021:1:problem` | 6.90 | 6.978 | 2.3 × 10⁻¹³ | −0.0720 | 9.49 |

The declared row tolerance is 10⁻¹⁰. All four inventory-preserving starts per row lost a positive phase. The named blocker is **phase disappearance in the L+L+V solve despite a resolved liquid descent from the closed L+V parent**. The reported negative at each key and the control descent both remain in the record.

The recovery reused the closed, positive L+V solve for the third-liquid trials. In the separate reconstruction probe, seeding the previous phase amounts reproduced three of four failed L+V reconstructions within their paired Gibbs errors. Hartono 2021 row 0 still lost its vapor during reconstruction. Reusing its original closed parent allowed the third-liquid trials to run.

For candidates whose matched vapor root had returned branch `unspecified`, the dilute density trace checked positive pressure slope and monotonic pressure through the candidate density. Both liquids still required matched liquid roots, closure and distinct densities or compositions. The Gibbs decrease had to exceed the paired error. At Hartono 2021 row 28 and 341.6 kPa, the qualified L+L+V solution decreases G/RT by about 0.190 mol against a paired error of about 5 × 10⁻⁹ mol.

### The two Hartono states on Engine `38fba6d4`

The L+V parent is above the stable state in Gibbs energy. Two liquids without vapor are lower, and that pair has a vapor descent (TPD/RT of −0.0207 and −0.0224). The three-phase solve with free amounts loses a phase on both wheels, even from the closed state below. Its failed starts have residuals of 9.5 and larger.

The state closes when the vapor amount is held fixed. Removing n mol of vapor from the feed leaves two liquids with a bubble pressure that falls smoothly as n rises. The n that gives the observed pressure is the three-phase state. The withdrawn vapor has the composition of the vapor in equilibrium with the liquids.

| Quantity | `hartono-2021:0:problem` | `hartono-2021:1:problem` |
| --- | ---: | ---: |
| Pressure (Pa) | 6800.000 | 6900.000 |
| Water-rich liquid (mol) | 9.718 | 7.408 |
| AMP-rich liquid (mol) | 0.506 | 0.902 |
| Vapor (mol) | 4.291 | 6.204 |
| Molecular AMP mole fraction, water-rich and AMP-rich liquid | 0.068 and 0.371 | 0.055 and 0.356 |
| Max absolute equilibrium residual | 3.4 × 10⁻¹³ | 1.4 × 10⁻¹³ |
| G/RT below the L+V parent (mol) | 0.260 | 0.254 |
| G/RT below the two liquids without vapor (mol) | 0.049 | 0.081 |
| Paired numerical error in G/RT (mol) | 3.3 × 10⁻⁹ | 1.5 × 10⁻⁹ |

Element balances close, and each phase matches a root on its declared density side. The reported AMP endpoint was repeated at both keys and again gives liquid plus vapor with no further liquid descent. Both keys are therefore new splits under the rule, and arm 1B is at line 1, **Release not admissible**.

- [Repeated searches and three-phase states](../../amp/full-release/phase/open-searches-38fba6d4.json.gz)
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

### Status on Engine `c8867574`

The selected endpoint loses the corrected-Kamps bubble-pressure prediction `comparison:113`. The cold solve stalls at 0.110 against a scaled row tolerance of 10⁻¹⁰. Starts from the closed reported and near-equal endpoint calculations both stop at the same vapor-root admission check. The sole stable root returned is approximately 19,215 mol/m³, above the negative-pressure-slope sample at approximately 10,066 mol/m³. The open pressure search appears under `comparison:113:problem` and its alias `comparison:113:0:phase`. The two keys count as phase pending for one source observation at 313.73 K and 7.565 MPa observed total pressure. The selected endpoint stays at line 0 with line 6 provisional. The near-equal endpoint has no pending phase keys and remains at line 6.

### The corrected-Kamps state on Engine `38fba6d4`

The cold solve still stalls at 0.110. Starts with the incipient phase declared as vapor still stop at the root of 19,215 mol/m³. That refusal is correct, because the CO₂-rich phase is on the liquid side of its density loop at this pressure. Declared as a liquid-side phase, both starts converge to a saturation pressure of 20.066 MPa with residuals of at most 3.4 × 10⁻¹³.

At the observed 7.565 MPa, both endpoints give liquid plus vapor. The finite search finds no second liquid in 2,980 supplied trials. The two keys close with no split.

The recovered saturation pressure also fills the one control prediction missing from the property comparison. The observed value is 7.565 MPa and the reported model gives 12.156 MPa, so the control model is worse on this row. The corrected-Kamps absorber group changes from R = 0.999 and A = 0.967 on 12 rows to R = 1.335 and A = 1.782 on 13. The loss cutoff is A ≥ 2, so the group stays at no change and the arm is at **line 6**. The near-equal endpoint has R = 1.239 and A = 1.708 on the same 13 rows.

- [Repeated search and saturation states](../../mdea/intercept-release/phase/open-searches-38fba6d4.json.gz)
- [Corrected-Kamps prediction diagnosis](../../mdea/intercept-release/properties/comparison-113-diagnosis.json.gz)
- [Open search and alias](../../mdea/intercept-release/phase/state-comparison.json.gz)

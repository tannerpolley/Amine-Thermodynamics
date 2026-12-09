# MDEA + PZ on the Stage 1 PZ round-4 foundation

## Results

Round 4's zero-fit M0 predicts the 84 Derks measurements to 17.97% AARD,
versus 77.90% on A12 and 19.95% from pooling the rounded published e-EOS
group values. M2 improves the Bishnoi correlation on round 4, but its
Derks error rises to 51.28%. The largest loss is on the 0.5 M MDEA /
1.5 M PZ stock, where M2 gives 100.13% AARD with +98.77% signed bias.
The matched A12 M2 held out the same data and gave 21.71% aggregate
AARD. Dropping MDEA–PZCOO⁻ weakens both fitted campaigns and raises Derks
AARD to 76.98% despite improving conditioning.

| PZ foundation and arm | Kamps AARD / bias (%) | Bishnoi AARD / bias (%) | Derks AARD / bias (%) |
| --- | ---: | ---: | ---: |
| Round 4 M0 | 39.11 / -32.18 | 77.78 / -77.78 | 17.97 / +0.33 |
| Round 4 M1 | 35.66 / +5.16 | 82.42 / -82.42 | 110.49 / +91.26 |
| Round 4 M2 | 41.23 / +1.85 | 24.52 / +5.35 | 51.28 / +44.02 |
| Round 4 M2-reduced | 44.69 / +3.84 | 37.30 / +17.57 | 76.98 / +76.76 |
| A12 M0 | 44.17 / +21.28 | 41.09 / -29.71 | 77.90 / +77.90 |
| A12 M2 | 27.69 / -7.74 | 20.93 / +6.06 | 21.71 / +14.38 |

M0 has the better Derks transfer and the clearer tested liquid envelope.
Use it as the cross-foundation prediction in the unified packet. Keep
M2 as the matched correlation and duty sensitivity, with its dense-liquid
limits attached. Retain M1 and M2-reduced as calibration diagnostics.

### Fluid phase screen

Counts are parents with resolved descents / fully available / requested.
All resolved descents are dense liquid. Each arm has zero unresolved
trials. The largest parent residual is 2.13×10⁻¹³.

| Cohort | M0 | M2 | Deepest M2 TPD/RT |
| --- | ---: | ---: | ---: |
| 45/5 full grid | 0/256/256 | 5/256/256 | −0.010081 |
| Kamps states | 0/20/20 | 13/20/20 | −0.000706 |
| Bishnoi states | 0/26/26 | 0/26/26 | — |
| Derks states, including blanks | 0/200/200 | 8/200/200 | −0.013079 |
| Duty endpoints, both factors | 0/14/14 | 0/14/14 | — |
| Lean and midpoint caloric pressures | 0/6/6 | 0/6/6 | — |
| Exact historical cold state | 0/1/1 | 0/1/1 | — |
| Total | 0/523/523 | 26/523/523 | −0.013079 |

A12 M0 and M2 each had 3/16/16 dense descents on the historical 4×4
grid. The strongest were at 40 °C, 0.50 loading and 100 kPa (−0.148560
and −0.124934 RT, respectively). Neither round-4 arm has a resolved
descent there at 100 kPa or either specified pressure multiple.
All five M2 grid descents occur at 0.80 loading and 326.01–351.72 K.
The deepest is at 338.864 K and 1.05× bubble pressure, with a dense
liquid trial at packing fraction 0.452 and mole fractions 0.723 water,
0.106 bicarbonate and 0.071 piperazinium. Six of the eight Derks descents
occur on coordinates with a measured pressure (6/168, deepest −0.012540 RT).
The deepest Derks descent overall is at 303 K, the unusual printed 0.838
loading in Table 8.7 with blank pressure, and 1.05× bubble pressure. Its
trial has packing fraction 0.481 and mole fractions 0.856 water and 0.076
HPZCOO. The original #464 protocol also gives zero resolved descents in
all seven checks per arm. [TPD ledger](tpd_parents.csv.gz) ·
[All competing phases](tpd_descents.csv)

### Crystallization margin

The refitted laws give Table 1 MAEs of 1.35 K (hexahydrate, 24 rows),
1.78 K (hemihydrate, seven), and 2.16 K (anhydrous, five). The fixed ice
law gives 0.16 K (12). All 1,020 grid states have finite affinities
with liquid packing fractions of 0.441–0.488. Every positive margin
against the four solids on this grid comes from hexahydrate.

| Arm and unloaded stock wt% MDEA/PZ | Highest unloaded / loaded saturation crossing (°C) | Largest hexahydrate index at 20 °C, unloaded / loaded (log₁₀ Q/K) | Supersaturated grid states, unloaded / loaded |
| --- | ---: | ---: | ---: |
| M0 45/5 | 29.33 / 21.06 | +0.612 / +0.071 | 8/15 and 9/240 |
| M0 35/15 | 36.07 / 34.21 | +1.031 / +0.920 | 10/15 and 34/240 |
| M2 45/5 | 9.55 / 3.36 | -0.681 / -1.031 | 4/15 and 5/240 |
| M2 35/15 | 24.67 / 20.30 | +0.298 / +0.019 | 7/15 and 28/240 |

At 40 °C and 0.25 loading, 45/5 gives a hexahydrate index of −3.65
decades on M0 and −3.10 on M2, or Q/K of roughly 0.00022 and 0.00079.
At 20 °C the unloaded 45/5 result is sensitive to the blend treatment:
M0 gives +0.612 and M2 gives −0.681. Switching M2 from 45/5 to 35/15
at that state increases log₁₀ a(PZ) by 1.118 decades, while the six water
terms together subtract 0.140 decades. The net index increases to
+0.298. At 0.25 loading the model gives −2.337 and −0.887 respectively,
consistent with depletion of neutral PZ by dissolved CO₂ and with the
concentrated stock staying closer to the boundary. These cold limits
are predictions on extrapolated single-liquid chemistry.
[Grid affinities and liquid compositions](sle_grid.csv.gz) ·
[Bracketed solid boundaries](sle_boundaries.csv)

### Screening duty

Each cell lists desorption / sensible / water vaporization / total in
GJ/t CO₂. The largest absolute partial-pressure target error is 0.00167 Pa.
The 130 °C rows extend the organic laws past their source temperature
intervals.

| PZ foundation and arm | 110 °C | 120 °C | 130 °C |
| --- | ---: | ---: | ---: |
| Round 4 M0 | 1.599 / 1.088 / 0.354 / 3.041 | 1.638 / 0.991 / 0.305 / 2.934 | 1.643 / 0.918 / 0.274 / 2.835 |
| Round 4 M2 | 1.614 / 0.933 / 0.296 / 2.842 | 1.561 / 0.893 / 0.252 / 2.706 | 1.467 / 0.868 / 0.225 / 2.560 |
| A12 M0 | 1.614 / 1.059 / 0.370 / 3.044 | 1.602 / 0.985 / 0.316 / 2.902 | 1.546 / 0.937 / 0.279 / 2.763 |
| A12 M2 | 1.571 / 0.944 / 0.310 / 2.825 | 1.541 / 0.893 / 0.265 / 2.698 | 1.469 / 0.861 / 0.237 / 2.567 |

## Foundation and pressure protocol

This Paper 2 comparison applies the owner-selected Stage 1 PZ 11-coordinate
round-4 endpoint, with liquid-only HPZCOO, tied Born diameters and the Paper 1
shared base. December's PZ calibration inherits two model-pressure stability
cuts at a **single-amine Kamps stock** and uses zero Kamps pressure residuals.
MDEA uses frozen Paper 1 Fit A. The blend uses the existing Wolbach–Sandler
cross-association and charge-balanced dilute reference; the vapor support is
water, CO₂, MDEA and PZ. [Stage 1 provenance](../../pz/README.md) ·
[Wave 2 adoption](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454)

Kamps Table 4 contributes 10 total pressures at 353.14 K on the measured 1.975
mol MDEA and 1.966 mol PZ per kg water stock. Bishnoi thesis Table 5.7
contributes 13 CO₂ partial pressures at 313 and 343 K. Derks thesis Tables
8.6–8.10 contribute 84 measured CO₂ partial pressures between 298 and 323 K
plus 16 states with blank pressure cells. The same comparator stock
construction as #466 converts unloaded molarity on the M0 endpoint and
freezes it across arms. Loading is mol CO₂ per mol total analytical amine.
[Source transcriptions and preparation basis](../../amines/results/prototype/amine-suite-stripper-blends/README.md)

The pressure objective is ln(calculated/measured) on the native pressure basis,
weighted by the inverse square root of each fitted campaign's row count. M0
fixes every cross dispersion coefficient to zero. M1 uses the three leading
Kamps QR pivots. M2 retains the four #466 cross pairs to isolate the change of
PZ foundation in the joint Kamps–Bishnoi fit. M2-reduced removes MDEA–PZCOO⁻
from that chart. The same two independent starts and [−1, +1] bounds are used
in each fit. All 84 measured Derks states are held out of screening, objective,
initialization and selection among starts. The reduced comparison was specified
before reading Derks. The 16 unreported cells contribute no error term.
Conditional standard errors use the Engine's exact implicit derivatives of the
weighted log-pressure residuals, with the active bounds fixed and the fitted
residual variance estimated on the remaining degrees of freedom. These quantify
local sensitivity to this objective, with fixed single-amine parameters and
equal campaign weighting. [Predecessor](../../amines/results/prototype/mdeapz-zwitterion-blend-refit/README.md)

Kamps's Pitzer transfer predicted its blend pressures to about 35% using
single-amine interactions. Derks's e-EOS fitted the Kamps rows (6.5% AAD).
Table 16 of that study reports prediction AADs of 27.2%, 16.2% and 19.6% on the
20-, 36- and 28-row Derks composition groups. Those 84 measurements were
excluded from the published regression. [Kamps et al., Fig. 4 and p. 2667](https://doi.org/10.1002/aic.690491019) ·
[Derks et al., Tables 14 and 16](https://pure.rug.nl/ws/portalfiles/portal/6738312/2010JChemThermodynDerks.pdf#page=12)

## Fit and uncertainty results

Both QR step sizes (0.010 and 0.005) reproduce the leading orders. Kamps
starts with MDEAH⁺–HPZCOO, MDEA–HPZCOO and MDEA–PZCOO⁻. Their RMS
derivatives of ln P per unit k are 2.597, 1.235 and 0.222. Adding Bishnoi
puts MDEA–PZ first, followed by MDEA–HPZCOO, MDEA–PZCOO⁻, and
MDEAH⁺–HPZCOO. The matched M2 chart retains MDEA–PZ(COO)₂²⁻
(the fifth joint pivot) in place of the second joint pivot, consistent
with #466. There are 1,587 available screen evaluations and 276
same-sign pair exclusions, across 1,863 requests.

| Arm | Cross pair | Fitted k | Exact conditional SE |
| --- | --- | ---: | ---: |
| M1 | MDEAH⁺–HPZCOO | 0.94002 | 442.03 |
| M1 | MDEA–HPZCOO | 0.80037 | 1659.29 |
| M1 | MDEA–PZCOO⁻ | 0.58379 | 30.857 |
| M2 | MDEA–PZ | −0.23930 | 0.02575 |
| M2 | MDEA–PZCOO⁻ | 0.29016 | 0.15550 |
| M2 | MDEA–PZ(COO)₂²⁻ | 0.29391 | 0.32113 |
| M2 | MDEAH⁺–HPZCOO | 0.23875 | 0.09545 |
| M2-reduced | MDEA–PZ | −0.38935 | 0.01738 |
| M2-reduced | MDEA–PZ(COO)₂²⁻ | 0.01205 | 0.16219 |
| M2-reduced | MDEAH⁺–HPZCOO | 0.19055 | 0.10485 |

All estimates are interior to [−1, +1]. The two starts agree in cost
within 2.8×10⁻⁷ for M1, 8.9×10⁻⁹ for M2 and 1.3×10⁻¹⁰ for
M2-reduced. The M1 local errors far exceed the box width, so the
Kamps-only fit weakly constrains its coordinates. The joint M2
MDEA–PZCOO⁻ SE drops from 8.39 in #466 to 0.1555. Removing that pair
lowers the exact free-Jacobian condition number from 23.49 to 10.35,
while increasing the calibration cost from 0.14360 to 0.21683.
[Selected M1](M1.json) · [Selected M2](M2.json) ·
[Reduced diagnostic](M2-reduced.json)

## Stability, solids and duty bases

The 45/5 wt% temperature grid matches the Paper 2 non-PZ grid. Eight evenly
spaced temperatures from 313.15 to 403.15 K cover loadings 0.05–0.80 every
0.05. Each grid point and each experimental coordinate has two liquid parents
at exact 1.05× and 3× the model bubble pressure. The Derks stability census
includes the 16 unreported pressure states. Native trials use liquid and
vapor supports. A resolved trial with packing fraction at least 0.1 is
classified as dense, regardless of the support the native search gave it.
A fully available search completed without unresolved trial evidence. A
resolved descent limits the single-liquid interpretation at its conditions.
A completed finite trial set bounds the search evidence. The old 313.15 K,
0.50 loading state is also repeated at the exact historical 100 kPa parent
pressure, separately from the two factor states.

At 100 kPa the solid check uses the prior Fosbøl protocol. The ice-Ih
approximation uses the IAPWS-06-based 6.01 kJ/mol constant fusion enthalpy
and pure water at 273.15 K. The 24 hexahydrate, seven hemihydrate and five
anhydrous Table 1 observations are fitted to respective two-coefficient
ln K = a + b/T laws using activities on the round-4 single-amine PZ model.
The solid reference is raw mole-fraction infinite dilution for PZ with
pure liquid water as solvent reference. The two blends use the same four
solid laws. Each stock is assessed from 263.15 to 333.15 K every 5 K and
0–0.80 mol CO₂/mol total analytical amine every 0.05 on the unloaded mass
basis. The 35/15 wt% stock is a concentrated analogue, with higher PZ
mass fraction than the measured Kamps stock. log₁₀(Q/K) < 0 denotes
undersaturation. Roots are native checks bracketed by adjacent grid nodes.
Results concern a constrained single liquid and four CO₂-free solids. Cold
reaction extrapolation, gas partition and other possible solids limit the
physical interpretation. [Fosbøl et al., Table 1 and §3.1](https://doi.org/10.1021/je200959m) ·
[Reviewed SLE procedure](../../amines/results/prototype/pz-fosbol-sle/README.md)

The #464 duty procedure solves the 40 °C, 5 kPa CO₂ absorber and 110, 120
and 130 °C, 10 kPa CO₂ lean exits. It uses a 10 K cross-exchanger approach,
1 kg unloaded solvent, water ideal-gas heat capacity through 500 K, estimated
PZ Joback heat capacity and reaction windows admitted through 423.15 K.
Desorption uses rich and lean equilibrated enthalpies at the common hot-rich
pressure; sensible heat uses the equilibrium midpoint heat capacity; water
vaporization uses the hot-rich bubble vapor ratio and water latent heat.
Caloric pressures retain the #464 floor of 100 kPa. The two-factor endpoint
TPD check includes the absorber, lean exits and hot rich tops. A separate
ledger keeps the original seven #464 checks. The six lean caloric and
exchanger midpoint states are checked at their calculation pressures.
The 130 °C organic reaction laws are above their source characterization
intervals. These are screening duties, with extrapolation flags in the
[bubble ledger](stripper_bubbles.csv) and [duty table](stripper_duty.csv).
[Caloric and reaction evidence](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md)

## Reproduction and ledgers

With the repository's locked Engine archive installed, run from the
repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3
study=analyses/paper2/mdeapz-round4
agent-heavy uv run --no-sync python "$study/calibration.py" screen
agent-heavy uv run --no-sync python "$study/calibration.py" fit
agent-heavy uv run --no-sync python "$study/run.py"
agent-heavy uv run --no-sync python "$study/verify.py"
uv run --no-sync python "$study/render.py" "$(mktemp -d)/paper2-mdeapz-round4.png"
```

- [Compact packet](packet_mdeapz_round4.json), [QR order](directions.json),
  [sensitivity diagnostics](sensitivity.csv), [full screen](screen.csv.gz)
  and [pressure replay](pressure_predictions.csv).
- [TPD parents](tpd_parents.csv.gz), [resolved trials](tpd_descents.csv),
  [M0 native ledger](tpd_M0.json.gz), [M2 native ledger](tpd_M2.json.gz)
  and [#464 stability checks](stripper_protocol_tpd.json.gz).
- [Solid fit](solid_fit.csv), [solid margin grid](sle_grid.csv.gz),
  [bracketed solid boundaries](sle_boundaries.csv) and
  [stripper calorics](stripper_calorics.csv).

# CO₂ dispersion in aqueous MEA, DEA and MEA + MDEA

Exploratory [issue #463](https://github.com/tannerpolley/Amine-Thermodynamics/issues/463).
The intended use is to decide whether releasing molecular CO₂ dispersion pairs
can improve physical solubility and reactive pressure together on the
salt-anchored ePC-SAFT base. The two experimental physical-solubility datasets
enter calibration and the blend correlation is conditional on its pairing
and reaction model.

## Engineering result

The joint MEA refit matches the positive endpoint-to-endpoint Henry
trend along all three Wong cell-pressure paths. The isolated interaction
overlay corrects the Henry level and still slopes down over each measured
loading range. At fixed pressure the joint fit still gives a net decrease
over the sampled loading range. Both fitted arms worsen molecular CO₂
concentration error. The physical and reaction/speciation comparisons
therefore give different verdicts on the overlays.

| MEA comparison | Rows | Fit A | PAS′ | S1 | PAS′-SO |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wong fugacity-basis Henry AARD (%) | 29 | 69.8 | 56.1 | 8.4 | 6.4 |
| Wong fugacity-basis Henry signed bias (%) | 29 | −69.8 | −56.1 | +1.7 | +5.0 |
| Wong molecular CO₂ concentration AARD (%) | 29 | 35.9 | 33.5 | 43.5 | 44.0 |
| Unloaded N₂O-analogy Henry AARD (%) | 23 | 29.8 | 29.9 | 7.4 | 7.4 |
| Lee & Lee MEAH⁺Cl⁻ vapor pressure AARD (%) | 105 | 3.0 | 8.5 | 3.0 | 6.2 |
| Hilliard original pressure AARD (%) | 30 | 8.3 | 23.0 | 8.3 | 18.4 |
| Jou original pressure AARD (%) | 17 | 17.8 | 36.8 | 18.0 | 29.3 |
| Added absorber pressure AARD (%) | 23 | 34.7 | 17.4 | 34.6 | 21.2 |
| Added stripper pressure AARD (%) | 87 | 35.2 | 23.2 | 29.0 | 19.3 |
| Dugas zero-flux pressure AARD (%) | 12 | 30.3 | 22.4 | 30.2 | 24.3 |
| All VLE, common pressure AARD (%) | 363 | 33.8 | 30.4 | 32.2 | 29.8 |

From the lowest to highest measured Wong loading at 30, 40 and 50 °C,
observed Henry secants are +151, +1,324 and +1,755 Pa m³/mol per unit
loading. Fit A gives −875, −1,209 and −1,686. PAS′ already gives weak
positive secants of +11, +79 and +173 while missing the Henry level by 56%.
S1 gives −1,257, −1,270 and −718. PAS′-SO gives +47, +470 and +1,422 on
those same measurement paths. The PAS′-SO secants at 1 MPa across loadings
0.15–1.05 are −155, −235 and −340. These are composition and pressure
paths through a reacting liquid. A positive coefficient raises the
fixed-composition CO₂ fugacity, as the Engine probe shows, while the
concentration of the interacting species and liquid density both change
along the loading path. [Wong et al., Table 3, p. 309](https://doi.org/10.1016/j.jngse.2016.10.029)

PAS′-SO narrows the Hilliard/Jou versus stripper trade-off. Hilliard and Jou
remain above Fit A error, and the rich absorber and Dugas errors rise from
PAS′. At Dugas loading 0.496, PAS′-SO predicts 1.86 and 9.51 kPa at 40 and
60 °C against 4.216 and 16.157 kPa. Its deficits of 55.8% and 41.1% exceed
PAS′'s 47.4% and 32.5%. The Lee & Lee guardrail recovers part of the loss
from PAS′ to Fit A. S1 reproduces Fit A's salt pressure since the changed
CO₂ dispersion pairs are absent from the salt runs.

For the all-VLE bubble-pressure comparison, 369 of 369 in-domain rows are scored
for both controls, 366 for S1 and 363 for PAS′-SO. The three S1 and six
PAS′-SO misses are Jou's additional rich states at 298.15–313.15 K and
loadings 1.097–1.247. Continuation from the Fit A branch reaches pressures of roughly
5–10 MPa before either losing the anchored vapor branch or stalling on the
equilibrium equations. Several continuation states meet the equation
tolerance but have no admitted vapor branch. The final stalled states
retain their residuals and messages and do not establish absence of
another equilibrium. The pooled comparison uses the common 363 evaluated
rows. [S1 continuation](S1-pressure-continuation.csv) · [S2 continuation](S2-pressure-continuation.csv)

### Transfer and stability

| Austgen comparison | Pressure AARD (%) | Scored | States with resolved TPD descents |
| --- | ---: | ---: | ---: |
| MEA + MDEA, zero pairs | 129.3 | 16/16 | 5/21 |
| MEA + MDEA, inherited carbamate pair | 76.5 | 16/16 | 4/21 |
| MEA + MDEA, one fitted pair | 49.7 | 16/16 | 3/21 |
| MEA + MDEA, three fitted pairs | 24.1 | 16/16 | 4/21 |
| MEA + MDEA, three pairs + S1 CO₂ | 25.2 | 16/16 | 4/21 |
| MEA + MDEA, three pairs + PAS′-SO CO₂ | 25.1 | 16/16 | 4/21 |
| MEA + MDEA, three pairs + PAS′-SO CO₂, omitting 80 °C | 16.7 | 6/6 held out | 4/21 |
| DEA + MDEA, zero-pair Table IV benchmark | 18.0 | 16/16 | 0/16 |

The three-pair fit explains the drop from 49.7% toward the DEA + MDEA
benchmark. Adding the S2 CO₂ interactions increases AARD by 1.0 percentage
point compared with those three pairs alone. The combined fit gives
−0.6226, −0.8330 and −0.02373 for MEACOO⁻–MDEAH⁺, HCO₃⁻–MDEAH⁺ and
MEA–MDEA, respectively. The 110 °C rich-top repeat uses the #461
15 wt% MEA + 35 wt% MDEA stock, loading 0.5275745 and 1.05 times each arm's
bubble pressure. The inherited single-pair arm reproduces −0.004258 TPD/RT
at 1.494 MPa with two dense descent trials. The combined arm's finite
rich-top search completes without a resolved descent at 2.439 MPa.
Four of the 16 Austgen rows still have dense descents under that same
combined fit, with minimum TPD/RT −0.03541. Thus agreement with these
pressures does not qualify the homogeneous blend throughout the measured
range. [Austgen et al., Tables III–IV and p. 545](https://doi.org/10.1021/ie00051a016) · [Blend finite TPD ledger](blend-tpd.json.gz)

| DEA comparison | Fit A | Direct S1 ion transfer | Nonnegative fit | Additional repulsion fit |
| --- | ---: | ---: | ---: | ---: |
| Kennard–Meisen screened 150–205 °C AARD (%) | 162.8 | 185.3 | 124.1 | 162.8 |
| Kennard–Meisen 180–205 °C holdout AARD (%) | 183.0 | 201.5 | 148.8 | 183.0 |
| Lawson 394.26 K holdout AARD (%) | 8.7 | 13.1 | 21.2 | 8.7 |

DEA Fit A already has CO₂–DEAH⁺ at 0.443085 and CO₂–DEACOO⁻ at zero.
The bound-constrained fit that only permits additional repulsion stays
at those values. Direct transfer increases the cation coefficient to
0.662312 and worsens both hot and Lawson pressure errors. Letting the
cation coefficient fall to zero improves the hot overprediction and
worsens the independent Lawson comparison.

Both MEA overlays complete all 126 native finite TPD searches with no
resolved liquid or vapor descent. The grid covers 25, 30 and 35 wt% MEA,
six temperatures from 303.15 to 393.15 K, and seven loadings from 0.05 to
0.60. The liquid parent is at 1.05 times its bubble pressure. The raw
minima are −1.14 × 10⁻¹³ (S1) and −1.42 × 10⁻¹³ (S2), within the Engine's
state-specific numerical resolution. These finite searches support the
sampled envelope. [S1 finite search](S1-tpd.json.gz) · [S2 finite search](S2-tpd.json.gz)

### Parameters and replay

| Arm | CO₂–MEA | CO₂–MEAH⁺ | CO₂–MEACOO⁻ |
| --- | ---: | ---: | ---: |
| Fit A and PAS′ | 0 | 0 | 0 |
| S1 | 0.0834872492144 | 0.662312160902 | 0 (bound) |
| PAS′-SO, selected | 0.0841561498194 | 0.595141173642 | 0 (bound) |

The physical-only ion starts both give cost 1.64635591. The joint fits give
initial costs of 223.516410 (A) and 370.945683 (B). Both stop on function
tolerance with successful independent cost replay across all 469 terms.
A gives 201.03429883942442 over 58 evaluations and B gives
201.03429882769836 over 17. B is selected. Its #450 objective contribution
is 199.3746528315615, versus 237.6897703387447 on the retained PAS′
endpoint, and its physical Henry contribution is 1.6596459961368861.
The full coordinates, optimizer conditions and independent native residuals
are in the start records. [S1 fits](S1-fit.json) · [Joint start A](S2-A-fit.json) · [Joint start B](S2-B-fit.json)

The Engine probe independently sets each new pair to 0, 0.5 and 1 on
the same loaded Fit A composition and density. All three changes reach the
CO₂ fugacity calculation. No parameter-admission limit blocks these pairs
on the locked wheel. The probe records the exact composition and readback.
The locked Engine is ePC-SAFT 0.1.2, commit
`38fba6d496b64f932c3235359f86fc4ffa7393cf` and SHA-256
`9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`.
The prescribed display check exited 0 with 27 tables, 17 figures and
154 records read. The focused phase, reported-amine and fit-selection
tests passed 19/19. [Engine probe](engine-probe.json)

## Figures and retained outputs

- [Wong Henry, Dugas zero flux and MEAH⁺Cl⁻ PNG](figures/fig1_salting_out_wong_and_dugas.png) · [vector PDF](figures/fig1_salting_out_wong_and_dugas.pdf)
- [MEA pressure trade-off and Austgen parity PNG](figures/fig2_mea_tradeoff_and_blends.png) · [vector PDF](figures/fig2_mea_tradeoff_and_blends.pdf)
- The 240 dpi PNGs and rasterized PDF previews were visually inspected.
  Each PDF has one page and contains no raster images.
- [Summary, counts and source hashes](summary.json) · [Austgen CSV](blend.csv) · [DEA CSV](dea.csv) · [Fit A Engine pair probe](engine-probe.json)
- The four MEA arm prefixes P0, PAS-prime, S1 and S2 each have a physical,
  fixed-pressure-Henry, pressure and salt CSV. The plotted points reproduce
  the retained evaluation coordinates. The pressure trade-off plot uses
  the common all-VLE subset.

## Experimental basis and calculations

- **Wong, Table 3.** The 29 loaded 30 wt% MEA rows use reported cell pressure,
  analytical loading and Raman free molecular CO₂ concentration at 30, 40 and
  50 °C. The [calculation](study.py#L95-L104) reconstructs the apparent Henry
  ratio from the rounded tabulated pressure and concentration, then applies
  the pure CO₂ vapor fugacity coefficient at cell pressure. This gives the
  30 °C secant of +151 Pa m³/mol per unit loading. Applying the same fugacity
  correction to Wong's printed Henry column gives +59 in the same units.
  The equivalent model ratio is
  $H_c = f^L_{\mathrm{CO_2}}/c_{\mathrm{CO_2}} = P\phi^L_{\mathrm{CO_2}}/\rho_\mathrm{mol}$ in Pa m³/mol. The liquid is
  equilibrated at the measured pressure and loading. The 0.517 mol/kg NaClO₄
  Raman internal standard is absent from the model. Pressure varies along
  each measured loading sequence, so a separate 1 MPa calculation gives a
  fixed-pressure loading check. The two paths can differ even on the same
  isotherm. The reported Henry comparisons use pure CO₂ gas as in the
  [precursor source audit](../low-hanging-checks/README.md).
- **Unloaded physical Henry.** The 23 Hartono and Xu N₂O-analogy estimates
  are evaluated as neutral, infinite-dilution CO₂ in water + MEA at 101.325
  kPa. The fits use $H_c$, and the ledger also carries mole-fraction
  $H_x$. The analogy is an indirect estimate of the physical observable.
- **Reactive pressure.** The 47 original Hilliard/Jou calibration observations,
  23 absorber and 87 stripper observations retain the #450 GC-first
  comparison coordinates. The all-VLE inventory uses canonical Jou
  coordinates and retains all 441 rows, including 72 outside its declared
  293.15–393.15 K evaluation window. Dugas's 12 zero-flux points are independent
  of the fits. The Lee & Lee MEAH⁺Cl⁻ check uses the 105 salt solutions,
  supplemented by five pure-water references in each output table.
- **S1.** Fit the neutral $k_{ij}$ to N₂O first, then fit both CO₂–ion
  coordinates to Wong with the neutral value fixed. The 11 Fit A coordinates
  and their dependent diameters stay fixed. Each new coefficient is bounded at
  0 to 1, reducing the unlike dispersion attraction as it increases.
- **S2 (PAS′-SO).** The objective is the 417 #450 PAS′ weighted residuals
  plus 52 physical Henry residuals. Each physical residual is
  $\ln(H_c^\mathrm{model}/H_c^\mathrm{obs})/0.30$, an exploratory common scale
  matching the base log-pressure scale in #450. It is not a reported
  measurement uncertainty. Wong molecular concentration is retained as a
  second observable. The salt guardrail is evaluated out of sample. Start A
  uses the PAS′ coordinates and the S1 overlay. Start B uses Fit A's original
  coordinates and a smaller ion perturbation. The locked Engine supplies
  pressure, caloric, composition and density residual derivatives. The
  application combines these with numerical derivatives of physical Henry
  ratios, which do not have a direct native regression observation kind in
  this wheel. Both endpoints are rebound and replayed with the original
  native observations and the same physical rows. The lowest replay cost
  determines selection. For costs within the 10⁻⁸ relative replay tolerance,
  prefer a tolerance stop and then fewer trial evaluations.
- **Blend.** Austgen Tables III and IV tabulate analytical loading in two
  liquid samples and CO₂ partial pressure for 2 M + 2 M amines. Use the mean
  loading and each arm's stock density at 298.15 K. Compare zero cross pairs,
  transfer of the MEA carbamate–cation coefficient, a one-pair fit, a
  three-pair fit, and three-pair fits with the three transferred molecular CO₂
  coefficients from S1 and S2. The relevant source precedent is the specific
  carbamate–MDEAH⁺ pair in Austgen's electrolyte NRTL model (p. 545). These
  correlations minimize log-relative pressure errors on the 16 Table III
  points. A further three-pair fit with the S2 overlay reserves the hottest
  isotherm as a separate check. The MEA and MDEA parent parameterizations are
  Fit A for all blend arms. This isolates the transferred dispersion changes
  and the new blend coefficients from the MEA joint refit.
- **DEA.** Compare against the printed Kennard–Meisen partial pressures,
  screen inconsistent total-minus-partial pressure offsets as in the
  [source curation](../dea-stripper-extension/README.md), and retain the
  flagged values. The exploratory fit uses the 33 screened 150–175 °C
  rows. The 27 screened 180–205 °C rows and the seven Lawson–Garst 394.26 K
  results are held out. As a stress test, evaluate the direct transfer of
  the S1 cation and carbamate coefficients to their DEA analogs. Fit A
  already has a positive CO₂–DEAH⁺ coefficient. One hot fit restricts each
  coefficient to its Fit A value or higher. Another permits reductions
  within the 0–1 box. The
  calculations extend the DEA reaction temperature interval to 478.15 K
  with the reaction-law coefficients fixed, following the DEA precursor.
  This extrapolates the candidate EOS domain above 393.15 K. The published
  high-temperature pressure subtraction and possible degradation limit
  interpretation. [Kennard and Meisen, Eq. 1 and Tables II–V](https://doi.org/10.1021/je00037a025)

## Reproduce

Use the repository root and set `PYTHONPATH=.`, `OMP_NUM_THREADS=1`,
`OPENBLAS_NUM_THREADS=1` and `AGENT_HEAVY_CORES=3`. Each command below is
run with `uv run --locked python` and a script path under this directory.
Use a finite timeout per run (180 s per assessment, 420 s per transfer or
phase stage, and 1,100 s per S2 joint start).

1. Run `study.py probe`, `study.py S1`, `study.py S2 A` and `study.py S2 B`.
2. Run `assess.py assess <arm>` for P0, PAS-prime, S1 and S2. Run
   `assess.py phase <arm>` for S1 and S2, then `assess.py diagnose <arm>`
   for any arm with a pressure refusal inside the declared domain.
3. Run `transfer.py blend` and `transfer.py DEA`.
4. Run the prescribed `analyses.amines.displays --check` against the
   Publications checkout. Pass the exit code to `report.py --display-exit`.

The engine probe, all starts, parameter declarations, assessment CSVs and
finite stability records are retained in this directory. The summary records
source CSV hashes and every scored and refused observation count.

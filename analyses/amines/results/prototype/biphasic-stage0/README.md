# Stage 0 — reacting liquid splits and unloaded DEEA–water

**Go for the Engine.** On the locked wheel, the sodium acetate reference feed separates into two reacting, electroneutral liquids at 298.15 K and 100 kPa. Their simultaneous bubble pressure is **3.59687 kPa**. Lowering pressure by 1% at the same temperature and feed produces **0.2285 mol vapor** alongside both liquids. All three states close the elemental balances, reaction equilibria and interphase transfer conditions.

**No-Go for using the zero-interaction binary as the unloaded reference.** Crespo DEEA with frozen Fit A water predicts two liquids at all 30 unloaded feed conditions, including 293.15 K. The predicted miscibility gap narrows with heating. Using this baseline to attribute a split in DEEA + MAPA to CO₂ uptake would confound a pre-existing model split with the effect of loading. Experimental unloaded binary ebulliometry shows composition-dependent bubble pressures within the predicted gap. The separate primary tie-line inventory supplies the data gate for issue #455. [Hartono et al., Fig. 2](https://backend.orbit.dtu.dk/ws/files/57349768/prod21371141562601.Ardi_Waseem_TCCS7_Final.pdf#page=4)

## Reacting sodium acetate reference

The feed reproduces the Engine’s first sodium acetate tie-line test. Equal masses of the two tabulated solutions are averaged, converted to moles of water, 1-butanol and fully dissociated sodium acetate, and normalized to one mole of feed species. The six tabulated mass fractions agree with Mohammad et al., Supporting Information, Table S1, CH₃COONa row 1 (Zotero attachment 6FYN5ETB). Each liquid admits water, 1-butanol, Na⁺, acetate, acetic acid, H⁺ and OH⁻. The vapor admits water, 1-butanol and acetic acid. The acetic acid dissociation and water ionization constants use the Engine case's aqueous infinite-dilution molality reference and fixed-temperature pK values of 4.76 and 13.9945. This is a capability test at 298.15 K.

| Declaration | Pressure (kPa) | Aqueous (mol) | Organic (mol) | Vapor (mol) | Native row residual |
|---|---:|---:|---:|---:|---:|
| Fixed-pressure LLE | 100.000 | 0.70182 | 0.29818 | — | 1.6 × 10⁻¹² |
| Free-pressure VLLE bubble | 3.59687 | 0.70184 | 0.29816 | 0 (pinned) | 2.2 × 10⁻¹³ |
| Fixed-pressure VLLE flash, original feed | 3.56091 | 0.54859 | 0.22291 | 0.22851 | 5.2 × 10⁻¹³ |
| Fixed-pressure flash, original feed + 0.100 mol bubble vapor | 3.59687 | 0.70184 | 0.29816 | 0.10000 | 9.2 × 10⁻¹⁵ |

The 100 kPa liquids contain 0.95336 and 0.45537 mole fraction water and 0.021104 and 0.000527 mole fraction Na⁺, respectively. The organic sodium fraction reproduces the pinned Engine result. At vapor incipience the vapor contains 0.832077 water, 0.167922 butanol and 5.46 × 10⁻⁷ acetic acid on a mole basis. At 3.56091 kPa the calculated water mole fractions are 0.94259, 0.44173 and 0.82850 in aqueous liquid, organic liquid and vapor.

The residual checks reconstruct each phase pressure and species potentials from its composition and molar density. Elemental differences are reported in mol of C, H, O and Na, and electroneutrality ($\sum_i x_i z_i$) in moles of elementary charge per mole of phase (equivalently elementary charges per molecule). For interphase comparison the species potential divided by RT is ln(xᵢρ) + μᵢʳᵉˢ/RT up to a common species constant. Neutral potentials match directly. For ions the Na⁺/acetate sum, H⁺ minus Na⁺, and OH⁻ minus acetate transfer differences remove the common electrical offset. The liquid potential difference is 2.93 mV in the 100 kPa state. Contracting the potentials against each reaction and applying the Engine reference conversion independently checks both equilibria in both liquids. All four declarations above meet the original Engine case's row tolerance (10⁻¹⁰), and each reconstructed pressure agrees within its 10⁻⁸ relative check.

**Independent fallback.** Holding the two 100 kPa liquids' analytical compositions separately and allowing reactions during their individual bubble solves gives **3596.910 and 3596.945 Pa**. Their largest vapor mole-fraction difference is 0.0000171. Equal chemical potentials at 100 kPa constrain transfer at that pressure. Once pressure changes, the coexisting liquid compositions can shift. Repeating LLE at the mean bubble pressure, then bubbling its liquids independently, gives **3596.873804 Pa** from each, with the same vapor composition to the digits above. A second update verifies pressure self-consistency. This route uses its own bubble pressures throughout.

At the tested Engine commit, the source references are:

- Neutral reacting LLE — `engine/tests/equilibrium/test_neutral_phase_boundaries.py::test_neutral_exchange_at_package_fugacities` and `engine/tests/cases/competitor-cross-check/inputs/grob-hasse-esterification.json`.
- Ionic reacting LLE — `engine/tests/equilibrium/test_sodium_acetate_butanol_lle.py::test_tie_line_one_conserves_closes_and_holds_acetate_in_both_liquids`.
- Vapor plus two ionic liquids — `engine/tests/equilibrium/test_positional_inputs.py::test_positional_problem_equals_scrambled_names` compiles NaCl/water without reactions. `test_electrolyte_coexistence.py::test_khudaida_liquids_at_vapor_incipience` solves a separate nonreacting case. The active-reaction evidence here is the executable acetate probe. This repository also has a reacting AMP bubble replay in `tests/test_amines_phase.py::test_amp_full_release_three_phases_coexist_at_the_observed_pressure`.

## Unloaded binary and pure DEEA

Each isotherm includes 10, 30, 50, 70 and 90 mass % DEEA. Mixed feeds use one mole of neutral species and the input molar masses. An initial liquid flash supplies the two liquids for a free-pressure VLLE bubble calculation. The final single-liquid stability test and two-liquid flash use **max(101.325 kPa, 1.05 × equilibrium bubble pressure)**. At fixed temperature, a binary with three coexisting phases has one equilibrium pressure. The five independent feed calculations recover that pressure, with the liquid amounts following the feed composition.

| T (K) | Pure DEEA saturation (kPa) | Saturated liquid (kg/m³) | Binary VLLE bubble (kPa) | Test P (kPa) | Water-rich x(DEEA) | DEEA-rich x(DEEA) |
|---:|---:|---:|---:|---:|---:|---:|
| 293.15 | 0.08890 | 878.7 | 2.413 | 101.325 | 0.000000241 | 0.8726 |
| 313.15 | 0.4084 | 861.8 | 7.728 | 101.325 | 0.000000916 | 0.8352 |
| 333.15 | 1.492 | 844.8 | 21.167 | 101.325 | 0.00000315 | 0.7919 |
| 353.15 | 4.516 | 827.4 | 50.932 | 101.325 | 0.00000970 | 0.7433 |
| 373.15 | 11.716 | 809.5 | 109.970 | 115.468 | 0.0000268 | 0.6904 |
| 393.15 | 26.761 | 790.8 | 216.744 | 227.581 | 0.0000666 | 0.6342 |

All six pure saturations meet the row tolerance and neutral potential equality, with a denser liquid and monotonically increasing vapor pressure. For each of the 30 zero-interaction feeds, the homogeneous liquid has a resolved liquid tangent-plane descent. Replacing it with the two liquids lowers G/(RT) by 0.0053–0.6125 on the one-mole feed. Both phases have positive amounts and equal species potentials. The Engine's finite search found no further descent from any of the 30 split states.

At 353.15 K, for example, the model gives a bubble-pressure plateau of 50.93 kPa across the five feeds. Hartono's measured DEEA–water isotherm at 80 °C changes with liquid composition inside this predicted interval. Arshad et al. tabulate the unloaded binary total-pressure data separately from the loaded blend LLE. Mouhoubi et al. follow the same distinction. These sources do not establish an unloaded DEEA–water LCST at 313–320 K. [Hartono et al., Fig. 2](https://backend.orbit.dtu.dk/ws/files/57349768/prod21371141562601.Ardi_Waseem_TCCS7_Final.pdf#page=4) · [Arshad et al., §3.4 and Table A4](https://doi.org/10.1016/j.ijggc.2016.08.014) · [Mouhoubi et al., Fig. 3 and §3.3.4](https://doi.org/10.1016/j.cherd.2020.02.029)

### Interaction sensitivity

| T (K) | kᵢⱼ | Water-rich x(DEEA) | DEEA-rich x(DEEA) | Feeds with two liquids |
|---:|---:|---:|---:|---:|
| 293.15 | −0.05 | 0.0000149 | 0.7670 | 5/5 |
| 293.15 | 0 | 0.000000241 | 0.8726 | 5/5 |
| 293.15 | +0.05 | 0.00000000371 | 0.9296 | 5/5 |
| 353.15 | −0.05 | 0.000246 | 0.5960 | 5/5 |
| 353.15 | 0 | 0.00000970 | 0.7433 | 5/5 |
| 353.15 | +0.05 | 0.000000359 | 0.8356 | 5/5 |

Increasing kᵢⱼ widens the predicted gap at both temperatures. Every diagnostic value retains two liquids throughout the sampled feeds. This sweep neither locates a critical point nor identifies a fitted interaction.

### Source parameters

The retained `inputs/deea.json` is byte-identical to `data/packets/crespo-2021-deea/3/parameters/parameters.json` at Engine commit `38fba6d496b64f932c3235359f86fc4ffa7393cf`, SHA-256 `a8d00fe1f3eda812295ef619e858129388262a62eef71095ce6adf63e3ace91a`. Crespo et al., Table 3 and its footnote give M = 117.19 g/mol, m = 3.844, σ = 3.6406 Å, ε/k = 248.55 K, one donor and one acceptor (2B), εᴬᴮ/k = 2033.2 K and κᴬᴮ = 0.02412. The fit used experimental pure-liquid densities and vapor pressures from refs. 38–42. The packet's fitted temperature and pressure interval is unreported. Its declared convention uses dimensionless κ multiplied by σ³ and omits the separate ionic-liquid volume shift. Table 3 was checked against Zotero PDF IVVYAI77. [Crespo et al., Table 3](https://doi.org/10.1016/j.fluid.2021.113277)

Fit A's frozen water comes from `analyses/amines/results/move/mdea/reported/fit/A.json.gz`, member `endpoint.parameters`, SHA-256 `e955c252bc664459fbf03cf9e27050b1ef4f5b86be3bc7d792949e8fcbcf2bc0` for the compressed file. Water has M = 18.01528 g/mol, m = 1.252753837934407, ε/k = 432.3788130932931 K, one donor and one acceptor, εᴬᴮ/k = 1756.6497964508999 K, and κᴬᴮ = 0.0376197279502706. Its diameter in Å at T in kelvin is

```text
σ(T) = 2.780432614942962 + 10.11 exp(−0.01775 T) − 1.417 exp(−0.01146 T).
```

The binary uses the Engine’s two directional Wolbach–Sandler cross-association declarations, each linking the two self-association inputs. They use arithmetic mean energy and geometric mean volume with the segment-size correction. The size interaction lᵢⱼ is zero throughout. The only varied input is the dispersion interaction kᵢⱼ. No cross parameter is fitted here.

## Reproduction and retained records

From the repository root on the locked Linux wheel:

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/biphasic-stage0/run.py
```

The script runs serially and checks the installed Engine against the locked archive and the four packaged inputs and Fit A against their SHA-256 values. The three acetate inputs come directly from the pinned Engine's `engine/tests/cases/sodium-acetate-butanol-reacting-lle/inputs/` tree. The table is its `source/table-s1-ch3coona.csv`. Reproduction requires no Engine source checkout. The qualified wheel SHA-256 is `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`.

- `three_phase_probe.csv` records each declaration, native status, phase amount, density, mole fractions, pressure and independent closure checks. Species order is water, butanol, Na⁺, acetate, acetic acid, H⁺, OH⁻. Reaction error order is acetic acid, water. Neutral transfer order is water, butanol, acetic acid.
- `deea_water_probe.csv` uses species order DEEA, water. Rows with `at_target=True` contain the final single-liquid test and LLE at the specified pressure. VLLE bubble rows report the two liquids followed by the incipient vapor. The native tangent-plane trials report their phase, sign, estimated error and composition.
- The CSV also retains the preliminary constrained homogeneous bubble attempts. Across 50 feeds including sensitivities, 10 returned a homogeneous bubble, 32 reached a negative liquid stability eigenvalue, and 8 returned with residuals from 0.0090 to 232. The 8 attempts leave that constrained branch unresolved. All 50 feeds independently reached a closed VLLE bubble with two distinct liquids. The constrained homogeneous pressures are excluded from the final pressure specification wherever the split gives a different pressure.
- `summary.json` records identities, outcomes, fallback differences, tie lines, Gibbs changes and runtimes. The `timing_s` field uses wall-clock seconds and varies by machine. The two CSVs reproduce byte-for-byte and all remaining JSON fields match between runs.

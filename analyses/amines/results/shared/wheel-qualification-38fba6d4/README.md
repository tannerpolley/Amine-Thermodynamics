# Replay of the reported models on Engine `38fba6d4`

The locked Engine moved from `c8867574` (wheel W, SHA-256 `48309bb7…`) to merged commit `38fba6d496b64f932c3235359f86fc4ffa7393cf` (SHA-256 `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`). The reported endpoints were fitted on wheel W. Each was replayed on the new wheel without refitting.

**The reported fits stand, and refitting is immaterial.** No objective moves by more than 4 × 10⁻¹¹. No pressure, composition, heat or density moves by more than 6 × 10⁻¹² of its value. No source-group AARD moves by more than 2 × 10⁻¹⁰ percentage points. All fitted rows evaluate, and no phase conclusion changes.

## Fitted observations

| Model | Rows | Refused | Objective, `c8867574` | Objective, `38fba6d4` | Change |
| --- | ---: | ---: | ---: | ---: | ---: |
| MEA | 307 | 0 | 152.932402269890 | 152.932402269884 | −6.1 × 10⁻¹² |
| DEA | 108 | 0 | 2.608122944263 | 2.608122944265 | 2.3 × 10⁻¹² |
| MDEA | 277 | 0 | 17.465058013177 | 17.465058013214 | 3.7 × 10⁻¹¹ |
| AMP | 214 | 0 | 74.928158141874 | 74.928158141878 | 4.6 × 10⁻¹² |
| Sodium salts | 139 | 0 | — | — | 2.2 × 10⁻¹³ relative, largest property change |

## Largest relative change over all retained property predictions

| Model | Rows | Available, both wheels | Pressure | Mole fraction or ratio | Heat | Density | Group AARD (percentage points) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MEA | 307 | 307 | 3.7 × 10⁻¹³ | 6.4 × 10⁻¹⁴ | 1.2 × 10⁻¹⁴ | 1.3 × 10⁻¹⁵ | 7.7 × 10⁻¹³ |
| DEA | 299 | 299 | 1.1 × 10⁻¹² | 1.7 × 10⁻¹² | 2.2 × 10⁻¹² | — | 6.9 × 10⁻¹² |
| MDEA | 731 | 719 | 3.0 × 10⁻¹³ | 3.8 × 10⁻¹³ | 5.8 × 10⁻¹² | 2.2 × 10⁻¹⁵ | 1.1 × 10⁻¹⁰ |
| AMP | 270 | 270 | 1.2 × 10⁻¹³ | 7.1 × 10⁻¹³ | — | — | 7.7 × 10⁻¹² |

The same 12 MDEA rows are unavailable on both wheels.

## Phase searches at the reported endpoints

| Model | Search | States | Class changes |
| --- | --- | ---: | ---: |
| MEA | grid | 2484 | 0 |
| MEA | measured pressures | 321 | 0 |
| MEA | census | 162 | 0 |
| DEA | declared trials | 1271 | 0 |
| MDEA | declared trials | 2482 | 10 |
| AMP | native trials | 666 | 0 |
| AMP | supplied trials | 666 | 0 |

The ten MDEA states are saturation-capped heats that the first search on wheel W left unavailable. Later searches on wheel W completed all ten with no descent. The new wheel gives that result in the first search. Its native trials also complete at 62 MDEA states where they stopped on wheel W, the ten heats included. The 80 MDEA states with a resolved descent are the same on both wheels.

## Records and commands

`{mea,dea,mdea,amp,salt}.json.gz` hold the replayed rows, the change in objective, the largest changes and the phase counts. Each replay repeats with

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python -m analyses.amines.run mea reported replay --output <folder>
```

The stages are `replay`, `properties` and `phase` for `mea`, `dea`, `mdea` and `amp`, and `sodium-salts replay` for `salt`. The earlier qualification of wheel W is in [`wheel-qualification`](../wheel-qualification/).

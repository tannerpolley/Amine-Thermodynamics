# mea-enrtl

Electrolyte NRTL evaluator for aqueous monoethanolamine (MEA) loaded with CO2. It returns true
speciation, CO2 fugacity and water activity at a given temperature and apparent composition.
It depends on NumPy and CasADi only.

```python
import mea_enrtl

model = mea_enrtl.load("zhang_que_chen_2011")
state = model.solve(313.15, {"CO2": 0.03, "MEA": 0.1, "H2O": 0.8})
state.fugacity_CO2_Pa, state.activity_H2O, state.true_mole_fractions
```

| Parameter set | Origin | Activity coefficients |
|---|---|---|
| `zhang_que_chen_2011` | Zhang, Que and Chen (2011), six-species reduction | exact derivatives of the excess Gibbs energy |
| `local_6param_packet_v1` | local fit of six reaction parameters | solvent permittivity and molar volume held constant, as in the fit |

Each parameter file under `src/mea_enrtl/parameters/` records its sources, limits and validated
domain. `load` checks the file against the SHA-256 in `manifest.json`. After an intended parameter
change, update that hash.

Comparisons with measurements are in `analyses/mea_enrtl_evaluator/results/README.md`.
Run the tests with `uv run --locked pytest -q` from this directory.

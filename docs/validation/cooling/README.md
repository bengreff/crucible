# Cooling and walls: what was tested

Both predictions were committed before the measured values were read (386eb15 and 8ccfd88 for the plug nozzle, bd7a88b for the tubes).
Nothing in the physics was changed afterward (an option for tubes and a helper were added between the two; the first prediction repeats exactly). `cargo run --release --example cooling_score` repeats the comparison and writes `score.json`.

| Case | Compared | Points | In band | Mean error | RMS |
|---|---|---|---|---|---|
| Copper cylinders, 54 MW/m2 (TM-105679) | inside the wall, configurations 1 and 2 | 12 | 8 | -76 K | 97 K |
| | outside of the wall, configurations 1 and 2 | 4 | 4 | +6 K | 13 K |
| | outside of the wall, configuration 3 (channels 5 times taller than wide) | 9 | 1 | -29 K | 30 K |
| | pressure drop | 13 | 9 | -0.7 MPa | 1.3 MPa |
| Steel tubes, our own gas side (TN D-7207) | hot-side wall temperature | 22 | 20 | +42 K | 142 K |
| | coolant pressure | 10 | 7 | +0.07 MPa | 0.23 MPa |
| | coolant temperature rise | 5 | 3 | +7 K | 9 K |

**How blind it was.** Copper cylinders: the gas-side flux is an input, measured by NASA in a matching water-cooled chamber. Already seen before
predicting: the design target for configuration 1 (778 K hot wall) and one sentence saying configuration 3 halved the wall temperature. Steel
tubes: no result was seen, and the gas side is our own boundary layer. All measured values were read from printed figures by eye.

**What the misses say**
- The copper report prints neither the coolant's inlet pressure nor its temperature; both were guessed (28 K, 8 MPa). Configuration 3 is low by a
  nearly constant 20 to 34 K at every flow, which a warmer inlet would explain, but that cannot be checked. Its pressure drops include manifolds.
- Inside the wall of configuration 2 the model is 36 to 195 K cold, although the outside matches.
- Worst wall error: run 44 of the tubes near the injector, 1,214 K predicted against 700 K. The hydrogen there is at about 3.5 MPa,
  and below 3.65 MPa the correlation's own source found only 40% of its points within 25%.
- The bands on wall temperature are wide (17 to 64% of the wall temperature) because the hydrogen correlation's scatter is amplified: a hotter wall is also
  cooled less well. Being inside such a band is a weak test.

**Not tested against an engine:** oxygen, methane, kerosene, water and hydrazine-family coolants, film cooling, ablative and radiating walls,
burnout, the carbon layer. Those rest on their published correlations, some written from memory; the code marks which.

# Hydrogen-cooled walls

**Two chambers at NASA Lewis**
- `plug_nozzle/`: copper cylinders at 54 MW/m2, NASA TM-105679 (1992, https://ntrs.nasa.gov/citations/19920016715) with TM X-73665 and TP-3380. The heat from the gas is an input, measured in a matching water-cooled chamber, so this
  tests the wall and the coolant only.
- `tube_chamber/`: 150 steel tubes, NASA TN D-7207 (1973, https://ntrs.nasa.gov/citations/19730010241). The gas side is our own wall layer.

`input.json` and `measured.json` in each name the table or figure of every number. Temperatures were read from graphs within 10 K, pressures within 0.05 MPa. `result.csv`: ours.

**What the misses mean**
- **Copper: the inside of the wall comes out 76 K cold on average (97 K RMS), 36 to 195 K in configuration 2,** although the outside of that wall matches within 13 K.
- Configuration 3 (channels five times taller than wide) is 20 to 34 K cold outside at every flow. A warmer inlet would explain it. **The report prints neither the coolant's inlet pressure nor its temperature: 8 MPa and 28 K are guesses.**
  The measured pressure drops include manifolds.
- **Tubes: hot side of the wall 42 K hot on average, 142 K RMS.** Worst is run 44 near the injector, 1,214 K against 700. The hydrogen there is at 3.5 MPa, and below 3.65 MPa the correlation's own source found only 40% of its points
  within 25%.
- Coolant pressure is right within 6% RMS, its temperature rise within 9 K.
- The bands on wall temperature are wide (17 to 64%), because a hotter wall is also cooled less well. Being inside one is a weak test.

**Never compared with an engine:** oxygen, methane, kerosene, water and hydrazine as coolants, ablative and radiating walls, burnout, the carbon layer. They rest on published correlations, some written from memory; the code marks which.

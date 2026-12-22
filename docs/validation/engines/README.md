# Flight and test engines from published figures

31 engines, 27 with enough printed to solve. **Nearly all the "measured" values are makers' ratings: 22 of the 24 vacuum Isp values.** Agreement here says the program reproduces data sheets.

- `engines.json`: inputs, every number with its source, page and how it was obtained (printed, derived, inferred, assumed, missing). A throat is never worked out from thrust or flow; where that was the only way it is
  marked missing and thrust and flow are not compared. `outcome_pointers` says where the engine's performance is printed.
- `measured.json`: the printed performance at the same operating point, with its label (rated, design, test, flight) and any other values printed for the same point.
- `result.csv`: ours, by `crates/crucible/examples/validate/engines.rs`.

**What is filled in where nothing is printed, by one rule for all engines** (the code has the numbers)
- Contraction ratio 8.0 / D^0.6 + 1.25 (D: throat diameter in cm), between 1.6 and 12. Chamber length from usual values of L* for the propellants. Entry 30 degrees, throat arcs 1.5 and 0.382 throat radii.
- Nozzle: 80% bell with Rao's wall angles; the band takes in 60 and 90%. No throat: 288 mm for pump-fed and 97 mm for pressure-fed engines, and only Isp and c* are compared.
- Pressure read at the injector face unless the source says otherwise. Walls: cooled by the propellant 700 K, ablative 1,900 K, others 700 K.
- Burning: the average of measured research injectors of the class (`data/calibration/injector_cstar_efficiency.csv`). Staged combustion counts as gas-liquid.
- Open cycles: the turbine's flow, 1 to 4% where it is not printed, leaves at low speed.
- Sea-level numbers only where the flow stays on the wall (wall pressure at the exit above 0.35 of the outside pressure).

**What the misses mean**
- Vacuum Isp: 0.4% low on average, 2.5% RMS. Kerosene engines read high and storable ones low: the research injectors behind the burning averages are not what engines deliver.
- Worst on thrust and flow: engines whose throat, pressure station or engine-against-chamber basis is unclear in the source.
- The two tested Isp values miss by 5% RMS, much more than the ratings.
- 9 of the 27 have a chamber pressure, mixture or area ratio only from a secondary source; `engines.json` marks each one.

**Tried and not adopted: burning averages taken from these engines** (published Isp over ours, 22 December 2026). They would have to be checked on engines that did not supply them, and no second set exists.

| Class | In use: central (low, high) | Implied by these engines: median (10th, 90th percentile) | Engines |
|---|---|---|---|
| hydrogen | 0.980 (0.978, 1.000) | 0.981 (0.973, 0.989) | 8 |
| hydrocarbon, liquid injection | 0.967 (0.939, 0.992) | 0.923 (0.908, 0.951) | 5 |
| hydrocarbon, staged combustion | 0.980 (0.978, 1.000) | 0.956 (0.934, 0.978), width guessed | 2 |
| storable | 0.941 (0.877, 0.973) | 0.964 (0.941, 0.984) | 9 |

The injector model with holes and element counts filled in by rules of thumb does worse here (mean -4.6%, RMS 8.5%) than the averages: 19 of the 24 engines have no printed element count.

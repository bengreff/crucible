# Where the flow leaves the wall of an overexpanded nozzle

**Sources**
- **Cold:** Hunter, AIAA 98-3107 (1998), https://ntrs.nasa.gov/citations/20040090513. Flat nozzle, dry air at 294 K, throat 1.106 in high and 3.990 in wide, throat arc 0.625 in, 11.01 degree flap, area ratio 1.797.
- **Hot:** JPL Progress Report 4-103 (about 1950), https://ntrs.nasa.gov/citations/19630039654. Red fuming nitric acid and aniline at mixture 1.9, throat 1.545 in, contraction 6.7, 30 degree entry, 15 degree cones of area ratio 10 and 20.8, sea level.
  The 6 to 7% of nitrogen oxide in the acid is left out; the throat's curvature is assumed.

`measured.csv`: cold from fig. 8, within 0.02; hot from the text on p. 1 ("about"), with 5 psia at the wall where it separates. `cold.json`, `hot.json`: our wall pressures, from the live solver (`crates/live/examples/separation.rs`, Spalart-Allmaras
turbulence, started from still air, wall cells of 0.03). **They are stored results; `validate` compares them and does not solve them again.** `result.csv`: the comparison.

Separation is where the wall pressure first stands 5% above the attached curve.

**What the misses mean**
- **Cold: 2% too early. Hot: 11% too late in area ratio**, with the wall at 0.28 of the outside pressure when it separates, against about 0.35 measured.
- Every run conserves mass within 0.35%. Wall cells three times thicker move the point by 1% or less.
- **These cases showed four faults in the solver, since corrected:** a reconstruction ratio overflowed beside a value of exactly zero and froze that cell; the hot nozzle's wall layer had only two or three cells; air let in at the lip took its speed
  from the wall; nothing checked that as much gas left as entered. Before that the solver was 4 to 8% late in the cold nozzle and found no separation in the hot one. No constant was adjusted.

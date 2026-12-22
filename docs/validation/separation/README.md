# Where the flow leaves the wall: two blind predictions by the live solver

Predictor: `crates/live/examples/separation.rs`, Spalart-Allmaras turbulence with a law-of-the-wall, started from still outside air. No constant was adjusted. Inputs: `../hotfire/INPUTS.md`, cases 5 and 6.
Outcomes (`../hotfire/SEALED_outcomes.md` and the reports' graphs) unread when this was committed. Separation is where the wall pressure first stands 5% above the attached curve
(`tools/separation_points.py`), a definition fixed after seeing the predicted curves and before any measurement.

- `cold_64.json`, `cold_96.json`: Hunter's flat cold-air nozzle at ten pressure ratios, 64 and 96 cells across the half height. The finer grid is the prediction; the difference is its numerical uncertainty.
- `hot_10.json`, `hot_20.json`: JPL's nitric acid and aniline cones, half angle 15 degrees, area ratios 10 and 20.8. The 6 to 7% of nitrogen oxide in the acid is left out; throat curvature is assumed.
- **Expected accuracy, stated beforehand (guessed):** separation position within 5% cold and within 15% in area ratio hot.

**Note added with the hot prediction, before opening the outcomes:** the hot runs hold on until the wall pressure is 0.14 to 0.20 of ambient. Schmucker's published correlation (recalled) gives about 0.33 at these
Mach numbers, so I expect the hot prediction to separate too late. It is committed as computed.

## Result (outcomes opened after 278ca4a)

| | Measured | Blind prediction | Settled rerun, corrected solver (not blind) |
|---|---|---|---|
| Cold, pressure ratio 2.4, separation at x/x_throat | 1.45 | 1.51 | 1.43 |
| Cold, 3.0 | 1.62 | 1.75 | 1.59 |
| Cold, 3.4 | 1.72 | 1.86 | 1.69 |
| Hot cone, 200 psia, separation at area ratio | 5.5 | 9.85 (no real separation) | 6.1 |
| Hot cone, 350 psia | 8.3 | 9.86 (no real separation) | 9.2 |

Cold values are read by eye from Hunter's figure 8 (about 0.02). **The blind predictions failed:** 4 to 8% late in the cold nozzle and no separation at all in the hot one.
**The corrected solver** separates about 2% early in the cold nozzle and about 11% late (in area ratio) in the hot cones, where the wall pressure at separation is 0.28 of the outside pressure against about 0.35 measured.
Every rerun conserves mass within 0.35%. Cells three times thinner at the wall (0.1 to 0.03) move the point by 1% or less. Files: `*_settled.json`.

**What was wrong, all in the solver and none of it tuned to these tests:** (1) beside a value of exactly zero, a reconstruction ratio overflowed single precision and froze that cell for good; (2) the wall layer had
only two or three cells in the hot nozzle; (3) a rule letting air in at the lip used the speed at the wall instead of the layer's edge, and is gone; (4) nothing checked that as much gas left as entered.

**Withdrawn:** a first rerun, committed at 19:15 on 21 December as agreeing within 1 to 10% (area ratio 5.56 at 200 psia), was made with fault (1) and had not settled. Its cold curves stay in
`cold_wall_resolved_not_blind.json` for the record only.

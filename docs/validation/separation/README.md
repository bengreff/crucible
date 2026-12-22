# Where the flow leaves the wall: two blind predictions by the live solver

Predictor: `crates/live/examples/separation.rs`, Spalart-Allmaras turbulence with a law-of-the-wall, started from still outside air. No constant was adjusted. Inputs: `../hotfire/INPUTS.md`, cases 5 and 6.
Outcomes (`../hotfire/SEALED_outcomes.md` and the reports' graphs) unread when this was committed. Separation is where the wall pressure first stands 5% above the attached curve
(`tools/separation_points.py`), a definition fixed after seeing the predicted curves and before any measurement.

- `cold_64.json`, `cold_96.json`: Hunter's flat cold-air nozzle at ten pressure ratios, 64 and 96 cells across the half height. The finer grid is the prediction; the difference is its numerical uncertainty.
- `hot_10.json`, `hot_20.json`: JPL's nitric acid and aniline cones, half angle 15 degrees, area ratios 10 and 20.8. The 6 to 7% of nitrogen oxide in the acid is left out; throat curvature is assumed.
- **Expected accuracy, stated beforehand (guessed):** separation position within 5% cold and within 15% in area ratio hot.

**Note added with the hot prediction, before opening the outcomes:** the hot runs hold on until the wall pressure is 0.14 to 0.20 of ambient. Schmucker's published correlation (recalled) gives about 0.33 at these
Mach numbers, so I expect the hot prediction to separate too late. It is committed as computed.

## WITHDRAWN, 21 December 2026, 19:50: the last column below

The "wall layer resolved" numbers came from a solver with a fault: beside a value of exactly zero, a ratio overflowed single precision and froze that cell for good. The hot run was also still drifting when
it was averaged (5.08, 5.58, 6.05). Agreement with the tests is therefore **not shown**. The blind predictions were made with the same faulty solver; they stay on record as they were. A rerun is under way.

## Result (outcomes opened after 278ca4a)

| | Measured | Blind prediction | With the wall layer resolved (not blind) |
|---|---|---|---|
| Cold, pressure ratio 2.4, separation at x/x_throat | 1.45 | 1.51 | 1.41 |
| Cold, 3.0 | 1.62 | 1.75 | 1.62 |
| Cold, 3.4 | 1.72 | 1.86 | 1.71 |
| Hot cone, 200 psia, separation at area ratio | 5.5 | 9.85 (no real separation) | 5.56 |
| Hot cone, 350 psia | 8.3 | 9.86 (no real separation) | 9.09 |

Cold values are read by eye from Hunter's figure 8 (about 0.02). **The blind predictions failed:** 4 to 8% late in the cold nozzle and no separation at all in the hot one. **Cause:** the grid gave the hot nozzle's
wall layer only two or three cells, so its slow part, through which outside pressure works its way upstream, did not exist. Nothing but the grid was changed (`wall_cell` 0.35 to 0.06 cold and 0.03 hot, cells
at the wall about a quarter of the layer's momentum thickness; the turbulence value in the wall cell is now also set by the wall law, which moved results by less than 1%). A finer wall than 0.03 did not finish
in the time allowed, so independence from the grid is not shown yet.

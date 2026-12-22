# Where the flow leaves the wall: two blind predictions by the live solver

Predictor: `crates/live/examples/separation.rs`, Spalart-Allmaras turbulence with a law-of-the-wall, started from still outside air. No constant was adjusted. Inputs: `../hotfire/INPUTS.md`, cases 5 and 6.
Outcomes (`../hotfire/SEALED_outcomes.md` and the reports' graphs) unread when this was committed. Separation is where the wall pressure first stands 5% above the attached curve
(`tools/separation_points.py`), a definition fixed after seeing the predicted curves and before any measurement.

- `cold_64.json`, `cold_96.json`: Hunter's flat cold-air nozzle at ten pressure ratios, 64 and 96 cells across the half height. The finer grid is the prediction; the difference is its numerical uncertainty.
- `hot_10.json`, `hot_20.json`: JPL's nitric acid and aniline cones, half angle 15 degrees, area ratios 10 and 20.8. The 6 to 7% of nitrogen oxide in the acid is left out; throat curvature is assumed.
- **Expected accuracy, stated beforehand (guessed):** separation position within 5% cold and within 15% in area ratio hot.

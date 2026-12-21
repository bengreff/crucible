# Heat flux along a cooled nozzle, JPL TR 32-415 test 298: blind prediction

Inputs: `../BACK_MASSIER_GIER_INPUTS.md` (extracted 6 October 2026, no outcomes). Prediction: `prediction_2026-12-21.csv`, made by
`crates/crucible/examples/jpl_heat.rs`, committed 21 December 2026 before any measured heat flux was read. The contour is the report's nominal shape
with throat radii of curvature of 2 throat radii (inferred; the pressure taps' radii are matched within 2.8%).

**The judged number:** the root-mean-square and mean difference between the central column and the measured heat flux over the measured stations. That
error becomes the friction and heat model's stated uncertainty for every engine, whatever it turns out to be. Nothing will be tuned to this test.

**Doubt recorded before the comparison:** the measured wall temperature (an input) peaks near the throat, which suggests a high heat flux there, while the
central prediction dips between z/L 0.45 and 0.58, where the wall is hottest. If the measurement shows no dip, the likely fault is that the layer remembers the
colder upstream wall for too long.

## Result, 21 December 2026

- **The blind run missed badly: mean -59%, RMS 61%.** The cause was an input, not the model: the October extraction had read Table B-3's wall temperature as
  degrees Fahrenheit, but the column is in degrees Rankine, so the wall was taken about 255 K too hot.
- **With that unit corrected and the model unchanged: mean -0.3%, RMS 12.4%, worst +24%** (`corrected_input_2026-12-21.csv`, 20 stations). The correction was made
  after the measurements were read, so this second run is not blind. The error of the unit itself can be checked without the heat flux model: the table's own h = q / (T_t - T_w).
- The predicted peak sits at the throat; the measured one is just upstream of it. Neighbouring measured stations scatter by about 8%, so part of the 12% is measurement.
- **Consequence:** friction and heat loss carry a band of -20% to +20% on the eddy viscosity in every engine prediction.

Score with `python3 tools/score_jpl_heat.py docs/validation/heat_flux_jpl/corrected_input_2026-12-21.csv`.

# Nuclear thermal: the XE' engine's nozzle flow, blind

- `INPUTS.md`: chamber conditions and geometry, compiled 21 December 2026 by an agent told to keep outcomes out. `SEALED_outcomes.md`: the outcomes, unread when the prediction was committed.
- `prediction_xe_2026-12-21.json`: six holds of test EP-5C (11 June 1969), by `crates/crucible/examples/nuclear_xe.rs`.
- **What is predicted:** hydrogen flow through the main nozzle, from measured chamber pressure and temperature. The pump's flowmeters also feed the turbine's hot bleed, so they
  should read somewhat higher. Vacuum Isp is predicted too, but no direct measurement of it is expected.
- **Declared before reading:** the throat area is the NRX-A6 engine's (same design family), 2% on it is a guess; contraction ratio 12 and throat curvature are inferred from Phoebus 2A's
  preliminary design. Search results in this session showed quoted Isp values for the engine family (825 and 841 s), so Isp is not blind; the flow is.

## Result, 21 December 2026 (the sealed file was opened after commit 20ed2ad)

| Chamber | Predicted flow (band) [lb/s] | Report's best value [lb/s] | Difference |
|---|---|---|---|
| 1,087 K | 27.98 (26.7 to 29.3) | 28.8 | -2.8% |
| 1,326 K | 32.07 (30.7 to 33.5) | 32.5 | -1.3% |
| 1,738 K | 37.94 (36.4 to 39.4) | 38.3 | -0.9% |
| 2,024 K | 45.21 (43.5 to 46.9) | 45.8 | -1.3% |
| 2,111 K | 55.08 (53.1 to 57.1) | 55.7 | -1.1% |
| 2,278 K | 69.62 (67.1 to 72.1) | 70.5 | -1.2% |

All six lie inside their bands. **How independent this is:** the report's value is the mean of two estimates. One is a choked-flow formula using the same chamber pressure and temperature
(69.03 lb/s near full power, 0.9% below the prediction). The other is the pump flowmeter less the off-takes, which is independent and reads about 4 lb/s above the formula at full power.
So the test confirms the choked flow of hot hydrogen through the core, and says little about specific impulse. No direct measurement of Isp was found.

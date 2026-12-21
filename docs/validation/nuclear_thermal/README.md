# Nuclear thermal: the XE' engine's nozzle flow, blind

- `INPUTS.md`: chamber conditions and geometry, compiled 21 December 2026 by an agent told to keep outcomes out. `SEALED_outcomes.md`: the outcomes, unread when the prediction was committed.
- `prediction_xe_2026-12-21.json`: six holds of test EP-5C (11 June 1969), by `crates/crucible/examples/nuclear_xe.rs`.
- **What is predicted:** hydrogen flow through the main nozzle, from measured chamber pressure and temperature. The pump's flowmeters also feed the turbine's hot bleed, so they
  should read somewhat higher. Vacuum Isp is predicted too, but no direct measurement of it is expected.
- **Declared before reading:** the throat area is the NRX-A6 engine's (same design family), 2% on it is a guess; contraction ratio 12 and throat curvature are inferred from Phoebus 2A's
  preliminary design. Search results in this session showed quoted Isp values for the engine family (825 and 841 s), so Isp is not blind; the flow is.

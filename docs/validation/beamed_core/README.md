# The beamed-core antimatter nozzle: why the old engine and the published number differ

21 December 2026. The old C++ engine gave 0.769 where Keane and Zhang (arXiv:1205.2281) publish about 0.855 (`checker/docs/evidence/ANTIMATTER_COMPARISON.md`). Same nozzle here:
linear field from 12.5 T to zero over 3.8 m, bore 1.5 m, births on the axis at 75%. Number: axial momentum carried out over the summed momentum magnitudes at birth.
Driver: `crates/crucible/examples/beamed_core.rs`, 60,000 pions per case, statistical error about 0.002 (estimated).

| At 12.5 T | One speed, 0.81c | Measured pion spectrum |
|---|---|---|
| Source at rest, decay on, backward escapes counted against | 0.772 | 0.734 |
| Source moving toward the exhaust, as in the paper | 0.802 | **0.757** |
| and pion decay ignored | 0.838 | 0.780 |
| and backward escapes not counted against | 0.873 | 0.818 |

- **The particle motion is not the cause.** The Rust tracker is independent code and agrees with the C++ engine on three cases (`crates/crucible/tests/particles.rs`).
- **The pions' speed matters.** Crystal Barrel's measured spectrum (digitized, `data/reference/antiproton/`) has a mean speed of 0.876c. The paper uses 0.81c, from an event generator.
- **The published value is reproduced only by the 0.81c pions together with a favorable way of counting:** ignoring decay gives 0.838, and also ignoring backward escapes gives 0.873. The paper does not
  say how it counted, so this is a likely explanation, not a proven one.
- **The physically complete number for this nozzle is 0.757**, with the measured spectrum. It needs about 25 T to reach 0.81.
- **Left out so far:** kaons, the change of the spectrum at 10 MeV, the coil's real fringe field, and any correction of the measured spectrum for the detector's acceptance (its source does not say).

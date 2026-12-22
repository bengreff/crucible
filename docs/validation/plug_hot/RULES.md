# Hot-firing linear aerospike (Rocketdyne test beds 1 and 2): rules, written before predicting (22 December 2026)

**Cases:** TB1 A-01 to A-32 and TB2 A2-01 to A2-14 (ramps in the design position). The hinged runs are not predicted: their hinge point is missing.
**Model:** the engine model as committed, one ramp side per meter of width, seen as a ring of 1 km radius (flat to 0.1%). Program: `crates/crucible/examples/plug_hot.rs`.
- Throat: the measured total area spread evenly over the row (TB1 111.38 in2 over 2 x 120 in; TB2 54.84 in2, the mean of three, over 2 x 60 in). The gaps between segments and the side fences are left out.
- Segment: contraction 3.25 at 6 degrees; bell to the printed exit area in 2.55 in, half angle 24 degrees after the throat and 6 at the exit (guessed).
- Tilt: from the design's own area ratios, as the turning the gas still has to do outside the segment. The ramp is the traced contour, smoothed; it starts where the segment's exit meets it.
- Stagnation pressure: injector-end pressure less the momentum loss for the contraction ratio. Propellants from the tank, liquid; the cooling heat goes back into the chamber; walls 800 K (guess).
- Burning: the class average for hydrogen, 0.980 (0.978 to 1.000). Engine Isp counts the turbine flow (bed 2: derived from the engine's and the chamber's mixture ratios) and none of its push, except through the base pressure rule.
- Base: the rule of `engine.rs`, set on cold plugs without bleed (1.05 of the outside pressure when open, 0.49 of the end-of-ramp pressure when closed). Here 1 to 3% of the flow is bled into the base, which it knows nothing of.

**A good result**
| Quantity | Limit |
|---|---|
| Thrust | RMS 4% (the throat area alone is uncertain by 2%) |
| Engine Isp | RMS 3% |
| Average base pressure | RMS 15% |
| Ramp pressures at the taps (TB1) | RMS 20% of the local pressure |

**What each miss would mean:** thrust and Isp both off the same way, burning or base; thrust alone, throat area; ramp pressures off in a wave, the jet edge without mixing or the traced contour.

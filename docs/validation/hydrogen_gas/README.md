# Hydrogen and oxygen gas, area ratio 1025 and 428

**Source:** Pavli, Kacynski, Smith, NASA TP-2720 (1987), https://ntrs.nasa.gov/citations/19870010948. 13 firings in an altitude chamber.

- `engine.json`: 25.4 mm throat, 2.4 MPa, chamber 52.2 mm wide (contraction 4.22) and 152 mm long, 25 degree entry, throat radius of curvature 2 upstream and 0.4 downstream. The wall is the
  report's printed table (its fig. 3) given as points. The table prints r = 4.2001 cm at x = 3.2062 cm, which is a misprint: the later report on the same nozzle prints 3.8572, which lies on the curve.
- `firings.csv`: Table II, inputs and measured performance. `wall_pressure.csv`: Table III. `result.csv`: ours, written by `validate`.
- Assumed: gases enter at ambient temperature; walls at 400 K (uncooled metal, 3 s firings).
- Measurement error as the report states it: flow 0.5%, thrust 0.1% of the stand's 13.3 kN range, so 13 N of 2,400.

**What the misses mean**
- **Isp reads 2.6% low on average, from 0.6% high to 5.5% low.** The report's c* efficiency climbs from 94% at mixture 5.5 to 99% at 2.8; the program uses one average for hydrogen injectors, 98%. It cannot see
  that trend without the injector's holes.
- **Thrust coefficient reads about 3% low: too much friction.** The answer lies between a turbulent wall layer (455 s for reading 112) and a laminar one (474 s); 468.9 was measured. At this size and pressure the
  throat probably calms the layer. The error band reaches the calmed answer; the central value stays turbulent, because the same change made the JPL nozzle worse (`../calming/README.md`).
- **Wall pressure is right within 7% RMS out to area ratio 500, 8% beyond.** The frictionless flow is not the problem.
- Flow and thrust are compared at the printed "momentum-corrected" pressure. The report then used an effective pressure from a thrust calibration, up to 1.5% higher, in its own coefficients. That is part of the 5% on thrust.

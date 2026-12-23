# Hydrogen and oxygen gas, area ratio 1025 and 428

**Source:** Pavli, Kacynski, Smith, NASA TP-2720 (1987), https://ntrs.nasa.gov/citations/19870010948. 13 firings in an altitude chamber.

- `engine.json`: 25.4 mm throat, 2.4 MPa, chamber 52.2 mm wide (contraction 4.22) and 152 mm long, 25 degree entry, throat radius of curvature 2 upstream and 0.4 downstream. The wall is the
  report's printed table (its fig. 3) given as points. The table prints r = 4.2001 cm at x = 3.2062 cm, which is a misprint: the later report on the same nozzle prints 3.8572, which lies on the curve.
- `firings.csv`: Tables II and III. **Pressure is the report's effective one at the nozzle** (from its thrust calibration, 1.1 to 1.5% above the "momentum-corrected" one), because its coefficients use that. **The throat is worked back from the
  printed thrust, flow and coefficients:** it was measured daily but not printed. Three values fit all 26 numbers within 0.6%: 12.73, 12.81 and 12.77 mm against a nominal 12.70, so 0.4 to 1.8% more area.
- `wall_pressure.csv`: Table III. `heat_flux.csv`: NASA TP-2726 (same firings), from the warming of the uncooled skirt. `pressure_sweep.csv`: NASA TM-100917 (1988), same nozzle, 2.4 to 6.9 MPa, read off plots. `result.csv`: ours, written by `validate`.
- Two corrections to the measured heat, both from the reports' own method: they took the steel's heat capacity as 434 J/(kg K) at every temperature, and the real value (Incropera and DeWitt, AISI 1010) adds 5 to 7% at area ratio 50 and 1 to 3%
  beyond 200. And, as the reports do before comparing, the heat is divided by the square of the c* efficiency. The sweep's wall temperatures are guessed.
- Assumed: gases enter at ambient temperature. Measurement error as stated: flow 0.5%, thrust 0.1% of the stand's 13.3 kN, so 13 N of 2,400.

**What the misses mean**
- **The throat calms the wall layer here, and the program now knows it.** Heat was 93% too high (RMS), now 14%, 1% on average; thrust was 5.0% low, now 1.2%. The rule's four numbers come from heated air in cooled nozzles (`../calming`), not from this
  engine. But this engine was in view when that rule was preferred to one in wall units that fits air equally well, so it counts as half a test.
- **About half of the old thrust miss, and all of the flow miss (-2.5%, now -0.2%), was ours:** the wrong one of the report's two pressures, and a nominal throat.
- **Not explained: with more pressure the layer should wake up, and in the test it wakes later than ours.** Heat reads 3% high at 2.4 MPa, 34% at 4.5 to 5.2, 46% at 6.9. The liquid oxygen engine, with the same skirt and the same kind of injector, also reads 46%
  high while its layer is surely turbulent (`../hydrogen_lox`). So about a third of the heat may be missing in this hardware for a reason that has nothing to do with calming, such as cool hydrogen along the wall (guess).
  **The two explanations do not fit together:** with the 17% of the hydrogen that this injector's drawing puts at the rim, the calmed layer would read 10 to 40% low here (`cargo run --release --example rim`). If the film is real, the 1% above is partly two errors cancelling.
- **Thrust coefficient still reads 1.2% low.** A laminar layer would give 0.4% low.
- Isp reads 1.0% low on average, from 2.4% high to 4.1% low. The report's c* efficiency climbs from 94% at mixture 5.5 to 99% at 2.8; the program uses one average for hydrogen injectors, 98%, and cannot see that trend without the injector's holes.
- Wall pressure is right within 6% RMS out to area ratio 500, 8% beyond.

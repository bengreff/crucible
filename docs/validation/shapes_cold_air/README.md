# Three contoured nozzles and a 15 degree cone, cold air

**Source:** Farley, Campbell, NASA TN D-293 (1960), https://ntrs.nasa.gov/citations/19980227854. One rig, dry unheated air at 1.05 MPa, throat radius 2.375 in. Each nozzle was cut shorter to run at area ratios 25, 20, 15 and 10.

- The contoured nozzles are the first part of ideal nozzles for Mach 5.02, 5.82 and 6.85. `contour_*.csv`: traced from fig. 2 (RMS 0.004 throat radii) and held to the wall angles the report prints at each area ratio.
  The throat arc that meets the drawn curve is 1.55 to 1.8 throat radii; the text says about 1.6.
- `measured.csv`: fig. 9, vacuum thrust over (flow coefficient x pressure x throat area). Each is an average of about 10 to 25 runs that scatter by 0.5%; the report puts the averages within 0.5%. Read within 0.0005.
- Assumed: 295 K; nitrogen in place of air; walls at 285 K (they were wood). `result.csv`: ours.

**What the misses mean**
- **Differences between the nozzles are right within 0.3 points RMS, at worst 0.7**, for measured differences from -2.3 to +1.1% of thrust.
- **The steady part of the miss is the Mach 5.02 nozzle:** 0.2 to 0.6% low in the test against ours. The report found the same against its own method of characteristics and could not explain it. Ours agrees with that method within 0.2%
  for all twelve contoured points, so the test, or how that nozzle was built, is the likelier cause (inferred).
- Changing the grid from 16 to 32 cells moves a difference by 0.04 points.

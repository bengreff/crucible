# Aerospikes in cold flow

**Sources**
- **High pressure ratio:** Wasko, NASA TN D-4462 (1968), https://ntrs.nasa.gov/citations/19680010861. Dried air at 6.9 MPa, isentropic plug of overall area ratio 16.6, whole and cut to 21, 10 and 0% of its length.
- **Low pressure ratio:** Berrier, NASA Langley (1969), https://ntrs.nasa.gov/citations/19690012101. Decomposed peroxide at 1,013 K, 15 degree plug designed for pressure ratio 16.5 and run at 1.4 to 4.

`data.md`: geometry, how it was read, what is missing, other reports looked at. `geometry_case*.csv`: walls (A is the low, B the high pressure ratio). `case_a_*.csv`, `case_b_*.csv`: measurements. `result.csv`: ours.
`calibration.csv`: base pressures of 11 cut plugs from Notre Dame (https://ntrs.nasa.gov/citations/19730003555, fig. 12), used by the base-pressure rule.

**What the misses mean**
- **High pressure ratio: thrust 1% high, 1.6% RMS, on 38 points from pressure ratio 40 to 880.** Below 40 the jet collapses onto the full plug, there is no steady answer, and the program says so.
- **Base pressure there: 23% low for the plug cut to nothing, 42% high for the 10% plug.** The rule (0.49 of the wall pressure where the plug ends, or 1.05 of the outside pressure, whichever is higher) is the average of 13 plugs from both
  laboratories, these two included, with 15% scatter. **So this case set the rule**, and the thrust of the cut plugs is not independent of it. A first formula, fitted to the Notre Dame plugs alone, put none of the 17 points in range.
- **Low pressure ratio: thrust 13% RMS, worst at the lowest ratios.** The measured full plug gives 2 to 7% more than the ideal thrust of the flow that fits through its drawn throat, and the report warns of errors in
  throat area and catalyst bed, so this says little about the solver.
- Wall pressure is right within 0.055 of chamber pressure. The waves sit in the right places and are too strong: our jet edge does not mix with the air.
- **The plug cut to nothing gives no answer from 20 cells across up** (14 of the 47 high-pressure points; all settle at 18 and below). The flow is not the problem: at pressure ratio 280 thrust reads 20,943 N at 18 cells and 20,945, 20,944, 20,939 and
  20,919 N at 20, 24, 28 and 32, none of which met the settling test. A small ripple where the jet turns the corner is the likely cause (guess).
- The full plug at pressure ratio 4.03 used to settle at either 1,746 or 1,753 N from the same code: the flow there has two near-equal ways to come to rest, and the number of cores and the order of the runs tipped it. Since 22 December 2026 neither can change any answer (tests `cores_do_not_matter`, `earlier_engines_do_not_matter`), so it always gives the same one. Fixing the order moved four of the low-pressure thrusts, by 0.05 to 0.6%, and no other number of the 1,836 in all cases by more than 0.03%. So below the design pressure ratio an aerospike's thrust carries about half a percent of doubt of this kind.
- All of this is cold gas and a full ring; real designs are mostly rows of separate small nozzles.

# Hot-firing linear aerospike

**Source:** Rocketdyne R-9049 volumes 1 and 2 (1974), https://ntrs.nasa.gov/citations/19740011779 and .../19740011780. Two test beds with liquid oxygen and hydrogen at sea level, rows of small rectangular nozzles firing along a curved ramp.

- `data.md`: geometry, how it was read, and a second small aerospike (Wang and others, 2009) that lacks a contour. `contour_ltb.csv`: the ramp, traced from a hand drawing (about 12 mm either way).
- `firings.csv`: all operating points with measured thrust and engine Isp. `base_pressure.csv`, `ramp_pressure.csv`: read from graphs. `result.csv`: ours, for the 46 firings with the ramps in their design position.
- One printed thrust (A-26, 212.1 klbf) contradicts its own flow and Isp; Isp times flow, 121.2, is used. With or without it the RMS is 4.3 or 3.7%.

**What the misses mean**
- **Thrust 3% high, engine Isp 2% high above pressure ratio 56 and 7% high below it.**
- Below 56 our pressure waves at the end of the ramp are too strong (19.6 psia against 14 at the last tap). Two suspects, not separated. The traced ramp: another fair curve through the same points moves the taps by 16% RMS and Isp by
  -1.0 to +0.8%. And the jet's edge, which we compute without mixing; a real one is 35 to 40 mm thick at the ramp's end in a jet of 200 mm (estimate).
- The steady 2% is about what is left out: gaps between the 20 segments, side fences, a corrugated surface, a contour change the report mentions without dimensions. Burning cannot be told apart from it (the report gives 97 to 102% c* efficiency).
- Base pressure: measured 0.96 of the outside pressure with 1 to 3% of the flow bled in. Ours uses 1.05, from cold plugs without bleed.

**Learned from this case:** the width of every aerospike's band at sea level (-4.5 to +1% on thrust). The central values were not moved.

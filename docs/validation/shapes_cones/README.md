# Cones of 15.3, 25 and 29 degrees, warm air

**Source:** NASA TN D-467 (1960), https://ntrs.nasa.gov/citations/19980227347. One rig, 6.5 in throats, air heated to 920 K by burning jet fuel in it, 0.3 to 1 MPa.

- `measured.csv`: near area ratio 10, vacuum thrust coefficients from fig. 9 (the measured straight line carried to zero outside pressure). Near 25, thrust over ideal thrust at the design pressure ratio, fig. 6.
- The exit area ratios differ a little between the cones (9.2, 9.9, 10.5 and 24.5, 24.3, 28.9). Ours are solved at the real ones.
- The throat arc, 2.0, 2.0 and 1.7 throat radii, follows from the printed lengths (derived).
- **The water in the burned fuel condensed in the nozzle.** The report corrected the figures near area ratio 25 for that (about 1%). Near 10 it found no effect.
- The report says its absolute values are about 1% high (flow coefficient). That cancels in a difference. It gives no error for a difference; 0.5 points is assumed, as in `../shapes_cold_air`.
- Assumed: nitrogen at 922 K in place of the burned mixture; walls at 820 K. `result.csv`: ours.

**What the misses mean**
- Order right in all six, size within 0.5 points RMS, on differences of 2.5 to 5%.
- **The 29 degree cone loses 0.4 to 0.8 points more in the test than ours.** Not explained. The throat arc is not the cause: anything from 0.8 to
  2.5 throat radii moves the difference from the 25 degree cone by 0.3 points at most. The report used one flow coefficient for all three cones; a difference between them would show up here (guess). The simple rule (1 + cos)/2 misses it the same way.

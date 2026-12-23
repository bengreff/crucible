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
- **The 29 degree cone loses 0.4 to 0.8 points more in the test than ours. The report's own wall pressures say this is not the divergence.** Its fig. 8 gives the measured push on each cone past the throat, near area ratio 10. As a part of the thrust
  coefficient (read off within 0.002, which is 0.13 points; ours from 32 cells, carried to an endless grid):

| Cone | measured: whole, past the throat, up to the throat | ours: past the throat, up to the throat |
|---|---|---|
| 15.3 degrees | 1.632, 0.377, 1.255 | 0.352, 1.250 |
| 25 degrees | 1.589, 0.335, 1.255 | 0.304, 1.253 |
| 29 degrees | 1.549, 0.300, 1.249 | 0.276, 1.253 |

  From 15.3 to 29 degrees the push past the throat falls by 0.077 in the test and by 0.077 in ours. What disagrees is the 25 degree cone's push, 0.006 high (0.4 points), and the 29 degree cone's part up to the throat, 0.006 low (0.35 points), where
  the cone's angle cannot act yet. The report measured one flow coefficient for all three nozzles, called it 1% too low, and gave throat diameters to 0.01 in (0.15% in area). An error of that size in one nozzle's throat is enough (likely, not proven).
- Every measured push is 0.024 to 0.031 above ours. That is common to all cones and drops out of a difference. The condensing water raises the pressure in the test.

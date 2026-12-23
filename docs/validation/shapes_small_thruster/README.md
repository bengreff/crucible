# Bell against cone of the same length, 110 N

**Source:** Arrington, Reed, Rivera, NASA TM-107285 (1996), https://ntrs.nasa.gov/citations/19960050633. Same hardware family as `../film_thruster`: hydrogen and oxygen gas, area ratio 33, throat Reynolds number 20,000 to 40,000.

- `bell_contour.csv`: Table I. `measured.csv`: how much the bell's thrust coefficient exceeds the cone's, from the text; both coefficients at mixture 6 from figs. 10 and 11; errors from Table III. `result.csv`: ours.
- The report's Table II prints the bell's and cone's throat areas and radii crosswise. The bell's contour starts at 6.38 mm, so 6.37 mm is taken as the bell's and 6.30 as the cone's. A swap would move the difference by 2.2 points.

**The program fails this comparison. It now answers only two of the six pairs, those at the highest pressure** (the others are refused, see `../film_thruster`), and puts the bell 3 points too low there. With a fully turbulent layer it gave +1.8% for the bell
at every pressure, against +4 to +11% measured. The test itself is in doubt, and the doubt is large enough to explain it:

| | 500 kPa | 370 kPa | 255 kPa |
|---|---|---|---|
| Bell, thrust coefficient at mixture 6, 61% film | 1.853 | 1.885 | 1.969 |
| Cone, the same | 1.754 | 1.747 | 1.742 |

- **The bell reads above what is possible.** At mixture 4.2 and 255 kPa it was measured at 1.97 to 2.09, plus or minus 6%. Perfect one-dimensional flow in full equilibrium gives 1.875 there (calculated); frozen chemistry gives 1.80.
- **It rises as the pressure falls.** Friction makes a coefficient fall at low pressure, as the cone's does.
- **One constant error in thrust fits it:** about 8 N (61% film) or 6 N (75%) too much, on thrusts of 64 to 118 N, with a coefficient that does not change, reproduces the three
  pressures within 0.4 and 0.9% (derived; two numbers fitted to three points, so a hint, not a proof). Without that offset the bell would come out level with the cone or up to 3% below it. For our +1.8% to be right, the
  stand would have read 3 to 6 N high.
- The report itself says the bell stood on the stand with too little preload in the first tests, which upset the stand's zero, and that later tests with more preload agreed. It gives the bell 2.6 to 7% uncertainty and the cone 0.4 to 1.1%.

This is an inference from the published numbers, not something the report concludes. It claims the opposite: that the bell is clearly better. Either way this test cannot settle a 2% difference.
**What the program itself gets wrong here:** its coefficient for the cone is 3 to 4% low, at a size where the wall layer is probably laminar and the film is most of the wall's gas. Below about 1 kN it is untested on shape.

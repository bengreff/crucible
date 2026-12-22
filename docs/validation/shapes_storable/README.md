# Cone, Apollo nozzle and Titan nozzle on one engine

Inputs, contours and measurements are in `../storable/`. This compares the differences: the Apollo contour (area ratio 60, 68% of a cone's length) and the Titan contour (area ratio 40) against the 15 degree cone at 60.

- Measured: differences of the thrust coefficient on the report's own lines at five mixture ratios. The five share those lines, so they are about one test per nozzle, not five.
- Error of a difference: 0.6 points assumed, from 0.25% on thrust and 0.5% on pressure for each nozzle.
- `result.csv`: ours.

**What the misses mean**
- **Order right.** Apollo contour measured 0.4 to 1.0% below the cone, ours 0.1 to 0.3% below. Titan contour measured 1.6 to 2.4% below, ours 1.5 to 1.9%.
- The Apollo contour's extra loss at fuel-rich mixtures (1% at 1.4) is not in ours. The report blames chemistry freezing earlier in the faster opening contour, and its own calculation showed the same sign.

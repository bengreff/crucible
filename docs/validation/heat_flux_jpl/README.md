# Heat flux along a cooled nozzle, JPL

**Source:** Back, Massier, Gier, JPL TR 32-415 (1965), https://ntrs.nasa.gov/citations/19650010083, test 298 (table B-3, p. 54). Air at 1,115 K and 0.867 MPa through a water-cooled nozzle: throat 1.803 in, contraction 7.75,
area ratio 2.68, 30 degree entry, 15 degree cone, after an 18 in cooled approach pipe. It is the report's hottest run at its highest pressure with the longest approach.

- `measured.csv`: heat flux and wall temperature at 20 stations. **The wall temperature is in degrees Rankine** (the heading prints "OR"); read as Fahrenheit, the wall comes out 255 K too hot and everything is 59% low.
- The report gives no throat radius of curvature. 2 throat radii match the 32 pressure taps within 2.8%.
- Stated errors: wall temperature 1.5%, gas minus wall temperature 5%. Neighbouring stations scatter by about 8%. `result.csv`: ours.

**What the misses mean**
- Right on average, 13% RMS, worst about 24%. Our peak sits at the throat, the measured one just ahead of it.
- **Learned from this case:** the band of plus and minus 20% on the eddy viscosity, which every engine's friction and heat carry. The central value was not moved.
- Flow comes out 3.6% above the report's 1.649 kg/s.

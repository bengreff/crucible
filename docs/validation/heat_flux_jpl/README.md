# Heat flux along a cooled nozzle, JPL

**Source:** Back, Massier, Gier, JPL TR 32-415 (1965), https://ntrs.nasa.gov/citations/19650010083, test 298 (table B-3, p. 54). Air at 1,115 K and 0.867 MPa through a water-cooled nozzle: throat 1.803 in, contraction 7.75,
area ratio 2.68, 30 degree entry, 15 degree cone, after an 18 in cooled approach pipe.
And 19 more runs of the same table (B-3): 0.2 to 1.7 MPa at 830 K, and four at 1,110 K.

- `measured.csv`: heat flux and wall temperature at 20 stations of test 298. `sweep.csv`: the other 19 runs; stations where the flow had left the wall are out. **The wall temperature is in degrees Rankine** (the heading prints "OR"); read as Fahrenheit, the wall comes out 255 K too hot and everything is 59% low.
- The report gives no throat radius of curvature. 2 throat radii match the 32 pressure taps within 2.8%.
- Stated errors: wall temperature 1.5%, gas minus wall temperature 5%. Neighbouring stations scatter by about 8%. `result.csv`: ours.

**What the misses mean**
- Above 0.7 MPa right on average, 17% RMS. Our peak sits at the throat, the measured one just ahead of it.
- **Below 0.5 MPa this nozzle goes quiet too.** A fully turbulent layer reads 42% high there, 63% RMS; with the calming rule it is 7% low, 20% RMS.
- **Learned from this case:** the band of plus and minus 20% on the eddy viscosity, which every engine's friction and heat carry; and, together with `../calming`, the four numbers of the calming rule.
- Flow comes out 3.6% above the report's 1.649 kg/s.

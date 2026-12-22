# Apollo storable propellants, 27 kN, three nozzles and six chamber lengths

**Source:** Aukerman, Trout, NASA TN D-3566 (1966), https://ntrs.nasa.gov/citations/19660024164. N2O4 with 50% hydrazine and 50% UDMH, 0.69 MPa at the throat (stagnation), in a vacuum tank.

- `engine.json`: the 15 degree cone to area ratio 60, throat radius 3.910 in, contraction 1.897, injector C (stable; 129 oxidizer and 258 fuel holes in triplets).
- `sps_contour.csv`, `transtage_contour.csv`: Table III, the Apollo service module's nozzle at 40% scale (area ratio 60) and the Titan transtage's (area ratio 40, throat 3.740 in), checked against the page image.
- `nozzles.csv`: thrust coefficient and Isp against mixture ratio. `chambers.csv`: c* efficiency against chamber length. Read from graphs, except the values the text prints. `result.csv`: ours.
- Stated error: flow under 0.1%, thrust 0.25%, pressure 0.5%. Points scatter within 0.5% of the lines used here.
- Assumed: propellants at 298 K. Injectors A (unstable) and B (6% fuel film) are not compared.

**What the misses mean**
- **Isp is right within 0.7%**, but by two errors that offset: thrust coefficient 2% low, c* 2% high.
- **c* efficiency comes out near 100% where 97 to 98.5% was measured, and 9 points high in the 12.7 in chamber.** The injector model does not see the loss in a very short chamber, and its band there is too narrow.
- The differences between the three nozzles are in `../shapes_storable/README.md`.

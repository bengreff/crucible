# Kerosene calorimeter chamber, 4.3 and 8.9 MPa

**Source:** Masters, Armstrong, Price, NASA TP-2862 (1988), https://ntrs.nasa.gov/citations/19890006608. Liquid oxygen and RP-1 in a water-cooled copper chamber that measures its own heat load ring by ring.

- `engine.json`: throat 65.9 mm, chamber 122 mm, 254 mm from face to throat, 37 oxidizer-fuel-oxidizer triplets (injector 1: 1.489 and 1.702 mm holes; injector 2, used at 8.9 MPa: 2.18 and 2.00 mm).
- `firings.csv`: Table III with the text's c* efficiency (99.5% for both injectors) and throat heat flux read from fig. 8 (within 3 MW/m2, 5 at 8.9 MPa). `result.csv`: ours.
- Not in the report: oxygen temperature (100 K assumed), the converging wall's shape, the coolant's state. Pressure was read at the injector face; the nozzle's is taken 1.7% lower (derived).

**What the misses mean**
- **c* efficiency is right within half a point.**
- **Throat heat flux is right at 8.9 MPa and 1.15 to 1.6 times too high at 4.3 MPa, worst at the fuel-rich end.** The report found soot on the wall and puts the
  coated wall's heat coefficient about 40% below a clean one's; ours needs 24%, so soot alone is enough. Calming by the throat is not it: the acceleration never reaches where that begins. These runs assume a clean wall; the program can add a carbon layer
  (`cooling.rs`), but its constant comes from this same report, so using it here would prove nothing.

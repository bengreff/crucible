# Hydrogen and liquid oxygen, area ratio 1025 and 440, 12 to 17 MPa

**Source:** Jankovsky, Smith, Pavli, NASA/TP-1999-208522, https://ntrs.nasa.gov/citations/19990051032. 10 firings, on the same nozzle shape as `../hydrogen_gas`.

- `engine.json`, `firings.csv` (Table II), `wall_pressure.csv` (Table IX), `heat_flux.csv` (Table VI, from the warming of the uncooled skirt), `result.csv` (ours).
- The three firings at area ratio 440 (601 to 603) have their own throat: 12.62 mm radius, contraction 4.274.
- Stated error: flow 0.5%, thrust 0.1% of 17.8 kN. None is given for the heat flux.

**What the misses mean**
- **Isp reads 3.5% low, flow 3.8% high, thrust right within 1%.** That is one error, the burning: this injector delivered 98.6 to 100.2% of ideal c*, the program's average for hydrogen injectors is 98%, and the
  spread between them is what an unknown injector costs. The upper end of the program's burning range (100%) was set because of these firings; the central value was not moved.
- **Heat flux in the nozzle reads too high: 1.7 times at area ratio 50, 1.4 to 1.6 from 200 to 500, 1.2 at 975. Not explained.** Calming the wall layer takes off only 5 to 7%.
- Wall pressure reads 5 to 8% high.

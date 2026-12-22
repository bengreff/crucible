# Nuclear thermal: nozzle flow of the XE-Prime engine

**Source:** Aerojet NTO-R-0171, SPEAR report on test EP-5C, 11 June 1969, https://www.osti.gov/servlets/purl/4234540, PDF p. 321 to 323.

- `engine.json`: hydrogen, 17.5 degree cone to area ratio 10, 45 degree entry. `xe_holds.csv`: six steady holds with measured chamber pressure and temperature, and the report's flow. `result.csv`: ours.
- **Assumed:** the throat is the NRX-A6 engine's, 59.173 square inches (same nozzle family; no XE throat was found), so 1% on its radius is a guess. Contraction 12 and the throat's curvature come from Phoebus 2A's preliminary design.
- `data.md`: everything found on this and five other Rover and NERVA tests, inputs and results.

**What the misses mean**
- Flow is right within 1 to 3%, 1.5% low on average.
- **It is not an independent test of the engine.** The report's flow is the mean of two estimates. One is a choked-flow formula using the same pressure and temperature (69.0 lb/s at full power). The other is the pump's flowmeter
  less the off-takes, independent, and about 4 lb/s higher at full power. So this confirms the choked flow of hot hydrogen and says little about Isp. No direct measurement of Isp was found.
- **The other tests cannot be compared.** Phoebus 1B, NRX-A6, NRX/EST and Pewee have no throat, no area ratio or two conflicting chamber temperatures (2,300 and 2,406 K for NRX-A6). Phoebus 2A has only a preliminary drawing
  sized from its own design flow. Their published Isp values are calculated from fuel temperature, not measured.

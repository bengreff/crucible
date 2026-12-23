# Hydrogen film in a rocket chamber

**Source:** Quentmeyer, Schacht, Jones, NASA TN D-6638 (1972), https://ntrs.nasa.gov/citations/19720009286. Hydrogen and liquid oxygen, 109 mm throat, 1.1 to 5.8 MPa, a cooling film of 2 to 7.5% of the hydrogen fed through holes at the injector.

- `data.md`: geometry, runs, what was measured, other reports looked at. `contour_d6638.csv`, `stations_d6638.csv`: inputs. `measured.csv`: fig. 12. `downstream.csv`: the same figure past the films (stations 7 to 19). `result.csv`: ours.
- Compared: heat with the film over heat without it, at the same place in the same firing, averaged over an injector's runs as the report does.

**What the misses mean**
- Right within 0.14 RMS, 0.06 low. **A weak test:** guessing the measured average, 0.80, everywhere would give 0.11. It shows that the film's effect has the right size, not that the program knows where it acts.
- Close to the injector the film cools far less than computed (0.59 to 0.88 against 0.38 to 0.74): the real film leaves separate holes and lands 2.5 cm downstream.
- Further on the thickest film wears off faster than computed (0.82 and 0.96 at 13 and 15 cm, against 0.62 and 0.66).
- The measurement's scatter is about as large as the effect: 3.75% film cooled less than 2% at four of five places.
- **Past the films the heat itself is right:** 4% high on average, 14% RMS, over 32 averages from the start of the converging part to area ratio 5.4 past the throat. Wall temperature is assumed, 600 K. This is the only hydrogen and liquid oxygen chamber here whose heat was measured directly.
- **Learned from it:** that the calming rule is not used for liquid sprays (`../calming`). With it the heat would read 40% low at 1 to 3 MPa.

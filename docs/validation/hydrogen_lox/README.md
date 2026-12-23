# Hydrogen and liquid oxygen, area ratio 1025 and 440, 12 to 17 MPa

**Source:** Jankovsky, Smith, Pavli, NASA/TP-1999-208522, https://ntrs.nasa.gov/citations/19990051032. 10 firings, on the same nozzle shape as `../hydrogen_gas`.

- `engine.json`, `firings.csv` (Tables I and II), `wall_pressure.csv` (Table IX), `heat_flux.csv` (Table VI, from the warming of the uncooled skirt), `rakes.csv` (Table XIV), `result.csv` (ours).
- **Pressure is the report's effective one at the nozzle**, 1% below the one used here before, because its coefficients use it. Heat corrected as in `../hydrogen_gas`; the steel's real heat capacity adds 18% at area ratio 50, 12% at 100, 6% at 200.
  Wall temperatures are guessed.
- The three firings at area ratio 440 (601 to 603) have their own throat: 12.62 mm radius, contraction 4.274.
- Stated error: flow 0.5%, thrust 0.1% of 17.8 kN. None is given for the heat flux.

**What the misses mean**
- **Isp reads 3.4% low, flow 2.9% high, thrust 0.6% low.** The first two are one error, the burning: this injector delivered 98.6 to 100.2% of ideal c*, the program's average for hydrogen injectors is 98%, and the spread between them is what
  an unknown injector costs. The upper end of the program's burning range (100%) was set because of these firings; the central value was not moved. One of the 3.9 points on flow was the pressure.
- **Friction is right.** Small tubes across the exit measured the wall layer itself: within 0.7 in of the wall ours is 2% low on average, 9% RMS. A laminar layer would be a quarter as thick. So the layer is turbulent, and the report's own guess,
  that it had partly gone laminar, is not needed.
- **Further out ours is right at area ratio 1025 and wrong at 440.** At 1025 it follows the tubes to the last one, 3.8 in from the wall, 0 to 26% high. At 440 the test drops suddenly 0.7 in from the wall, from 88 to 49 kPa, and climbs back to 88 at 3.2 in, in six
  firings and on separate rakes, while ours falls evenly from about 93 to 56. That looks like a shock inside the test's nozzle that ours lacks (guess). It is not explained.
- **Heat flux reads 46% high, and the wall layer is not why.** NASA's own two turbulent codes read 40 to 43% high on the same data. What fits is cool hydrogen along the wall. The injector drawing of the gas-fed engine (TP-2720, fig. 6) puts 17%
  of the hydrogen outside the outermost oxygen tubes, or 29% counted from their centers. Fed to the program's film law as it stands (`cargo run --release --example rim`), that turns a ratio of 1.8 to 1.0 along the skirt into 1.0 to 0.6 (17%) or
  0.7 to 0.4 (29%). So it can explain the whole miss and more. **It stays out of the result:** this injector's face was published only as a photograph, and the share decides the answer.
- Wall pressure reads 5 to 7% high.

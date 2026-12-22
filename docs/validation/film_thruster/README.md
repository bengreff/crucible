# Film-cooled thruster, 110 N

**Source:** Morren, Myers and others, NASA TM-106281 (1993), https://ntrs.nasa.gov/citations/19940006780. Hydrogen and oxygen gas; 60 or 75% of the hydrogen goes along the wall as a cooling film.

- `engine.json`: throat 12.7 mm, chamber 25.4 mm, 19 degree cone to area ratio 33, water-cooled copper. `firings.csv`: vacuum Isp of injector SN 02 read from figs. 6 and 14 (within 2 s) at round mixture ratios.
- Not in the report: the platelet injector's holes and the throat's curvature.
- The same hardware family later compared a bell with this cone: `../shapes_small_thruster/README.md`.

**What the misses mean**
- 60% film: right on average, 1.7% RMS. 75% film: 5% low, 6% RMS, at worst 10%.
- **Learned from this case.** The film first took up "as much core gas as itself", a guess, and read 8 and 16% low here. It was replaced by rates measured in another chamber (Rousar and Ewen, NASA CR-135052, fig. 29), and that law
  was kept because it improved these numbers. The rates cover core mixtures of 2 to 8; these cores burn at 10 to 32.
- The band is wide (about 25%), so being inside it says little.

# Film-cooled thruster, 110 N

**Source:** Morren, Myers and others, NASA TM-106281 (1993), https://ntrs.nasa.gov/citations/19940006780. Hydrogen and oxygen gas; 60 or 75% of the hydrogen goes along the wall as a cooling film.

- `engine.json`: throat 12.7 mm, chamber 25.4 mm, 19 degree cone to area ratio 33, water-cooled copper. `firings.csv`: vacuum Isp of injector SN 02 read from figs. 6 and 14 (within 2 s) at round mixture ratios.
- Not in the report: the platelet injector's holes and the throat's curvature.
- The same hardware family later compared a bell with this cone: `../shapes_small_thruster/README.md`.

**What the misses mean**
- **Ten of the 22 firings now get no answer.** The throat calms the wall layer of a gas-fed engine (`../calming`), and at this size the calmed layer's two sums of the thrust, from the walls and from the exit, differ by 0.5 to 0.8%; above 0.5% the program refuses.
  The rule is used here outside its data: throat Reynolds numbers are 20,000 to 40,000, its lowest is 300,000. Before, all 22 were answered with a fully turbulent layer, which this size hardly has.
- The 12 left: 60% film 2.1% high, 2.6% RMS; 75% film 3.5% low, 5.0% RMS. With the turbulent layer all 22 read 0.2% high (1.7% RMS) and 5.2% low (6.1%), so the 60% film got worse and the 75% film better.
- **Learned from this case.** The film first took up "as much core gas as itself", a guess, and read 8 and 16% low here. It was replaced by rates measured in another chamber (Rousar and Ewen, NASA CR-135052, fig. 29), and that law
  was kept because it improved these numbers. The rates cover core mixtures of 2 to 8; these cores burn at 10 to 32.
- The band is wide (about 25%), so being inside it says little.

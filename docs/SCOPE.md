# CRUCIBLE: scope and implementation plan

**Approved by Ben, 21 December 2026** (nuclear thermal added; mirrors and field-reversed configurations as the only confined-fusion machines; start).
Corrections after approval are dated here.

- 21 December: the engine database has 31 engines but only 27 have the inputs a calculation needs, so the bands are tested on 27.

- 21 December, 23:20 (Ben's answers before the night's work):
  - **General physics, not one nozzle type.** "It should be far more generalized in terms of physics if it can only do certain things. Bigger grid maybe? More physically accurate?" The review's
    point is that every tool carries its own family's assumptions. So: one solver for any walls and any medium, every assumption named, switchable and measured. Aerospikes and other unusual nozzles are in.
  - Exact values and design comparisons both matter. Large and small engines count equally. Liquids and gases only: no solid or hybrid motors.
  - Tonight: chemical, "and the foundation for everything else". Chemical until 31 December, then antimatter.
  - The window must let Ben "control what runs to do and all that".

- 22 December (Ben): the sealed-results and predict-before-reading rules are dropped everywhere. Results are compared with measurements openly.
  Order: every family goes through one shared format first, then the magnetic nozzle and beamed-core antimatter. Both done the same evening, so stages 2 and 3 of section 9 are ahead of
  their dates, but for hydrogen-heated antimatter and a plasma thin enough to compare with laboratory thrusters.

**Goal:** find new, defensible results about next-generation engines, using one simulator you can trust.
Numbers are marked (measured), (derived) or (guess).

## 1. What you get out of it
- **The map:** energy per kilogram of propellant against the best efficiency any shape achieves, every family on the same axes.
- **A verdict per family on how promising it is.** Three separate findings, never blended into one score:
  - what it achieves in simulation, with an uncertainty band
  - the one unproven number it depends on, and how far that is from the best ever demonstrated
  - a rough engine mass, so thrust-to-weight can be compared
- **Shape comparisons:** "A beats B by this much, with this confidence."
- **The inside view:** the 2D solution spun into 3D, with flow, temperature, field lines, particle paths, and where thrust and losses happen.

## 2. Families
- **Chemical:** full gas flow with real chemistry. This is the anchor, because 31 real engines can test it.
- **Nuclear thermal (my addition):** the same gas solver with reactor-heated hydrogen. Cheap to add, and 1960s ground tests exist to check it.
- **Magnetic-nozzle plasma thrusters:** computed. Hall and ion thrusters are quoted from published data.
- **Confined fusion:** simulated, burn included (section 3).
- **Pulsed fusion:** the pellet's burst is an input. The expansion, the push on the coil and the losses are simulated.
- **Antimatter:** measured annihilation products tracked through the field, with or without added hydrogen.

## 3. How confined fusion works
- **Machines:** straight ones that exhaust out an end, meaning magnetic mirrors and field-reversed configurations. No tokamaks: a donut has no natural nozzle.
- **Field and plasma shape:** solved in 2D from the coils you draw.
- **Burn:** D-T and D-He3 rates from published cross-sections. Charged products are tracked as they heat the plasma; neutrons and X-rays are booked as losses.
- **Leakage:** out the ends of a mirror it follows from known physics. Across the field it is fitted to published machines, and the scatter goes in the band.
- **Exhaust:** edge plasma plus added propellant, through the magnetic nozzle.
- **Why leakage decides everything:** to heat itself, D-T needs to hold its energy for 40 to 160 ms, and D-He3 for 0.8 to 3.1 s (derived, 5 to 10 tesla).
- The best straight machine on record managed 5 ms ([Wurzel and Hsu](https://arxiv.org/abs/2505.03834)). That is 8 to 32 times short for D-T and 160 to 630 times for D-He3 (derived; small lab machines, so not like for like).
- So the tool reports the confinement an engine needs against what has been shown. It won't pretend to predict a breakthrough.

## 4. Fast models calibrated on real data
- Injector mixing, wall friction and heat, combustion-instability warning, 3D plasma stability limits, plasma detachment, cross-field leakage.
- Engine mass: magnets, shielding, radiators, power supply. Your review left mass out; this brings it back as a labeled estimate only.
- Rule: never calibrated on an engine being predicted. The fit's scatter goes into the band.
- Outside its data, a model labels the result or refuses to give one.

## 5. Why anyone should believe it
- **Exact problems first:** every solver must match cases with known answers before it is used.
- **Three grids on every result,** so grid error is always known.
- **A second method for every family:** NASA CEA and the old C++ engine for gas, Geant4 for particles, published codes for plasma.
- **Published measurements:** every family is compared with the best tests available, and the misses are shown.
- **The bands are tested too:** at least 25 of the 31 engines must land inside their 90% band, with a typical band no wider than plus or minus 2%.
- Expected error: chemical 1 to 2%, nuclear thermal 2 to 4%, magnetic nozzle 10 to 20%, pulsed 20 to 50%, antimatter nozzle 5 to 10% (all guesses).
- Confined fusion performance is conditional: "if confinement reaches X, the engine does Y."

## 6. Boundary objects
- Injector, wall, coil, energy source, shield, surrounding space.
- Each trades only mass, momentum, energy and field with the gas or plasma.
- Each has settings, a response rule, a limit, and its own line in the loss ledger.

## 7. How it is built
- **One Rust program:** shared shape, mesh, ledger, uncertainty and run files, with one solver per kind of physics.
- **The app** uses Bevy, the same engine as Sunscatter: draw, run, look inside, compare. A command line runs large batches.
- **Every run is saved** with its inputs, program version and the source of each number, so any figure in your paper can be reproduced.
- **Sunscatter** reads exported performance tables.
- Geant4 runs offline to make tables. It is never needed to use the tool.

## 8. Compute
- One nozzle takes 1.6 s on the Mac (measured, no wall friction yet). A shape with a full band is about 1 minute (derived).
- 1,000 shapes take about 27 minutes, or 18 hours with full bands (derived).
- The 4070 stays free for Polytopia. Only pulsed fusion wants it, for minutes at a time; the Mac can do the same runs more slowly.

## 9. Order of work
Aims are my guesses. "Latest" is when we cut scope instead of slipping. Each stage ends with something you can open and try.
1. **Gas core:** chemical, nuclear thermal, ledger, bands, comparison with real engines, first app window. Aim Dec 24, latest Jan 4.
2. **Coils, particles, antimatter,** including hydrogen. Aim Dec 28, latest Jan 8.
3. **Magnetic nozzle.** Aim Jan 2, latest Jan 14. Go or no-go: if it fails its tests, plasma results ship with wide bands and a warning.
4. **Confined fusion.** Aim Jan 6, latest Jan 20.
5. **Pulsed fusion.** Aim Jan 10, latest Jan 25.
6. **Mass estimates, the map, finished app.** Aim Jan 14, latest Jan 28.
7. **Try to break it.** Freeze version 1.0 on Jan 31. Every experiment uses that version.
- Feb 1 to 19: you design the methodology. I write a one-page plain explanation of each model so you can defend it.
- If time runs short, cut in this order: pulsed fusion, app polish, mass estimates. Never cut the tests.

## 10. Results worth chasing
- **Lead: which next-generation engine is most promising, and what single number holds each one back?**
- How much does shape matter in each family, and is that more than the uncertainty?
- How much propellant should a fusion or antimatter engine add before extra thrust stops being worth the lost exhaust speed?
- Hydrogen in an antimatter engine with a computed nozzle. [The 1989 NASA study](https://ntrs.nasa.gov/citations/19890018329) assumed a perfect one.

## 11. Biggest risks
- Plasma detachment and leakage are unsolved physics. Wide bands may leave some families unranked, and the tool will say so.
- Two old mismatches are still unexplained: 0.34% on a chemical nozzle, and an antimatter prediction of 0.769 against a published 0.855. Stages 1 and 2 must explain both.

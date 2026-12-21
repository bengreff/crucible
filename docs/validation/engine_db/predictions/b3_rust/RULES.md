# Batch b3_rust: rules (the new Rust core)

Written 21 December 2026, before the core was run on any engine of the batch. Protocol: `../../PREDICTION_PROTOCOL.md`.

**This batch takes b2's place.** b2 was to be the C++ engine's prediction. Ben replaced that engine on 21 December 2026, and no b2 run was ever made. b2 is
withdrawn unrun. The sealed step that waited for b2 now waits for b3's prediction commit and register line, and then scores b1 and b3 together.

## The batch
- **Specs:** `engines.json` at SHA-256 `0283a1152643b8a16e6df6e507dc351600b59a875b3bb4999e9ddcf1e16f90e6` (round 3's version, with better sources than b1's).
- **Engines:** the 27 with a chamber pressure, a mixture ratio and an expansion ratio (b1's list). Groups P and S are recomputed by b1's rule: S is any engine whose
  chamber pressure, mixture ratio or expansion ratio has only a secondary source (9 engines, `../../ENGINE_DB.md`, *Round 3*).
- **Quantities:** vacuum Isp, sea-level Isp and c* for all 27; vacuum thrust, sea-level thrust and mass flow for the 14 with a throat. Chamber and engine basis (b1 rule 4, 10).

## The model
`crates/crucible::engine::run`: axisymmetric frictionless flow of the equilibrium gas; Cebeci-Smith boundary layer; second pass inside the displaced wall with regenerative
heat returned; GRI-Mech 3.0 recombination on five streamlines. 16 cells across, 2:1 cells. No quantity is fitted to any engine of the batch.

## Filling missing inputs (one rule for all)
1. **Throat:** as b1 rule 7 and b2 rule 1 (class geometric means and brackets where none is printed: pump-fed 0.288 m, 0.090 to 0.889; pressure-fed 0.097 m, 0.022 to 0.217).
2. **Contraction ratio:** printed, else b2 rule 2's fit, 8.0 D_t^-0.6 + 1.25 with D_t in cm, limited to 1.6 to 12. No member: its effect enters through rule 6.
3. **Chamber length:** b2 rule 3's L* central values, cylinder not shorter than half the chamber diameter. No member (it only sets the friction upstream of the throat).
4. **Convergent section and throat:** 30 degrees; corner radius 1 r_t; upstream throat radius 1.5 r_t with members 1.0 and 2.0; downstream 0.382 r_t.
5. **Nozzle:** an 80% length bell with the wall angles of Rao's chart (recalled values, status *memory*; the core's own scan of 49 shapes at area ratios 10 and 40 finds nothing more
   than 0.02% better). Printed bell length where there is one. Members: the 60% and 90% bells with their own chart angles.
   | area ratio | 4 | 5 | 10 | 20 | 30 | 40 | 50 | 100 |
   |---|---|---|---|---|---|---|---|---|
   | 60%: start / end | 26.5 / 20.5 | 28.0 / 20.5 | 32.0 / 16.0 | 35.0 / 14.5 | 36.2 / 14.0 | 37.1 / 13.5 | 38.0 / 13.0 | 40.0 / 11.2 |
   | 80% | 21.5 / 14.0 | 23.0 / 13.0 | 26.3 / 11.0 | 28.8 / 9.0 | 30.0 / 8.5 | 31.0 / 8.0 | 31.5 / 7.5 | 33.5 / 7.0 |
   | 90% | 20.0 / 11.5 | 21.0 / 10.5 | 24.0 / 8.0 | 27.0 / 7.0 | 28.5 / 6.5 | 29.5 / 6.0 | 30.2 / 6.0 | 32.0 / 6.0 |

   Linear in ln(area ratio), held at the ends.
6. **Pressure station:** b1 rule 3 (Rayleigh loss between injector face and nozzle), with rule 2's contraction ratio in place of the 2 to 5 bracket. A nozzle-stagnation station has no
   member. An unstated station is central at p0 = p_c, with the injector-face reading as the member.
7. **Wall:** regenerative 700 K (400, 1000), heat returned; ablative 1900 K (1500, 2300), heat lost; anything else 700 K (400, 1900), heat returned.
8. **Open cycles, mixture-ratio basis, conflicting printed values, sea level and separation:** b1 rules 4, 8 and 9 unchanged, with h1b's member now 633 psi (4.364 MPa), since round 3 made
   700 psi its record. Separation uses the computed wall pressure, as in b2 rule 11.
9. **Propellants:** NASA's thermo.inp states. Members: RP-1's alternative card (H/C 1.9423, -22.7 kJ/mol), and Jet-A for an unstated kerosene. MON-3 is taken as N2O4.
10. **Incomplete mixing and burning** (the one loss the core does not compute). Measured c* efficiencies of research injectors, none of them from an engine of the batch
    (`data/calibration/injector_cstar_efficiency.csv`; every source weighs the same; `tools/injector_classes.py`). Central is the median, members the 10th and 90th percentiles:
    | Class | Which engines | Central | Members | Data |
    |---|---|---|---|---|
    | gas-liquid | LOX/LH2; staged combustion; methane in an expander cycle | 0.980 | 0.978, 0.990 | 9 points, 2 sources |
    | liquid LOX/hydrocarbon | the rest of LOX/kerosene and LOX/methane | 0.967 | 0.939, 0.992 | 23 points, 5 sources |
    | liquid storable | N2O4 or MON-3 with a hydrazine fuel, not staged combustion | 0.941 | 0.877, 0.973 | 7 points, 4 sources |

    It multiplies Isp and c* and divides the mass flow at a given chamber pressure. **Declared weakness:** the gas-liquid spread rests on two sources and is probably too narrow, and
    research injectors include deliberately poor ones, so flight engines may do better than the medians.
11. **Film cooling:** only where a film fraction is printed (ce20 8%, r4d 11%) or the cooling is `film` (aerojet, 10%, b2 rule 9). The film is that share of the fuel, taken to leave
    at half the core's Isp. Central is half of the resulting loss; members are none of it and all of it.

## The band
One member at a time about the central value; the band is the central value plus and minus the summed deviations on each side; the root-sum-square is reported beside it. Members beyond the above:
- **grid:** 8 cells across. The scheme's observed order on these shapes is 1, so the central value is extrapolated, f16 + (f16 - f8), and the grid member is half of |f16 - f8| each way;
- **friction and heat:** eddy viscosity -20% and +20% (`../../../heat_flux_jpl/README.md`);
- **recombination:** all rates divided and multiplied by 3 (guessed).

**The claim tested:** these are meant as 90% bands. At least 22 of the 27 vacuum Isp values should lie inside. The target for the typical half-width is 2%; whether it is met is reported either way.

## Exposures
- The predictor's training knowledge of famous engines (`../../ENGINE_DB.md`, *Declarations*). No recalled performance is used in any rule. Rule 10's numbers come from the data file by a fixed statistic.
- Two agents worked on 21 December: one compiled the injector data under instructions to skip and not repeat values of these engines and reported none; the other compiled nuclear-rocket inputs.
- The JPL heat-transfer comparison (not an engine of the batch) was read before these rules were written.

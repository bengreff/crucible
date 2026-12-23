# How good this program is

Every measured case solved again with today's code. **This page is written by a program:** `cargo run --release --example validate` (two minutes on 8 cores;
`full` also recomputes the error bands). Last run of all cases 22 December 2026, 20:09 on 16 cells across, 492 s; bands from 22 December 2026, 20:09.

- **Miss** is ours minus measured. The mean shows a steady lean, the RMS the typical size.
- **In band:** how many measured values lie inside the error band the program gave, and that band's usual half-width. A wide band is easy to hit. The test's own error is not counted here.
- **Learned from it:** whether any model was set or adjusted with this data in view. Where it was, the row says nothing about new engines.
- Each case has a folder in `docs/validation/` with its inputs, the measurements, our result and what the misses mean.

## Can a difference between two nozzle shapes be trusted?

**Yes, above about 0.6% of the thrust, for nozzles of 120 mm throat or 27 kN and up that flow full. Below that, no.** Tested on pairs of nozzles run on one stand. Differences are in percent of the thrust ("pt"): +1 means the first nozzle gives 1% more.

- **Order:** right in 32 of the 32 pairs that the test itself could tell apart, out of 40.
- **Size:** half of the differences are within 0.25 pt of the measured ones, nine in ten within 0.64, the worst 0.97 off. The tests' own error is part of that: 0.5 in the one report that states it. The measured differences run from -5.1 to +1.1 pt.
- **When the program says one nozzle is better:** it did so for 29 pairs, and 0 of them went the other way in the test.
- **The band:** a comparison carries 0.6% for this either way, set from these same tests, so the "in band" counts below prove nothing by themselves. The pairs hold only about 18 independent tests, and none has two nearly equal nozzles.
- **Not shown for small thrusters.** On a 110 N engine a bell beat a cone by 4 to 11% in the test and by 2% here. The bell's thrust reads above the limit of perfect flow at the lowest pressure, so the test is in doubt and does not settle it ([why](validation/shapes_small_thruster/README.md)).

| Case | Quantity | Points | Mean miss | RMS | Worst | In band | Learned from it |
|---|---|---|---|---|---|---|---|
| [Three contoured nozzles and a 15 degree cone, cold air](validation/shapes_cold_air/README.md) | vacuum thrust coefficient | 16 | +0.2% | 0.3% | +0.6% | 6 of 16 (±0.1%) | no |
|  | contoured nozzle over cone | 12 | +0.3 pt | 0.3 pt | +0.7 pt | 12 of 12 (±0.7 pt) | the width of the band on a difference, not the difference |
|  | one contoured nozzle over another | 12 | -0.2 pt | 0.3 pt | -0.6 pt | 12 of 12 (±0.7 pt) | the width of the band on a difference, not the difference |
| [Cones of 15, 25 and 29 degrees, warm air](validation/shapes_cones/README.md) | steeper cone over shallower | 6 | +0.3 pt | 0.5 pt | +0.8 pt | 5 of 6 (±0.8 pt) | the width of the band on a difference, not the difference |
| [Cone, Apollo and Titan nozzles, storables](validation/shapes_storable/README.md) | Apollo contour over cone, same area ratio | 5 | +0.4 pt | 0.5 pt | +1.0 pt | 4 of 5 (±0.9 pt) | the width of the band on a difference, not the difference |
|  | Titan contour at 40 over cone at 60 | 5 | +0.2 pt | 0.3 pt | +0.5 pt | 5 of 5 (±0.9 pt) | the width of the band on a difference, not the difference |
| [Bell and cone of equal length, 110 N](validation/shapes_small_thruster/README.md) | thrust coefficient, bell | 2 | -6.3% | 6.3% | -6.4% | no band given | the film mixing law, on the same thruster with the cone |
|  | thrust coefficient, cone | 2 | -3.5% | 3.6% | -4.0% | no band given | the film mixing law, on the same thruster with the cone |
|  | bell over cone | 2 | -3.0 pt | 3.1 pt | -4.0 pt | 0 of 2 (±1.4 pt) | the film mixing law, on the same thruster with the cone |

## One engine at a time

| Case | Quantity | Points | Mean miss | RMS | Worst | In band | Learned from it |
|---|---|---|---|---|---|---|---|
| [Hydrogen and oxygen gas, area ratio 1025](validation/hydrogen_gas/README.md) | vacuum Isp | 13 | -1.0% | 2.2% | -4.1% | 13 of 13 (±4.1%) | which of two calming rules to use; the rule's numbers are from air |
|  | thrust in vacuum | 13 | -1.2% | 1.3% | -1.9% | 13 of 13 (±2.6%) | which of two calming rules to use; the rule's numbers are from air |
|  | vacuum thrust coefficient | 13 | -1.2% | 1.3% | -1.9% | 12 of 13 (±2.1%) | which of two calming rules to use; the rule's numbers are from air |
|  | characteristic velocity | 13 | +0.2% | 1.7% | -3.0% | 7 of 13 (±2.1%) | no |
|  | flow | 13 | -0.2% | 1.6% | +3.0% | 9 of 13 (±2.6%) | no |
|  | wall pressure, area ratio up to 500 | 88 | +0.6% | 6.3% | -26% | no band given | no |
|  | wall pressure, area ratio 635 to 975 | 33 | -2.3% | 8.1% | -25% | no band given | no |
|  | wall heat flux in the nozzle | 100 | +1.3% | 14.4% | +39% | 82 of 100 (±54%) | which of two calming rules to use; the rule's numbers are from air |
|  | wall heat flux, 2.4 MPa | 8 | +3.4% | 12.0% | +26% | 6 of 8 (±57%) | no |
|  | wall heat flux, 4.5 to 5.2 MPa | 8 | +34% | 36% | +49% | 8 of 8 (±50%) | no |
|  | wall heat flux, 6.8 to 6.9 MPa | 8 | +46% | 46% | +52% | 2 of 8 (±31%) | no |
| [Hydrogen and liquid oxygen, area ratio 1025](validation/hydrogen_lox/README.md) | vacuum Isp | 10 | -3.4% | 3.6% | -5.2% | 5 of 10 (±2.1%) | upper end of the burning range |
|  | thrust in vacuum | 10 | -0.6% | 1.1% | -1.7% | 8 of 10 (±1.3%) | no |
|  | vacuum thrust coefficient | 10 | -0.6% | 1.1% | -1.7% | 3 of 10 (±0.8%) | no |
|  | characteristic velocity | 10 | -2.8% | 2.8% | -3.5% | 3 of 10 (±1.4%) | upper end of the burning range |
|  | flow | 10 | +2.9% | 2.9% | +3.7% | 6 of 10 (±2.0%) | upper end of the burning range |
|  | wall pressure, area ratio up to 500 | 47 | +7.3% | 8.9% | +21% | no band given | no |
|  | wall pressure, area ratio 635 to 975 | 21 | +5.1% | 5.7% | +9.8% | no band given | no |
|  | wall heat flux in the nozzle | 63 | +46% | 48% | +68% | 2 of 63 (±14.1%) | no |
|  | impact pressure at the exit, within 0.7 in of the wall | 33 | -1.7% | 9.1% | -21% | no band given | no |
|  | impact pressure at the exit, further out | 42 | +13.9% | 35% | +107% | no band given | no |
| [Apollo storables, 27 kN](validation/storable/README.md) | vacuum thrust coefficient | 15 | -1.9% | 1.9% | -2.7% | 4 of 15 (±1.5%) | no |
|  | vacuum Isp | 8 | +0.6% | 0.7% | +1.2% | 8 of 8 (±3.9%) | no |
|  | c* efficiency, very short chamber | 3 | +9.0% | 9.2% | +11.4% | 0 of 3 (±2.4%) | no |
|  | c* efficiency | 12 | +2.2% | 2.3% | +2.8% | 12 of 12 (±2.5%) | no |
| [Kerosene calorimeter chamber](validation/kerosene/README.md) | c* efficiency | 8 | +0.0% | 0.3% | +0.7% | 8 of 8 (±2.7%) | no |
|  | throat heat flux, 4.3 MPa | 7 | +32% | 35% | +62% | no band given | no |
|  | throat heat flux, 8.9 MPa | 1 | -8.0% | 8.0% | -8.0% | no band given | no |
| [Film-cooled thruster, 110 N](validation/film_thruster/README.md) | vacuum Isp, 60% film | 6 | +2.1% | 2.6% | +3.8% | 6 of 6 (±8.9%) | the film mixing law was adopted because it helped here |
|  | vacuum Isp, 75% film | 6 | -3.5% | 5.0% | -9.4% | 6 of 6 (±10.3%) | the film mixing law was adopted because it helped here |
| [RL10A-3-3A](validation/rl10a33a/README.md) | vacuum Isp | 1 | -1.0% | 1.0% | -1.0% | 1 of 1 (±1.7%) | no |
|  | thrust in vacuum | 1 | +2.4% | 2.4% | +2.4% | 0 of 1 (±0.6%) | no |
|  | flow | 1 | +3.2% | 3.2% | +3.2% | 0 of 1 (±1.2%) | no |
|  | heat into the walls | 1 | -21% | 21% | -21% | no band given | no |
| [Nuclear thermal, XE-Prime](validation/nuclear_thermal/README.md) | nozzle flow | 6 | -1.1% | 1.3% | -2.5% | 6 of 6 (±3.7%) | no |
| [27 flight and test engines](validation/engines/README.md) | vacuum Isp, rated | 22 | -0.4% | 2.5% | -5.4% | 22 of 22 (±6.3%) | no |
|  | vacuum thrust, rated | 11 | -2.9% | 6.5% | -16.6% | 10 of 11 (±10.8%) | no |
|  | flow, rated | 5 | -2.1% | 7.8% | -16.5% | 5 of 5 (±11.6%) | no |
|  | sea-level Isp, rated | 7 | +2.1% | 2.6% | +4.1% | 7 of 7 (±5.8%) | no |
|  | characteristic velocity, rated | 1 | +5.7% | 5.7% | +5.7% | 0 of 1 (±3.6%) | no |
|  | sea-level thrust, rated | 2 | -3.0% | 3.2% | -4.1% | 2 of 2 (±19.3%) | no |
|  | vacuum Isp, tested | 2 | +3.4% | 5.0% | +7.0% | 2 of 2 (±7.5%) | no |
|  | characteristic velocity, tested | 1 | +9.2% | 9.2% | +9.2% | 0 of 1 (±4.8%) | no |
|  | vacuum thrust, tested | 1 | +13.3% | 13.3% | +13.3% | 0 of 1 (±8.1%) | no |
| [Hot-firing linear aerospike](validation/plug_hot/README.md) | sea-level thrust | 46 | +3.1% | 4.3% | +15.7% | 34 of 46 (±2.8%) | the width of the band, not the central value |
|  | engine Isp, pressure ratio above 56 | 27 | +2.1% | 2.5% | +4.9% | 27 of 27 (±3.9%) | the width of the band, not the central value |
|  | engine Isp, pressure ratio below 56 | 5 | +7.1% | 7.1% | +7.9% | 0 of 5 (±4.1%) | the width of the band, not the central value |
|  | ramp pressure over chamber's | 14 | +3.3% | 28% | -48% | no band given | no |
|  | base pressure | 33 | +7.8% | 7.9% | +10.2% | no band given | no |
| [Aerospikes in cold flow](validation/plug/README.md) | thrust, high pressure ratio, cold air | 38 | +1.0% | 1.6% | +3.8% | 30 of 38 (±1.5%) | through the base pressure, for the cut plugs |
|  | base pressure, high pressure ratio, cold air | 17 | +9.2% | 31% | +43% | 15 of 17 (±25%) | yes: 2 of the 13 plugs that set the rule |
|  | base pressure, small cut plugs | 11 | +2.7% | 14.1% | +21% | 11 of 11 (±30%) | yes: 11 of the 13 plugs that set the rule |
|  | thrust, low pressure ratio | 11 | +4.0% | 12.9% | +33% | no band given | no |
|  | wall pressure over chamber's, first 40% of the plug | 64 | +0.006 | 0.055 | +0.196 | no band given | no |
|  | wall pressure over chamber's, rest of the plug | 48 | -0.001 | 0.056 | +0.146 | no band given | no |
|  | base pressure above outside, low pressure ratio | 5 | -0.070 | 0.149 | -0.300 | no band given | no |
| [Heat along a cooled nozzle, JPL](validation/heat_flux_jpl/README.md) | wall heat flux, 0.2 to 0.5 MPa | 148 | -7.2% | 20% | -44% | 129 of 148 (±46%) | the calming rule's four numbers; the 20% band on friction and heat |
|  | wall heat flux, 0.7 to 1.7 MPa | 193 | -2.2% | 16.9% | +37% | 106 of 193 (±13.7%) | the calming rule's four numbers; the 20% band on friction and heat |
| [Heat along two quiet nozzles, NASA Lewis](validation/calming/README.md) | heat transfer, 1.1 and 2.1 MPa | 66 | -6.8% | 29% | +89% | 30 of 66 (±14.8%) | the calming rule's four numbers |
|  | heat transfer, 0.2 to 0.8 MPa | 132 | +19.6% | 54% | +132% | 67 of 132 (±42%) | the calming rule's four numbers |
|  | heat transfer on a flat accelerated wall | 19 | +8.5% | 24% | +61% | no band given | no |
| [Hydrogen film in a rocket chamber](validation/film/README.md) | heat with the film over heat without | 21 | -0.056 | 0.144 | -0.295 | no band given | no |
|  | heat past the films (coefficient) | 32 | +3.8% | 14.5% | -36% | 29 of 32 (±25%) | that a burning spray is not calmed |
| [Hydrogen-cooled walls](validation/cooling/README.md) | copper: inside the wall | 12 | -76 K | 97 K | -196 K | 8 of 12 (±117 K) | no |
|  | copper: outside of the wall | 13 | -18.4 K | 26 K | -34 K | 5 of 13 (±18.0 K) | no |
|  | copper: pressure drop of the coolant | 13 | -24% | 37% | -65% | 9 of 13 (±33%) | no |
|  | tubes: hot side of the wall | 22 | +41 K | 142 K | +514 K | 20 of 22 (±188 K) | no |
|  | tubes: coolant pressure | 10 | +2.1% | 6.4% | -10.2% | 7 of 10 (±9.8%) | no |
|  | tubes: coolant temperature rise | 5 | +7.2 K | 9.3 K | +18.0 K | 3 of 5 (±6.9 K) | no |
| [Injector and burning](validation/injector/README.md) | c* efficiency of stubs that burn less than 90% | 38 | +4.4 pt | 10.3 pt | +23 pt | 18 of 38 (±7.2 pt) | yes: its seven numbers |
|  | c* efficiency, fitted firings | 20 | -1.2 pt | 2.6 pt | -6.0 pt | 8 of 20 (±2.0 pt) | yes: its seven numbers |
|  | c* efficiency, firings left out of the fit | 14 | -0.5 pt | 2.5 pt | -6.9 pt | 9 of 14 (±2.7 pt) | its form, not its numbers |
| [Where the flow leaves the wall](validation/separation/README.md) | place of separation, cold air | 3 | -1.7% | 1.7% | -2.0% | no band given | faults in the solver were found here; no constant set |
|  | area ratio of separation, hot cones | 2 | +10.9% | 10.9% | +11.2% | no band given | faults in the solver were found here; no constant set |

## No answer

Test points where the flow did not settle in the last run. They are missing from the counts above.

- **Film-cooled thruster, 110 N:** film thruster 255 4 60: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.5% (run 1 of 16); film thruster 255 4 75: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.5% (run 1 of 16); film thruster 255 6 60: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.8% (run 1 of 16); film thruster 255 6 75: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.8% (run 1 of 16); film thruster 255 8 60: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.5% (run 1 of 16); film thruster 255 8 75: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.5% (run 1 of 16); film thruster 370 6 60: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.6% (run 1 of 16); film thruster 370 6 75: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.6% (run 1 of 16); film thruster 370 7 60: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.6% (run 1 of 16); film thruster 370 7 75: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.6% (run 1 of 16)
- **Bell and cone of equal length, 110 N:** bell: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.7% (run 1 of 16); bell: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.8% (run 1 of 16); cone: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.6% (run 1 of 16); cone: the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by 0.8% (run 1 of 16)

## Sources

- **Hydrogen and oxygen gas, area ratio 1025:** NASA TP-2720 and TP-2726 (1987): 13 firings, 25 mm throat, 2.4 MPa, nozzles of area ratio 1025 and 428 in vacuum. NASA TM-100917 (1988): the same up to 6.9 MPa.
- **Hydrogen and liquid oxygen, area ratio 1025:** NASA/TP-1999-208522: 10 firings, 25 mm throat, 12 to 17 MPa, area ratios 1025 and 440 in vacuum.
- **Apollo storables, 27 kN:** NASA TN D-3566 (1966): N2O4 with Aerozine-50, 0.69 MPa, three large nozzles in vacuum and six chamber lengths.
- **Kerosene calorimeter chamber:** NASA TP-2862 (1988): liquid oxygen and RP-1, 4.3 and 8.9 MPa, water-cooled chamber that measures its own heat load.
- **Film-cooled thruster, 110 N:** NASA TM-106281 (1993): hydrogen and oxygen gas, 60 or 75% of the hydrogen as a cooling film, area ratio 33 cone.
- **RL10A-3-3A:** NASA TM-107318 (1997), Table 6.1.1: a cycle model held to engine tests within 4%, not a measurement.
- **Nuclear thermal, XE-Prime:** Aerojet NTO-R-0171 (1969): hydrogen from a reactor, six steady holds; flow partly from the same chamber pressure.
- **27 flight and test engines:** Makers' data sheets and training manuals, each named in docs/validation/engines; 22 of the 24 vacuum Isp values are ratings or design figures, 2 are measured.
- **Hot-firing linear aerospike:** Rocketdyne R-9049 (1974): two test beds with liquid oxygen and hydrogen at sea level, 46 firings, 230 to 920 kN.
- **Aerospikes in cold flow:** NASA TN D-4462 (1968), cold air at pressure ratios 20 to 880; NTRS 19690012101 (1969), decomposed peroxide at 2 to 4; NTRS 19730003555 (1972), base pressure of 11 small cut plugs.
- **Three contoured nozzles and a 15 degree cone, cold air:** NASA TN D-293 (1960): one rig, 121 mm throat, 1.05 MPa, each nozzle cut to area ratios 10, 15, 20 and 25.
- **Cones of 15, 25 and 29 degrees, warm air:** NASA TN D-467 (1960): one rig, 165 mm throat, 1 MPa, 920 K, area ratios near 10 and 25.
- **Cone, Apollo and Titan nozzles, storables:** NASA TN D-3566 (1966): one engine with N2O4 and Aerozine-50, 27 kN; area ratio 60 (cone, Apollo) and 40 (Titan).
- **Bell and cone of equal length, 110 N:** NASA TM-107285 (1996): hydrogen and oxygen gas, area ratio 33, throat Reynolds number 20,000 to 40,000, strong film cooling.
- **Heat along a cooled nozzle, JPL:** JPL TR 32-415 (1965): air at 830 to 1,115 K and 0.2 to 1.7 MPa through a water-cooled cone, 20 runs.
- **Heat along two quiet nozzles, NASA Lewis:** NASA TN D-6594 (1972): air at 539 K, six pressures, 30 and 60 degree entries; and NASA CR-110653 (1970), an accelerated flat wall.
- **Hydrogen film in a rocket chamber:** NASA TN D-6638 (1972): hydrogen and liquid oxygen, 1.1 to 5.8 MPa, 2 to 7.5% of the hydrogen along the wall.
- **Hydrogen-cooled walls:** NASA TM-105679 (1992): copper cylinders at 54 MW/m2, whose heat flux is a measured input; and NASA TN D-7207 (1973): a chamber of 150 steel tubes, our own gas side.
- **Injector and burning:** 96 firings from six NASA reports (1959 to 1979), 2.5 to 60 cm chambers, 0.7 to 13 MPa; data/calibration/injector_firings.csv.
- **Where the flow leaves the wall:** Hunter, AIAA 98-3107 (1998), flat cold-air nozzle; JPL PR 4-103, nitric acid and aniline cones. Ours is the live solver's stored result, not solved again here.

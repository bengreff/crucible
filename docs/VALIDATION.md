# How good this program is

Every measured case solved again with today's code. **This page is written by a program:** `cargo run --release --example validate` (two minutes on 8 cores;
`full` also recomputes the error bands). Last run of all cases 22 December 2026, 17:32 on 16 cells across, 279 s; bands from 22 December 2026, 17:32; separation solved again 22 December 2026, 17:37 on 16 cells.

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
| [Three contoured nozzles and a 15 degree cone, cold air](validation/shapes_cold_air/README.md) | vacuum thrust coefficient | 16 | +0.2% | 0.3% | +0.6% | 4 of 16 (±0.1%) | no |
|  | contoured nozzle over cone | 12 | +0.3 pt | 0.3 pt | +0.7 pt | 11 of 12 (±0.6 pt) | the width of the band on a difference, not the difference |
|  | one contoured nozzle over another | 12 | -0.2 pt | 0.3 pt | -0.6 pt | 12 of 12 (±0.6 pt) | the width of the band on a difference, not the difference |
| [Cones of 15, 25 and 29 degrees, warm air](validation/shapes_cones/README.md) | steeper cone over shallower | 6 | +0.3 pt | 0.5 pt | +0.8 pt | 4 of 6 (±0.6 pt) | the width of the band on a difference, not the difference |
| [Cone, Apollo and Titan nozzles, storables](validation/shapes_storable/README.md) | Apollo contour over cone, same area ratio | 5 | +0.4 pt | 0.5 pt | +1.0 pt | 4 of 5 (±0.9 pt) | the width of the band on a difference, not the difference |
|  | Titan contour at 40 over cone at 60 | 5 | +0.2 pt | 0.3 pt | +0.5 pt | 5 of 5 (±0.9 pt) | the width of the band on a difference, not the difference |
| [Bell and cone of equal length, 110 N](validation/shapes_small_thruster/README.md) | thrust coefficient, bell | 6 | -10.8% | 11.2% | -15.0% | no band given | the film mixing law, on the same thruster with the cone |
|  | thrust coefficient, cone | 6 | -4.7% | 4.7% | -5.7% | no band given | the film mixing law, on the same thruster with the cone |
|  | bell over cone | 6 | -6.0 pt | 6.5 pt | -9.2 pt | 0 of 6 (±1.1 pt) | the film mixing law, on the same thruster with the cone |

## One engine at a time

| Case | Quantity | Points | Mean miss | RMS | Worst | In band | Learned from it |
|---|---|---|---|---|---|---|---|
| [Hydrogen and oxygen gas, area ratio 1025](validation/hydrogen_gas/README.md) | vacuum Isp | 13 | -2.6% | 3.2% | -5.5% | 13 of 13 (±4.2%) | no |
|  | thrust in vacuum | 13 | -5.0% | 5.1% | -6.3% | 3 of 13 (±2.6%) | no |
|  | vacuum thrust coefficient | 13 | -2.7% | 2.8% | -3.6% | 10 of 13 (±2.2%) | no |
|  | characteristic velocity | 13 | +0.1% | 1.7% | -3.1% | 7 of 13 (±2.2%) | no |
|  | flow | 13 | -2.5% | 2.7% | -4.0% | 2 of 13 (±2.6%) | no |
|  | wall pressure, area ratio up to 500 | 88 | +1.7% | 6.6% | -26% | no band given | no |
|  | wall pressure, area ratio 635 to 975 | 33 | +0.6% | 7.4% | -22% | no band given | no |
| [Hydrogen and liquid oxygen, area ratio 1025](validation/hydrogen_lox/README.md) | vacuum Isp | 10 | -3.4% | 3.5% | -5.1% | 5 of 10 (±2.1%) | upper end of the burning range |
|  | thrust in vacuum | 10 | +0.4% | 1.0% | +1.8% | 7 of 10 (±1.4%) | no |
|  | vacuum thrust coefficient | 10 | -0.6% | 1.1% | -1.7% | 4 of 10 (±0.9%) | no |
|  | characteristic velocity | 10 | -2.8% | 2.8% | -3.5% | 3 of 10 (±1.5%) | upper end of the burning range |
|  | flow | 10 | +3.9% | 4.0% | +4.7% | 0 of 10 (±2.1%) | upper end of the burning range |
|  | wall pressure, area ratio up to 500 | 47 | +8.4% | 9.9% | +22% | no band given | no |
|  | wall pressure, area ratio 635 to 975 | 21 | +6.2% | 6.7% | +10.9% | no band given | no |
|  | wall heat flux in the nozzle | 63 | +46% | 49% | +82% | no band given | no |
| [Apollo storables, 27 kN](validation/storable/README.md) | vacuum thrust coefficient | 15 | -1.9% | 1.9% | -2.7% | 8 of 15 (±1.7%) | no |
|  | vacuum Isp | 8 | +0.6% | 0.7% | +1.2% | 8 of 8 (±4.1%) | no |
|  | c* efficiency, very short chamber | 3 | +9.0% | 9.2% | +11.4% | 0 of 3 (±2.4%) | no |
|  | c* efficiency | 12 | +2.2% | 2.3% | +2.8% | 12 of 12 (±2.5%) | no |
| [Kerosene calorimeter chamber](validation/kerosene/README.md) | c* efficiency | 8 | +0.0% | 0.3% | +0.7% | 8 of 8 (±2.7%) | no |
|  | throat heat flux, 4.3 MPa | 7 | +32% | 35% | +62% | no band given | no |
|  | throat heat flux, 8.9 MPa | 1 | -8.0% | 8.0% | -8.0% | no band given | no |
| [Film-cooled thruster, 110 N](validation/film_thruster/README.md) | vacuum Isp, 60% film | 11 | +0.2% | 1.7% | +2.9% | 11 of 11 (±8.5%) | the film mixing law was adopted because it helped here |
|  | vacuum Isp, 75% film | 11 | -5.2% | 6.1% | -10.2% | 11 of 11 (±10.1%) | the film mixing law was adopted because it helped here |
| [RL10A-3-3A](validation/rl10a33a/README.md) | vacuum Isp | 1 | -1.0% | 1.0% | -1.0% | 1 of 1 (±1.8%) | no |
|  | thrust in vacuum | 1 | +2.4% | 2.4% | +2.4% | 0 of 1 (±0.6%) | no |
|  | flow | 1 | +3.2% | 3.2% | +3.2% | 0 of 1 (±1.3%) | no |
|  | heat into the walls | 1 | -21% | 21% | -21% | no band given | no |
| [Nuclear thermal, XE-Prime](validation/nuclear_thermal/README.md) | nozzle flow | 6 | -1.1% | 1.2% | -2.5% | 6 of 6 (±3.7%) | no |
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
|  | thrust, low pressure ratio | 11 | +3.9% | 12.9% | +33% | no band given | no |
|  | wall pressure over chamber's, first 40% of the plug | 64 | +0.006 | 0.055 | +0.196 | no band given | no |
|  | wall pressure over chamber's, rest of the plug | 48 | -0.001 | 0.056 | +0.146 | no band given | no |
|  | base pressure above outside, low pressure ratio | 5 | -0.070 | 0.149 | -0.300 | no band given | no |
| [Heat along a cooled nozzle, JPL](validation/heat_flux_jpl/README.md) | wall heat flux | 20 | -0.5% | 12.6% | +24% | 11 of 20 (±11.3%) | the 20% band on friction and heat |
| [Heat along two quiet nozzles, NASA Lewis](validation/calming/README.md) | heat transfer, 1.1 and 2.1 MPa | 66 | -0.6% | 32% | +122% | 23 of 66 (±11.0%) | an optional fading model, which marks the low end of the band; not the central value |
|  | heat transfer, 0.2 to 0.8 MPa | 132 | +84% | 131% | +287% | 33 of 132 (±30%) | an optional fading model, which marks the low end of the band; not the central value |
|  | heat transfer on a flat accelerated wall | 19 | +8.5% | 24% | +61% | no band given | an optional fading model, which marks the low end of the band; not the central value |
| [Hydrogen film in a rocket chamber](validation/film/README.md) | heat with the film over heat without | 21 | -0.056 | 0.144 | -0.295 | no band given | no |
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

## Sources

- **Hydrogen and oxygen gas, area ratio 1025:** NASA TP-2720 (1987): 13 firings, 25 mm throat, 2.4 MPa, nozzles of area ratio 1025 and 428 in vacuum.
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
- **Heat along a cooled nozzle, JPL:** JPL TR 32-415 test 298 (1965): air at 1,115 K and 0.87 MPa, water-cooled cone, 20 stations.
- **Heat along two quiet nozzles, NASA Lewis:** NASA TN D-6594 (1972): air at 539 K, six pressures, 30 and 60 degree entries; and NASA CR-110653 (1970), an accelerated flat wall.
- **Hydrogen film in a rocket chamber:** NASA TN D-6638 (1972): hydrogen and liquid oxygen, 1.1 to 5.8 MPa, 2 to 7.5% of the hydrogen along the wall.
- **Hydrogen-cooled walls:** NASA TM-105679 (1992): copper cylinders at 54 MW/m2, whose heat flux is a measured input; and NASA TN D-7207 (1973): a chamber of 150 steel tubes, our own gas side.
- **Injector and burning:** 96 firings from six NASA reports (1959 to 1979), 2.5 to 60 cm chambers, 0.7 to 13 MPa; data/calibration/injector_firings.csv.
- **Where the flow leaves the wall:** Hunter, AIAA 98-3107 (1998), flat cold-air nozzle; JPL PR 4-103, nitric acid and aniline cones. Ours is the live solver's stored result, not solved again here.

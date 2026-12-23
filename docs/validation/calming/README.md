# When a throat calms the wall layer

**Sources**
- Boldman, Ehlers, NASA TN D-6594 (1972), https://ntrs.nasa.gov/citations/19720008558: air at 539 K through two water-cooled nozzles, 30 and 60 degree entries, 38 mm throats, six pressures from 0.2 to 2.1 MPa.
- Kearney, Moffat, Kays, NASA CR-110653 (Stanford, 1970), https://ntrs.nasa.gov/citations/19700023543: a flat wall along which air is sped up and then left alone.

`data.md`: conditions, definitions, errors, other reports looked at. `contour_*`, `stations_*`, `wall_temperature_*`, `plate_kearney_*`: inputs. `heat_*.csv`, `plate_stanton.csv`: measurements. `result.csv`: ours.

**What the misses mean**
- **Below 0.8 MPa both nozzles go quiet, and so now does ours, not quite enough.** Heat was 84% too high on average and 131% RMS; now 20% and 54%. The 60 degree entry stays 10 to 60% too high, the 30 degree one is within 20%.
- At 1.1 and 2.1 MPa 7% low, 29% RMS (was 1% low, 32%). The rule takes away a little too much at 2.1 MPa.
- The flat wall is not calmed by the rule: its acceleration stays below where the rule begins. Miss as before, 24% RMS.

**The rule** (`boundary.rs`, `CALMING`): where the acceleration K = nu/u2 du/dx passes 4.7 millionths, turbulence begins to fade; past 8.6 millionths none would be left. It fades over 6 layer thicknesses and comes back over about 590, so a layer
calmed ahead of the throat stays calm far past it. The four numbers were fitted to these two nozzles and JPL's 20 runs (`../heat_flux_jpl`), 32 runs in all and no engine. Typical error of a run: a factor of 1.64 without the rule, 1.39 with it.
Redo it with `cargo run --release --example wall_models fit`.

**What it does to runs it never saw** (wall heat, mean miss)

| Runs | never calmed | with the rule |
|---|---|---|
| gas-fed hydrogen engine, 2.4 MPa (`../hydrogen_gas`) | +89% | +1% |
| the same engine, 4.5 to 5.2 MPa | +63% | +34% |
| the same engine, 6.9 MPa | +50% | +46% |
| hydrogen and liquid oxygen chamber, 1 to 3 MPa (`../film`) | +9% | **-40%** |
| the same chamber, 3.6 to 6 MPa | +1% | **-22%** |

**So the rule is used for bells and cones fed with gas, and not for engines that burn a liquid spray.** That chamber stayed turbulent down to 1 MPa under an acceleration that calms heated air. The likely reason is that burning drops keep stirring the layer
(guess). It rests on one chamber: 14 firings. For sprays the band reaches down to the calmed answer; for gas it runs from no calming to calming 1.5 times as strong.

**What this choice was made on, and what still tests it**
- The four numbers: heated air only.
- Leaving sprays out: the chamber in `../film`. It no longer tests the rule.
- Taking acceleration as the measure, not the version in wall units: the gas-fed engine at 2.4 MPa was in view. Its heat and thrust are half a test.
- Unseen when the rule was set: the pressure sweep of that engine. The rule gets the low end right and fails at the high end.

**Where it is weak**
- Aerospikes are left turbulent. A calmed layer cannot climb the pressure rises that the outside air makes on a spike, the solution broke down there, and no measurement was found.
- Near its threshold the answer depends on the grid: the nuclear engine in `../nuclear_thermal` is calmed a little on 16 cells and not at all on 32, so the value carried to an endless grid moves by 3.5% in heat for no physical reason.
- Below a throat Reynolds number of 300,000 it is used outside its data. Ten of 22 film-cooled 110 N firings (`../film_thruster`) are now refused: the two ways of adding up their thrust differ by 0.5 to 0.8%.

**Other models tried on 22 December 2026, none kept**

| Model | Why not |
|---|---|
| a rule in wall units (pressure gradient over wall friction), fitted to the same 32 runs | fits air as well and leaves the chamber alone, but does nothing for the gas-fed engine (+88%) |
| one energy budget for the whole layer (McDonald and Fish; NASA CR-2370, 1974), its published numbers unchanged | right on flat plates, then calms the chamber by up to 58% and still leaves these nozzles 51% high |
| turbulence carried along (Jones and Launder) | these nozzles 56% RMS, but JPL's at high pressure 29% low |
| lagging wall damping (STAN5) | no better here than no calming |
| the rule, but ended at once where a laminar layer would lift off the wall (Thwaites, 1949) | cures the aerospikes, but a brief slowdown past the gas-fed engine's throat then ends the calming that its test shows |

The code of the energy budget is in git at `fabea41`; the last two are still choices in `boundary.rs`.

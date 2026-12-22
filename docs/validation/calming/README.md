# When a throat calms the wall layer

**Sources**
- Boldman, Ehlers, NASA TN D-6594 (1972), https://ntrs.nasa.gov/citations/19720008558: air at 539 K through two water-cooled nozzles, 30 and 60 degree entries, 38 mm throats, six pressures from 0.2 to 2.1 MPa.
- Kearney, Moffat, Kays, NASA CR-110653 (Stanford, 1970), https://ntrs.nasa.gov/citations/19700023543: a flat wall along which air is sped up and then left alone.

`data.md`: conditions, definitions, errors, other reports looked at. `contour_*`, `stations_*`, `wall_temperature_*`, `plate_kearney_*`: inputs. `heat_*.csv`, `plate_stanton.csv`: measurements. `result.csv`: ours.

**What the misses mean**
- **At 1.1 and 2.1 MPa the heat is right on average, with 32% RMS. Below 0.8 MPa it is about twice too high.** Both nozzles go quiet below throat Reynolds numbers of 1.3 million (30 degrees) to 2 million (60 degrees). The program's wall
  layer takes its turbulence from the local flow and cannot remember that the throat calmed it.
- **Small engines and cold gas are where this matters.** For them the program's band reaches down to a calmed layer.

**Three other models were tried on 22 December 2026; none became the default** (RMS error)

| Model | These two nozzles | Flat accelerated wall | JPL nozzle (`../heat_flux_jpl`) |
|---|---|---|---|
| in use: turbulence from the local flow | 108% | 24% | 12% |
| turbulence carried along (Jones and Launder) | 50% | 7% | 34% |
| lagging wall damping (STAN5) | 114% | 11% | not recorded |
| fading share, four numbers fitted to these two nozzles (`examples/fade_fit.rs`) | 45% | 21% | 41% |

Whatever fixes these nozzles spoils JPL's. JPL's air came out of a burner, these nozzles' out of a quiet pipe, so how rough the incoming gas is probably decides. A rocket chamber is more like JPL's, so the turbulent model stays the central
answer, and the fitted fading model (`boundary.rs`) marks the other end of the band. **That is what was learned from this case.**

# Calming of the wall layer: rule for changing the friction model, written before the new model exists and before any outcome is read

**Now:** the Cebeci-Smith model sets the turbulence from the local flow alone. It cannot remember that a throat has calmed the layer, nor how long recovery takes.

**Candidate:** turbulence carried along by the flow with two transport equations (kinetic energy and its dissipation), in the low-Reynolds-number form Jones and Launder made for calmed layers (1972), with
Launder and Sharma's constants (1974). Every constant as published; none will be adjusted to any case here.

**Tests, both models run on all of them**
1. Smooth plates already in `tests/boundary_layer.rs` (open): candidate within 7% of the measured friction law at constant density, and within 12% of Van Driest's at high speed.
2. JPL nozzle heat flux (open, `../heat_flux_jpl/`): candidate RMS error at most 15.4%, which is today's 12.4% plus the 3 points allowed before.
3. Blind: NASA TN D-6594, two nozzles, six pressures each (`INPUTS.md`, A1a and A1b). Score: RMS error of the heat transfer coefficient over all stations and runs.
4. Blind: Stanford accelerated wall (A2). Score: RMS error of the Stanton number over plates 5 to 23.

**The candidate becomes the default if** it passes 1 and 2, and on 3 and 4 its RMS error is lower than today's model by at least a tenth of today's value on one and not higher on the other.
Otherwise it stays available as a choice and widens the band. Hot-fire engines (cases 1 and 2) are not part of the rule; they are reported afterwards.

Both models' predictions are committed before `SEALED_outcomes.md` is opened.

**Amendment, before any outcome was read.** The candidate as first written passed the constant-density plate (worst 3.7%) and failed the high-speed one (9% low at Mach 2, 21% low at Mach 5). That is a
published defect of these two equations when density varies across the layer. The published cure is added: turbulent diffusion acts on density times energy, and on density to the power 3/2 times
dissipation (Catris and Aupoix, Aerospace Science and Technology 4, 2000). It follows from the log law and has no constant to choose. The rule above is unchanged.

**First result on the open tests (22 December, outcomes still unread).** Carried turbulence passes the plates (3.7% and 5.4%) but fails the JPL nozzle: RMS 33.8%, mean 31% low, and finer steps change nothing. It
cannot become the default. Its blind predictions are still made and scored.

**Second candidate, added before any outcome was read:** the STAN5 mixing-length model (Crawford and Kays, NASA CR-2742, 1976, p. 12 to 24): the damping near the wall answers to a pressure gradient that lags
the local one over 4000 wall units (1200 when the local one is the larger), the outer length is 0.085 of the thickness with its low-Reynolds-number form, and the turbulent Prandtl number varies. Constants
as printed. Same tests, same limits. If both candidates qualified, the one with the lower blind error would win. Note: STAN5's constants came from Stanford's own accelerated-wall
experiments, so test 4 is blind to me but not independent of the model; test 3 is both.

## Result, blind (22 December, predictions committed in e8f4fdf)
| Model | Two nozzles, 198 heat readings, RMS | Accelerated wall, RMS |
|---|---|---|
| today's (local) | 108% | 23.8% |
| carried (Jones and Launder) | 50% | 7.3% |
| lagged (STAN5) | 114% | 11.1% |

Both nozzles go quiet at throat Reynolds numbers below about 1.3 million (30 degrees) to 2 million (60 degrees), and today's model does not see it: 2 to 3 times too much heat there. Where the
layer stays turbulent it is within 20 to 35%. The carried model sees the calming but reads 30% low in turbulent runs. Neither candidate qualifies; today's model stays the default for now.

## Third candidate, calibrated: rule written before it is built
**Form:** today's model times a share of surviving turbulence S that is carried along the wall. S moves toward a target set by the acceleration parameter K = (viscosity / density / speed squared) x (change of
speed per length): 1 below K1, 0 above K2, straight line between. It gets there over a length of so many layer thicknesses, one number for fading and one for recovery. Four numbers in all.

**Calibration:** those four, on the two nozzles above only (now open).
**Judged on data that had no part in it:** JPL nozzle heat flux (RMS at most 15.4%), and the accelerated wall (RMS below today's model's). If it passes both it becomes the default, and the hot-fire cases 1 and 2
are rerun and reported whatever they show. The limits of K in the literature (fading starts near 2 to 3.5 millionths) are a check on the fitted numbers, not an input.

## Result of the third candidate
Fitted: K1 = 2.2 millionths, K2 = 4.0 millionths, fades over 9 layer thicknesses, comes back over 150. The two values of K are where the literature puts them. On its own two nozzles the error falls from 108% to 45%.

| Judged on | Limit | Result |
|---|---|---|
| JPL nozzle | 15.4% | **41%** (38% low): failed |
| Accelerated wall | below 23.8% | 21.0%: passed |

**So it does not become the default, and neither did the others.** What was learned: the JPL layer stayed turbulent at accelerations that calmed both Lewis nozzles. JPL's air came out of a burner, Lewis's out of a
quiet pipe, and its layer was thicker. How rough the incoming gas is probably decides which happens, and for a rocket chamber nobody measures that. A chamber with injectors and flames is more like JPL's,
so the turbulent model stays the central answer, and the fitted model, which is what happens when the incoming gas is quiet, now marks the other end of the error band.

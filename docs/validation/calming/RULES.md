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

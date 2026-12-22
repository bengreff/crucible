# Session handoff

**State, 22 December 2026, about 02:00.** Chemical engines work end to end on one general flow solver, aerospikes included, and the same solver now runs magnetized plasma. Plan: `docs/SCOPE.md`.
Older states of this file are in git (last long one: 80c3aef).

**Not pushed:** everything after 3801165. The remote is public; Ben's yes on 21 December covered the commits up to there. Ask again.

## What Ben wants now (21 December, 23:20)
- Chemical until 31 December, "really good", plus "the foundation for everything else". Then antimatter. No solid or hybrid motors. No plume, pumps or engine cycle.
- "It should be far more generalized in terms of physics": one solver for any walls and any medium, every assumption named, switchable and measured. His review's point is that every tool carries its own family's assumptions.
- Exact values and design comparisons both matter; large and small engines equally. February experiments vary nozzle shape first, then propellant and mixture.
- "You should be able to control what runs to do and all that" (built). Compute is entirely his choice, by time or by hand. The tool must be functional, not a show.
- Methodology paper due **19 February 2027**.

## What exists
- `crates/crucible`: the physics (f64, processor). `crates/live`: resolved bell flow with turbulence and separation (graphics chip). `crates/cli`, `crates/app`.
- **`flow.rs` + `mesh.rs` + `region.rs`:** the general solver. Any mesh of four-sided cells; the medium is a trait (`Medium`): `HotGas` in `flow.rs`, `Plasma` in `plasma.rs`. Implicit march to the steady state.
- **`engine.rs`:** gas engine around it: wall layers, chemistry, cooling, ledger. `spike.rs` builds aerospikes; `Plug::Walls` takes drawn walls. Thrust is the sum of wall forces.
- **`magnetic.rs`:** a magnetic nozzle with free plasma around coils (`examples/magnetic_nozzle.rs`).
- **`assume.rs`:** six named, switchable assumptions; `crucible audit` puts the textbook ones back one at a time. **`runs.rs`, `compare.rs`:** the list of runs (sweeps, maps, audits, comparisons), restartable, also on backhouse.
- Input format: `spec.rs`, examples in `engines/`. `assess.rs` gives the band. Gas tables are shared between runs (`table.rs`, `Shelf`).
- **Speed (Mac, one core, once a propellant's tables exist):** bell 0.25 s at 16 cells, 4.1 s at 64; aerospike 1.4 s at 16, 5.5 s at 32. A full band for a bell at 32 cells: 3.4 s on 8 cores.
- App: `cargo build --profile app -p crucible-app` (not `--release`, which links for minutes). Off-screen shots: `--shot FILE --early [--spike SHARE] [--slice]`.

## How good it is
| Check | Result |
|---|---|
| NASA CEA, 153 points; Cantera kinetics, 9 cases | worst 0.0025%; within 0.1% |
| New solver against the old one, 27 engines / 52 hot-fire cases | +0.06 to +0.31% Isp; ordinary nozzles within 0.3%, area ratio 1000 up to +0.9% thrust |
| 27 engines, blind | 24 of 24 ratings in band, RMS 2.8%. **Do not quote as accuracy:** 22 are ratings, bands are about 6% |
| Hot-fire cases 1 to 4, 7 (`hotfire/SCORES.md`) | small hydrogen engines with huge nozzles 2 to 4% low; storables 1%; wall heat of case 2 up to 1.7 times too high, unexplained |
| **Aerospike, hot, 46 firings, blind** (`plug_hot/RESULT.md`) | **thrust +3.3% mean, RMS 4.4% (limit 4): failed narrowly;** 2% high above pressure ratio 56, 6.5% high below; base pressure 8%; ramp pressure 28% (limit 20): failed |
| Aerospikes, cold, blind (`plug/RESULT.md`) | case B thrust RMS 1.34% (passed); case A thrust failed, source doubtful; base pressure failed, then replaced by the average of 13 plugs |
| Film-cooled chamber, blind (`film/RESULT.md`) | heat ratio RMS 0.143 (passed, but guessing the average does as well) |
| Calmed wall layers, blind (`calming/RULES.md`) | 2 to 3 times too much heat in small or low-pressure throats; four models tried, none qualifies; they widen the band |
| JPL nozzle heat | RMS 12.7% |
| Plasma: shock tubes, held column, magnetic nozzle | area rule within 0.5% (Mach 4.050 against 4.031); thrust against push on the coils 0.7 to 1.6% of thrust apart at 48 cells |

**What limits a single engine's number:** how completely it burns (2 to 3% of Isp). **What limits a comparison:** only what differs between the two, so differences are known far better, except bell against aerospike:
there the band is -12 to +11 s at sea level because of the test misses above.

## Next
1. **Aerospikes far below design pressure** run 6 to 7% high because the pressure waves on the spike are too strong. Suspects: no mixing at the jet's edge (estimated to explain only part), and the hand-traced ramp (another fair
   curve moves the taps by 16%). First find a hot aerospike with a printed contour; the DTIC reports likely to have one refuse automatic access (AD0384856, AD0380190, AD0383260), so Ben would have to fetch them.
2. **Cooling for spikes.** Their walls are held at one temperature; `cooling.rs` finds the throat as the smallest radius, which fails on a spike.
3. **Burning classes.** Recalibrated values and the acceptance rule are committed (`burning_classes/RULES.md`), not accepted: the second engine set was never made (the helper collecting it was stopped by a safety filter; do not
   look for a way around that without Ben). Its downloads contain outcomes and were deleted.
4. Case 2's wall heat. Hot-cone separation 11% late. Kerosene soot.
5. Small known errors: chemistry follows the equilibrium flow's pressures, not the nozzle's areas (about 0.04% of Isp too much loss). Friction in very thick layers: two ways of adding up differ by 6% of the friction loss.
6. **From 31 December, antimatter:** annihilation events from measured channels, real coils, added hydrogen as `Plasma`, relativistic ledger, coil and shield heating, a tab in the window. `coils.rs` and `particles.rs` are tested.

## Limits of the plasma solver
One perfectly conducting fluid: no resistance, no separate electrons, no conduction, so how plasma finally lets go of the field is not decided by it. Settles for plasma pressure above about 0.3% of the field's. The space around the
plasma is filled at 1% of its density. Needs 20 sweeps per step and Powell's terms; without them it blows up.

## Rules that matter
- Blind tests: rules, then predictions, committed before the sealed file is opened. Helpers never report outcomes. `docs/validation/rl10a33a/` must not change.
- A model change needs a written acceptance rule first. Nothing is tuned to the engine being predicted.
- On 22 December a run of mine grew to 52 GB and nearly took the Mac down (a collapsing jet asked for endless grid cells; now refused). Run long jobs under a memory watcher.

## Earlier decisions of Ben (21 December) still in force
1. Steady, reduced models by default: "an incredibly reliable performance measure and a simulation of what is actually going on inside the 3d (from our 2d representation) chamber and nozzle".
2. Rust core; the C++ engine in `checker/` only checks.
3. Magnetic-nozzle thrusters are computed; Hall and ion thrusters are quoted.
4. Centerpiece: efficiency against energy per kilogram of propellant, every family on the same axes. Aim: "genuinely novel results about next generation propulsion technologies that can inform future research".
5. A pellet's burn is an input; in a magnetically confined plasma "the fusion is definitely simulated" (mirrors and field-reversed configurations only).
6. Everything else left out is "approximated with fast models calibrated on real data".
7. A one-page plain explanation of each model in February.

## Facts worth not rediscovering
- **Antimatter with hydrogen:** LaPointe (NASA CR-185131, 1989) heats hydrogen in a magnetic mirror; under 2% of the energy reaches the plasma at 1e16 per cm3; a perfect magnetic nozzle is assumed. That assumption is the opening.
- **Antimatter mismatch** (0.769 against 0.855): the paper's 0.81c pions are slower than measured ones (0.88c) and its way of counting is probably favorable (`beamed_core/README.md`).
- **Geant4 antiproton models** miss carbon yields by about 7% in opposite directions (arXiv:2407.06721). For hydrogen use measured yields.
- **Confined fusion** (derived, beta 0.6): self-heating needs 40 ms (10 T) to 160 ms (5 T) for D-T, 0.8 to 3.1 s for D-3He. Best linear machines (arXiv:2505.03834): C-2W 5 ms, GDT 0.6 ms, TMX-U 1 ms.
- **Not blind:** published values for the ANU magnetic-nozzle thruster were seen.
- The old engine: 15 of 24 tests pass after the move, the same 8 fail as before (`checker/docs/evidence/`). Four tags starting `old/` keep side branches.

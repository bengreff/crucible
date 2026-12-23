# Session handoff

**State, 22 December 2026, night.** The plan Ben approved for tonight is done. One format for every engine family. Chemical and nuclear thermal engines, a plasma in a magnetic nozzle, and beamed-core antimatter all go through the same files, bands, sweeps, audits,
comparisons, rankings, searches and four-stage ledger, on the command line and in the window. Plan: `docs/SCOPE.md`. Older states of this file are in git.

**Pushing:** always allowed (Ben, 22 December), public remote included. Results are compared with measurements openly; there are no sealed or predict-first rules.

## What Ben wants now
- 22 December: finish and polish chemical, make the tool fully versatile for any regime, start the other regimes and advanced tools, an efficient window, professional-grade software. He approved tonight's plan as written.
- Chemical "really good" by 31 December. No solid or hybrid motors. No plume, pumps or engine cycle.
- "It should be far more generalized in terms of physics": one solver for any walls and any medium, every assumption named, switchable and measured.
- Exact values and design comparisons both matter; large and small engines equally. February experiments vary nozzle shape first, then propellant and mixture.
- Compute is entirely his choice, by time or by hand. The tool must be functional, not a show.
- Methodology paper due **19 February 2027**.

## How it is put together
- `crates/crucible`: the physics. `crates/live`: resolved bell flow with turbulence and separation (graphics chip). `crates/cli`: `crucible` alone prints what it can do. `crates/app`: the window.
- **`case.rs` is the center.** A `Case` is an engine of one family. Each family (`gas.rs`, `magnetic.rs`, `beam.rs`) supplies: inputs with limits, assumptions with a textbook choice, causes of error, and `solve`, which gives an `Answer`
  (numbers by name, ledger, curves, a picture, where the model holds, notes). Everything else is written once: `assess.rs` (bands), `compare.rs`, `runs.rs`, `search.rs`. **To add a family, add one file and one line in `Case`.**
- `flow.rs` + `mesh.rs` + `region.rs`: the general steady solver. The medium is a trait: `HotGas`, `Plasma` (`plasma.rs`).
- `ledger.rs`: release, convert, expand, detach (`docs/LEDGER.md`). Efficiency is given twice: of all power released, and of what a nozzle could steer.
- A cause carries a key that says when two engines share it; shared causes move together in a comparison.
- Walls can be cones, bells, drawn, plugs, or measured points (`{"points": {"wall": [[z, r], ...], "error": 0.004}}`).
- `Answer::trouble()` says why an answer must not be used (`docs/LEDGER.md`, "Answers that are refused"). Searches found two old faults on their first day; let them
  loose on wide ranges after every change to a model (bells, drawn walls, spikes, plasmas), and look for answers that are too good.
- **The same answer to the last bit** on any number of cores and whatever was solved before (tests `cores_do_not_matter`, `earlier_engines_do_not_matter`). Keep it so: parallel sweeps go in tiles along diagonals (`flow.rs`), and shared
  tables start from a fixed state (`table::start`), never from the engine that asks.
- **Wall layer:** the throat's acceleration calms it in bells and cones fed only with gas (`boundary::CALMING`, `Engine::calms`), by a rule fitted to 32 runs of heated air. Sprays and aerospikes stay turbulent; that rests on one chamber.
  The band reaches the other answer either way. `docs/validation/calming/README.md` has the evidence.
- A run keeps the inputs every try was solved with and the widest cause of each band (`Part.at`, `Part.widest`), so an older version's search is shown as it was solved.
- **Largest time step:** 200 wave crossings for a gas (`Flow::cfl`), up to 1,000 for a plasma in a strong field (`magnetic.rs`). At 1,000 a nuclear engine at 48 cells circled its answer, 0.02 to 0.11% off or without settling.
- A search goes by what a try surely reaches: its number less the calculation's own errors (class "grid"), never less what is unknown about the engine.
- A search starts from a dozen plain bells (`wall_search`), or it stops on a lower hilltop. `Kind::Frontier` searches again at every value of one input.
- `crucible search ENGINE.json` looks for the best wall, or with `--over` the best values of any inputs of any family. `crucible rank` marks engines that cannot be told from the best.

## Working on it
- Tests: `tools/test.sh` here, or `tools/far.sh tools/test.sh 8` on backhouse (about a minute; everything but the graphics chip's). `tools/far.sh COMMAND` runs anything there on the present files.
- Window: `cargo build --profile app -p crucible-app` (not `--release`, which links for minutes). Always give a scratch `--runs FOLDER` when taking pictures: the default is Ben's own list. If
  `the_first_answer_is_current` fails, the first screen's saved answer needs remaking; the test says how.
- After a change of file format: `tools/backhouse_install.sh`, so that the window's far runs use the same build.
- `cargo run --release --example validate` rewrites `docs/VALIDATION.md`; `--example regress -- FOLDER` solves saved runs again and compares.
- The Mac has gone down once from a run that grew to 52 GB. Long jobs go to backhouse.

## How good it is
**All measured cases, with every miss: `docs/VALIDATION.md`.** In short:
- **Between two nozzle shapes:** order right in all 32 pairs a test could tell apart; half of the differences within 0.25% of thrust, nine in ten within 0.64%. So a comparison of two shapes never claims better than 0.6%. Not shown below about 1 kN.
- **One engine:** Isp within 1 to 3.5%, limited by how completely it burns. At area ratio 1025: gas-fed hydrogen thrust 1.2% low; hydrogen and liquid oxygen flow 2.9% high (6 of 10 in band).
- **Wall heat is the weak spot:** 46% high in the skirt of the hydrogen and liquid oxygen engine (its wall layer is right, so perhaps cool hydrogen along the wall), 20% high in quiet nozzles below 0.8 MPa, 21% low in the RL10 (its tubes).
- **Refused:** 10 of 22 film-cooled 110 N firings on gas, and 4 of 6 bells and cones of that kind. They are far smaller than the calming rule's data, and the thrust added up two ways differs by 0.5 to 0.8%.
- **Aerospikes:** thrust +3% hot, +1% cold; 7% high far below design pressure.
- **Gas against NASA CEA:** 0.0025% at worst over 153 points, 0.0005% for 15 further propellant pairs.
- **Magnetic nozzle: checked, not tested.** The thrust added up two ways agrees within 0.5% of thrust at 32 cells. No test exists in the range where one perfectly conducting fluid is right: laboratory thrusters are too thin (ion inertial length
  1 to 30 plasma radii), fusion and antimatter exhausts are dense enough (below 0.02).
- **Beamed core: checked, not tested.** Efficiency 22% of all energy released, 61% of the charged pions' motion, for the published nozzle. Published studies often do not say which they mean.
- **Search:** from a straight cone it finds Rao's bell by itself: 442.1 s against 442.0 s for the usual parabola of the same length, a tie within the error of such comparisons.
- **First number after a change in the window:** 0.01 to 0.42 s for every family (8 cells, Mac at load 10).

## Next
1. Chemical, what is left (README of each folder in `docs/validation/`): a film of cool propellant along the wall as an input, which could explain the 46% (`--example rim`); soot; tubes as wall area; small gas thrusters that are now
   refused; the plug cut to nothing, which does not settle at 20 to 32 cells (a ripple at the jet's corner, guess). The 29 degree cone's miss is probably the test's.
2. **The map** (built: "All engines" in the window; `Kind::Frontier` searches for the best shape at every step of one input). What it still lacks is the engines: fusion, hydrogen-heated
   antimatter, quoted Hall and ion thrusters, and a choice by Ben of what each family holds fixed.
3. Early January: a second plasma medium with free ions and tied electrons, which opens the comparison with laboratory magnetic nozzles.
4. Hydrogen-heated antimatter, then mirrors and field-reversed fusion, then pulsed fusion (`docs/SCOPE.md` section 9).
5. Aerospikes: a hot test with a printed contour (AD0384856, AD0380190, AD0383260 refuse automatic access; Ben would have to fetch them). Cooling for spikes: `cooling.rs` finds the throat as the smallest radius, which fails there.
6. Burning classes: a second set of engines was never collected; do not look for a way around the helper's safety filter without Ben.
7. Small known errors: chemistry follows the equilibrium flow's pressures, not the nozzle's areas (about 0.04% of Isp). Friction in very thick layers: two ways of adding up differ by 6% of the friction loss.

## Open questions for Ben (nothing waits on them)
- Confined fusion as mirrors only, leaving out field-reversed machines? Leave out engine mass estimates? Both would change the approved scope.
- A license for the public repository: there is none.

## Decisions of Ben still in force
1. Steady, reduced models by default: "an incredibly reliable performance measure and a simulation of what is actually going on inside the 3d (from our 2d representation) chamber and nozzle".
2. Rust core; the C++ engine in `checker/` only checks.
3. Magnetic-nozzle thrusters are computed; Hall and ion thrusters are quoted.
4. Centerpiece: efficiency against energy per kilogram of propellant, every family on the same axes. Aim: "genuinely novel results about next generation propulsion technologies that can inform future research".
5. A pellet's burn is an input; in a magnetically confined plasma "the fusion is definitely simulated" (mirrors and field-reversed configurations only).
6. Everything else left out is "approximated with fast models calibrated on real data".
7. A one-page plain explanation of each model in February.

## Facts worth not rediscovering
- **Antimatter with hydrogen:** LaPointe (NASA CR-185131, 1989) heats hydrogen in a magnetic mirror; under 2% of the energy reaches the plasma at 1e16 per cm3; a perfect magnetic nozzle is assumed. That assumption is the opening.
- **Antimatter mismatch** (0.769 against 0.855): the paper's 0.81c pions are slower than measured ones (0.88c) and its way of counting is probably favorable (`docs/validation/beamed_core/README.md`).
- **Geant4 antiproton models** miss carbon yields by about 7% in opposite directions (arXiv:2407.06721). For hydrogen use measured yields.
- **Confined fusion** (derived, beta 0.6): self-heating needs 40 ms (10 T) to 160 ms (5 T) for D-T, 0.8 to 3.1 s for D-3He. Best linear machines (arXiv:2505.03834): C-2W 5 ms, GDT 0.6 ms, TMX-U 1 ms.
- **Plasma solver:** needs 20 sweeps per step and Powell's terms, or it blows up. The space around the plasma is filled at 1% of its density. A field line far enough out always loops back around the coil, so the grid's edge must leave it.
- The old engine: 15 of 24 tests pass after the move, the same 8 fail as before (`checker/docs/evidence/`). Four tags starting `old/` keep side branches.

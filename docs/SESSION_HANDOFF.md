# Session handoff

**State, 21 December 2026, evening.** Ben approved the plan (`docs/SCOPE.md`) and said to start, adding nuclear thermal. **Stage 1 (gas engines) is being built** in the new Rust core.
Commits since 30 November are local, not pushed: the remote is public, so pushing is Ben's call.

## Newest direction (Ben, 21 December, about 18:30): chemical engines only, to professional grade
"Make it truly responsive to the characteristics of the engine." Two views, plain 2D and the slice. "How much compute you spend should be ENTIRELY customizable, you choose resources and the solver decides what
settings to use ... Or you can choose." Build: injector and burning, cooling and walls, flow separation with altitude up to "a defined boundary" at the exit; no plume, no pumps or engine cycle. Machines: Mac and
backhouse. Later the same evening: the website shot was "just illustrative of the quality bar. The actual tool should still be functional." So no ignition show: the window displays the settled engine.

**Built that evening**
- `crates/live`: the resolved flow on the graphics chip (friction, turbulence, mixing, separation). `settle.rs` runs it to rest, coarse grids first; nothing counts as settled unless mass balances.
- `crates/crucible/src/injector.rs`, `cooling.rs`, `coolant.rs`: in the specification as `injector` and `wall.cooling`, coupled into both solvers. What is untested is labeled in the notes.
- `crates/app`: settled picture, values under the cursor, sweeps, compute by time or by hand, injector and cooling controls. `--shot FILE` draws off screen (options at the top of `main.rs`).

| Check | Result |
|---|---|
| Resolved flow against steady solver, four propellants, area ratio 20 | Isp within 0.2 to 0.5%, wall heat 1 to 14% lower |
| Separation, two published tests | **blind predictions failed**; after solver fixes (not blind) about 2% early cold, 11% late hot (`docs/validation/separation/`) |
| Injector, 96 firings | 2.5 points RMS at 90% burned or more, 8 to 12 below (`docs/validation/injector/`) |
| Cooling, two hydrogen-cooled chambers, blind | mixed, wall temperature RMS 97 and 142 K (`docs/validation/cooling/`) |

**Hot-fire tests, cases 1 to 4 and 7 scored** (`docs/validation/hotfire/SCORES.md`): Isp of small hydrogen engines with huge nozzles 3 to 4% low, mostly outside the band; storables within 1%; wall pressure 7% RMS (blind); wall heat 1.4 to
1.7 times too high in case 2. **Do not quote the 24-of-24 engine test as the tool's accuracy:** those were mostly ratings.

**Runs on backhouse:** `tools/backhouse_install.sh` builds the committed core in `~/crucible-app`; the window's "numbers on: backhouse" asks `tools/backhouse_serve.sh` there, which runs each engine as a `bh-job`. Validation batches use `~/crucible-core`.

**Next**
1. Film mixing now follows NASA CR-135052 (`film_uptake` in `injector.rs`); case 7 went from 8.7 and 16.6% RMS to 1.7 and 6.1%, not blind and outside the source's mixture range. Find another film-cooled engine and predict it blind.
2. **The wall layer is the weakest part of the performance numbers.** It is turbulent everywhere. Calming it by throat Reynolds number (`Options.calmed`, limits from NASA TM-100917) was tried on 21 December and rejected by the rule set
   beforehand: case 1 better, JPL nozzle worse. It only widens the band. Next idea: a transport equation for the turbulence, so that calming and recovery along the wall are computed. Case 2's high heat flux is unexplained: its layer should be turbulent.
3. Recalibrate the burning classes with cases 1 to 3; judge on engines not used.
4. Hot-cone separation is 11% late. Kerosene soot and cooling films have no engine test yet.

## The Rust core so far
- `crates/crucible` (the physics), `crates/cli` (`cargo run --release -p crucible-cli -- run engines/hydrogen-oxygen.json`), `crates/app` (the window: `cargo run --profile app -p crucible-app`).
- `spec.rs` is the one input format; `assess.rs` runs an engine at two grids and at both ends of every range, and returns the band. Saved runs go to `runs/` (not in git).
- One engine takes about 1.3 s at 16 cells across on a free Mac; a full band is 6 runs plus 2 per uncertain input.

| Check | Result |
|---|---|
| Equilibrium and ideal rocket against NASA CEA, 153 points | worst 0.0025% |
| Grid error at 16 cells across | about 0.1% of Isp |
| Boundary layer: flat plate, wedge, compressible | 0.01 to 5.3%, `tests/boundary_layer.rs` |
| Finite-rate chemistry against Cantera, 9 cases | within 0.1% of speed |
| JPL nozzle heat flux | first blind run failed on a wrong input unit; corrected: mean -0.3%, RMS 12.4% (`docs/validation/heat_flux_jpl/`) |
| XE' nuclear engine nozzle flow, six holds, blind | 0.9 to 2.8% low, all in band; the reference is only half independent (`docs/validation/nuclear_thermal/`) |
| 27 engines, blind (vacuum Isp) | 24 of 24 published values in band, mean -0.3%, RMS 2.8%; bands about ±6%; 22 of the 24 are ratings, not measurements (`docs/validation/engine_db/predictions/b3_rust/RESULT.md`) |

**What limits the accuracy** (median half-range over the 27 engines, share of vacuum Isp): incomplete burning 2.7%, nozzle length 0.9%, turbine flow 0.9%, turbine exhaust 0.5%, engine size
0.5%; friction, chemistry and grid each under 0.3%. The solver is not the limit; the injector and unpublished inputs are.

**Corrections to remember:** the blind set is 27 engines, not 31 (four lack an input). The C++ engine's odd 0.34% on C1 came from its 4 October version; its current code gives
428.24 to 428.41 s against the Rust core's 428.49 s. The antimatter mismatch (0.769 against 0.855) has a likely cause: the
published 0.81c pions are slower than measured ones (0.88c), and the paper's way of counting is probably favorable (`docs/validation/beamed_core/README.md`).

## Next
1. **Stage 1 leftovers:** burning efficiency by class, recalibrated on the now-open 24 engines and judged on engines not in that set (needs a new blind input set).
2. **Stage 2:** coils (`coils.rs`) and the particle tracker (`particles.rs`) are built and tested. Still to do: annihilation events sampled from measured channels, real coils instead of the ideal field, added
   hydrogen, the relativistic ledger, coil and shield heating, and the antimatter tab in the window.

## What Ben has decided (21 December 2026)
1. Steady and reduced models by default. The tool needs "an incredibly reliable performance measure and a simulation of what is actually going on
   inside the 3d (from our 2d representation) chamber and nozzle". This replaces the October and November rulings against static solutions and
   multi-fidelity.
2. A new Rust core. The C++ engine stays only as a checker.
3. Magnetic-nozzle electric thrusters are computed. Hall and ion thrusters are quoted from published data.
4. Centerpiece: a map of efficiency against energy per kilogram of propellant, every family on the same axes ("yes, pretty much").
5. Aim: "genuinely novel results about next generation propulsion technologies that can inform future research", with "an analysis of how
   promising each engine type is as a direction of development" as one overall result. "It should be reliable as a simulator, not just a toy."
6. Fusion burn in a pellet is left out (the burst is an input). In a magnetically confined plasma "the fusion is definitely simulated".
7. Everything else once listed as left out (combustion instability, 3-D plasma instabilities, engine mass and so on) is "left out or rather
   approximated with fast models calibrated on real data".
8. Dates: experiments and methodology design start in February; methodology paper due **19 February 2027**; finished tool in 1 to 2 months.

## Facts worth not rediscovering
- **Cost of the steady approach, measured** (`prototypes/lean/README.md`): a C1 nozzle at 64x12 in 1.6 s and 128x24 in 6.3 s on the Mac, against 2,375 s and
  11,457 s for the C++ engine. Vacuum Isp 428.55 to 428.74 s across four grids.
- **Shape test, same prototype,** inviscid, area ratio 10, vacuum Isp on 32x6 / 64x12 / 128x24: 10 deg 432.35 / 433.03 / 433.13; 15 deg 428.74 / 428.63 /
  428.55; 20 deg 424.60 / 425.01 / 425.03; 25 deg 416.31 / 416.41 / 416.37 s. Numerical error only.
- **Antimatter with hydrogen:** LaPointe (NASA CR-185131, 1989) heats hydrogen with antiprotons in a magnetic mirror. Under 2% of the annihilation energy
  reaches the plasma at 1e16 per cm3. Rate equations, no geometry, "100% efficient magnetic nozzle" assumed. That last part is the opening.
- **Geant4 antiproton models** miss measured carbon yields by about 7% in opposite directions (arXiv:2407.06721). For hydrogen use measured yields.
- **Confined fusion, sizing estimate** (derived, 0-D, uniform plasma, charged products heat the plasma, beta 0.6): self-heating needs an energy
  confinement time of 40 ms (10 T) to 160 ms (5 T) for D-T and 0.8 to 3.1 s for D-3He. Best published values in linear machines, from Wurzel and Hsu 2025
  (arXiv:2505.03834, Table II): C-2W 5 ms, GDT 0.6 ms, TMX-U 1 ms. Tokamaks: 0.2 to 0.8 s.
- **Exposure to record:** search results showed this session published values for the ANU magnetic-nozzle thruster, and a November worker saw the ones in the
  parked Astra note. Comparisons against those are not blind.

## The old engine
It lives in `checker/`; its records are in `checker/docs/evidence/`, its last full state in
`archive/superseded-2026-12-21/SESSION_HANDOFF_to_2026-12-21.md`. Older notes name paths from before the move: `core/`, `tests/`, `tools/`,
`docs/evidence/` are now under `checker/`. Checks rerun after the move: see the end of this file.

Four tags starting `old/` keep side-branch commits that never reached `main` in the same form.

**Checked after the move (21 December 2026, this Mac, full rebuild in `checker/build/check`):** every target builds, once `tests/mhd_tests.cpp` got a Mac
fallback for a Bessel function Apple's library lacks. Of 24 ctests, 15 pass and 8 fail, the same 8 as in `INTEGRATION_2026-11-29.md` (ledger, evaluation,
energetic, amr, amr_subcycling, transport, chemistry_pair, spray). The failing lines were compared for five of them (ledger, evaluation, energetic,
chemistry_pair, amr); for amr_subcycling, transport and spray only the pass or fail verdict was. The last test, turbulence_pipe, takes hours and was not
completed: it hit a 15-minute limit. Its smallest case loads and runs; its bulk velocity is 0.025% from the 4 October record, on engine code that changed
in between.

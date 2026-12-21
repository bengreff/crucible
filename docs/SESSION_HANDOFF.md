# Session handoff

**State, 21 December 2026.** The repository was cleaned up for a new Rust core. Nothing of that core is written. Ben is reviewing the scope and
implementation plan; **do not start building until he says so.** Nothing is running on the Mac or backhouse. Commits since 30 November are
local, not pushed (the remote is public).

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
- **Open:** the C++ engine's 128x24 C1 value is 0.34% above that series, cause not found. Its beamed-core prediction missed the published 0.855 (0.769);
  source motion explains a third, 0.054 is unexplained.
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

**Plan under review:** `~/.claude/plans/12af92b7-edfd-4c4d-b630-08f527d644ed-drafts/plan-for-review.md` (outside the repository). When Ben approves it, it
becomes the scope document here.

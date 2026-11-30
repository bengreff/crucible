# runfail: the two run-level failures blocking window H (night of 29 November 2026)

Worker "runfail". All numbers measured on backhouse (gcc 13, one thread) unless labelled. Scripts and the small logs
are in `night_2026-11-29/runfail/`.

**Two disks.** Backhouse's Linux disk went read-only at 22:10 CST (not our doing; the lead's note).
- **Before 22:10, on the old disk** (`/home/greff/crucible_n29_runfail`, still readable): the reproduction and
  bisection (c0, d1, d2, d3), the gdb reads of the stalled i10s copy, and F4's two builds and runs.
- **After 22:10, on the RAM disk** (`/dev/shm/n29_runfail`, gone if WSL restarts): check 5 unfixed and fixed, the
  fixed tier 1 binary (`bin/t1_fx`, md5 1892d010), run R1 and the other checks on the fix. Their logs are copied
  into `runfail/`.

## Task 1: the explicit lead failure at 3.108 ms. FIXED (the transport fits held below their floor), tested

**Result (measured, 22:15 to 22:20 CST).**
- **Check 5** (`runfail/transport_floor_unfixed.log`, `transport_floor_fixed.log`): unfixed FAIL on all four parts
  ((a) 11,490, (b) 7,068 and (c) 13,280 of 16,000 points; (d) 1.0 against 1e-12); fixed PASS ((a) to (c) 0 points,
  (d) 2.2e-16). H2's viscosity at 5.8553 K is 8.36e-7 Pa s with the fix, where the polynomial gave 6.61e-14.
  - One test correction after the first run, recorded in the test's header with the first results: (a) asked a pure
    gas's own diffusion coefficient to be positive, and it is zero by its definition ((1 - Y_k) / sum). The rule
    and (b) to (d) are as registered.
- **R1** (`runfail/r1_progress.log`): e1s's settings on the fixed build from 0, cold limit on. **PASS**: exit 0 at
  5.000 ms in 223 s, 17,300 base steps, 0 redone, no error; the gas budget at most 5.80e-14 at the ten progress
  lines (limit 1e-11).
  - What R1 does and does not show: the fix changes the trajectory, so passing 3.108 ms alone would not prove the
    fault gone. Check 5 is the proof that the viscosity can no longer run to zero below 60 K; R1 shows the lead runs
    with the rule in place.
- **The other checks on the fix** (`runfail/ct.sh`, `ct_fixed.out`; one thread each, 22:20 to 22:25 CST): tier 1's
  selftest 0 failed; chemistry_skip 0 failures; turbulence 0 failures (44 s); core "All core verification checks
  passed" (32 s); transport 2 failures (210 s), both the long-standing ones with their old values (check 1's
  radial momentum order 1.218 and 4b's 1.444 against 1.8, the same digits as `face_inlet/ctest_2026-10-22_backhouse.txt`),
  and check 5 passing inside it. Those two cases are above 600 K, where the fix changes nothing.
- **e1, e1h and i10k are no longer references** for any binary with this fix: the lead's trajectory changes wherever
  the gas is under 60 K. Window L and window H need a new explicit reference (prepared below, not launched).

**The switch (measured).** `runs/c0`: e1s's settings on `t1_f` with `CRUCIBLE_CHEM_COLD=0`, from 0 to 3.3 ms: exit 0,
311 s, 0 cold updates. e1s (cold limit on) stopped at 3.108 ms.

**The cold limit only moves the trajectory; the fault is older.**
- c0 against e1 and e1h (the older binaries, no cold limit): the march columns are identical over 330 samples, the
  instrument's (p0, c*) to 2.0e-15.
- c0 against e1s: identical to 7e-13 up to 1.5 ms, then 4.0e-6 by 2.0 ms and 5.9e-4 by 2.5 ms (mdot). The start-up
  amplifies any difference: the Mac against backhouse on the same source already differ by 0.27% by 3.2 ms (SPEED_PLAN 7.4).
- `runs/d1` (a print-only diagnostic build of f381625, `runfail/adm2.py`, the cold limit on) is identical to e1s on all
  310 samples, and stops with the same error. So the failure reproduces on current `main`.
- 24 October's failure at 1.78 ms (`admdiag_2026-10-24/README.md`) was the same check in the same place (rho omega
  below zero at a stage, an interior cell of the cold expansion, column 102). Its cause was left open; this is it
  (inferred: the same region and signature, not rerun).

**Which cell, which quantity** (`runs/d1`, `d2`, `d3`: ADMDIAG, ADMCELL and ADMTERM lines).
- Level-0 cell 1617 (column 101, row 1 of 16; z 1.022 m, r 0.037 m): the cold core of the nozzle, 0.7 m past the
  throat, far from any wall. rho 1.574e-3 kg/m3, **T 5.855 K**, k 10,960 m2/s2.
- Every one of the 14 attempts fails the stage check rho omega > 0 in that cell. rho omega is steady at 52 to 53 up to
  3.10774 ms, then 44.1, 12.0 and 7.86 over three accepted steps (the last of 7e-11 s), and the stage values run from
  -21,687 at dt 2.86e-7 s to -2.87 at 7e-11 s: a sink of 4e10 to 6e11 kg/(m3 s2) on a value of 8.
- **The cause is the molecular viscosity.** In cell 1617 mu is 1.83e-13 Pa s at 5.8568 K, 9.25e-14 at 5.8557 K,
  6.18e-14 at 5.8552 K and 5.10e-14 at 5.8550 K. Its four neighbours, at 5.71 to 6.00 K, hold 1.6e-10 to 3.1e-10.
  These fit mu = 1.36e-8 (T - 5.853 K)^2 Pa s (derived from the nine values, to about 5%).
- Why: the fits are Cantera's form, mu_k = (T^(1/4) P(ln T))^2 with P of degree 4, made from 60 K
  (`thermo::transportFits(mechanism, 60)`). `Medium::transport` evaluates P wherever it is asked. A decade below its
  range H2's P crosses zero at 5.853 K (derived from the fit above), so mu has a double zero there. Hydrogen's real
  viscosity near 6 K is of order 3e-7 Pa s (guessed, from about 1.1e-6 at 20 K).
- How that reaches omega: the corrected diffusion of Hasan et al. (`core/transport.cpp`, the inner form) carries
  F1 rho S_n / mu^2. In cell 1617 that factor is 8.4e7 at 3.10774 ms and 1.8e12 at the end, against 0.86 to 1.8e5 in
  the neighbours. It multiplies a face sum of about -2e-5, giving a volume-integrated rate of -2.4e3 to -2.5e7
  (cell volume 5.29e-5 m3), where the conventional diffusion is -2 to -27.
- It runs away: as omega falls, F1 = tanh(arg^4) with arg = sqrt(k) / (0.09 omega d) rises from 1.2e-4 to 1, so the
  sink grows as the value shrinks.
- **Why halving the step cannot cure it.** The cell's temperature drifts toward the zero by about 1 mK per 0.3 us step,
  and the sink is a rate, not a step error: at the end rho omega of 8 against 5e11 per second is gone in 2e-11 s,
  under the smallest of the 14 halvings (3.5e-11 s). Smaller steps would follow omega to zero, not avoid it.
- Why e1 and e1h passed: their cells crossed 5.853 K without resting on it (inferred from d2: cell 1617 itself crossed
  it twice near 3.03 ms without harm, and then sat 3 to 10 mK above it for 0.07 ms before drifting in).

**The fix planned** (`core/medium.*`, one line in `adapters/reaction.cpp`): `TransportFits` records the lowest
temperature its fits were made over, and below it `Medium::transport` holds each fitted polynomial at its value
there. Only the explicit powers of T continue: mu and lambda as sqrt(T), D as T^1.5 / p, which is kinetic theory
with the collision integrals frozen at the floor. Fits without a recorded floor (hand-made ones) are evaluated as
before. At and above the floor nothing changes, bit for bit.
- This is a model below 60 K, not a validated property: for H2 at 6 K it gives about 9e-7 Pa s (derived, guessing
  2.9e-6 at 60 K), about three times the guessed real value, where the extrapolated polynomial gave 1e-10 to zero.
  **For Ben's review, not a decision needed:** real hydrogen at 6 K and 100 Pa is not a gas the ideal-gas medium
  describes at all; the rule only keeps the properties positive, smooth and of the right order.
- It changes the lead's trajectory wherever the gas is under 60 K (the nozzle's core), so e1, e1h and i10k are no
  longer references for a new binary: window L's explicit reference has to be rerun on the fix (about 26 minutes to
  20 ms at e1's pace, measured 5 November; prepared, not launched, below).
- `Spray::filmTransport` (`core/spray.cpp`, the spray worker's) evaluates the same fits by its own copy. Films are
  above 54 K, so it meets the floor only between 54 and 60 K; it should take the same rule. Not edited here.

**Checks, pre-registered** (written 29 November at about 22:05 CST and committed before the fix was built or either run).
- **Check 5** in `tests/transport_tests.cpp` (`crucible_transport_tests floor` runs it alone): tier 1's medium and
  fits, four gases, 4,001 temperatures from 60 K down to 2 K. (a) everything finite and positive; (b) nothing rises
  as T falls; (c) mu and lambda over their 60 K values within [(T/60)^1.5, 1]; (d) pure H2 and O2 against the rule's
  form at 11 temperatures on both sides of the floor, to 1e-12. Expected: (b), (c), (d) FAIL unfixed, all PASS fixed.
- **R1, the run:** e1s's settings on the fixed build from 0 (cold limit on, as e1s). Pass: no "could not advance"
  error; it passes 3.108166 ms; it reaches 5 ms with exit 0; the gas budget is under 1e-11 at every progress line.
  Reported: base steps redone. About 8 minutes on one thread (derived from d1's 280 s to 3 ms).
- The other ctests that use a medium (transport 1 to 4, turbulence, core, chemistry_skip) keep their verdicts; their
  values can change only where a case goes below its fits' floor.

### A regression from the fix, found by the tables worker and corrected (22:31 to 22:33 CST)

- **What broke.** With f2296f5, `crucible_reaction_tests` failed its six "mixture-averaged transport" checks: Medium
  against Cantera's own MixTransport to 1e-12, at 8.7% (viscosity), 11% (conductivity) and 9.8% (D_km), on h2o2 and
  gri30 (the tables worker's numbers). I had run transport, turbulence, core, chemistry_skip and tier 1's selftest
  on the fix, and not reaction_tests. My miss.
- **Why.** That check uses the default fits, `thermo::transportFits(mechanism)`, and includes states at 250 K.
  f2296f5 recorded the phase's lower limit as the floor for every set of fits. For h2o2.yaml and gri30.yaml that is
  300 K (AR and N2 start there; the other species at 200 K), so the hold acted from 300 K down, and Cantera does
  not hold: it evaluates its polynomial at 250 K.
- **Which is right** (the lead's question). The recorded floor is true: Cantera fits its polynomials on 50
  temperatures spaced evenly from the phase's lowest to its highest (read in Cantera 3.2's `GasTransport.cpp`,
  lines 497 to 509 and 633 to 642, on backhouse). So the 250 K states were always extrapolations, 50 K below the
  default fits' range.
- **The decision, mine, for Ben's review.** The hold is kept only where the caller named the fits' lowest
  temperature (`transportFits(mechanism, 60)`: tier 1, the spray's cases, mascotte). Fits over the mechanism's own
  range record no floor and are evaluated exactly as before, everywhere. Reasons:
  - The hold is a cure for a polynomial a decade outside its range (the zero at 5.853 K from fits starting at 60 K).
    Just under a floor it is the worse of the two: at 250 K it sits 9 to 11% from Cantera's polynomial, which is
    only 50 K outside its range there (the tables worker's numbers; which of the two is nearer kinetic theory at
    250 K was not computed).
  - Applying it to the default fits would move every case with gas between 200 and 300 K on those fits, with C1's
    300 K supply on the edge, and would need dated amendments to checks that hold Medium to Cantera. No case asked
    for that and nothing known is wrong there.
  - The cold cases all take fits from 60 K by the project's own convention since the 23 October spray NaN.
  - **Left open, stated:** a case on the default fits that goes far below 300 K is unprotected, as it was before
    tonight. A better rule for both (continue each polynomial below its floor as the power law it has there, which
    is smooth at the floor and cannot cross zero) was thought of and not built: it would change check 5 (d), which
    is registered on the hold.
  - **An observation for later, not acted on:** with 50 points spaced evenly in T from 60 to 6000 K (derived: 121 K
    apart), the fits from 60 K have one point below 181 K. Their quality between 60 and 181 K is not pinned by
    data there (not measured tonight).
- **The correction** (`adapters/reaction.cpp`, one line): `fits.floor = minTemperature > 0 ? phase minimum : 0`.
- **Checks added beside check 5** (written at about 22:31 CST, after the failure was reported and before the
  correction was built; the run's copy of the test carried "22:36" in that comment, a guess, corrected since with no
  change of code): **5e**, at and above the floor the transport equals, bit for bit, the same fits
  with the floor removed (the evaluation before the fix), on 7,515 states from 60 to 3500 K (five gases, three
  pressures); **5f**, tier 1's fits record 60 K and the default fits record none.
- **Measured** (backhouse, RAM disk, 22:33 CST; `runfail/rt_reaction_and_floor.out`; the tree is main at the
  period-mean pre-registration plus this correction): check 5 (a) to (f) all pass, 5e with 0 of 7,515 states
  differing; `crucible_reaction_tests` exits 0 with 0 failures, its transport lines at 1.0e-14, 9.3e-14 and 1.5e-14
  (h2o2) and 1.1e-14, 6.4e-14 and 3.3e-14 (gri30) against 1e-12.
- Tier 1 is unaffected by the correction: its fits still record 60 K (5f), so check 5 (a) to (d), R1 and the fixed
  binary's behaviour stand. R1 was not rerun.
- For the gpu worker's device copy: hold only when the fits carry a floor above 0; the default fits carry none.

## Task 2: the i10s stall. Handed to the spray worker (the lead, about 22:02); my findings agree with theirs

The lead: spray found the same loop (their `spray.md`, 1a98cdb: sub-steps of 9.1e-22 s) and owns `core/spray.cpp`. My
F4 and one-line fix are withdrawn from the two spray files and kept as patches for them:
`runfail/f4_spray_tests.patch` and `runfail/f4_spray_fix.patch`.

**Where it spins (measured).** A copy of i10s's 14 November checkpoint (md5 995c70e3, 21.18 ms) resumed in
`runs/i10s` on a copy of `t1_f` (md5 1ef89249, argv[0] set to the held run's path, the same environment) stalls at
once. The held directory was only read.
- gdb: 20,136 calls of `Spray::rates` and 0 of `Spray::moveParcel` in 8 s; the calls cycle with period 3 and every
  argument is identical to 17 digits from cycle to cycle.
  1. Stage 1, the drop: d 1.5093421620034806 um, T 96.281096999481491 K, cell 50; gas 172.35818 K, 735,936.28 Pa,
     Y_O2 0.87302. Result: mass 0, clamped (condensing), heat 6.351e-5 W, stiffness 8.349e-7 W/K, Re 11.07.
  2. Stage 2 at the first predictor: T 114.58364099927915 K, 7.8e-12 K under saturation (114.58364099928696 K).
     Result: not boiling, B_M 4.07e12, Sh 179, stiffness 1.0136e9 W/K.
  3. Stage 2 after the retake, at a predictor equal to the drop to 17 digits.
- The limit is 1.0e-6 x 8.349e-7 / 1.0136e9 = 8e-22 s (derived; spray measured 9.1e-22 s).

**Why the limit runs to zero** (the states measured, the reading from `Spray::moveParcel`). The drop is condensing,
so its sub-step is stage 1's thermal quarter and the predictor's enthalpy, h + 0.25 c_p (T_gas - T), depends on the
drop's temperature alone. A sub-step retaken at stage 2's limit warms the drop a little, so the next predictor is
nearer saturation and its limit smaller: geometric, until the enthalpy step is under half an ulp of h. F3's drop is
in hotter gas, where the predictor overshoots saturation and is clamped onto it (inferred from the code).

**F4 and a one-line fix, run before the hand-over** (`runfail/f4.sh`; A is 80e4b18's `spray.cpp`, md5 dfa546ed; B the
same with a retaken sub-step at max(stage 2's limit, half the step), md5 81ebc779). F4 was committed in 84a69e9
before B was built: the stalled cell's gas and drop, 41 start temperatures over 10 K, three steps (123 runs), each
advance to return in 30 s with at most 1,000 sub-steps and F3's bounds.
- A: **FAIL**: the first run (the stalled drop's own temperature, 2 us) does not return in 30 s.
- B: **PASS**: 123 runs return, the most sub-steps in a run 138, the worst energy budget 6.8e-16, no bad drop.
- F3 passes on both (budget 7.8e-16 on A, 7.0e-16 on B). Both fail the two checks known on this machine, S0(b) and
  KH-RT's mass at 1.044e-12.
- Not run: tier 1 on B. A new binary cannot read `t1_f`'s checkpoint, so that is i10s from 0 (over 20 minutes).

## On backhouse

Nothing of mine is running (22:26 CST). Stopped by PID: the stalled copy `runs/i10s` (wrapper 3826, binary 3833).
Finished on the old disk: c0, d1, d2, d3, the F4 builds and runs. Finished on the RAM disk: check 5 (twice each
way), R1 (`runs/r1`, `done` reads exit 0), the other checks (`log/ct.done`).
`CrucibleWSLKeepalive` was found `Ready` (not running) at about 21:41 with the distro just restarted; started with
`schtasks /run /tn CrucibleWSLKeepalive` (tools/resume/README.md's own step).

## Prepared, not launched
- **The explicit reference on the fix**, e1's settings from 0 to 20 ms (window L's reference, and the lead of window
  H's): about 15 to 26 minutes on one thread (derived: R1 took 223 s to 5 ms alone on the box; e1 took 1,582 s to
  20 ms under load on 5 November). To launch, with a tier 1 binary of this fix at `$R/bin/t1_fx`:
  `bash $R/fx.sh run e1fx 20e-3` (`runfail/fx.sh`; e1s's and e1's environment, one thread, a checkpoint every 5
  minutes, `done` file in `$R/runs/e1fx`). Pre-registered pass: exit 0 at 20 ms, the gas budget under 1e-11 at
  every progress line, the lead's gate passing at t_L if the run is taken past it.

## Next
1. From the lead: the periodMean port to tier 1's series and the AMR composite (PERIOD_MEAN.md, "Not fixed").
2. From the lead: the outlet's total energy flow booked as a rate and an integral in `Measurements`, and the exit
   column's rho k, for the shared ledger (docs/LEDGER.md, section 7, "Next (L4c)"), with a core test.
3. The moving-window settle judge the lead also listed is already built (tier1_run_definition.md, "Built on 24
   October"; R4 (d) to (g) in tier 1's selftest, 0 failed on the fixed build).

## Commits on main (fast-forwarded by the lead to cc91307, about 22:33 CST)

The text above and the tests' headers name the pre-registration commits by their SHAs on my branch before two
rebases. On `main` they are:
- 84a69e9 is 2dfb056 (the i10s diagnosis; F4's text survives as `runfail/f4_spray_tests.patch`, since the spray
  worker's own fix and check landed in `tests/spray_tests.cpp` first and that file is theirs);
- 2e49f4e is fe060dd (the explicit failure's mechanism, check 5 and R1 registered);
- f2296f5 is the fix (224f083 before the second rebase); 4ea3700 is R1 and the other checks; cc91307 the notes.

## The periodMean port (the lead's next item). Checks pre-registered; code NOT BUILT

Backhouse is off limits from 22:45 CST until the lead's all-clear (the Linux disk is being repaired; the RAM disk
is wiped). My last ssh was at 22:30:02 and found nothing of mine running. Everything below is written on the Mac
and is not compiled or run until then.

**What is ported** (PERIOD_MEAN.md, *Not fixed tonight*): tier 1's series and `tests/amr_c4.cpp` sum each level's
`measurements()`, which are the last step's rates. The last base step before a sample is shortened to land on it.
- `Amr::measurements()` (new): the composite's `Measurements`. The levels' booked boundary rates and their time
  integrals are summed (each boundary face is booked by the one level that owns its cell, `Flow::isOwned`), and the
  mass, energy and axial momentum are the composite's content. The fields that belong to one mesh are left at zero.
- Tier 1's series takes `periodMean(now, previous)` of two composites for the outlet flow, the gas's part of F_vac,
  and the wall and plate heat. The previous sample's composite is in the driver's checkpoint, so **tier 1's
  checkpoint format changes**: a checkpoint from an older binary does not load.
- The spray's part of F_vac (`ledger().injectionThrust + wallThrust`) is still the last step's. Its integrals live in
  `core/spray.*`, the spray worker's; not ported here.
- With the implicit step every step ends on a sample, so its series does not change (derived from the driver's loop).
  The explicit series changes: its mdot, F_vac, q_wall and q_face become period means.

**Written at about 22:36 CST, NOT BUILT, NOT RUN** (no compiler has seen it; backhouse closed at 22:45 and nothing
may be built on the Mac): `Amr::measurements()` in `core/amr.hpp` and `core/amr.cpp`; tier 1's `sample`, its
checkpoint fields and P2's line at the end of the run in `tests/rl10_tier1.cpp`. `tests/amr_c4.cpp` is not ported
(a study driver, not a ctest; its `sample` would take the same `periodMean` of `Amr::measurements()`). First thing
after the all-clear: build `crucible_amr_subcycling_tests` and `crucible_rl10_tier1`, run `pm`, the selftest and P2.

**A slip, caught at 22:41 by reading my own diff:** the commit that said it ported tier 1's series held only
`Amr::measurements`; the edit of `tests/rl10_tier1.cpp` had been refused by the shell wrapper and I did not see it.
It is in the commit after the energy flows' (the driver had meanwhile gained the implicit worker's passing step,
where samples are interpolated between step ends; `sample()` now gives the mean since its last call, which there
is the mean between sampled step ends, and P2's line says when the samples are interpolated).

**The first build after the all-clear:** `runfail/pa.sh <root>` builds the seven targets one after another at -j 4
and runs, one thread each: pm, core, tier 1's selftest, P2 (to 1 ms), transport, reaction, turbulence and
chemistry_skip, with a summary in `<root>/log/pa.out`.

**Checks, pre-registered** (written 29 November at about 22:35 CST, before `Amr::measurements` was written).
- **pm** in `tests/amr_subcycling_tests.cpp` (`crucible_amr_subcycling_tests pm` runs it alone): 1(a)'s chamber on
  the base plus two levels with both supplies opening from 0, 20 periods of 4.3 base steps. (a) the period means
  close the composite's axial momentum budget over every period within 1e-10 of the inlet's momentum per period;
  (b) the mass budget likewise; (c) the levels' summed last-step rates miss (a) by over 1,000 times as much; (d) the
  composite's own last-step rates equal those sums exactly.
- **P2, the run:** tier 1 development on the base alone, explicit, e1s's settings, to 1 ms (about 45 s on one
  thread, derived from R1). The end block prints the series' outlet flow summed over its sample periods against
  the composite's booked outlet mass, and the hot-gas wall heat likewise. Pass: both within 1e-10 relative, and
  the run's budgets under 1e-11 as before.
- Tier 1's selftest keeps 0 failed; a restart of P2's run from a checkpoint gives the same series (RESTART.md's
  tier 1 case, on the new format). Not judged tonight unless time allows; listed so it is not forgotten.

## The outlet's energy flow for the ledger (docs/LEDGER.md, L4c). Checks pre-registered; code NOT BUILT

Asked by the lead at about 22:35 CST. Written on the Mac while backhouse is closed.

**What is added.** `Measurements` gains the total energy the inlet brings and the outlet takes, as rates
(`inletEnergyFlow`, `outletEnergyFlow`, W) and as time integrals (`integrals.inletEnergy`, `integrals.outletEnergy`,
J), and `periodMean` covers them.
- They are the energy budget's own terms: at each end face the convective flux of total energy (E includes rho k)
  and, with transport, the face's conduction, species-enthalpy diffusion, viscous and turbulent work. A wall face's
  share stays in the wall heat. So, by construction, the budget's net energy rate is
  inlet - outlet + igniter + wall heat + body work + heating (derived from `Flow::rhs` and `Flow::transportFluxes`),
  with the turbulence correction's energy beside it as before.
- **The checkpoint format changes** for every driver: `Flow::BoundaryRates` is written whole and gains two fields.
- **The exit column's rho k needs no new code:** `Flow::turbulence()` is public and holds rho k and rho omega per
  cell, so the exit column's is `flow.turbulence()[flow.mesh().index(nz - 1, j) * 2]`.

**Written at about 22:40 CST, NOT BUILT, NOT RUN:** `Flow::BoundaryRates`, `Measurements` and its `Integrals` in
`core/flow.hpp`; the booking in `Flow::rhs`, `BoundaryRates::average` and `accumulate`, `Flow::measurements` and
`periodMean` in `core/flow.cpp`; the end faces' viscous share in `core/transport.cpp`; the composite's sums in
`Amr::measurements` (`core/amr.cpp`). After the all-clear: build `crucible_tests` and `crucible_transport_tests`, run
both, then the ctests that print budgets (the march must not change).

**Checks, pre-registered** (written 29 November at about 22:37 CST, before the code).
- **core_tests** (after the period-mean check): the supplied chamber with its igniter firing, 20 periods of 13 us
  from 0. Over each period (inlet - outlet energy flow + wall heat flow) times the period, plus the igniter's energy,
  is the change of the gas's energy within 1e-10 of the inlet's energy per period; the last step's rates miss by
  over 1,000 times as much; the period mean equals the integral's change over the period; a one-step period gives
  that step's rates. The lead's settled case (supply + igniter + wall heat = outlet) is this identity with no change
  of the gas's energy; the unsteady form is judged because it is exact at every time, not only once settled.
- **transport_tests 3b** (the closed chamber with conducting walls and an open exit, 200 steps): inlet - outlet +
  wall heat integrals against the gas's energy change within 1e-10 of the largest term. This is the case with
  conduction and viscous work through the outlet.
- The existing checks keep their verdicts and values: the march does not change (only what is booked beside it).

## The ledger's check L4c (the lead, about 22:45 CST). Registered in LEDGER.md; code NOT BUILT

I am the ledger's worker for the chemical engine from here. L4c is registered in `docs/LEDGER.md` (after L4b) before
its code: the exit's turbulent line (5/3 k), the elements' total energy flow against the booked outlet energy flow,
four bars at 1%, and the reported lines that say where L4b's 1.94% residual sits.
- Written, not built: `core/ledger.hpp` and `core/ledger.cpp` (additive: `Element::turbulentEnthalpy`,
  `Inputs::enthalpyZero`, `Ledger::turbulent`, `totalEnergyFlow`, `ofChamber` reading rho k), `tests/ledger_c1.cpp`
  (the L4c block; L4 and L4b keep their registered form by zeroing the turbulent enthalpy for their two ledgers).
- A ledger with no turbulent energy keeps its residual and its table bit for bit (the line is subtracted and printed
  only when it is not zero), so L1 to L3, L5 and L6 should keep their lines: `crucible_ledger_tests` is in `pa.sh`.
- **Prepared, not launched:** L4c's run. `CRUCIBLE_EQ_TABLE=<Table A> crucible_ledger_c1` (C1 64 x 12 to 8 ms, 12.5
  minutes on one thread, the ledger worker's measured time). It needs Table A's file, which was on the wiped RAM
  disk (`/dev/shm/n29_ledger`); its builder is `crucible_build_equilibrium_table`.

## Not started: tier 1's evaluation step (the lead's item 2)

The driver printing the shared ledger at the end of a run from the period mean over the judged window, with the
liquid parcels leaving the exit as elements and a `ledger::Band` on Isp, c* and eta whose settling part comes from
the scatter of the period means. Not designed or written tonight. What it will need, from what was read tonight:
- one function taking a `Measurements` period mean and the exit's cells, for a single `Flow` (as `ofChamber`) and for
  the composite (`Amr::measurements()` and each level's owned exit cells, `Flow::isOwned`);
- the spray's outflow as elements needs the parcels' mass, momentum and enthalpy leaving the exit over the window:
  `Spray::ledger()` has `outflowMass`, `outflowEnergy` and `outflowMomentum` as totals, so their change over the
  window gives one liquid element (the spray worker's file is not touched);
- the settling contribution: the batch means the settle judge already forms over the window (`settle()` in the
  driver) give the scatter; the other three sources' slots stay named and empty.

## The implicit worker's note on the port (via the lead, about 22:45 CST)

Its passing branch (steps over the sample spacing) interpolates point values between step ends, so a mean since the
last call would lag by half a step there. `sample()` therefore keeps the step end's own rates when the implicit step
may pass samples (`s.implicitDt > kSample`), bit for bit as before (pm (d)), and takes period means otherwise. The
implicit worker takes its own period means from the composite's integrals, which hold every rate `sample()` reports.

## For the worker taking tier 1's evaluation step (written 22:50 CST; you start on my branch at c89d187)

**The state of what you build on.** Eight commits above main db76479 are NOT BUILT (no compiler has seen them): the
period-mean port, the energy flows, L4c. After the all-clear I run `runfail/pa.sh` and fix what the compiler finds,
so expect small corrections under you in `core/amr.cpp`, `core/flow.*`, `core/ledger.*`, `tests/rl10_tier1.cpp`.
Rebase when the lead says they are merged.

**Names you can code against** (all in `namespace crucible`).
- `Measurements Amr::measurements() const`: the composite. Rates summed over the levels (`inletMassFlow`,
  `outletMassFlow`, `inletMomentumFlux`, `outletMomentumFlux`, `wallAxialForce`, `bodyAxialForce`, `wallHeatFlow`,
  `plateHeatFlow`, `inletEnergyFlow`, `outletEnergyFlow`), their `integrals`, and the composite's `mass`, `energy`,
  `axialMomentum`, `time`, `dt`, `steps`. Every other field is zero: `supplyMassFlow`, `igniterEnergy`,
  `injectorPressure`, `correctionEnergy` and the like are NOT filled. Take those from `amr.level(0).measurements()`
  or sum them yourself.
- `periodMean(now, previous)` works on two composites as on two single-level `Measurements`.
- A single level is the same code path with `flow.measurements()`, so one function taking
  (`const Measurements& mean`, the exit cells' owner) serves both.
- `ledger::ofChamber(const Flow&, const Measurements& mean, double storage, bool atFace)` is single-level: it walks
  `mesh.index(nz - 1, j)` of ONE Flow. For the composite you need each level's owned exit cells
  (`amr.active(l)`, `amr.covered(l, q)`; the driver's `owned(l, q)` lambda in `tests/rl10_tier1.cpp` does this for
  the face pressure) and each cell's own face area. `ofChamber` also takes the supplies from
  `flow.definition().supplies`, which describe the gas supplies only: tier 1's LOX enters as parcels, not through a
  `Supply`, so the available power must add the liquid's enthalpy flow (`Spray::ledger().injectedEnergy` and
  `injectedMass`, as changes over the window) or the ledger will miss the oxidizer's power in.
- Liquid leaving the exit: `Spray::ledger()` has `outflowMass`, `outflowEnergy`, `outflowMomentum` as running totals;
  their changes over the window make one liquid element (mass flow, axial velocity = momentum / mass). Its enthalpy
  split needs the liquid's enthalpy on the medium's zero (`LiquidOxygen` is loaded with
  `medium.enthalpy(298.15, o2)` as its reference in the driver).
- `ledger::Band`, `Contribution`, `Source::{Discretization, Settling, Model, Input, Closure}` are in
  `core/ledger.hpp` as the ledger worker left them.
- The judged window and its batches: `settle(series, dt, span)` and `runCheck` in the driver; `Settle` holds `mean`,
  `se`, `halves`, `tau`, `batch`. The settling contribution to a band is that SE (the rule in
  `tier1_run_definition.md`, *Settled*), not a new estimator.

**What `sample()` returns now.** Explicit runs and implicit runs that land on every sample: the mean since the last
call (10 us) for mdot, the gas's part of F_vac, q_wall, q_face. Implicit runs that may pass samples
(`s.implicitDt > kSample`): the step end's own rates, as before; the implicit worker replaces those with means
from interpolated integrals. The spray's part of F_vac (`ledger().injectionThrust + wallThrust`) is still the last
step's in every mode. p0, the face pressure and c*'s numerator are point values.

**Transport below 60 K** is a model (the polynomials held at the floor), only for fits made from a stated minimum.
e1, e1h and i10k are not references for any binary after f2296f5.

**Backhouse, things that cost me time tonight.**
- The shell wrapper on the Mac refuses many compound commands and some heredocs with "too complex", and prints that
  as the FIRST result of a batch: read every result. Two of my edits silently did not happen that way. Write
  scripts and Python edits to a file in the scratchpad and run the file.
- `ssh backhouse "wsl ... "` goes through cmd.exe: pipe a script (`bash -s < file`), never inline quotes or pipes.
- A job launched with `setsid nohup ... &` dies if the ssh session ends in the same second: `sleep 3` after it.
- Files sent with `git archive | tar -x` carry the commit's time, files sent with `tar` carry the Mac's file time:
  either can be older than the objects, and make then rebuilds nothing. `touch` what you send.
- The Mac's clock and my sense of elapsed time disagreed by a factor of several all night: run `date`.
- Table A: `/home/greff/crucible_wf/table_a.bin` (md5 75b15a1c, the lead's note). Table B: `/home/greff/crucible_p0/rl10_s.bin`.

## After the all-clear: the first build and run of everything written while backhouse was closed (22:58 to 23:06 CST)

On the RAM disk (`/dev/shm/n29_runfail/pa`, a `git archive` of the branch at 299bfc3 plus `pa.sh`), gcc 13, builds at
-j 4, runs one at a time on one thread in the foreground of the ssh session. All numbers measured.

- **Build:** all nine targets compile and link at the first attempt, 0 compiler warnings (34 s): amr_subcycling,
  core, ledger tests, transport, tier 1, reaction, turbulence, chemistry_skip, ledger_c1.
- **pm** (the composite's period means, two levels, 101 base steps, 0 redone):
  - (a) momentum: 1.079e-14 N s at worst, 2.27e-13 of the scale (bar 1e-10). **PASS.**
  - (c) the levels' summed last-step rates miss by 4.163e-07 N s, 3.86e7 times as much (bar 1,000). **PASS.**
  - (d) the composite's own rates equal the levels' sums exactly. **PASS.**
  - (b) mass: **FAILED as registered**, 1.119e-08 of the inlet's mass per period against 1e-10. The miss is 5.684e-16
    kg on a content of 5.207 kg, 1.09e-16 of it and under one ulp of the content (8.9e-16 kg, derived). The registered
    scale (the inlet's 5.08e-8 kg per period, early on the ramp) put the bar under the round-off of the reference.
    Corrected with a dated note in the test: (b) also allows 1e-14 of the composite's mass. Rerun: **PASS** at
    1.09e-16. Momentum has no such floor because the gas starts at rest.
- **core_tests:** "All core verification checks passed" (34 s). The new energy-flow check: the period means close
  the gas's energy change to 6.44e-14 J at worst on a scale of 1.959 J (3.3e-14 of it, derived; bar 1e-10); the last
  step's rates miss by 0.4388 J. The older period-mean momentum check keeps its digits (7.6e-17 N s, 5.5e-4 N s).
- **P2** (tier 1 development, base alone, explicit, to 1 ms, 100 samples, exit 0): the series' outlet flow summed
  over its periods is 1.5979056020669503e-06 kg against the booked 1.5979056020669503e-06 (relative difference 0);
  the hot-gas wall heat -35.666959176848856 J against -35.666959176848842 (4.0e-16). Bar 1e-10. **PASS.** Budgets at
  most 8.3e-15.
- **Tier 1's selftest:** 0 checks failed. **chemistry_skip:** 0 failures.
- **crucible_ledger_tests:** 2 failed, both L6a at 8.291e-07, the failure already on record in LEDGER.md ("L6a FAILS
  as registered", 8.3e-7). No other line fails, so the turbulent line left L1 to L3, L5 and L6 as they were.
- **transport_tests** (233 s): 2 failures, the two long-standing order checks with their old digits (1.218, 1.444).
  The new **3b: PASS**, inlet - outlet + wall heat against the gas's energy change to 2.17e-12 of the largest term
  (bar 1e-10): inlet 0 J (the plate is closed), outlet -1.202856e-03 J, wall heat -2.102366e-03 J, change
  -8.995101e-04 J. Check 5 (a) to (f) pass as before.
- **reaction_tests:** 0 failures. **turbulence:** 0 failures (43 s).
- So the march is unchanged by the booking (every budget and order check keeps its verdict and digits), the two
  format changes stand (tier 1's checkpoint; every driver's, through `BoundaryRates`), and nothing written while
  backhouse was closed needed a correction from the compiler. One test bar was wrong (pm (b), above).
- Not run: a restart of a tier 1 run on the new checkpoint format (RESTART.md's tier 1 case); L4c's run (next).

**Rebased onto main 267fd4f and rebuilt (23:08 to 23:10 CST).** The rebase conflicted in `core/ledger.*`: main had
split `evaluate()` into `sums()` and `fromSums()` (the pulse worker's). Resolved by keeping main's structure and
adding the turbulent line to it: `Sums::turbulent`, formed in `sums()` for elements that are not relativistic,
copied in `fromSums()`, subtracted from the residual and printed only when it is not zero; `totalEnergyFlow` beside
`evaluate`. `PulseAccumulator` does not accumulate it (its totals name each field), so a pulse's ledger has no
turbulent line: stated, not built.
- On the rebased tree: all nine targets build with 0 warnings; pm (a) to (d), core, tier 1's selftest, P2 and
  chemistry_skip give the same numbers as above to every digit printed; `crucible_ledger_tests` fails L6a alone at
  8.291e-07 as before.
- transport, reaction and turbulence were run on the tree before this rebase (main db76479) and not again; the
  rebase changed nothing in the files they exercise except `core/ledger.*`, which they do not use (derived from the
  conflict list, not rerun).

## L4c's run: all four bars PASS (23:10 to 23:19 CST, measured; `runfail/l4c_run.out`, LEDGER.md has the table)

C1 64 x 12 to 8 ms on one thread, 8 minutes, on the 267fd4f build. L4 and L4b reproduce their recorded numbers.
- Mass 0.025%, thrust 0.65%, the elements' total energy flow against the booked outlet 0.048% of the available power,
  residual with the turbulent line 0.073% (bars 1%).
- **The turbulent line is 99.83 kW, 1.868% of the available power:** L4b's unexplained 1.94% was the exit's turbulent
  kinetic energy (5/3 k, a mass-weighted k of 1.50e5 m2/s2, derived). I had registered that bar 4 would more likely
  fail again; that expectation was wrong.
- The ledger's power in equals the booked inlet energy flow to 1.5e-16, and the booked budget closes to 4.8e-16.
- The driver exits 1 because L4b's registered residual failure is kept on record in the same run ("1 failed").
- Open, for Ben or the next owner: whether SST should carry k of 1.5e5 m2/s2 (about 8% intensity, the ledger
  worker's estimate) out of C1's nozzle. The ledger closing does not say the turbulence model is right.

## State at hand-back (23:19 CST)

- **On backhouse:** nothing of mine is running. The RAM disk tree `/dev/shm/n29_runfail` (about 1 GB, guessed) can be
  deleted by anyone; every result is in this folder.
- **On my branch, built and passing, waiting for the lead's fast-forward:** the period-mean port, the energy flows,
  the ledger's turbulent line with L4c, and these notes.
- **Next, in order:** (1) tier 1's evaluation step (a new worker has it; the section above lists what it needs, and
  the first trap is that `ofChamber` takes its power in from the gas supplies only). (2) The explicit reference on
  the transport fix, e1's settings to 20 ms (15 to 26 minutes; `runfail/fx.sh run e1fx 20e-3` with a tier 1 binary at
  `$R/bin/t1_fx`), then window L and window H again, since e1, e1h and i10k are no longer references. (3) A tier 1
  restart on the new checkpoint format (RESTART.md's tier 1 case). (4) `tests/amr_c4.cpp` on `Amr::measurements`.
  (5) The turbulent line in `PulseAccumulator`. (6) Ben's review of the transport floor's rule and scope.

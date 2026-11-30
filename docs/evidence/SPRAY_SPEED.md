# The spray's speed (SPEED_PLAN.md section 5, item 2; 29 November 2026)

What the Lagrangian spray costs past t_L, where the time goes, and the changes that cut it. Every number is labelled
**measured** (a run, a probe, a timer), **derived** (arithmetic on measured numbers) or **guessed**. All runs are on
backhouse (gcc 13, WSL Ubuntu), shared tonight with other jobs (load 30 to 49 on 28 threads), so walls carry that noise.
Evidence files: `spray_speed_2026-11-29/`.

## 1. The probe (print-only)

- **What it is.** `spray_speed_2026-11-29/probe.patch` on t1_f's `core/spray.cpp` (md5 dfa546ed). With `SPRAYPROBE` set
  (outside the CRUCIBLE_* environment, so a checkpoint's signature holds) it prints one line per base step: sub-steps by the
  limit that set them and by stage 1's state, parcels by sub-steps in one move, sub-steps by start diameter and by z,
  rates() calls and their wall by caller and inside rates(), and the wall of each phase of `Spray::afterStep`, plus the
  driver's `exchangeDt` (outside the spray's own timer). It changes no value the spray computes. `probe_sum.py` sums the lines.
- **The case.** i10s's `ck.ckpt` (written 14 November by t1_f): **21.18 ms, 45,210 parcels** (measured at the restart; the
  checkpoint is not the 20.82 ms one the brief expected). Run under t1_f's argv[0] and i10s's environment (resume job
  `agree_i10s`: `runh.sh i10s 1 10e-6 3e-3 t1_f`), base mesh, implicit step, one thread (`run_case.sh`).
- **The base steps from 21.18 ms** (12 steps to 21.19126 ms, measured, `probe1_base_steps.txt`):
  - 45,357 parcels a step; **3.64 sub-steps a parcel**; 9.28 rates() calls a parcel (applyLoads 1, stage 1 3.64,
    stage 2 3.64, exchangeDt 1). One rates() call is 3.2 to 3.4 us.
  - **Which limit binds:** the old thermal limit (a quarter of m c_l / stiffness) **71.4%** of sub-steps; the base step's
    end 27.4%; the eddy's end 1.2%; the 5 November retake 0.01%; drag, mass and the cell crossing never.
  - **By drop size:** drops under 3 um are 22% of parcels and take **75%** of the sub-steps (under 0.3 um: 223 a parcel;
    0.3 to 1 um: 32; 1 to 3 um: 5.0; above 10 um: 1.06). 70% of parcels take one sub-step.
  - **By state:** 99.99% of sub-steps are drops evaporating below saturation; condensing drops 240 sub-steps; none boiling.
  - **Where the wall goes:** the spray is **88%** of the base step's 1.78 s (one thread), counting exchangeDt. The run's own
    "spray's share" line leaves exchangeDt out. Of the spray: the parcel loop 77%, exchangeDt 12%, applyLoads 10%; snapshot,
    locate, gather, merge, exchange and release together 0.9%. rates() is 90% of the spray.
  - **Inside rates():** the film integrals 34%, the B_T solves 31%, Medium::transport 14%, the two Medium::properties 5%,
    the rest 16%.
- **Reading (derived).** The cost is the stiff heating of small drops near their wet bulb: their thermal time scales as d^2,
  so a 0.3 um drop's limit is hundreds of times shorter than the base step. The floor with every parcel at one sub-step is
  4 rates() calls a parcel (2.3 times fewer than now); below that, the cost of one rates() call (film integrals and solves).

## 2. The Zeno stall in the 5 November retake

**Found by the probe** (measured, `stall_parcel.txt`). The step after 21.19126 ms never ends. One parcel (index 34345) takes
more than 1,000,000 sub-steps in one move, each of 9.1e-22 s, and its state does not change in the last printed digit.
Stack samples (gdb, 5 of 5) are all in `moveParcel` and `rates()`. i10s's log has no progress line past 21.18 ms from its last
launch (14 November) to its stop (25 November), which fits this (inferred).

- **The drop.** 1.509342 um, 96.281097 K, condensing (clamped: no evaporation at stage 1, so its stiffness is the
  conductance alone, 8.35e-7 W/K), in gas at 172.358 K, 735,936.3 Pa, Y_O2 0.8730; T_sat 114.58 K. Stage 1's thermal
  limit is 1.03 us, so each sub-step first tries 1.03 us.
- **The loop.** That predictor heats the drop about 19 K (derived from its 6.35e-5 W on 2.0e-15 kg), to just short of
  saturation, where stage 2's evaporation is far stiffer (the 5 November mechanism). The retake sets the step to stage 2's
  limit *at that predictor*, 9.1e-22 s. At that step the predictor barely moves, stage 2 agrees with stage 1, and the
  sub-step is accepted with the drop where it was. The next sub-step starts from the same state and repeats.

### 2.1 The fix and its checks (pre-registered: written and committed before the fix is built or run)

**The fix** (`core/spray.cpp`, `Spray::moveParcel`). A retaken sub-step shrinks to stage 2's limit, but never below a
quarter of the step it retakes: `step = max(limit, step / 4)`, at most 30 times as now. The quarter keeps the predictor short
of the stiff region it overshot into, and the existing test (a step over twice stage 2's own limits at its own predictor is
retaken) still decides acceptance. So the accepted step has the same property as now, and the loop cannot settle on a step at
which the drop does not move. Every sub-step that is not retaken, or is retaken to a limit of at least a quarter of its
step, is computed exactly as now.

**Check F5** (new, in `tests/spray_tests.cpp`, beside F3):
- The stalled drop alone in a chamber at rest (4 x 2 cells, 4 mm by 2 mm), filled with O2 0.30223 and H2 0.69777 by moles
  (Y_O2 0.87302, derived) at 735,936.3 Pa and 172.358 K. The drop: d 1.509342 um, T 96.281097 K, at rest, count 1.
  One-way; breakup and dispersion off.
- At rest its Nusselt number is 2. The run's conductance, 8.35e-7 W/K, matches pi d lambda 2 with lambda 0.088 W/(m K)
  (derived), a plausible film conductivity, so the run's drop was probably near Re 0 too (inferred). Still, the step that
  lands the predictor just short of saturation is not known exactly, hence a sweep, as in F3: one `advance(dt)` for each dt
  from 0.10 to 2.00 us by 0.02 us (96 runs), each a fresh spray on the same flow.
- **Pass**, on every run:
  - nothing throws;
  - the advance takes at most 10,000 sub-steps (`ledger().substeps`);
  - the drop vaporised, or its T is finite, at least its start and above the table's floor;
  - the liquid energy budget (`balanceErrors()[1]`) is at most 1e-12 in magnitude.
  - Reported: the most sub-steps in a run, the coldest and hottest end T, the worst budget.
- **Expected:** on the unfixed `spray.cpp` at least one run does not finish (the test is killed at 300 s of wall), or one
  run exceeds 10,000 sub-steps if a printout shows it. With the fix: PASS. If the unfixed code passes F5 (the at-rest drop
  misses the stall), that is reported, and the tier 1 check below is the evidence.

**The other checks** (on the fix, against the same build without it):
- The spray checks (`crucible_spray_tests`, `crucible_spray_amr_tests`, `crucible_spray_transfer_tests`) and the ctests
  face_inlet and chemistry_skip: every check keeps its verdict. The only failures stay the three known on backhouse
  (S0(b) 1,245 J/kg; KH-RT's mass 1.044e-12; the AMR spray's dt at 1.087e-12). F3 still passes. The check lines that change
  value are listed.
- Tier 1's selftest: 0 checks failed.
- **Tier 1 from i10s's 21.18 ms checkpoint** (one thread, i10s's environment, the fixed binary): it passes 21.19126 ms and
  reaches 21.50 ms (its first progress line) within 20 minutes of wall, with no throw and budget (b) under the run's 1e-11 at
  that line. Reported, not judged: the 21.19 ms series row against the unfixed binary's (equal when no deep retake came
  before it).

## 3. The cheaper sub-step: the drop's heating in exponential form

**Why** (section 1): the old thermal limit sets 71% of sub-steps. Below 3 um the drop's thermal time m c_l / stiffness is far
shorter than the base step, and the explicit Heun needs a quarter of it to stay stable. The drop then sits at its wet
bulb, so those sub-steps mostly resolve a relaxation that is already over.

### 3.1 The change and its checks (pre-registered: written and committed before the change is built or run)

**The change** (`core/spray.cpp`, `Spray::moveParcel`; `Spray::Settings::exponentialHeating`, default true; false keeps
the 5 November sub-step with the Zeno fix, for comparisons):
- The thermal limit no longer bounds the sub-step. The other limits (a quarter of the drag time and of the mass time, half
  a cell, the eddy's end, the base step's end) stay as they are.
- A sub-step **within** the old thermal limit is computed exactly as now (Heun on s = m^(2/3) and h).
- A sub-step **beyond** it takes the drop's temperature as relaxing within the step at stage 1's rate
  lambda = stiffness / (m c_l), with x = lambda step:
  - h by the exponential form of Heun (ETD2RK, Cox and Matthews 2002). The predictor is h + step phi1(x) f1 with
    phi1 = (1 - e^-x) / x. The corrector is h_a + step phi2(x) (f2 - f1 + lambda (h_a - h)) with phi2 = (1 - phi1) / x.
    It is exact for a linear relaxation, it does not overshoot the linearised wet bulb at any x, and it is Heun as x
    goes to 0.
  - s by the integral of a mass rate linear in T along that relaxation: s0 + step ((1 - w2) fs1 + w2 fs2), with
    w2 = (1 - phi1) / (1 - e^-x). w2 is 1/2 as x goes to 0 (Heun) and tends to 1 as x grows (the rate at the relaxed state).
  - Stage 2's thermal limit triggers a retake only if stage 2 is more than twice as stiff as stage 1 (within the old limit
    this is the old test exactly, derived). The retake keeps the Zeno fix's quarter floor.
- The exchange stays minus the parcel's change, so the budgets stay exact by construction.

**Check F4** (new, `tests/spray_tests.cpp`): the new heating against the old sub-steps (`exponentialHeating` false),
single drops at rest, one-way, breakup and dispersion off, each over 20 `advance(1.26 us)` (the probe case's base step):
- Drops: d0 0.2, 0.5, 1, 2, 5 and 20 um; T0 90 and 100 K.
- Gases (4 x 2 cells at rest): F3's O2/H2 at 183.932 K and 579,378.25 Pa; H2 at 1,000 K and 660 kPa; H2 at 2,500 K and
  660 kPa. That makes 36 drops, each run by both methods.
- **Pass** (bands guessed):
  - nothing throws;
  - each drop vaporises in the same base step by both methods, or in adjacent ones;
  - at every step's end where both hold the drop: the liquid mass within 1e-2 of the initial mass, and T within 0.5 K;
  - the liquid energy budget at most 1e-12 in every run.
- Reported: the sub-steps per gas by each method; the runs that are identical bit for bit (expected for drops never past
  the thermal limit); the largest differences.

**The other checks** (on the change, against the Zeno fix alone):
- As 2.1: every spray check keeps its verdict, the only failures stay the three known; F3 and F5 pass; the ctests
  face_inlet and chemistry_skip pass; tier 1's selftest 0 failed. The lines that change value are listed.
- **Tier 1 from i10s's 21.18 ms checkpoint** (one thread, i10s's environment):
  - it reaches 21.50 ms with no throw and budget (b) under 1e-11 at that line;
  - at each of the 32 series rows from 21.19 to 21.50 ms: the liquid mass within 2% of the Zeno-fix run's, and mdot,
    F_vac, p0 and c* within 0.5% (bands guessed).
- **The gain**, reported, not judged. Walls are not measured tonight (Ben: the machines are busy, so timings wait for a quiet
  machine). The load-independent counts are: sub-steps a parcel, rates() calls a parcel and the most sub-steps of one parcel
  in one move, from the probe on both builds over the same 12 base steps from 21.18 ms.

- **runfail's check F4 on the fix: PASS** (22:28, RAM disk; `runfail_F4_on_zeno_fix.log`). It is runfail's independent check
  of the same stall (`night_2026-11-29/runfail/f4_spray_tests.patch`), now in `tests/spray_tests.cpp` as F4: the stalled
  cell's gas and the drop's slip (Re 11.07), 41 start temperatures by 3 steps, 123 runs. All return and none is bad; the most
  sub-steps in a run is 125 (limit 1,000); the energy budget is 6.9e-16. No other check line changes. runfail's own fix
  retakes at half the step, not a quarter. The quarter is kept here, and both checks pass on it.

### 3.2 Result: FAILS as registered (measured 22:24 CST on the RAM disk; not landed)

The change (`spray_speed_2026-11-29/exponential_v1.patch`, on top of the Zeno fix) was built with 0 warnings and its spray
tests were run once (`exp_spray_tests_C.log`). It fails its own check and two checks that passed before. So it is not on
main, and the run-level checks were stopped before they ran.
- **F4 FAILS** on every band:
  - 4 of 36 drops vaporise more than one base step apart;
  - the largest mass difference is 0.57 of the initial mass, against 1e-2;
  - the largest T difference is 58.5 K, against 0.5 K;
  - the worst energy budget is 1.0, against 1e-12.
  - Sub-steps: 12.5 times fewer in F3's cold gas, but 1.4 times *more* in the hot H2 gases (retakes).
  - 17 of the 36 runs are identical bit for bit, as designed.
- **S1(a) fails, which passes without the change.** The 100 um drop at its wet bulb in H2 at 1,200 K should stay at
  115.1556 K. It drifts to saturation (119.6212 K at the end), so d^2 departs from the d^2 law by 2.1e-3 (limit 1e-10),
  and the vaporisation time check fails. The N2 case is unchanged (108.5532 K throughout).
- Every budget check of S3 and S8(c) still passes, at changed values. F3 and F5 pass (most sub-steps 2 and 3).
  KH-RT's known failure moves from 1.044e-12 to 1.043e-12.
- **Reading** (inferred from the code and these results, not traced):
  - The exponential form takes stage 1's `stiffness` as the true slope of the heating against h. That `stiffness` counts
    the conductance and the evaporation's slope through Y_s alone; Sh*, B_T and the film integrals also move with T.
  - At large x the corrector is a Newton step with that slope. If the true slope is more than twice it, the error grows
    each sub-step: the wet-bulb drop drifts to saturation, and an overshoot below the table creates energy (the budget of 1.0).
  - The old explicit Heun tolerated the estimate being up to 8 times low, because it never went past x = 0.25.
- **What would fix it** (a new design, to be pre-registered on its own): a slope measured along the step (from the two
  stages), or an implicit end state solved by a bracketed secant on h - h0 - step f(h). Either needs F4's bands as stated.

## 4. The walls, before and after: prepared, not run tonight

Ben (29 November, through the lead): no benchmarking tonight, because the machines are busy (backhouse ran at load 28 to 49
on 28 threads). So walls wait for a quiet machine. `spray_speed_2026-11-29/timing.sh` runs the probe builds before (A) and
after (the exponential heating) over the same 12 base steps from 21.18 ms, at 1, 2 and 4 threads, one at a time, and the
probe's own overhead against the plain build. Tonight's gain is stated in load-independent counts instead (section 3).

## 5. The parcel-count study (pre-registered; prepared, not launched)

**Question.** How far can the parcel rate (kParcelRate, 5e5 per s per injector) come down? Fewer parcels cost
proportionally less in the spray, but add sampling noise to the exchange. Ben's bar (29 November): when the hour and the
resolution conflict, resolution gives. So the answer is a rate together with its stated sampling error.

**Runs** (`spray_speed_2026-11-29/parcel_study.sh`, one binary, i10s's settings: base mesh, implicit step, development,
2 threads each, from 0 to 25 ms; CRUCIBLE_T1_RATE_FACTOR and CRUCIBLE_T1_SEED are in the signature, so each starts at 0):
- rate factor 1 with seeds 1, 2 and 3;
- factor 0.5 with seeds 1 and 2;
- factor 0.25 with seeds 1 and 2.

**Quantities.** The means over [22, 25] ms of mdot, F_vac, p0, c* and the liquid mass, from the 10 us series.

**Criteria** (stated before any run; `parcel_study_judge.py`):
- (a) **No bias.** For each lower factor r and each quantity, |mean_r - mean_1| <= 3 sqrt(s_1^2 / n_1 + s_r^2 / n_r).
  Here s is the seed-to-seed standard deviation of the window mean at that rate and n is its number of seeds.
- (b) **The sampling error stated.** s_r for every quantity, and its ratio to s_1 against the Monte Carlo expectation
  r^-1/2 (derived).
- (c) **The reading.** The lowest factor that passes (a) on every quantity is the candidate. It is reported with its s_r,
  and its saving is the ratio of parcel counts in the window (the series' parcel column).
- **Declared weakness.** With two or three seeds, s is itself uncertain by up to about a factor of 2 (guessed), so (a) can
  only catch a bias of a few standard errors. A firmer answer needs more seeds.

### 2.2 Results (measured, backhouse, gcc 13; A is main's spray.cpp, md5 dfa546ed; B the fix, md5 69a6da2e)

Built at 22:05 on the old disk. A and B differ in `core/spray.cpp` alone; both carry F5. Logs: `zeno_spray_tests_*`, `zeno_B_*`.
- **F5 on A: FAIL, as predicted.** The spray tests on A were killed at 300 s inside F5 (exit 124), after F3 had finished.
  The whole suite on B takes 23 s.
- **F5 on B: PASS.** 96 runs: none threw or vaporised; at most 12 sub-steps in a run; end T 97.406 to 107.149 K (start
  96.281); worst energy budget 7.8e-16.
- **F3 on B: PASS.** Coldest end T 95.175885 K, energy budget 7.0e-16. The most sub-steps in a run fell from 23 to 9:
  F3's sweep had retakes below a quarter, so its path changed, as the fix allows.
- **Every other check line printed by A is the same on B** (`zeno_spray_tests_AB.diff`: 0 lines differ; A's log stops in F3).
  On B the only failures are the known S0(b) 1,245 J/kg, KH-RT's mass 1.044e-12 and the AMR spray's dt 1.087e-12.
  spray_transfer, face_inlet and chemistry_skip pass. Tier 1's selftest: 0 checks failed.
- **Tier 1 from i10s's 21.18 ms checkpoint, B: PASS** (on the RAM disk; `zeno_tier1_B_to_21.50ms.txt`). It passes
  21.19126 ms, where A stalls, and reaches **21.50 ms** in 282 implicit steps and 277 s of wall (one thread, a busy machine).
  There is no throw, and budget (b) is 1.52e-13 at the 21.50 ms line (limit 1e-11). At 21.50 ms: 57,571 parcels, 0.00752 kg
  of liquid.
- Reported: the 21.19 ms row, A against B, differs at about 1e-9 relative (p0 667,816.47606 against 667,816.47651 Pa;
  liquid 6.0597762e-3 against 6.0597761e-3 kg). So some retake below a quarter came before 21.19 ms (the probe counted 168
  retakes in those steps).

## 6. The film's transport below the fits' floor (pre-registered: written and committed before it is built or run)

runfail's f2296f5 holds `Medium::transport`'s polynomials at the fits' floor (TransportFits::floor, 60 K for the fits tier 1
and the spray tests use) while T's explicit powers continue. `Spray::filmTransport` evaluates the same fits by its own copy,
so below the floor the two now disagree. That matters only for films that reach below 60 K, which needs a drop under 60 K
(the table starts at 54.361 K).

**The change:** in `filmTransport`, ln T is taken at max(T, floor), exactly as in `Medium::transport`.

**Checks:**
- S1(c) is extended to draw T from 50 K, not 60, to 3,500 K. Same 10,000 states otherwise; the bar is unchanged (1e-13).
  - Expected: FAIL without the change (the draws below 60 K differ), PASS with it.
- Every other spray check line is unchanged against the same build without the change (no other check's film reaches
  below 60 K, inferred). The failures stay the known ones (S0(b), KH-RT's mass, the AMR spray's dt). F3, F4 and F5 pass.
- Tier 1's selftest: 0 failed.

### 6.1 Results: PASS as registered (measured 22:59 to 23:04 CST, backhouse's RAM disk after the repair; `floor_checks_part1.txt`)

E0 is the branch tip (the Zeno fix, the floor in filmTransport, F4, S1(c) from 50 K), built with 0 warnings. D0 is E0 with the
Zeno fix's spray.cpp (md5 69a6da2e), so without the floor.
- **S1(c) from 50 K:** D0 FAIL (2.9e-1), E0 PASS (6.9e-16), as predicted.
- **No other check line changes.** The spray tests on D0 and E0 differ in S1(c) alone. Against the Zeno fix's 22:10 lines,
  E0 differs only in S1(c)'s value (new draws) and the added F4 lines. spray_transfer and spray_amr print the same lines as
  at 22:18.
- F3, F4 and F5 pass. The only failures are the three known (S0(b), KH-RT's mass, the AMR spray's dt). Tier 1's selftest:
  0 checks failed.

## 7. The cheaper sub-step, second design: an implicit end state (pre-registered: written and committed before it is built or run)

Section 3's exponential form failed (3.2): it trusted stage 1's stiffness as the slope of the heating, and that estimate
can be more than twice too low. This design needs no slope to be right. It solves for the end state, and it is used only
where its known weakness (backward Euler's lag in a transient) is far under the check's band.

**The change** (`core/spray.cpp`, `Spray::moveParcel`; `Spray::Settings::implicitHeating`, default true; false keeps the
sub-step with the Zeno fix exactly):
- The thermal limit no longer bounds the step directly. A sub-step that would pass it (step > thermal, with
  x = lambda step and lambda = stiffness / (m c_l) from stage 1) takes the implicit end state if and only if both hold:
  - x >= 8. Below that, the old sub-steps cost about as little as the solve.
  - The linearised gap to the quasi-steady state, |f1| / (lambda c_l), is at most 0.05 K (1 + x). Backward Euler's lag in
    T is at most about that gap over 1 + x, so it is held to 0.05 K, a tenth of the check's band (derived for a linear
    relaxation; with lambda too low the gap is over-stated, so the test errs safe).
  Otherwise the sub-step is cut to the thermal limit and computed exactly as now.
- **The implicit end state:**
  - h by backward Euler, the root of g(h_x) = h_x - h - step f(h_x). The bracket is [h, h_sat] when heating; there f is 0,
    since a saturated drop's heat all evaporates. When cooling it is [h_floor, h], the table's floor, checked to give g < 0;
    if it does not, the thermal limit after all.
  - The root is found by the Illinois form of regula falsi, from the linearised root h + step f1 / (1 + x). It stops at a
    bracket under 1e-3 J/kg, |g| at most 1e-4 J/kg, or 40 evaluations.
  - The rates at h_x are taken at the explicit predictor's mass s0 + step fs1.
  - s by backward Euler at the end state's rate. A step over twice the end state's mass limit is retaken at the larger of
    that limit and a quarter of the step (the Zeno fix's floor). An end mass under the smallest followed size vaporises.
  - Velocity, position, walls, breakup and the exchange are unchanged. The exchange is minus the parcel's change, so the
    budgets stay exact by construction.
- Sub-steps within the thermal limit are bit for bit as now.

**Checks:**
- **F6**, 3.1's check with its bands unchanged (there called F4, renamed since runfail's F4 took the name; same 36
  drops, three gases, 20 steps of 1.26 us), now against `implicitHeating` false. Pass: no throw; vaporised in the same or an
  adjacent step; mass within 1e-2 of the initial and T within 0.5 K at every step's end while both hold the drop; the
  energy budget at most 1e-12.
- Every other spray check keeps its verdict against the same build with `implicitHeating` false. That build is today's code,
  and its lines are the Zeno fix's: S1(a) passes in both cases; F3, F4 and F5 pass; the only failures are the three known.
  The lines that change value are listed.
- Tier 1's selftest: 0 failed.
- Tier 1 from i10s's 21.18 ms checkpoint to 21.50 ms, as 3.1:
  - no throw, and budget (b) under 1e-11 at the 21.50 ms line;
  - at each of the 32 rows the liquid mass within 2% of the Zeno-fix run's (2.2), and mdot, F_vac, p0 and c* within 0.5%.
- The gain, reported: the probe's counts (sub-steps and rates() calls a parcel, the most sub-steps of one parcel in one
  move) over the 12 base steps from 21.18 ms, against section 1's.

### 7.1 F6 passes, but it does not test the implicit end state (measured 23:05; part 2's log, committed with 7.3)

- F6 PASSES as registered. All 36 runs are **identical bit for bit** to the old sub-steps, so the implicit branch never ran:
  - in F3's cold gas, the drops started at 90 and 100 K and never came within the gap the gate allows;
  - in the hot H2 gases they vaporised or were not stiff enough (x under 8).
  S1(a) is identical too (1,393 sub-steps in both), as its drops are not stiff at its step either.
- So F6 is a valid check that the change leaves non-stiff and far-from-equilibrium drops alone. It is **not** evidence for
  the implicit path's accuracy. That needs drops that are both stiff at the base step and near their quasi-steady state.
  Section 1's probe shows such drops are the cost in tier 1: under 1 um, near the face, in cold O2-rich gas.

- The other part-2 lines (`implicit_checks_part2.txt`; E1 is E0 plus the patch, built with 0 warnings):
  - the spray tests on E1 print E0's lines plus F6's;
  - spray_transfer and spray_amr print E0's lines;
  - F3, F4 and F5 pass; tier 1's selftest: 0 failed.
- **The tier 1 runs did not start.** Today's main refuses i10s's checkpoint ("not a checkpoint of this version"):
  f21dbb6 (the implicit step's items) raised the checkpoint version from 1 to 2. So the run-level check moves to the
  old base the checkpoint was written for (7.3).

### 7.2 Check F7: the implicit end state where it runs (pre-registered: written and committed before it is built or run)

- **Gases** (4 x 2 cells at rest): F3's O2/H2 (O2 0.27, H2 0.73 by moles, 579,378.25 Pa, 183.932 K), and F5's (the stalled
  cell's: O2 0.30223, H2 0.69777 by moles, 735,936.3 Pa, 172.358 K).
- **Drops:** d0 0.15, 0.2, 0.3, 0.5 and 1 um. Each starts at its own wet bulb in that gas: the bisection on Q - mdot L
  with the model's own rates, as S1(a) does. At rest, one-way, breakup and dispersion off.
- Each advanced over 20 steps of 1.26 us by both methods (`implicitHeating` true and false).
- **Pass** (F6's bands, unchanged):
  - no throw;
  - vaporised in the same or an adjacent step;
  - while both hold the drop, mass within 1e-2 of the initial and T within 0.5 K at every step's end;
  - energy budget at most 1e-12.
- **Void, not pass,** if no run differs between the two methods (the branch did not run). Reported: the sub-steps by each
  method per gas, and the runs that differ.

### 7.3 F7 on the implicit heating: VOID, so FAILS as registered (measured 23:11, `implicit_F7_v2.txt`)

- All 10 runs are bit for bit the old sub-steps. The drops of 0.15 to 0.3 um vaporise within the first base step and the
  0.5 and 1 um drops within 2 and 7, the same step in both methods. The sub-steps are the same too: 1,745 and 1,978.
- **Why** (derived from the code, consistent with these counts): the gate asks for x >= 8, a step of at least 32 thermal
  limits. Once the thermal limit is lifted, the next limit is the mass limit, a quarter of m / mdot. At the wet bulb the
  two stand in the ratio stiffness / (c_l mdot), which is L / (c_l dT) from the conductance alone (about 1.5 at
  L 2e5 J/kg, c_l 1,700 J/(kg K), dT 80 K), plus the evaporation's own slope. So the step stops at a few thermal limits,
  well short of 32, and the implicit end state never runs.
- Not landed. A gate of x >= 1 (7.4) is the one change that lets it run; it is registered next, on its own.
- **Tier 1 on the old base agrees** (`implicit_part3_v2_tier1.txt`). The old base is `src2`'s source (main 08d6f32 plus the
  Zeno fix), copied to the RAM disk.
  - t1_B from 21.18 ms reproduces 2.2's 21.50 ms line exactly: 57,571 parcels, 0.0075153 kg, (b) 1.52e-13, 282 implicit steps.
  - t1_Bv2 (the patch on that base) matches it bit for bit at all 32 rows to 21.50 ms.
  - The probe on Bv2 counts **0 implicit end-state sub-steps** in 12 base steps from 21.18 ms. The counts are section 1's:
    3.640 sub-steps and 9.28 rates() calls a parcel; the thermal limit sets 71.4% of sub-steps.


### 7.4 The implicit heating with the gate at x >= 1 (pre-registered: written and committed before it is built or run)

- **The change:** 7's design with one number changed. The implicit end state is taken from x = lambda step >= 1
  (a step of at least 4 thermal limits), not 8; the gap condition (0.05 K (1 + x)) is unchanged. At x = 1 the old way
  takes 4 sub-steps (8 rates() calls) against the solve's typical 1 to 6 calls (guessed).
- **Checks** (bands unchanged):
  - F7 must now be non-void and pass its bands.
  - F6, F3, F4 and F5 pass; the other spray check lines are as 7 states.
  - On the old base (main 08d6f32 plus the Zeno fix, which still reads i10s's version-1 checkpoint): tier 1 from
    21.18 ms to 21.50 ms against t1_B (2.2's run), with 3.1's bands. At each of the 32 rows the liquid mass within 2%,
    and mdot, F_vac, p0 and c* within 0.5%. No throw, and budget (b) under 1e-11.
  - Reported: the probe's counts over 12 base steps from 21.18 ms.

### 7.5 Results with the gate at x >= 1: PASS as registered (measured 23:23 to 23:32 CST, backhouse's RAM disk; `implicit_v3_checks.txt`)

E3 is main's base with the floor and the change; it builds with 0 warnings (spray.cpp md5 3facaed8, tests d2c7dcd8). Bv3 is the
same change on the old base, the one that reads i10s's checkpoint.
- **F7 PASS, not void.** 4 of 10 runs differ from the old sub-steps. The 0.15 to 0.3 um drops vaporise within the first
  step in both methods, identically.
  - Mass difference at most 1.2e-14 of the initial; T at most 2.8e-14 K; energy budget 2.4e-16.
  - Sub-steps: 1,745 to 74 in F3's gas and 1,978 to 76 in F5's (24 and 26 times fewer).
- **F6 PASS.** 6 of 36 runs differ. Mass at most 1.8e-4 of the initial (band 1e-2); T at most 0.015 K (band 0.5);
  energy budget 4.4e-15. Sub-steps in F3's gas: 3,178 to 293. The hot H2 cases are unchanged.
- F3, F4 and F5 pass; F4's most sub-steps in a run falls from 125 to 19.
- S1(a) passes on both drops (1.222e-13 and 1.907e-13, against 1.224e-13 and 1.908e-13 before). Its sub-steps fall from 1,700
  to 1,134 (N2) and from 1,393 to 1,095 (H2).
- S3's and S8(c)'s budgets pass at changed values (each under 4e-13 against 1e-11). The only failures are the known ones.
  spray_transfer is unchanged. Tier 1's selftest: 0 failed.
- **spray_amr: one verdict changes, from FAIL to PASS** (`implicit_v3_spray_amr.txt`). The registered criterion asked every
  check to keep its verdict, so it is **not met to the letter**. The known failure, "every step's dt within the limit and
  the end time equal", was 1.087e-12 against 1e-12 and is now 1.7e-15. No check goes from pass to fail. All of spray_amr's
  budgets pass at changed values, and its bit-identity checks pass (now on 248 parcels, 247 before). Read: the AMR spray's
  dt check sat on its bar by rounding, and the path changed. Whether this counts is the lead's call; it is not a regression.
- **Tier 1, Bv3 against t1_B, 21.18 to 21.50 ms: PASS.** It reaches 21.50 ms with no throw; budget (b) is 1.55e-13; 285
  implicit steps against 282. Largest relative differences over the 32 rows:
  - liquid mass 3.8e-4 (band 2e-2);
  - mdot 7.1e-6, F_vac 2.6e-4, p0 4.4e-4 and c* 4.4e-4 (band 5e-3 each).
  - At 21.50 ms: 57,602 parcels and 0.00751299 kg, against 57,571 and 0.0075153.
- **The gain** (the probe on Bv3, the same 12 base steps from 21.18 ms; load-independent counts):

| | Before (section 1) | Implicit heating, gate 1 |
|---|---|---|
| sub-steps a parcel | 3.640 | **1.386** (2.6 times fewer) |
| rates() calls a parcel | 9.28 | **5.16** (1.8 times fewer) |
| parcels over 32 sub-steps in one move | 7,220 | **6** |
| sub-steps set by the thermal limit | 71.4% | 19.7% |
| sub-steps a parcel under 0.3 um / 0.3 to 1 um | 223 / 32 | 11.2 / 2.6 |
| stage-2 rates() calls over stage-1 calls | 1.00 | 1.28 (the solves) |

  - The floor for any per-parcel scheme is 4 calls a parcel (section 1). At 5.16, the two calls outside the sub-steps
    (applyLoads and exchangeDt) are now 39% of the calls.
  - The cost per base step now follows the parcel count: 99.9% of parcels take at most 16 sub-steps. Walls were not taken
    (Ben: busy machines); `timing.sh` measures them.

**Verdict on 7.4's criteria (29 November, 23:40 CST):**
- **Criterion missed as worded.** "Every check keeps its verdict" fails on spray_amr's dt check, which went from FAIL to
  PASS (1.087e-12 to 1.7e-15). No check went from pass to fail. Every other criterion of 7.4 passes.
- **The tier 1 check ran on the old base** (main 08d6f32 plus the Zeno fix), because main has not read version-1
  checkpoints since f21dbb6. **It must be repeated on main from a new checkpoint** (a version-2 one past t_L) before the
  implicit heating's run-level agreement is claimed for main's build.

## 8. Threading the parcel loop: already parallel (read from the code; shares measured in section 1)

- The parcel loop (`Spray::move`, every `moveParcel`), `applyLoads`' rates() and `exchangeDt`'s rates() all run on the
  flow's pool. Blocks of 16 (64 for the latter two) are taken from a shared atomic counter by whichever worker is free
  (`core/pool.hpp`). So the parcels that take hundreds of sub-steps do not leave the other workers idle.
- The serial rest of the spray is 0.9% of its wall at one thread (section 1): the snapshot and locate, the moved list,
  gatherGas's marking, applyLoads' sums into cells, the merge of the records, Flow::exchange and the release. Each pass is
  O(parcels) with no rates() call, so at 4 threads it stays under about 4% (derived, Amdahl).
- Nothing to change; no patch. Tier 1's runs take CRUCIBLE_T1_THREADS (1 in the agreement runs), and the spray uses the
  same pool. How the spray's wall scales with threads is in `timing.sh` (section 4), for a quiet machine.

## 9. State at the park (29 November, 23:40 CST)

- On main: the probe (1); the Zeno fix with F5 (2) and runfail's F4; the failed exponential heating (3.2); the film floor
  (6.1); and the implicit heating with the gate at x >= 1 (7.4, 7.5), with F6 and F7. Also the pre-registrations of the
  timing (4) and of the parcel-count study (5).
- On record as FAILED, not landed: the exponential form (3.2), and the implicit heating with the gate at x >= 8 (7.3,
  inert: F7 void, bit for bit in tier 1).
- Next, in order: the hot-window rerun on main from a new version-2 checkpoint, repeating 7.5's tier 1 check; the
  timing (`timing.sh`) on a quiet machine; the parcel-count study (`parcel_study.sh`, criteria in 5); then the two calls a
  parcel outside the sub-steps (applyLoads and exchangeDt, now 39% of the calls). Threading needs no change (8).
- Added at 23:55 (spray2): the two calls hold nothing reusable bit for bit (10.1). The lagged exchangeDt failed its
  registered check E1 (10.3) and is a patch only. Before more work on them: port section 1's probe to main's spray.cpp, and
  register run-level criteria in the hot window (10.3 (a)).

## 10. The two rates() calls a parcel outside the sub-steps (worker spray2, 29 November 23:40 CST; read from the code)

At 5.16 rates() calls a parcel a base step (7.5, measured), applyLoads and exchangeDt take one each, 39% of the calls.

### 10.1 What they recompute, and why none of it is bit for bit a value moveParcel has

`rates()` reads only the parcel's t, d, u_z, u_r, u_t and the gas's T, p, rho, u_z, u_r, u_t (with the parcel's eddy added)
and mass fractions. A value can be reused bit for bit only where all of these are the same.
- **applyLoads** (each move, after gatherGas): `rates(p, seenBy(p))` at the parcel's start state and the gathered gas (T from
  the gather's own temperature solve, p = rho R T, the state's velocity) with the eddy as it stood. It keeps N m / tau, N G
  and T_s (the film properties, B_M, the B_T solves, the film integrals and the conductance all go into these). Then it
  changes the cached gas of every loaded cell: T, p (scaled by T), u_z and u_r become the backward-Euler end state.
- **moveParcel's first sub-step, stage 1:** `rates(p, seenBy(p))` at the same start state of the parcel, but at the
  **loaded** gas. Every cell holding a moving parcel is loaded (tau is finite, so N m / tau > 0, and G > 0), so its T, p, u_z
  and u_r differ from applyLoads' gas (they could match only if T_s = T and v = u exactly). Before stage 1, moveParcel also
  draws a new eddy where the last interaction ended (gas u_z, u_r, u_t change), and flashes a drop above the loaded
  pressure's saturation (t and d change). So applyLoads' Spalding numbers, film properties and transfer rates are at a
  different gas from every rates() call in moveParcel. The reverse reuse is the same comparison.
- **exchangeDt** (the driver's, between base steps, before the next flow step): rates at the parcel's **end** state (after
  the last corrector, breakup and walls) and the level's gas **after Flow::exchange** took the spray's sources, with the
  flow's own temperature (`Flow::temperature`, not the gather's solve) and no implicit load. moveParcel never evaluates the
  end state: Heun's stage 1 is at a sub-step's start, stage 2 at the predictor, the implicit end state's iterates at the
  predictor's mass and the start's velocity. The gas differs too: every moved parcel deposits into its cell. The next
  applyLoads takes the same parcel state but the gas after the next flow step, so it cannot share exchangeDt's call either.
- Shared inputs exist only on the liquid's side (`liquid_.at(p.t)`, a table lookup). The cost inside rates() (the film
  integrals 34%, the B_T solves 31%, Medium::transport 14%; section 1, measured) is all at the gas.
- **So the pure reuse (every check line keeps its digits) does not exist.** It is not forced. The design below changes the
  arithmetic on purpose, so it carries accuracy criteria and stays a patch until they are run.

### 10.2 The design: exchangeDt from the step's own rates (pre-registered: written and committed before it is built or run)

What exchangeDt is: a cap on the next base step, a quarter of each occupied cell's smallest relaxation time toward its
drops (m c_v / sum N G, m / sum N mdot). It enters no balance; a different value changes only steps it cuts.

**The change** (`core/spray.*`; `Spray::Settings::reuseExchangeRates`, default true; false keeps exchangeDt bit for bit;
`exchangeDt(fraction, fresh)` with fresh true also gives today's value):
- moveParcel keeps, for a parcel alive at the move's end, the per-drop G and mdot of its **last sub-step's stage 1** (that
  sub-step's start state, at the loaded gas of its cell). For the 70% of parcels with one sub-step (section 1) that is
  the parcel's start state. A parcel whose d or count breakup changed in that sub-step keeps none.
- move() carries the pair with the kept parcels (on AMR the unmoved parcels keep theirs). Children, released parcels, and
  every parcel after a redo or a checkpoint read have none (redo and readCheckpoint clear the pairs).
- exchangeDt: a parcel with a pair uses N times it; one without calls rates() as now. Locating, the per-cell sums in parcel
  order, the gas mass and c_v are unchanged.
- Expected effect (derived, not measured): exchangeDt's one call a parcel falls to the parcels with no pair, so in 7.5's
  hot window about 5.16 to about 4.2 calls a parcel; the lag is one sub-step of the parcel's state and one exchange of
  the gas, which makes the bound smaller for a shrinking drop and larger for a drop whose rates rise.

**Checks:**
- **E1** (new, spray_tests, on the two-way run that takes the bound without applying it, `runSpray`): at every step the
  reused bound against `exchangeDt(0.25, true)` taken just before it. Pass: their ratio within [0.9, 1.1] at every step
  (band guessed: a 10% error moves the fraction from 0.25 to at most 0.275 of the relaxation time, far under the
  explicit exchange's stability limit). Reported: the worst ratio each way and the share of steps where reuse is smaller.
- Every other spray check (spray_tests, spray_transfer, spray_amr) keeps its verdict; the three known failures stay. Lines
  that change value are listed. Only those that print the bound (B1, B1 (c), spray_amr's bound ratios) or follow from a
  run that applies it (spray_amr's bounded run) may change; any other line moving means the patch changed more than
  exchangeDt, and it fails.
- Tier 1's selftest: 0 failed.
- Reported, not a criterion: the probe's rates() calls a parcel a base step, before and after.
- **Not landable tonight in any case:** landing also needs 7.5's tier 1 run-level check (3.1's bands) on main from a
  version-2 checkpoint past t_L, which is section 9's first item. The hot-window checkpoints on disk are version 1, which
  main no longer reads (f21dbb6); they are not to be converted.

### 10.3 Result: FAILS as registered on E1 (measured 23:43 to 23:54 CST, backhouse's RAM disk; `exchange_reuse_checks.txt`)

A is HEAD's code (main's; spray.cpp md5 3facaed8). B is A plus `exchange_reuse.patch` (md5 760c2956; spray.cpp a29518f9).
Both build with 0 warnings. Not landed; no band is widened after the fact.
- **E1 FAILS.** Over the 5,360 steps of S3's chamber run (`chamberRun`; the registration called it runSpray) the reused
  bound over the fresh one runs from **0.850 to 1.142** (band 0.9 to 1.1; worst |ratio - 1| 0.150). It is the smaller in
  3,478 steps and differs in 5,359.
- **Every other check line keeps its digits except the bound's own**, as registered. Spray tests: B1 143.1 to 143.3,
  B1 (c) 143.4 to 143.6. spray_amr: its B1 lines 143.1 to 143.3, 143.4 to 143.6 and 59.75 to 59.81 (three runs). All still
  pass. Nothing else moves in spray_amr (only its wall-time prints). spray_transfer is identical. The bound never binds in
  these tests (B1 at least 59), so no trajectory changed.
- **Failures:** the spray tests' two known ones in A and in B: (b) |h_medium - h_NIST| 1.245e3 and KH-RT 1.044e-12. B also
  fails E1. spray_amr and spray_transfer fail none in either; spray_amr's old dt failure has passed since 8a82b9e (7.5).
  Tier 1's selftest on B: 0 failed.
- **The count** (measured; print-only, on the RAM disk copy, not committed). Over every reused exchangeDt call in the spray
  tests (20,306 calls, 1,665,892 located parcels), **84.8%** of parcels take a kept pair. So exchangeDt's rates() calls
  fall from 1 to **0.152** a parcel.
  - At the same share, 7.5's hot window would go from 5.16 to about 4.3 rates() calls a parcel a base step. That is
    derived from a share guessed to carry over. The hot window was not run: its checkpoints are version 1, which main no
    longer reads, and they were not converted.
  - Section 1's probe was not ported to main's spray.cpp tonight, so there is no full per-base-step count.
- **Reading** (guessed from the code, not measured): the 15% comes mostly from the gas, not the drop. The kept pair is at
  the gas the step started with (loaded). The fresh one is at the gas after the exchange, which has taken the step's vapour
  (a higher Y_O2 lowers B_M and mdot) and its heat. That the reused bound is the smaller in 65% of steps fits a kept mdot
  above the end state's.
- **What would be needed** (not registered tonight):
  - (a) A band set by the bound's job rather than by its value: a 15% error moves the fraction from 0.25 to at most about
    0.29 (derived). Whether that is safe is a run-level question, tier 1 past t_L where the bound binds, with 3.1's bands,
    registered before that run.
  - (b) applyLoads' call has the same problem. A lagged load from the last stage 1 is at a different gas, and it enters
    the seen gas, so every trajectory moves. Only run-level criteria fit it.

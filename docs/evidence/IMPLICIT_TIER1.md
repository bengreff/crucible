# The implicit step on tier 1: samples from the interpolant, k and omega in the time error, the history in the checkpoint (29 November 2026)

SPEED_PLAN.md section 5, item 6, and lever I's open items (7.4). Worker "implicit", night of 29 November. The criteria below were written and committed before any build or run of the code they judge (the project's pre-registration rule). Labels as SPEED_PLAN.md's: measured, derived, guessed.

## What is built

1. **Samples from BDF2's interpolant** (`Amr::implicitStep`, the sampling loop of `tests/rl10_tier1.cpp`).
   - `Amr::implicitStep` takes the caller's next sample and the samples' spacing. A step of at most the spacing ends on the sample, as before (the same minimum the caller's `maxDt` took); a longer one passes it.
   - Tier 1 passes samples only when the implicit cap (`CRUCIBLE_T1_IMPLICIT`'s dt) is over the 10 μs spacing. It then samples every step end that reaches the next sample (lands on it or passes it; third amendment), keeps the last three, and reads a sample the step passed from the quadratic through those three: BDF2's own interpolant (the quadratic through U^(n-1), U^n, U^(n+1)) taken on each sampled quantity. A sample the step ended on (within 1e-13 s) is the step end's own. c* and the two Isps are derived from the interpolated p0, outlet flow and F_vac, as `sample()` derives them.
   - Events (the valve ramps, t_L, the igniter, the spray's events, the run's end) still end a step exactly.
   - **The rates** (outlet flow, F_vac's fluxes and forces, the heat flows) are each step end's booked rates, interpolated as point values, as a landed sample's are (the series reports the last step's rates; PERIOD_MEAN.md's port to tier 1 is not done). Not the period means the brief named, for two reasons: a period mean would change the series of every run, landed ones included, so the bit-for-bit check below could not hold; and the implicit step books its rates as a constant over the step (its integral is linear within a step), so a period mean inside one passing step is the step's end rate, first order in time, where the interpolant is second order (derived).
   - Cost: one sample per step end that reaches a sample, so never more p0 evaluations than landing, and with steps over 10 μs fewer than one per sample (derived).
2. **k and omega in the time error** (`Flow::implicitStep`, `ImplicitControl::turbulenceTimeError`, on by default; tier 1's `CRUCIBLE_T1_TIME_TURBULENCE=0` sets it off).
   - Per cell the wall functions do not prescribe: e_k = (the step's rho k increment less the predictor's) / (rho k + mu omega) and e_omega = (the same for rho omega) / rho omega, at the step's start after the first half source; mu the molecular viscosity. The scale rho k + mu omega is omega (mu_t + mu) without the limiter, so k counts in proportion to the eddy viscosity plus the molecular one, and k below the molecular level does not set the step.
   - The turbulence's error is their RMS over those cells. **The time error is the larger of the bulk's (unchanged) and the turbulence's.** So at the same state the step is never longer than before, and without turbulence the arithmetic is the old one.
   - The progress line prints both parts and the count of accepted steps whose error was the turbulence's.
3. **The BDF2 history in the checkpoint** (`Flow::checkpoint`): the last increment, the last step, the end time and step count that validate the history, the suggested next step, the budgets' increments and the implicit counts; tier 1 adds the interpolant's three step ends. **The checkpoint's format changes: `CheckpointFile::kVersion` goes from 1 to 2** (`tests/checkpoint_file.hpp`), so a version-1 file is refused by name ("not a checkpoint of this version"), and no running job can resume from an old file on the new binary.

## The binaries and the runs

- **base**: `main` at 3f42ed4 (before this work). **new**: this work. Both Release, gcc 13 on backhouse, built in `/home/greff/crucible_n29_implicit/{base,new}`.
- Tier 1 runs: development, base 149x16 alone (`CRUCIBLE_T1_LEVELS=0`), one thread, nice 10, seed 1, Table B `rl10_s.bin` (md5 1be4531e...), `CRUCIBLE_T1_IMPLICIT="<cap>,8.975e-5,400,3,1,3e-3"` (7.4's i10u settings but the cap), to 10 ms unless stated. Names: `b10` (base, cap 10 μs), `b40` (base, cap 40 μs), `n10`, `n40` (new), `n40x` (new, cap 40 μs, `CRUCIBLE_T1_TIME_TURBULENCE=0`).
- Comparisons by `docs/evidence/implicit_tier1/compare.py` (RMS and largest difference of two series over a window, over the reference's RMS magnitude there), run on backhouse.

## The checks, pre-registered (written 29 November, about 22:00 CST, before the new binary is built)

### G, the explicit path unchanged

- **G1** (the existing gate, `implicit_prototype/gate/`): `crucible_chamber_study eqt 64 12 1e-3 1 g` with `CRUCIBLE_EQ_TABLE` (backhouse's `crucible_b2/table_a.bin`) and `CRUCIBLE_STATE_DUMP`, one thread, base against new. **Pass:** the state dump, `g_history.csv` and every `g_field_*.csv` `cmp`-identical.
- **G2** (tier 1's explicit path through the rewritten sampling loop): explicit development (no `CRUCIBLE_T1_IMPLICIT`) to 0.5 ms, base against new. **Pass:** the series CSV `cmp`-identical and the same base step counts on every progress line.

### Item 1, samples from the interpolant

- **S2, unchanged bit for bit while the step never exceeds 10 μs.**
  - (a) b10 against n10 to 10 ms. **Pass:** the series CSV `cmp`-identical, and on every progress line the same base steps (redone) and implicit counts (steps, inner iterations per step, most, unconverged, rejected, on the time error).
  - (b) b40 against n40: every sample up to and including the one before n40's first step over 10 μs (the line "the first step over the sample spacing ... (after sample k)": samples 1 to k) identical in every column. **Pass:** identical there. If n40 takes no step over 10 μs before 10 ms, the whole series must be identical, and S1 and M are then not tested.
- **S1, interpolated against landed samples, to the step's own time tolerance.** n40 (interpolated past its first step over 10 μs) against b40 (every sample landed, every step at most 10 μs) over [0.5, 10] ms. For each of mdot, F_vac, p0, p_face and q_wall:
  - the RMS of (n40 - b40) over b40's RMS magnitude on the window at most **3e-3** (the time tolerance), and
  - the largest |n40 - b40| over the same scale at most **2e-2** (window L's largest bar, 7.2).
  - Also judged on n40: gas budget (a) at most 1e-11 on every progress line, no non-finite value in the window's samples, and every sample on the 10 μs grid (the end line's grid figure at most 1e-13 s).
  - Reported, not judged: q_face; the same figures of n40 and b40 against 7.4's e1 (7eb8956's explicit series; an older source, so a report only).

### Item 2, k and omega in the time error

- **K1, the laminar case unchanged.**
  - (a) `crucible_implicit_prototype 192 1e-11 1e6 1e-6` (new): case P marched under the time error alone (tolerance 1e-6), with rho k and rho omega in the error and without. **Pass:** the program's K1 line, every step and the final state identical bit for bit.
  - (b) `crucible_implicit_prototype 192` (criterion 1, the fixed steps), base against new. **Pass:** every printed line identical but the wall times.
- **K2, a smaller step where turbulence changes fastest** (tier 1's lead, where the time error's parts are both printed). n40 (with) against n40x (without), to 10 ms.
  - (a) Reported: n40's count of accepted steps whose error was the turbulence's. If it is 0, the lead never has turbulence as its fastest-changing field by this measure, and K2 is **not tested** by this case (stated so, not a pass).
  - (b) If it is above 0: **pass** if n40 takes more accepted steps than n40x over [0, 10] ms, and the two series are identical to the sample before n40's first step set by the turbulence's error (where the two runs first differ by construction).
  - The laminar cases' identity is K1.

### Item 3, the history in the checkpoint

- **R1, landed** (n10's settings, to 2 ms). Run A uninterrupted. Run B with `CRUCIBLE_CHECKPOINT=<stem>`, `CRUCIBLE_CHECKPOINT_STEPS=50` and `CRUCIBLE_KILL_AT_STEP=130` (exit 75, no done-file), then resumed with `CRUCIBLE_RESTART=auto` and `CRUCIBLE_T1_THREADS=2` (A and B's first leg at 1), from sample 100. Both with `CRUCIBLE_STATE_OUT`. **Pass:** the state files `cmp`-identical (they hold the implicit history), the series CSVs `cmp`-identical, the end lines identical, and B printing its restart.
  - The negative control, reported: the same pair on the base binary, whose resumed first step is backward Euler, is expected to differ.
- **R2, passing** (n40's settings, to 10 ms). A is n40 itself, with `CRUCIBLE_STATE_OUT`. B as R1's, killed at sample K = 50 ceil(k/50) + 30, k from n40's "the first step over the sample spacing ... (after sample k)", resumed at 2 threads from the checkpoint before K. **Pass** as R1's.

### Item 4, the measure (measured, not judged)

- Wall and steps over **[0.5, 5] ms** and **[0.5, 10] ms** from the progress lines at 0.5, 5 and 10 ms: b10 (before: 7.4's setting), n40 (after) and n40x (item 1 alone), concurrent in pairs on backhouse with the load recorded.
- Against the 7.1 baseline's own figures for the windows (measured on 5 November from the logs in `crucible_p0/agree/`, concurrent runs at load 20 to 25): i10u 99 s and 1,561 steps on [0.5, 5] ms, 149 s and 2,061 steps on [0.5, 10] ms; e1 406 s and 16,004 steps on [0.5, 5] ms, 790 s and 32,346 steps on [0.5, 10] ms.

### Amendment, 29 November, about 22:00 CST (before any new-binary run; b10 and b40 at 4 ms, unread)

- **The flaw:** S2's new runs carry item 2 by default (the turbulence in the time error). Wherever the turbulence's error exceeds the bulk's, their step differs from the base's by design, so S2 as written would judge item 2, not item 1.
- **So S2 is judged on the new binary with the turbulence off** (`CRUCIBLE_T1_TIME_TURBULENCE=0`, the base's time error), which isolates item 1:
  - S2(a): b10 against **n10x** (new, cap 10 μs, the turbulence off), as written.
  - S2(b): b40 against **n40x**, up to the sample before n40x's first step over 10 μs.
  - n10 (new, cap 10 μs, the turbulence on) against b10: reported, with the first differing sample and whether n10's first step set by the turbulence comes before it.
- **S1 is judged on both n40x (item 1 alone) and n40** (items 1 and 2, the new default), each against b40, with the bars as written.
- **M:** the "before" is b10; n10x is the same run bit for bit if S2(a) passes, and runs concurrently with n40, so its wall is the before under the same load. Reported: b10, n10x, n40, n40x.
- The lanes waiting to launch the new-binary runs were stopped by PID (34228, 34230) and relaunched with n10x added; no new-binary run had started.

### Second amendment, 29 November, about 22:05 CST (the lead, relaying Ben: no benchmarking tonight; before any new-binary tier-1 run)

- **M is not measured in wall time tonight.** backhouse's load is 34 to 42 from five workers, so walls are not comparable. M reports only the load-independent counts over [0.5, 5] and [0.5, 10] ms: accepted steps, steps redone, inner iterations per step (from the progress lines) and the number of p0 evaluations (the step ends, with passing steps). Judged: nothing (a measurement).
- **The timing run is prepared, not launched:** `docs/evidence/implicit_tier1/timing.sh`, with its criteria in *The timing run* below.
- **One run at a time, one thread; only the runs a check needs.** n10 (reported only) is dropped. The base control of R1 stays (four 2 ms runs, under a minute each at the measured pace).

### Third amendment, 29 November, about 22:08 CST (a code change before any passing run; G1, G2 and K1 done, n10x running)

- **The defect, found by reading, not by a run:** the build sampled every step end in passing mode. Short steps between samples (the start-up's 0.3 to 3 μs, the spray's bound of about 1 μs past t_L) then cost a p0 evaluation each: up to about 10 a sample past t_L, where p0 takes Cantera's equilibrium path on hot gas (derived from 7.4's and 7.6's steps). Passing would have sampled more often than landing.
- **The change** (`tests/rl10_tier1.cpp`, the passing branch only): a step end is sampled only when it reaches the next sample (lands on it or passes it). The interpolant runs through the last three sampled ends: consecutive step ends once the steps pass samples, and after short steps the last samples, within about two steps of the passed ones.
- **The checks are unchanged.** n10x (S2(a)) runs on the first build (tier 1 md5 6547cee9); the change is inside the passing branch, which a cap of 10 μs never enters (derived from the code), so S2(a) judges the non-passing path of both builds. Every passing run (n40, n40x, R2) runs on the second build, md5 recorded with the results.

### Fourth amendment, 29 November, about 22:24 CST (after n40 stalled; before n40x and R2 run)

- **n40 stalled** (on the RAM disk; measured from its log): it reached 8.5 ms at 242 s of wall, with 6,613 steps against b10's 2,449 there, 6,225 of them set by the turbulence's error (turbulence 3.9e-4 to 7.7e-4 against the bulk's 6.8e-6 to 9.4e-6 on the last lines), then printed nothing for the next 281 s, where 8.0 to 8.5 ms had taken 21 s. Stopped by PID at 22:22 (exit 143). So S1 on n40, K2 as registered (to 10 ms) and R2 on n40's settings cannot be judged.
- **R2 moves to n40x's settings** (the turbulence off): A is n40x, rerun with `CRUCIBLE_STATE_OUT`; B as written, K from n40x's first step over the spacing. The pass bar is unchanged.
- **K2** is judged on the span both runs reach: if n40x passes 8.5 ms, n40's accepted steps to 8.5 ms against n40x's to 8.5 ms (the same bar, more steps); the stall is reported as a failure of item 2 as built, whatever K2 shows.
- Whether the stall is item 2's or item 1's is decided by n40x (item 1 alone): if n40x also stops near 8.5 ms, item 1 is suspect.

### The timing run (prepared, not launched; for a quiet machine)

- b10 (base, cap 10 μs) and n40 (new, cap 40 μs), each alone on an otherwise idle backhouse (1-minute load under 2 before each launch, checked by the script), one thread, to 10 ms, then the pair repeated in the other order.
- Reported: the wall over [0.5, 5] and [0.5, 10] ms from the progress lines, and the speed-up b10 / n40 per window, each as the mean of the two orders with both values shown. Not judged; the step and iteration counts must equal tonight's (the runs are deterministic), else the timing is void.

### Item 5: a cheaper p0 sample (proposed; not built tonight, the reason below)

- **What it costs now** (measured, from the progress lines' "p0's" share): 0.0 to 0.1% of the wall in every 7eb8956-or-later run on the base mesh, to t_L and past it (i10u to 20 ms; i10s to 21 ms, where 288 cells took the equilibrium path with 1,201 SP solves over the restart's span). On the CPU path tonight no cheaper sample could show a measurable gain, and any change of the instrument would move p0 and c* in the series that every other check compares bit for bit.
- **What item 1 already does for it:** with passing steps the driver evaluates p0 once per step end that reaches a sample, so at steps of 20 to 40 μs in the lead's second half there are 2 to 4 times fewer evaluations than samples (derived), and never more than one per sample (the third amendment).
- **When it matters:** at a gas speed-up of 1,000 (the GPU path, SPEED_PLAN.md section 4) the sample's share grows by about that factor (derived: its cost is fixed per sample), so 0.1% becomes most of the wall past t_L, where the hot gas takes Cantera's equilibrium path.
- **The proposal, for that session:** the equilibrium p0 at every m-th sample (m = 10, 100 μs; `CRUCIBLE_T1_P0_EVERY`), the frozen p0 at every sample, and each sample's equilibrium p0 as its frozen value times the ratio (equilibrium / frozen) interpolated linearly between the bracketing evaluated samples. The rows are written once their later bracket is evaluated (at most m - 1 samples late), and the lead's gate and the settle judge read only written rows. The checkpoint carries the pending rows.
  - Its check, to be pre-registered before it is built: on a hot window (t_L + 2 to t_L + 5 ms, seed 1, base mesh), m = 10 against m = 1 on the same trajectory (the instrument does not feed back into the march): p0 and c* within 0.1% at every sample and 0.02% RMS (a fifth of window L's p0 RMS bar), and the march's columns identical as text.
- Not built tonight, by this worker's call: the gain is not measurable on the CPU path (0.0 to 0.1%), the lead asked for minimal load, and the change touches the series every gate compares.

## Results (backhouse, gcc 13, one thread, nice 10, under five workers' load of 30 to 42; all measured unless labelled)

Runs and logs: `/home/greff/crucible_n29_implicit/runs/` on backhouse; the judged figures are copied below. Binaries: tier 1 base md5 0f330b70, new (first build, e6726a0) 6547cee9, new (second build, the third amendment) in *The passing runs*.

### G, the explicit path unchanged: PASS

- **G1: PASS.** chamber_study eqt 64x12 to 1 ms, base against new: `state.bin` identical (86,016 bytes), `g_history.csv` identical (501 lines), all 10 `g_field_*.csv` identical (`runs/gate/result.txt`, 22:06).
- **G2: PASS.** Tier 1 explicit to 0.5 ms, base (g2b) against new (g2n): the series identical (52 lines), the progress lines' step counts identical (4 lines), the end lines identical (worst budget (a) 8.29e-15 in both).

### S2(a), unchanged bit for bit at a cap of 10 μs: PASS

- b10 (base) against n10x (new, first build, the turbulence off), to 10 ms: the series identical (1,002 lines), the step counts identical on all 42 progress lines, the implicit lines identical (21), the end lines identical (1,000 samples, grid to 6.42e-17 s, worst budget (a) 9.95e-14, 0 non-finite).

### K1, the laminar case unchanged: PASS

- **(a) PASS.** Case P 192 columns under the time error at tolerance 1e-6: 271 steps (2 redone on the time error) with and without the turbulence in the error, the last time error 4.8085521668226407e-09 in both (turbulence part 0), every step and the final state identical bit for bit (the program's check).
- **(b) PASS.** `crucible_implicit_prototype 192`, base against new: every line identical but the wall times. (Criterion 1's printed orders are 0.847 and 1.497 in both, so FAIL in both at this inner tolerance; IMPLICIT_PROTOTYPE.md records criterion 1 as FAIL as registered. Not compared here with that record's numbers; unchanged by this work.)

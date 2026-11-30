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

- **n40 stalled** (on the RAM disk; measured from its log): it reached 8.5 ms at 242 s of wall, with 6,613 steps against b10's 2,469 there (corrected at 22:26 from 2,449, which was i10u's), 6,225 of them set by the turbulence's error (turbulence 3.9e-4 to 7.7e-4 against the bulk's 6.8e-6 to 9.4e-6 on the last lines), then printed nothing for the next 281 s, where 8.0 to 8.5 ms had taken 21 s. Stopped by PID at 22:22 (exit 143). So S1 on n40, K2 as registered (to 10 ms) and R2 on n40's settings cannot be judged.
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

### The passing runs (RAM disk, `t1_new` md5 f2780444, the second build)

- **n40x** (item 1 alone, cap 40 μs): reached 10 ms, exit 0. Its first step over the spacing: 11.9067 μs, ending at 3.30786 ms (after sample 329). From about 3.5 ms its step sits at the 40 μs cap (every progress line to 9 ms), with the bulk's time error 8.2e-5 at 10 ms against the tolerance 3e-3: the cap binds again.
- **n40** (items 1 and 2): stalled after 8.5 ms (the fourth amendment); stopped by PID.

### S2(b), unchanged bit for bit until the first step over 10 μs: PASS

- b40 against n40x: identical as text on samples 1 to 329; the first differing sample is 330 (3.30 ms), the first after n40x's first step over the spacing (after sample 329).

### S1, interpolated against landed samples: PASS on n40x; n40 not judged (stalled)

- **n40x against b40, [0.5, 10] ms, 951 samples** (RMS / largest, over b40's RMS magnitude; bars 3e-3 / 2e-2):

  | mdot | F_vac | p0 | p_face | q_wall | q_face (reported) |
  |---|---|---|---|---|---|
  | 8.23e-5 / 5.22e-4 | 5.33e-5 / 2.35e-4 | 4.51e-5 / 2.28e-4 | 1.18e-4 / 2.07e-4 | 1.72e-4 / 4.20e-4 | 2.66e-3 / 5.15e-3 |

  Every judged RMS is at least 17 times under 3e-3 and every largest at least 38 times under 2e-2 (derived). Also met: worst gas budget (a) 1.70e-13 (limit 1e-11); 0 non-finite values in the window (4 p0 at the start, before 0.5 ms, as in every run); the grid 0 s (every sample on the 10 μs grid).
- **n40 against b40** (reported, to 8.5 ms, 801 samples from 0.5 ms): mdot 8.26e-4 / 8.78e-3, F_vac 9.45e-5 / 5.72e-4, p0 4.88e-5 / 6.55e-4, p_face 4.55e-5 / 2.33e-4, q_wall 6.02e-5 / 1.38e-4. It differs from sample 1, since item 2 sets its steps from the start.
- **Against 7.4's e1** (reported; 7eb8956's explicit, an older source), [0.5, 10] ms, mdot RMS / largest: b40 1.26e-3 / 1.51e-2, n40x 1.26e-3 / 1.51e-2, n40 (to 8.5 ms) 6.81e-4 / 7.00e-3. Every other judged observable at most 5.1e-4 largest. The interpolant adds nothing visible against the reference: n40x and b40 share the start-up's 1.6 ms surge error, which sets the largest.

### K2, the turbulence in the time error: the step is smaller, as asked, but the run stalls; item 2 is off by default

- **(a)** n40's accepted steps whose error was the turbulence's: 6,225 of 6,613 to 8.5 ms (94%, derived). The turbulence's error was 3.9e-4 to 7.7e-4 against the bulk's 6.8e-6 to 9.4e-6 on the last progress lines: about 100 times the bulk's (derived).
- **(b), on the span both reach (the fourth amendment):** to 8.5 ms n40 took 6,613 accepted steps, n40x 2,070 (3.2 times, derived); n40 differs from n40x from sample 1. **PASS as amended:** where the turbulence changes fastest, the step is smaller.
- **But n40 stalled after 8.5 ms**, and n40x, the same binary and settings without item 2, ran on to 10 ms. So the stall is item 2's. Its norm (each transported cell's rho omega and rho k + mu omega, every cell alike) lets cells whose turbulence moves far faster than the bulk set the step, and in the lead's second half it drove the step to where no sample was reached in 281 s. Which cells set it is not probed. Inferred, not checked: cells beside the wall functions' prescribed cells, whose rho omega the prescription holds orders above theirs.
- **So `ImplicitControl::turbulenceTimeError` is now off by default** (and tier 1's `CRUCIBLE_T1_TIME_TURBULENCE` defaults to 0). Every check above with the turbulence off ran with `CRUCIBLE_T1_TIME_TURBULENCE=0`, the arithmetic the default now takes (derived from the code). The next step is a print-only probe of the cells that set the turbulence's error, then a norm that does not stall, judged again by K2 to 10 ms.

### M, the load-independent counts (measured; no walls tonight, by the lead's instruction)

| Run | Steps [0.5, 5] ms | Steps [0.5, 10] ms | Inner iterations [0.5, 10] ms (derived from the averages) | p0 evaluations to 10 ms |
|---|---|---|---|---|
| b10 (= n10x, bit for bit) | 1,573 | 2,084 | 11,017 | 1,000 |
| n40x | 1,442 | 1,570 | 11,165 | 503 |
| n40 (stalled after 8.5 ms) | 3,591 | n/a | n/a | n/a |

- **What item 1 buys at a 40 μs cap: 25% fewer steps on [0.5, 10] ms, half the p0 evaluations, and no fewer inner iterations** (derived from the table). From 5 to 10 ms n40x took 128 steps at 27.9 iterations each, b10 511 at 7.9 (derived): **the inner iterations grow about in proportion to the step**, so past 10 μs LU-SGS's convergence, not the cap, sets the cost of a simulated ms.
- The gain on the wall is therefore the per-step costs only (the chemistry hook, the two half sources' refreshes, the time error, the sample), not measured tonight. The timing run is prepared (below).
- 7.1's baseline for the same window (5 November): i10u 1,561 steps on [0.5, 5] ms and 2,061 on [0.5, 10] ms, e1 16,004 and 32,346 (measured then). b10 takes 1,573 and 2,084 on today's source.

### R1, the restart at a 10 μs cap: PASS

- r1a (uninterrupted) against r1b (killed at sample 130 with exit 75, resumed at 2 threads from its checkpoint at 1 ms, 100 samples, 2,904 base steps), to 2 ms, `t1_new` f2780444 (whose default then had item 2 on, so the restart also carries its counts): the state files identical (1,757,416 bytes, holding the BDF2 history), the series identical (202 lines), the end lines identical, and the implicit line at 2 ms identical (3,838 steps, 1.32 inner iterations a step, 82 redone on the time error).
- **The base control (reported) shows the defect the check guards:** r1c against r1d on the base binary (0f330b70), the same kill and restart (from 1 ms, 917 base steps): the state files differ, and the series is identical on samples 1 to 100 and differs from sample 101, the first after the restart (mdot largest 9.2e-5 of its RMS to 2 ms). Its first resumed step was backward Euler.

### R2, the restart in the passing regime: PASS

- n40x (with `CRUCIBLE_STATE_OUT`) against r2b, the turbulence off (the fourth amendment): k = 329, so K = 380; r2b was killed at sample 380 and resumed at 2 threads from its checkpoint at 3.5309 ms (353 samples, 1,941 base steps: written at the end of a step that had passed samples 351 to 353), to 10 ms. The state files identical (1,757,416 bytes), the series identical (1,002 lines), the end lines identical, and the implicit line at 10 ms identical (2,108 steps, 6.09 inner iterations a step, 102 redone).

### The merged build (this work rebased on main at 22:26, item 2 off by default; RAM disk, -j 4, no warnings)

- Tier 1 md5 b177aa10. m40 (cap 40 μs, to 4 ms, no `CRUCIBLE_T1_TIME_TURBULENCE`) against n40x: identical as text on samples 1 to 397, with the same first step over the spacing (after sample 329); they part at sample 398, inside m40's last step, which its end at 4 ms cut to 29.1 μs where n40x took 40 μs (the counts at 4 ms are the same, 1,955 steps). So the default is the checked arithmetic, and the merge changes nothing before the end's landing (measured).
- **A limit this shows** (derived): with passing steps, the run's end is an event, so the samples in the last step before it depend on `CRUCIBLE_T1_END`. A run extended across a restart (RESTART.md allows it) is then bit for bit the uninterrupted run to the new end only if the old end fell on a step end that run took anyway. With landed steps (a cap of at most 10 μs, every end on the sample grid) nothing changes.
- K1(a) on the merged prototype: PASS (the same line).
- **The final rebase** (onto main 572e599 at 22:31; one conflict, SPEED_PLAN.md's lever table, resolved by keeping main's tables and spray rows and this work's lever I row) was built on the RAM disk at 22:33: exit 0, no warnings; tier 1 md5 bcfe09c2, prototype db38baa6, chamber_study e5a4b7b9; K1(a) PASS on it. No tier-1 run on it: main's chemistry routes are now on by default in tier 1, so its series would not be comparable bit for bit with tonight's.

### K1, the laminar case unchanged: PASS

- **(a) PASS.** Case P 192 columns under the time error at tolerance 1e-6: 271 steps (2 redone on the time error) with and without the turbulence in the error, the last time error 4.8085521668226407e-09 in both (turbulence part 0), every step and the final state identical bit for bit (the program's check).
- **(b) PASS.** `crucible_implicit_prototype 192`, base against new: every line identical but the wall times. (Criterion 1's printed orders are 0.847 and 1.497 in both, so FAIL in both at this inner tolerance; IMPLICIT_PROTOTYPE.md records criterion 1 as FAIL as registered. Not compared here with that record's numbers; unchanged by this work.)

## Part 2: the inner iterations, a parallel smoother, K2's stall (criteria written 29 November, about 22:40 CST, before the code; built on the Mac's editor only, NOT built or run until backhouse returns)

Asked by the lead at 22:35 after M's counts. Every candidate sits behind a switch, off by default, so the checked default path is unchanged; each check below names the run that judges it. Runs as tonight's: tier 1 development, base mesh, one thread, n40x's settings (cap 40 μs, time tolerance 3e-3, inner tolerance 8.975e-5, at most 400 inner iterations, pseudo CFL 3, extrapolated first iterate, the turbulence off in the time error) to 10 ms, unless stated.

### What the counts already say (measured, tonight's progress lines)

- **The turbulence's defect sets the inner iterations.** On every progress line of the lead's second half the bulk's defect ends 2 to 3 orders under the inner tolerance and the turbulence's just under it: b10 at 10 ms, bulk 1.96e-7 and turbulence 8.74e-5 against 8.975e-5; n40x at 10 ms, 4.82e-7 and 8.94e-5 after 28 iterations. So each candidate is judged by the total inner iterations, which the turbulence sets.
- 28 iterations from a bulk first defect of 1.24e-4 to a turbulence defect of 8.9e-5 is a slow contraction (the turbulence's first defect is not printed; the probe below adds it).

### D, K2's stall after 8.5 ms: the diagnosis by reading (not run)

- **Mechanism (inferred from the code):**
  1. Item 2 took rho k and rho omega per cell over the cell's own values, every cell alike (`Flow::implicitStep`'s time error).
  2. The step's rho k and rho omega are the last iterate's, so their increment carries the inner iteration's unconverged part.
  3. The inner loop bounds that part only in its own norm: a volume-weighted RMS over the transported cells, over the RMS of rho k and rho omega there, at 8.975e-5. In a cell whose rho omega is far below that RMS, or whose volume is small (the thin nozzle), the unconverged part can be a large fraction of its own rho omega, and it does not shrink with the step.
  4. So the per-cell turbulence error has a floor that does not fall with h, and the controller, which takes the error to fall as h^2, cuts h without end.
- **Evidence in n40's lines (measured):** at 8.0 ms, step 2.77 μs, turbulence error 3.76e-4; at 8.5 ms, step 1.03 μs, error 7.74e-4. The error grew while the step fell 2.7 times, where an h^2 error would have fallen 7.3 times (derived). n40's inner iterations were 1.1 to 2.1 a step against b10's 3 to 5: by the loop's own norm the small steps converged at once, so the floor is not the loop's to remove.
- **The fix, F2:** the turbulence's time error in the inner loop's own norm: the volume-weighted RMS over the transported cells of the increment less the predictor, over the RMS of rho k and of rho omega there (the stopping rule's scales). Its floor is then about the inner tolerance, 8.975e-5, which is 3% of the time tolerance (derived), so it cannot drive the step down alone. What it gives up: a single thin cell no longer sets the step; the omega guard and the redo of unconverged steps (7.4) stay for that case.
- **Built (not compiled):** `ImplicitControl::turbulenceTimeError` becomes a mode: off (the default), cell (item 2 as checked tonight), rms (F2); tier 1's `CRUCIBLE_T1_TIME_TURBULENCE` = 0, 1, 2. And a print-only probe on the progress line: the cell with the largest share of the cell norm's sum, with its volume over the mean volume, its rho omega over the transported RMS, and whether a face neighbour is a wall-function cell; and the turbulence's first defect.
- **Check P, the probe's prediction (registered now, before the probe runs):** on n40's settings (mode cell) to 8.5 ms, on each of the 8 progress lines from 5.0 to 8.5 ms the probed cell has rho omega under 1e-2 of the transported RMS or volume under 1e-2 of the mean. Pass on all 8 lines; otherwise the diagnosis is wrong, and K2' is not read as F2's proof.
- **Check K2' (F2):** mode rms, cap 40 μs, to 10 ms. (a) It reaches 10 ms with at most 2 times n40x's accepted steps there (2,108); (b) at least n40x's steps over [0.5, 10] ms (by construction; checked); (c) against b40 over [0.5, 10] ms, S1's bars on mdot, F_vac, p0, p_face, q_wall (RMS 3e-3, largest 2e-2); (d) budget (a) at most 1e-11. PASS needs all four; F2 then may become the default by a later commit, and stays off until then.

### I, fewer inner iterations per step

Judged on tier 1 at n40x's settings, each candidate alone, against n40x. The work is the total inner iterations over [0.5, 10] ms, accepted and rejected attempts together (the progress line gains the rejected attempts' iterations).
- **I1, the pseudo-time schedule (switched evolution relaxation):** each inner iteration's pseudo CFL is c_m = min(c_max, c_0 max(1, d_0 / d_m)), d the larger of the bulk's and the turbulence's defects, c_0 the run's pseudo CFL (3). The diagonal's pseudo-time term (1/c) sum(l) then fades as the defect falls, leaving LU-SGS on the physical-time system. Switch: `ImplicitControl::pseudoCflMax` (0, off; tier 1 `CRUCIBLE_T1_PSEUDO_MAX`, judged at 1e3).
- **I2, a second-order first iterate:** the quadratic through the last two increments, U^n + w D_n + h (h + h_n) / (h_n + h_(n-1)) (D_n / h_n - D_(n-1) / h_(n-1)), in each cell where it is admissible (the linear one, U^n + w D_n, elsewhere, on a retry, and while the history is one step deep). The previous-previous increment and its step join the checkpoint (version 3). Switch: `ImplicitControl::predictorOrder` (1, today's; tier 1 `CRUCIBLE_T1_PREDICTOR`, judged at 2).
- **I3, Anderson acceleration:** designed, not built tonight (below, *Not built*).
- **Check I (each of I1, I2):** PASS if (a) the total inner iterations over [0.5, 10] ms are at most 0.8 times n40x's (a cut of at least 20%); (b) its series against n40x over [0.5, 10] ms within S1's bars (RMS 3e-3, largest 2e-2) on the five observables; (c) it reaches 10 ms with budget (a) at most 1e-11 and no non-finite sample in the window. (a) alone failing with (b) and (c) met is reported as "no gain", not a failure of the code.
- **Check I0 (each switch off is the old path):** n40x's settings on the new build, all switches off: the series identical to n40x's (`cmp`), and S2(a)'s pair again (b10 against the new build at a 10 μs cap): identical.

### S, a smoother that is not sequential (for the device)

- **Built (not compiled):** `ImplicitControl::smoother`: LU-SGS (the default), red-black (symmetric two-colour Gauss-Seidel on the same per-cell block: each cell solved with all four neighbours' current increments, the cells of one colour independent, so all of a colour at once on the device), Jacobi (every cell from its neighbours' previous increments). `ImplicitControl::smootherSweeps` passes per inner iteration (red-black: one red and one black pass a sweep; default 2, about LU-SGS's neighbour work per cell twice over). Tier 1 `CRUCIBLE_T1_SMOOTHER` = lusgs, rb[:sweeps], jacobi[:sweeps]; the prototype's 5th argument the same.
- **Check S-P (the same steps):** case P, 192 columns, the criterion-1 ladder (fixed steps), inner tolerance 1e-11, for rb:2 and jacobi:4 against LU-SGS. Reported: inner iterations per step at each step size, and their ratio to LU-SGS's. PASS (correctness): at every step size the error against the explicit reference within 1e-3 relative of LU-SGS's (the same equations at the same inner tolerance), budgets within 1e-11, no rejected step left unrecovered.
- **Check S-T (tier 1):** rb:2 at n40x's settings to 10 ms. Reported: total inner iterations over [0.5, 10] ms against n40x's. PASS (correctness): the series against n40x within S1's bars, budget (a) at most 1e-11, 10 ms reached.
- No gain bar: the device's choice between the wavefront LU-SGS and red-black is by wall on the card (GPU_PORT.md).

### Not built tonight

- **I3, Anderson acceleration (designed):** depth 4 over the transported fields (bulk, species, rho k, rho omega, every cell), after each damped update: the candidate is the least-squares mix of the last five iterates' updates (the standard type-II form), taken in a cell only where the cell is admissible, the plain update elsewhere; restarted on a rejected attempt. Its check would be check I's.

### Part 2's notes after the code was written (22:45 CST; wording and one added check, before anything is built)

- **Wording:** the red-black smoother as written is a two-colour Gauss-Seidel (`sweeps` passes of red then black), not the symmetric form named in *S* above: a symmetric red, black, black, red repeats the black pass on unchanged inputs (derived), so it buys nothing. The checks are unchanged.
- **Check R3 (added; the checkpoint is now version 3):** R2's kill and resume with I2 on (`CRUCIBLE_T1_PREDICTOR=2`, n40x's settings otherwise; K from that run's first step over the spacing as R2's). PASS as R2: the state files, the series and the end lines identical. Without the increment before the last in the checkpoint, the resumed first iterate would differ.
- **Tonight's references are partly gone:** n40x's series was on the RAM disk, which the disk repair wipes. So check I0 reruns n40x on the second build (f2780444, on the old disk, deterministic) beside the part-2 build, and every part-2 check compares against that rerun. b10 and b40 are on the old disk.
- **The runs are prepared, not launched:** `implicit_tier1/part2.sh` (build at -j 4, then one run at a time: I0, P, K2', I1, I2, R3, S-P, S-T), about 25 minutes at tonight's pace (guessed from n40x's 90 s to 10 ms on the quiet RAM disk and n40's 4 min to 8.5 ms).

## Part 3: the passing samples' rates from the interpolated integrals (criteria written 29 November, about 22:55 CST, before the code; for after runfail's period-mean port)

Why: runfail's port (branch `worktree-agent-acde165d63993f6b9`, 4a4406a, not built) makes `sample()` return each boundary rate as its mean since the last call, from the composite's booked integrals (`Amr::measurements`, `periodMean`). The passing branch calls `sample()` only at step ends that reach a sample, so a mean placed at a step end would cover the whole last step (up to 40 μs) and lag by about half of it: first order in time, where the interpolant is second order (derived).

- **The design.** In passing mode each sampled step end also keeps the composite's integrals (outlet mass, the inlet's momentum, the wall's and body's axial impulse, the wall and plate heat). Each emitted sample takes its rates as `periodMean(now, last emitted)`: `now` is the step end's composite when the step ended on the sample, or the integrals of the quadratic through the last three sampled ends at t_s when it passed it; `last emitted` is the previous sample's (both in the driver's checkpoint). The series' rate columns are then each period's mean to the interpolant's order, and their sum over the periods telescopes to the booked integral at the last sample. The state columns (p0, p_face, the liquid) and the spray's part of F_vac stay the interpolated point values of item 1. Landed samples after landed samples are `periodMean` of the same two composites as `sample()`'s own, so they are the same numbers bit for bit.
- **The code** is its own commit on a branch from runfail's tip (`implicit-period-mean`), to be rebased onto main once runfail's port lands, then built and run. Not built tonight.

### Checks (after runfail's port is on main; the build "pm" is main with this commit, "rf" main without it)

- **S2'(a), landed runs untouched:** a cap of 10 μs (n10x's settings) to 10 ms, rf against pm: the series `cmp`-identical.
- **S2'(b), passing runs untouched before their first step over 10 μs:** n40x's settings, rf against pm: identical as text on every sample before the first step over the spacing (the line "after sample k": samples 1 to k).
- **S1', the interpolated period means against landed ones:** pm's passing run (n40x's settings) against pm's landed run (cap 10 μs) over [0.5, 10] ms: S1's bars (RMS 3e-3, largest 2e-2) on mdot, F_vac, p0, p_face, q_wall.
- **P2', the series telescopes:** on pm's passing run the end line's "series against the booked integrals" (runfail's P2 print) has relative differences at most 1e-12 for the outlet mass and the hot-gas wall heat (the last sample at 10 ms ends a step, so its integrals are booked; derived). On rf's passing run the same figures are reported, not judged.
- **A note for runfail's own S2 amendment (not judged here):** a 1e-12 bar on the rate columns between last-step rates and period means holds where one implicit step makes a sample (the lead's second half at a 10 μs cap), but not in the start-up, where the implicit steps are 0.3 to 3 μs (several a sample) and a period mean differs from the last step's rate by the rate's change over the period (derived from tonight's step counts: 538 steps in the first 0.5 ms).

### Part 3, amended after reading runfail's code and before anything is built (29 November, about 22:55 CST)

- **Runfail's `sample()` already leaves the passing branch alone:** with a cap over 10 μs it returns the step end's own rates, not a mean since the last call (its comment hands the passing period means to this work). So on rf a passing run's landed samples carry last-step rates, and on pm they carry period means: the two differ from the start-up's first sample with several steps, and **S2'(b) as written cannot hold**.
- **S2'(b) is replaced:** pm's passing run (n40x's settings) against pm's landed run at a 10 μs cap: identical as text on samples 1 to k, k from the passing run's "after sample k". Before its first step over 10 μs a cap-40 run takes the cap-10 run's steps (b40 and b10 tonight: identical on samples 1 to 333, parting at 334, 3.34 ms, from the series files' first differing line; n40x's k was 329), and pm's landed samples after landed samples are the landed run's numbers (part 3's design). If k is 334 or more, the comparison runs to sample 333 and says so.
- The code is commit eba334c on branch `implicit-period-mean` (from runfail's 1640586). Not built.

### Part 2, two more candidates for check I (registered 29 November, about 23:00 CST, before their code; the lead's 22:58 message)

- **I3, Anderson acceleration (now to be coded as designed above):** `ImplicitControl::andersonDepth` (0 off; tier 1 `CRUCIBLE_T1_ANDERSON`, judged at 4). After each damped update, with at least two iterates stored, the next iterate is the type-II Anderson mix g_m - sum_i gamma_i (g_(i+1) - g_i), gamma the least-squares fit of the residual f = g - x (x the iterate before the update, g after it) over the last depth differences, in the defect's weights (each cell's volume over the squared scales: the bulk's four, rho's for the species, the transported RMS for rho k and rho omega; a wall-function cell's turbulence weight 0), by the normal equations with a ridge of 1e-12 of their trace. A cell takes the mix only where it is admissible (rho k floored at 0, a wall-function cell's turbulence kept), else the plain update; a singular or non-finite fit skips the mix for that iteration; the history restarts with each attempt.
- **I4, the turbulence's own relaxation:** `ImplicitControl::turbulenceRelaxation` (0, off: today's one damping factor for the whole cell, so a cell whose rho omega must fall by more than half holds back its bulk update too). Above 0: each cell's bulk and species update is damped alone (density at most halved, halving until admissible with the turbulence as it was), then its rho k and rho omega update, scaled by the relaxation, is damped alone (rho omega at most halved, rho k floored at 0, halving until admissible with the new bulk). Tier 1 `CRUCIBLE_T1_TURBULENCE_RELAX`; judged at 1 (the separate damping alone), reported at 1.5 (over-relaxed).
- **Check I applies to each** (at least 20% fewer total inner iterations over [0.5, 10] ms than x40, the series within S1's bars against x40, 10 ms reached with budget (a) at most 1e-11). Both join `part2.sh`; both off by default, so check I0 covers them.

### Part 2's code read line by line against LU-SGS and the checkpoint path (29 November, about 23:05 CST; not built)

- **The smoothers solve LU-SGS's own system.** LU-SGS's forward sweep is D dU*_q = b_q - sum over the lower faces of A_qp dU*_p, and its backward dU_q = dU*_q - D^-1 sum over the upper faces of A_qp dU_p, with A_qp du = (J_S(U_p) du - l du) / 2 - l_v du and S the area vector out of q (-axialArea(i, j) and -radialAreaVector(i, j) below, +axialArea(i + 1, j) and +radialAreaVector(i, j + 1) above; `implicitSweeps`). Red-black and Jacobi take D dU_q = b_q - sum over all four faces of the same A_qp dU_p, with the same face rates, viscous rates, area vectors and boundary omissions (no neighbour past i = 0, i = nz - 1, j = 0, j = nr - 1), and the same D. So they iterate on (D + L + U) dU = b, which LU-SGS factors approximately as (D + L) D^-1 (D + U); the outer dual-time iteration converges to the same step either way (its defect is the full residual's).
- **A risk for Jacobi, derived, not measured:** with |J_S| at most l, each A_qp has norm up to l + l_v, while D carries (1/2 + 1/c) l + (1 + 2/c) l_v per face, 0.83 l at the tier-1 pseudo CFL of 3. So point Jacobi is not diagonally dominant in the inviscid limit and may diverge inside a step; red-black Gauss-Seidel uses the newest neighbours and is the likelier device smoother. Check S-P measures both.
- **I2 and the restart:** after an accepted step, the swap leaves the increment before the last in `implicitDelta_`, valid (history depth 2) only when that step had a history itself; nothing writes `implicitDelta_` between steps (`Amr::implicitStep` and `ReactingFlow::implicitStep` only call `Flow::implicitStep`; an explicit step in between breaks the history by its step count). Within a step it is read only before the first defect overwrites it, and only on attempt 0 (a rejected attempt 0 may have overwritten it, so later attempts take the linear predictor). The checkpoint now carries it, its step and the depth, so a restart takes the same first iterate (R3).
- **The default path:** every switch off leaves the arithmetic of the checked step: the linear predictor's sums are formed as before and the quadratic's term is added only when taken; the pseudo CFL and the LU-SGS sweeps are as before; the turbulence's time error is skipped in mode off; I3 and I4 are skipped at 0. Check I0 measures it.

### Part 2, amended before any part-2 run (29 November, about 23:00 CST, at the all-clear)

- **The references move to main's own build.** Since tonight's checks main has gained changes that move tier 1's series by design: the chemistry routes I and P on by default in tier 1 (16ef4c3) and the transport floor below 300 K (cc91307), both acting in the lead's cold gas. So a part-2 build with every switch off cannot equal x40 (f2780444) as text, for reasons that are not part 2's.
- **So:** the reference build "m" is main at 8b3a6cb, the commit part 2 is rebased on, built beside it. Every part-2 comparison registered against x40, b40 or b10 is made against m's run at the same settings instead: **m40** (cap 40 μs, the turbulence off) in place of x40, and **m10** (cap 10 μs) in place of b10 and b40 (a landed run). I0 is then p40 against m40 and p10 against m10, `cmp`-identical. K2'(c) and check I's series bars are against m10 and m40 as before. The bars do not change.
- x40 on f2780444 is still run, as a report: how far main's changes since tonight's checks have moved the n40x series (against m40).

## Part 2's results (backhouse's RAM disk after the all-clear, from 22:59 CST; one run at a time, one thread; measured unless labelled)

Builds at -j 4, no warnings: part 2 (this branch on main 8b3a6cb) tier 1 md5 1bdaadc2; main's reference 6caa5e61; x40's f2780444 (tonight's second build, on the old disk).

### I0, every switch off is the checked path: PASS

- p40 against m40 (cap 40 μs, the turbulence off): the series identical (1,002 lines), the implicit line at 10 ms identical (2,117 steps, 5.32 inner iterations a step, 87 redone).
- p10 against m10 (cap 10 μs): the series identical (1,002 lines).
- Reported: x40 (tonight's binary) against m40 over [0.5, 10] ms, so what main's changes since tonight's checks did to the n40x series: first difference at sample 9 (0.09 ms); RMS at most 5.95e-5 (mdot), largest 8.40e-4 (mdot at 3.13 ms); q_face 5.2e-4 / 4.0e-3.
- The work baseline on p40, to 10 ms: 11,257 inner iterations on accepted steps and 479 on rejected attempts. Its last step's first turbulence defect was 0.131 against the inner tolerance 8.975e-5, 3.2 decades to converge (derived).

### Check P, the probe's prediction: FAIL, so the diagnosis D is wrong as stated

- pP (mode cell, cap 40 μs, to 8.5 ms) on the 8 progress lines from 5.0 to 8.5 ms (registered bar: on every line, the probed cell's rho omega under 1e-2 of the RMS or its volume under 1e-2 of the mean):

  | t (ms) | probed cell (i, j) | share of the sum | volume / mean | rho omega / RMS | beside a wall-function cell |
  |---|---|---|---|---|---|
  | 5.0 | 586 (36, 10) | 0.269 | 0.102 | 1.01 | no |
  | 5.5 | 602 (37, 10) | 0.192 | 0.117 | 0.815 | no |
  | 6.0 | 618 (38, 10) | 0.091 | 0.134 | 0.651 | no |
  | 6.5 | 602 (37, 10) | 0.192 | 0.117 | 0.809 | no |
  | 7.0 | 602 (37, 10) | 0.205 | 0.117 | 0.814 | no |
  | 7.5 | 602 (37, 10) | 0.256 | 0.117 | 0.818 | no |
  | 8.0 | 586 (36, 10) | 0.197 | 0.102 | 1.02 | no |
  | 8.5 | 3 (0, 3) | 0.110 | 0.078 | 25.6 | no |

  (i, j) derived from the cell index, q = 16 i + j. **No line meets the bar.** The cells that set the per-cell error are ordinary in volume and in rho omega, away from the walls, and no single cell dominates (shares 0.09 to 0.27). So the thin-cell floor of D's step 3 is not what sets the error, and K2' below is not read as F2's proof.
- What the probe does show (measured): from 5 to 8 ms the error sits in one place, cells (36 to 38, 10) at mid radius (j = 10 of 16), about a quarter of the base's 149 columns from the face, and the turbulence's error stays at 1.8e-4 to 7.2e-4 while the bulk's is 1.6e-6 to 1.1e-5. Inferred, not checked: a turbulence feature there (a shear layer or a k-omega front) whose transport increments are not smooth from step to step.
- The cost (measured on pP's lines): by 8.5 ms 18,781 inner iterations went into rejected attempts, against 10,912 on accepted steps; 536 steps were redone on the time error.
- On this build pP passed 8.5 ms's line normally (its end), where tonight's n40 stalled on f2780444; whether it stalls after 8.5 ms is not tested here (pP ends at 8.5 ms).

### K2', F2 (the turbulence's time error in the inner loop's norm): FAIL on (a)

- pK (mode rms, cap 40 μs) to 10 ms, against the registered bars (the references per the amendment):
  - **(a) FAIL:** 5,218 accepted steps to 10 ms, against at most 2 times m40's 2,117 (4,234). 4,837 of them (93%, derived) were set by the turbulence's error, which was 1.25e-3 at 10 ms in this norm against the bulk's 3.4e-6.
  - (b) met: 4,235 steps over [0.5, 10] ms against m40's 1,579 (derived from the lines at 0.5 and 10 ms).
  - (c) met: against m10 over [0.5, 10] ms, RMS at most 6.03e-4 (mdot) and largest at most 8.91e-3 (mdot at 1.60 ms); F_vac 5.3e-5 / 3.4e-4, p0 2.1e-5 / 2.2e-4, p_face 3.1e-5 / 1.4e-4, q_wall 3.9e-5 / 9.1e-5.
  - (d) met: worst budget (a) 1.45e-13; 10 ms reached, 0 non-finite values.
- So in the inner loop's own norm the turbulence still changes far faster than the bulk (1.25e-3 against 3.4e-6), and it is not a floor: it is 14 times the inner tolerance (derived). With check P's failure, the stall's cause is not the norm. What the two runs do show is that rho k and rho omega, as the step's transport increments measure them, vary over a 40 μs step far more than the bulk. Whether that variation is the turbulence's real time scale (then a turbulence-limited step is right, and costs about 2.5 times the steps) or the split sources' interplay with the transport increment is not settled tonight.
- The work, total inner iterations over [0.5, 10] ms (accepted plus rejected attempts, derived from the lines at 0.5 and 10 ms): p40 10,021; pK 18,119.
- Item 2 stays off by default.

### Check I, fewer inner iterations: I3 (Anderson) PASSES; I1, I2 and I4 do not reach the 20% bar

Work = inner iterations over [0.5, 10] ms, accepted plus rejected attempts, from each run's lines at 0.5 and 10 ms (derived); n40x's settings on the part-2 build; the series against m40 over [0.5, 10] ms (bars RMS 3e-3, largest 2e-2).

| Run | Work | Against p40's 10,021 | Steps to 10 ms | Series against m40: worst RMS / worst largest | Budget (a) | Check I |
|---|---|---|---|---|---|---|
| p40 (all off) | 10,021 | 1 | 2,117 | identical | 9.5e-14 | (baseline) |
| pI1, pseudo-CFL schedule to 1e3 | 8,312 | 0.829 | 2,095 | 3.3e-5 / 4.3e-4 (mdot) | 9.5e-14 | **no gain** (17% cut; (b), (c) met) |
| pI2, second-order first iterate | 9,660 | 0.964 | 2,088 | 5.3e-5 (q_wall) / 5.2e-4 (mdot) | 7.5e-14 | **no gain** (4% cut; (b), (c) met) |
| **pI3, Anderson, depth 4** | **6,687** | **0.667** | 2,083 | 5.1e-5 / 6.2e-4 (mdot) | 1.2e-13 | **PASS** (33% cut) |
| pI4, the turbulence's own damping at 1 | 10,021 | 1 | 2,117 | identical to m40 | 9.5e-14 | **no gain** (0%) |
| pI4b, the same over-relaxed at 1.5 (reported) | 8,376 | 0.836 | 2,110 | 1.1e-4 / 9.4e-4 (mdot) | 8.7e-14 | (reported) |

- **pI4 is m40 to the bit:** with a relaxation of 1 the separate damping gives the joint damping's numbers wherever no damping binds (derived from the code), so in this run the damping never bound. The slow turbulence convergence is therefore not the damping's: it is LU-SGS's contraction on rho k and rho omega.
- **Anderson cuts the work a third** at no visible cost to the series. Its mix applies to every transported field; I1 and I3 together were not run.
- All five reached 10 ms with no non-finite sample in the window.

### R3, the restart with the second-order first iterate: PASS

- pI2 (with `CRUCIBLE_STATE_OUT`) against r3b, killed at sample 380 (k 329) and resumed at 2 threads from 3.53092 ms (353 samples, 1,926 base steps): the state files identical (2,062,592 bytes, the increment before the last in them), the series identical, the end lines identical.

### S-P and S-T, the smoothers that are not sequential: PASS (correctness); red-black costs LU-SGS's inner iterations on tier 1

- **S-P** (case P, 192 columns, the criterion-1 ladder's fixed steps, inner tolerance 1e-11): at every step size the error against the explicit reference is the same to the 5 printed digits for LU-SGS, red-black (2 sweeps) and Jacobi (4 sweeps): 1.6904e-1, 1.2891e-1, 7.1685e-2, 2.5404e-2, 7.0831e-3, 1.8389e-3. Budgets at most 2.5e-15; no rejected step; one step at acoustic CFL 8 ended at the 400-iteration limit in all three (the fixed-step mode takes it). Criterion 1's order is the same FAIL in all three (0.847, 1.497), as on the base binary. **PASS.**
  - Inner iterations per step against LU-SGS's, from CFL 8 down to 0.25: red-black 1.07, 1.03, 1.24, 1.29, 1.30, 1.08; Jacobi 1.04, 1.02, 1.01, 1.00, 0.99, 0.98 (derived). Jacobi's feared divergence (the derived risk above) did not show on this inviscid case with 2 rows; its 4 sweeps do about 4 times LU-SGS's neighbour products per iteration, red-black's 2 about twice (derived).
- **S-T** (pS: red-black, 2 sweeps, n40x's settings, to 10 ms): work 9,878 inner iterations over [0.5, 10] ms against p40's 10,021 (0.986, derived); the series against m40 within RMS 2.9e-5 and largest 3.1e-4 (mdot); worst budget (a) 1.53e-13; 10 ms reached, 0 non-finite values. **PASS** (correctness); no gain bar was set.
- So on tier 1's lead a two-colour Gauss-Seidel converges as fast per iteration as LU-SGS's sequential sweeps (measured), at about twice the neighbour work per iteration (derived). For the device that is the parallel smoother to try first against the wavefront LU-SGS (GPU_PORT.md).

### Part 2 in one place

- PASS: I0, R3, I3 (Anderson: a third fewer inner iterations), S-P, S-T. FAIL as registered: P (the diagnosis of K2's stall), K2' (F2 still sets 93% of the steps). No gain at the 20% bar: I1 (17%), I2 (4%), I4 (0%; 16% over-relaxed at 1.5, reported).
- Every switch stays off by default. Anderson is the candidate to turn on, after its own restart check (its history is restarted at each attempt and lives only inside a step, so a restart cannot see it; derived from the code, not run).

### R1, R2, R3 and K1 again after the rebase onto main a45dad7 (runfail's period means and energy flows; checkpoint version 3): PASS

`implicit_tier1/rchecks.sh`, backhouse's RAM disk, 23:18 to 23:25 CST, tier 1 md5 4519d095, no warnings; n40x's settings (the turbulence off) unless stated; each B killed at its sample K and resumed at 2 threads:
- R1 (cap 10 μs, to 2 ms, killed at 130, resumed from 1 ms, 917 base steps): the state files identical (2,062,624 bytes), the series identical (202 lines), the end lines identical.
- R2 (cap 40 μs, to 10 ms, k 329, killed at 380, resumed from 3.53096 ms, 1,955 base steps): state, series (1,002 lines) and end lines identical.
- R3 (R2 with the second-order first iterate, resumed from 3.53092 ms, 1,926 base steps): state, series (1,002 lines) and end lines identical.
- K1(a): PASS (case P under the time error, with and without the turbulence in it, bit for bit).

## Part 3 on main, and Anderson's restart check and default (worker implicit2; registered 29 November, about 23:32 CST, before any build or run of this)

- **Part 3's code** (eba334c) cherry-picked onto main ade40d4 with no conflict. Tier 1's checkpoint gains `books` and `lastEmitted` (the passing samples' period means), so **the checkpoint is now version 4** (tests/checkpoint_file.hpp; a version 3 file is refused by name). Builds: "rf" is main ade40d4, "pm" is this branch. Part 3's checks are judged as registered above (S2'(a), S2'(b) as amended, S1', P2'), unchanged. Runs: `implicit_tier1/part3b.sh`, backhouse's RAM disk `/dev/shm/n29_implicit2`, one at a time in an attached session.
- **R4, the restart with Anderson on** (on pm, so the same pair also restarts part 3's books in the passing regime): R2's pair with `CRUCIBLE_T1_ANDERSON=4`, n40x's settings (the turbulence off), to 10 ms. a40 uninterrupted with `CRUCIBLE_STATE_OUT`; a40b killed at K = 50 ceil(k / 50) + 30 (k from a40's "after sample k") and resumed at 2 threads from its checkpoint before K. **Pass:** the state files `cmp`-identical, the series `cmp`-identical, the end lines identical, and a40b printing its restart. Anderson's history (`andersonX_`, `andersonG_`, `andersonWeight_`) is assigned afresh at the start of each attempt in `Flow::implicitStep` and is not in the checkpoint; that it needs no checkpoint field is derived from the code, and R4 is the test of it.
- **A, Anderson on by default** (coded only if R4 passes, after its result). `ImplicitControl::andersonDepth` defaults to 4 (from 0) and tier 1's `CRUCIBLE_T1_ANDERSON` defaults to 4 (0 turns it off). Build "ad" = pm with that change. **Pass**, all three:
  - (a) the explicit path unchanged: tier 1's explicit development (no `CRUCIBLE_T1_IMPLICIT`) to 0.5 ms, pm against ad: the series `cmp`-identical and the end lines identical.
  - (b) the Anderson-off path unchanged: ad with `CRUCIBLE_T1_ANDERSON=0` at pm40's settings against pm40: the series `cmp`-identical and the end lines identical.
  - (c) the default is I3's setting: ad with no `CRUCIBLE_T1_ANDERSON` at pm40's settings against a40: the series `cmp`-identical and the end lines identical.
  - Reported, not judged: K1(a) on ad (the implicit prototype's case P under the time error, which now takes Anderson by default too).

## Part 3's results (backhouse's RAM disk, `/dev/shm/n29_implicit2/p3`, from 23:32 CST; one run at a time, one thread; measured unless labelled)

Builds at -j 4, no warnings: rf (main ade40d4) tier 1 md5 4eb4fa15; pm (this branch, part 3, checkpoint version 4) faf8703a. Every run n40x's settings (the turbulence off) to 10 ms, at the cap stated; each reached 10 ms with exit 0.

- **S2'(a), landed runs untouched: PASS.** rf10 against pm10 (cap 10 μs): the series `cmp`-identical (1,002 lines), the end lines identical.
- **S2'(b) as amended, passing runs untouched before their first step over 10 μs: PASS.** pm40's first step over the spacing: 11.7023 μs, ending at 3.30755 ms (after sample 329), so k = 329. pm40 against pm10: identical as text on samples 1 to 329; the first differing sample is 330 (3.30 ms).
- **S1', the interpolated period means against landed ones: PASS.** pm40 against pm10 over [0.5, 10] ms, 951 samples (RMS / largest, over pm10's RMS magnitude; bars 3e-3 / 2e-2):

  | mdot | F_vac | p0 | p_face | q_wall | q_face (reported) |
  |---|---|---|---|---|---|
  | 4.27e-4 / 1.76e-3 | 3.21e-4 / 1.29e-3 | 3.76e-5 / 2.31e-4 | 1.19e-4 / 1.99e-4 | 1.10e-3 / 2.87e-3 | 2.35e-3 / 3.44e-3 |

  Every judged RMS at least 2.7 times under its bar and every largest at least 6.9 times under (derived). 0 non-finite values in the window for pm40. Against item 1's S1 (point rates, n40x against b40) the rate columns' differences are larger, mdot RMS 5.2 times and q_wall's 6.4 times (derived from the two tables): a period mean over one 10 μs sample from a quadratic through step ends 40 μs apart carries the integral's interpolation error divided by the 10 μs period, about h / 10 μs = 4 times the point rate's (derived, an order estimate). The state columns (p0, p_face) are item 1's point values and moved little (p0 RMS 3.8e-5 against 4.5e-5).
- **P2', the series telescopes: PASS.** pm40's end line "the series against the booked integrals (samples interpolated between step ends)": outlet mass relative difference 0, hot-gas wall heat 2.1e-16 (bar 1e-12). Reported: pm10 and rf10 (landed) 0 and 6.3e-16; rf40 (passing, last-step rates at the step ends) 7.7e-5 and 2.4e-4, the error part 3 removes. The judge's whole output: `implicit_tier1/part3b_judge_2026-11-29.txt`.
- Also on pm40: worst budget (a) 9.53e-14 (limit 1e-11), the grid 0 s, 1,000 samples; inner iterations to 10 ms 11,257 accepted and 479 on rejected attempts, identical to p40's tonight (part 3 changes only the series' rate columns, not the steps; derived from the code, and the counts agree).
- **R4, the restart with Anderson on (and part 3's books): PASS.** a40 (pm, `CRUCIBLE_T1_ANDERSON=4`, with `CRUCIBLE_STATE_OUT`) against a40b: k = 329, so K = 380; a40b was killed at sample 380 (exit 75) and resumed at 2 threads from its checkpoint at 3.53165 ms (353 samples, 1,921 base steps), to 10 ms. The state files identical (2,062,624 bytes, the same size as version 3's: Anderson adds nothing to Flow's checkpoint), the series identical (1,002 lines), the end lines identical, and the implicit line at 10 ms identical (2,083 steps, 3.71 inner iterations a step, 85 redone on the time error; 7,723 inner iterations on accepted steps and 313 on rejected attempts to 10 ms). a40's P2' figures: 0 and 0. Anderson's history needs no checkpoint field, as derived.

### Check A, Anderson on by default: PASS (backhouse's RAM disk, 23:40 to 23:43 CST; measured)

Build ad (this branch at 38c0a48, the default flipped) tier 1 md5 3f35d703, no warnings; the implicit prototype built beside it. References: part3b.sh's pm runs (faf8703a).
- **(a) the explicit path unchanged: PASS.** adx against pmx (explicit development to 0.5 ms): the series identical (52 lines), the end lines identical.
- **(b) the Anderson-off path unchanged: PASS.** ad40off (`CRUCIBLE_T1_ANDERSON=0`, it prints "Anderson depth 0") against pm40: the series identical (1,002 lines), the end lines identical, and the implicit line at 10 ms identical (2,117 steps, 5.32 inner iterations a step, 87 redone).
- **(c) the default is I3's setting: PASS.** ad40 (no `CRUCIBLE_T1_ANDERSON`, it prints "Anderson depth 4") against a40: the series identical (1,002 lines), the end lines identical, the implicit line identical (2,083 steps, 3.71 inner iterations a step, 85 redone).
- Reported: K1(a) on ad PASSES (case P under the time error, with and without rho k and rho omega in it, bit for bit). Inner iterations to 10 ms, accepted plus rejected: ad40 8,036 against ad40off's 11,736 (0.685 over [0, 10] ms, derived; check I's 0.667 was over [0.5, 10] ms).
- **So Anderson (depth 4) is now the implicit step's default** (`ImplicitControl::andersonDepth`, and tier 1's `CRUCIBLE_T1_ANDERSON`; 0 turns it off). Not checked tonight: the implicit prototype's other criteria and the chamber study's implicit mode, which take the new default too; their outputs will move by the inner solve's tolerance where they are not bit-for-bit comparisons of one build with itself. The judge's output: `implicit_tier1/anderson_default_judge_2026-11-29.txt`.

### Part 3, R4 and check A again after the rebase onto main 613bbe0 (tier 1's evaluation records): PASS, the same figures

`part3b.sh` then `anderson_default.sh`, unchanged, in one attached session on backhouse's RAM disk (`/dev/shm/n29_implicit2/rb`), 23:45 to 23:56 CST, no warnings: rf (main 613bbe0) tier 1 md5 bd743d27, pm (43c6d92) 56e015ec, ad (bb3f5da) 9b707b98. Every verdict as above: S2'(a) identical (1,002 lines); S2'(b) identical on samples 1 to 329 (k 329); S1' the same table to its printed digits; P2' 0 and 2.1e-16 (rf40 7.7e-5 and 2.4e-4, reported); R4 state (2,062,624 bytes), series and end lines identical, resumed from 3.53165 ms; A(a), A(b), A(c) identical; K1(a) PASS. Each of the nine runs' series is `cmp`-identical to its run before the rebase (main's changes since ade40d4 do not move these runs). Output: `implicit_tier1/rebased_613bbe0_judge_2026-11-29.txt`.
- **And again on main 1378a7a** (main moved during the check above: the chemistry integrator's route R and the evaluation's energy fields; ROOT `/dev/shm/n29_implicit2/rb2`, 23:58 to 00:07 CST, no warnings; rf 5f2d89c8, pm (43092ad) e1c97086, ad (4f8a916) a0d4356f): every verdict and printed figure the same (S2'(a), S2'(b) at k 329, S1''s table, P2', R4, A(a) to A(c), K1(a)). Output: `implicit_tier1/rebased_1378a7a_judge_2026-11-30.txt`.

# runfail: the two run-level failures blocking window H (night of 29 November 2026)

Worker "runfail". Tree on backhouse: `/home/greff/crucible_n29_runfail` (`src` a `git archive` of f381625, `bin` copies of
`t1_f`, `t1_g`, `t1_h0` and the diagnostic build, `runs`, `log`). Scripts used are in `night_2026-11-29/runfail/`. All
numbers measured on backhouse (gcc 13, one thread) unless labelled.

## Task 1: the explicit lead failure at 3.108 ms. Mechanism found; checks pre-registered (this commit); fix not yet built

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

Nothing of mine is running (22:06 CST). Stopped by PID: the stalled copy `runs/i10s` (wrapper 3826, binary 3833).
Finished: c0, d1, d2, d3 (each with a `done` file), the F4 builds and runs (`log/f4.done`).
`CrucibleWSLKeepalive` was found `Ready` (not running) at about 21:41 with the distro just restarted; started with
`schtasks /run /tn CrucibleWSLKeepalive` (tools/resume/README.md's own step).

## Prepared, not launched
- The explicit reference on the fix, e1's settings from 0 to 20 ms (window L's and window H's reference): about 26
  minutes on one thread. `runfail/d1.sh`'s environment with `CRUCIBLE_T1_END=20e-3` on the fixed binary.

## Next
1. Build check 5 unfixed (FAIL expected), then the fix (PASS), then R1 on the fixed tier 1 build.
2. Then, from the lead: the driver's moving-window settle judge with a unit test on synthetic series; then the
   periodMean port (PERIOD_MEAN.md, "Not fixed").

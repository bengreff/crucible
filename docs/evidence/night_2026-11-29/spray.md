# Night of 29 November 2026: worker "spray" (the spray lever, SPEED_PLAN.md section 5 item 2)

Running notes, kept current so nothing lives only in the session. Evidence: `docs/evidence/SPRAY_SPEED.md` and
`docs/evidence/spray_speed_2026-11-29/`.

## For runfail: why i10s stalls past t_L (measured 21:57 CST; the cause is in core/spray.cpp, which the spray worker owns)

**The 5 November retake (80e4b18) has a Zeno stall.** From i10s's `ck.ckpt` (it is at 21.18 ms, 45,210 parcels, not 20.82),
the print-only probe on t1_f's source runs 12 base steps, then the step after t = 21.19126 ms never ends: one parcel
(index 34345) takes more than 1,000,000 sub-steps in one move, each of 9.1e-22 s, with its state unchanged to the last digit.
Stack samples (gdb, 5 of 5) are all in `Spray::moveParcel` -> `rates()`.

- The parcel (`spray_speed_2026-11-29/stall_parcel.txt`): a 1.509 um drop at 96.281 K, condensing (clamped, so its
  evaporation is zero at stage 1 and its stiffness is the conductance alone), in gas at 172.4 K, 735,936 Pa, Y_O2 0.873;
  T_sat 114.58 K. Stage 1's thermal limit is 1.03 us, so the first try is a 1.03 us step.
- That predictor heats the drop about 19 K, to just short of saturation (derived from its heat 6.35e-5 W and mass 2.0e-15 kg),
  where stage 2's evaporation is enormously stiff (the 5 Nov mechanism). The retake cuts the step to stage 2's limit there,
  9.1e-22 s; at that step the predictor barely moves, stage 2 agrees with stage 1, the step is accepted, and the drop is
  where it was. The next sub-step starts from the same state, so it repeats without end (`remaining` stays 1.063755e-6 s).
- So any drop whose stage-1 step lands its predictor just short of saturation stalls the run. i10s's log shows no line past
  21.18 ms from its last launch on 14 November to its stop on 25 November, which fits (inferred, not traced in i10s itself).
- **The spray worker will fix it in core/spray.cpp tonight** with the sub-step change below, pre-registered first. runfail
  need not change spray.cpp; if it does, say so in runfail.md and I rebase.

## The probe's first result (measured; 12 base steps from 21.18 ms, one thread, backhouse load 30 to 45 from other jobs)

- 45,357 parcels a step; 3.64 sub-steps a parcel; 9.28 rates() calls a parcel (applyLoads 1, stage 1 3.64, stage 2 3.64,
  exchangeDt 1). rates() is 3.2 to 3.4 us a call and 90% of the spray's wall.
- **The thermal limit binds 71.4% of sub-steps**; the base step's end 27.4%, the eddy 1.2%; drag, mass and cell 0.
- Drops under 3 um are 22% of parcels and take 75% of the sub-steps (under 0.3 um: 223 a parcel; 0.3 to 1 um: 32).
  70% of parcels take one sub-step.
- The spray is 88% of the base step's wall (1.78 s a step), counting exchangeDt (12% of the spray), which the run's own
  share line leaves out. Inside rates(): film integrals 34%, B_T solves 31%, Medium::transport 14%, properties 5%.

## Running on backhouse (mine; stop only by these PIDs)

**Backhouse's Linux disk went read-only at 22:10** (the lead: a bad block bitmap on /dev/sdc, first error 19:31; not
ours; no repair attempted). From then on everything of mine is on the RAM disk `/dev/shm/n29_spray` (lost if WSL restarts;
results come back by ssh and are committed at once).
- **Before 22:10, on the old disk** (`/home/greff/crucible_n29_spray`, still readable): the baseline and probe builds; the
  probe runs (21:48 to 21:57); the A and B builds (22:05); the spray tests on A (killed at 300 s in F5) and on B (F5 and F3
  pass), logs copied to `spray_speed_2026-11-29/zeno_spray_tests_*`. The ctest step was cut by the read-only disk and stopped
  by its process group (44447) at 22:13.
- **After 22:10, on the RAM disk:** everything else (zeno2, cheap2).

**None running (22:31).** zeno2 and f4 finished (done-files); cheap2 stopped by its group (56550) at 22:25; the floor checks
were not launched. All results are committed on the Mac. **Backhouse is off limits from 22:45 until the lead's all-clear**
(Ben's other project runs `wsl --shutdown` and e2fsck; /dev/shm will be wiped). No ssh at all until then.

Not built (written on the Mac after 22:30): the film transport floor (SPRAY_SPEED.md 6), the exponential heating v2.

Since 22:03 (Ben via the lead): no benchmarking tonight; runs one at a time, at most 2 threads, builds at -j 4; sub-step
counts instead of walls. Merge protocol: rebase on main and send the lead "ready: ..."; the lead fast-forwards main.

## After the all-clear (22:58; RAM disk /dev/shm/n29_spray, runs in an attached ssh session, one at a time)

- 22:59 to 23:04, part 1: the film floor built and checked, PASS as registered (SPRAY_SPEED.md 6.1); merged by the lead.
- 23:04 to 23:09, part 2: the implicit heating (gate x >= 8). F6 passes but is vacuous (bit for bit). Tier 1 could not
  start on today's main: f21dbb6 raised the checkpoint version to 2, so i10s's version-1 checkpoint is refused.
- 23:11, part 3: F7 VOID (fails as registered): the gate is never reached, because the mass limit binds a few thermal limits
  out. Tier 1 is on the old base (src2's source copied to /dev/shm/n29_spray/srcOld): zB reproduces 2.2's 21.50 ms line
  exactly; zBv2 and its probe are running.
- Next: part 4, the gate at x >= 1 (SPRAY_SPEED.md 7.4, pre-registered in f1565bf): F7, then tier 1 Bv3 against zB, then
  the probe.

## Next

1. Zeno fix: DONE, on main (ce340f3 with F5; 1c1d3c7 adds runfail's F4, PASS on it).
2. Exponential heating v1: FAILED as registered (SPRAY_SPEED.md 3.2), not landed. v2, the implicit end state: pre-registered
   (SPRAY_SPEED.md 7), written as `spray_speed_2026-11-29/implicit_v2.patch`, NOT BUILT.
3. Film transport floor (SPRAY_SPEED.md 6): on the branch (8435566 and the comment commit), NOT BUILT; main holds only
   built code until the all-clear.
4. Threading: already parallel with dynamic blocks (SPRAY_SPEED.md 8); nothing to do.
5. Scripts left unlaunched: `timing.sh` (quiet machine) and `parcel_study.sh` (criteria in SPRAY_SPEED.md 5).
6. After the lead's all-clear: put `allclear.sh`, `run_case.sh`, `probe_sum.py`, `compare_series.py`, srcE (git archive of
   the branch tip) and files/ (scratch: spray_D0.cpp = the Zeno fix's spray.cpp md5 69a6da2e; v2 files; probe_v2.cpp) in
   the base directory and run `allclear.sh <base>` detached. It takes about 25 minutes (guessed). Then judge sections 6 and 7
   against their bands and send "ready".

## Pre-registration commits after the rebases (commit messages name the old SHAs)

3e43dfa is 5435908 on main (the Zeno fix and F5); 40e1a9a is 4bd93b4 (the exponential heating, F4 then, F6 now);
8d8a199 is 6a4075a (the film floor); f4d2236 is 58a1503 on the branch (the implicit end state). Each was committed before
its code was built: the build logs' times are later than the commit times.

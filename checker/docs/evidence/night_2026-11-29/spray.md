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

## Next (hand-off at 23:40 CST)

Landed on main tonight: the probe and the i10s stall's cause (1a98cdb, 5435908); the Zeno fix with F5 (ce340f3) and its
tier 1 check (694e1ea); runfail's F4 on it (1c1d3c7); the film floor (f843b1c, a70041f, checked in its results commit);
the implicit heating (8a82b9e). Failed and on record: the exponential form (SPRAY_SPEED.md 3.2) and the gate-8 variant (7.3).

1. **The hot-window rerun on main.** main reads only version-2 checkpoints (f21dbb6), so make a new checkpoint past t_L on
   main's build and repeat 7.5's tier 1 check there (bands as 3.1). Then window H on the fixed spray (the Zeno stall held
   i10s since 14 November).
2. **Timing** on a quiet machine: `spray_speed_2026-11-29/timing.sh` (probe builds before and after, 1, 2 and 4 threads).
   Rebuild the probe binaries first: the RAM disk copies are gone at the next WSL restart.
3. **The parcel-count study**: `parcel_study.sh`, criteria pre-registered in SPRAY_SPEED.md 5 (7 runs from 0 to 25 ms).
4. **Threading the parcel loop**: nothing to do. It already runs on the pool in dynamic blocks; the serial rest is 0.9%
   (SPRAY_SPEED.md 8). Measure the scaling in item 2.
5. Then the two rates() calls a parcel outside the sub-steps (applyLoads, exchangeDt: 39% of the calls now).

Nothing of mine runs on backhouse. The RAM disk tree `/dev/shm/n29_spray` holds rebuildable sources, builds and run copies
only; every result is committed.

## Pre-registration commits after the rebases (commit messages name the old SHAs)

3e43dfa is 5435908 on main (the Zeno fix and F5); 40e1a9a is 4bd93b4 (the exponential heating, F4 then, F6 now);
8d8a199 is 6a4075a (the film floor); f4d2236 is 58a1503 on the branch (the implicit end state). Each was committed before
its code was built: the build logs' times are later than the commit times.

## spray2 (took over at 23:37 CST; the two rates() calls a parcel outside the sub-steps)

- 23:40, read from the code (SPRAY_SPEED.md 10.1): applyLoads' and exchangeDt's rates() calls hold **no** value that
  moveParcel already has bit for bit. applyLoads is at the gathered gas, every stage 1 at the loaded gas (every cell with
  a moving parcel is loaded), and a new eddy or a flash can come between. exchangeDt is at the parcel's end state, which no
  sub-step evaluates, and at the gas after Flow::exchange. So the pure reuse the brief asked for does not exist.
- 23:40, registered instead (SPRAY_SPEED.md 10.2, commit aa42a89 on main's line, 9eb3e55 before the rebase; before any build): exchangeDt from each parcel's last
  stage-1 G and mdot, with check E1 (within 10% of the fresh bound at every step). Patch:
  `spray_speed_2026-11-29/exchange_reuse.patch` (md5 760c2956). It changes the bound's value, so it does not land before
  the tier 1 run-level check on main from a version-2 checkpoint (section 9's first item).
- 23:43, on backhouse's RAM disk `/dev/shm/n29_spray2` (attached ssh, -j 4, at most 2 threads): A = HEAD's code, B = A plus
  the patch; the spray tests, spray_transfer, spray_amr on both, tier 1's selftest on B.
- 23:54, **FAILS as registered** (SPRAY_SPEED.md 10.3, `exchange_reuse_checks.txt`, measured). E1: the reused bound over
  the fresh one runs from 0.850 to 1.142 (band 0.9 to 1.1). Every other check line keeps its digits but the bound's own B1
  lines (still passing; the bound never binds in the tests). Known failures only, plus E1. Selftest 0 failed. 84.8% of
  parcels take a kept pair, so exchangeDt's rates() calls fall from 1 to 0.152 a parcel (print-only count). Not landed;
  the code is only in the patch.
- Next, in order: (1) section 9's hot-window rerun on main from a version-2 checkpoint. (2) Port section 1's probe to
  main's spray.cpp (the old patch is for t1_f's), for full per-base-step counts. (3) Only then, if the two outside calls
  still matter: register run-level criteria for a lagged exchangeDt (10.3 (a)) and run them in that window.
- Nothing of mine runs on backhouse. `/dev/shm/n29_spray2` holds a rebuildable source tree, builds and logs only.

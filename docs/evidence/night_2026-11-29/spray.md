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

None at 21:59 (the probe runs were stopped by PID: 14594 and 27254, both stalled at 21.1913 ms).

Tree: `/home/greff/crucible_n29_spray/src` (git archive of 3f42ed4, t1_f's source by md5); binaries in `bin/` (t1_base,
t1_probe); the case in `case/` (copies of i10s's ck.ckpt and series; the originals are not written).

## Next

1. Pre-register the new sub-step (the exponential Heun beyond the old thermal limit, and a retake that cannot stall), commit.
2. Build, run the spray checks, F3, and the probe case past 21.1913 ms; measure before and after at 1 and 4 threads.

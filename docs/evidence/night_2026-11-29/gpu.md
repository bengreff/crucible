# Worker "gpu", night of 29 November 2026: running notes

Goal: the first step of the GPU port of the gas step (gpu/), checks against the CPU `Flow` (G1 to G5, pre-registered in docs/evidence/GPU_PORT.md), and a measured FP64 updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Hard stop 00:35 CST.

## State (22:39 CST)

- On main (merged by the lead): the inviscid device step and G1 PASS; the provisional benchmark (3.0e7 updates/s, shared card) and GPU_PORT.md's design; molecular transport and G2 PASS; SST-2003 and G3 PASS; the transport floor and G2c PASS (under cc91307's rule).
- About 22:05, Ben via the lead: no more timing runs tonight; keep the one figure as provisional; do not rewrite SPEED_PLAN.md's verdict from it; put the missing terms on the device with short pre-registered checks; builds at -j 4.
- **22:10 backhouse's WSL ext4 root went read-only** (bad block bitmap; first error 19:31, before our work). Not repaired by us. From then on my tree was on the RAM disk /dev/shm/n29_gpu.
- **From 22:45 until the lead's all-clear backhouse is off limits** (Ben's other project runs `wsl --shutdown` and e2fsck at about 22:50; /dev/shm is wiped). Checked at 22:30:14: nothing of mine running there; every result was already committed. No ssh to backhouse since.
- Written on the Mac since, **not built**: wall functions (G4 pre-registered in 540c6df), Table A's lookup (G5 pre-registered with the G2c amendment in 8498061), gpu/checks.sh (builds, makes the table, runs G1 to G5 at 128x32, both builds).
- The floor rule settled on main (80ee90d): a floor only when the caller names one. The device's `dmax(T, floor)` needs no change. G2c amended to name 300 K. G2, G2c and G3 to be rerun after the all-clear.

## Built and checked where

- **Before 22:10, old disk (/home/greff/crucible_n29_gpu, read-only now):** the inviscid build, G1 (both builds, 128x32 and 256x64), the benchmark, the profile, ncu's permission refusal, the FP64 peak.
- **22:10 to 22:30, RAM disk (/dev/shm/n29_gpu, wiped by the repair):** G1 rerun, G2, G3, G2c (and G1, G2 reruns).
- **Not built yet:** wall functions, Table A on the device.

- **22:57 all-clear** (backhouse read-write again; tree on /dev/shm/n29_gpu only, nothing on the Linux disk; keepalive down, so runs stay attached to an ssh session). 22:58 to 22:59: gpu/checks.sh built e81d436 without a compiler error and ran G1 to G5 on both builds: **all PASS** (G4 5.7e-15 and 6.6e-15, G5 7.5e-15 and 7.0e-15; G1, G2, G2c, G3 as before, G3 back to its first lines). The rebuilt Table A's builder reported 297 failed nodes and criterion 1 FAIL (flagged to the lead).

- 23:01 the lead: next, the first end-to-end engine run on the device (C1 eqt from t = 0, igniter, valve ramp, Table A after each step) against the CPU history, and the ledger from the device state. G6 and G7 pre-registered (a711f17), the igniter, budgets and measurements written (b49b192), built at the first compile; G1 reran identically. Trial to 0.1 ms: the CPU side threw a non-admissible composition from tonight's rebuilt table, so G6 uses the 5 October table (amendment); the registered relative measure is undefined at round-off-noise values, so an amended floored measure is judged beside it (second amendment, 84f4fd8), both recorded before the 6 ms run.

- 23:11 to 23:17 G6 and G7 ran (C1 to 6 ms, 102,227 steps each side): history agreement 2.7e-15 to 1.1e-12, final means equal to 10 digits; **G6 FAILS as registered and amended** on its balance bound (5.3e-12 against 1e-12; the balance errors are normalised by the tiny ambient fill); **G7 PASS** (ledger within 1.2e-15). G5 rerun on the 5 October table: PASS (7.0e-15, 6.2e-15). The tables worker: never rebuild Table A on backhouse (297 failed nodes there).

## Running on backhouse (PIDs)

Nothing (G6 exited 23:17:27, the G5 rerun 23:19, G6b 23:31:06; all ran attached). G6b PASS (budgets 2.4e-15 and 4.3e-14 of the throughput).

- (earlier) 23:10: G6 and G7, C1 64x12 to 6 ms, `crucible_gpu_bench_fma c1 64 12 6e-3`, attached to my ssh session (local background task bui48dz2l), timeout 1200 s; output teed to /dev/shm/n29_gpu/runs/g6.out. Stopping it means ending that ssh session (the remote dies with it, the keepalive being down).

## After the all-clear

1. Ship the tree (`git archive HEAD | ssh backhouse "wsl -d Ubuntu -- tar -x -C <tree>/src"`), to /home/greff/crucible_n29_gpu if the lead says it is writable, else /dev/shm/n29_gpu.
2. Launch `bash <tree>/src/gpu/checks.sh <tree>` in tmux (TMUX_TMPDIR under the tree if /tmp is read-only), with its PID recorded; it writes <tree>/runs/checks.out and checks_done.
3. Fix compile errors if any; record G2, G2c (amended), G3 reruns, G4 and G5 in GPU_PORT.md; commit; rebase; "ready".
4. Hard stop 00:35: everything of mine on backhouse finished or stopped by PID.

## For the next owner (23:25)

- State: the whole one-level explicit gas step plus Table A, the igniter and the budgets is on the device, checked against `Flow` (G1 to G5 PASS, G7 PASS; G6 FAIL on a mis-scaled balance bound, kept; G6b, with the budgets over the throughput, on the FMA-off build, see GPU_PORT.md). The provisional rate is still the only timing (3.0e7 inviscid, shared card); `gpu/bench.sh` is ready for a quiet machine and should gain the full-step (`gpu ... wallfn`) and `c1 64 12 6e-3 deviceonly` lines.
- What the hour needs next, in order: GPU_PORT.md, *What the hour needs on the device next* (the per-step latency floor first: the supply face's bisection, then the round trips; then the implicit smoother in its red-black form from the implicit worker's branch; AMR; the spray; Table B).
- The load-independent accounting toward the bar: GPU_PORT.md, *Toward Ben's bar*.
- Do not rebuild Table A on backhouse (297 failed nodes there); use /home/greff/crucible_wf/table_a.bin.
- Build on /dev/shm only (the Linux disk is near full and was corrupted tonight), -j 4, keep an ssh session attached to every run (keepalive down).

## Backhouse notes

- A job started with `&` or `nohup setsid` from `wsl -- bash -s` dies when the ssh session closes; tmux sessions survive.
- Nsight Compute is refused the counters (ERR_NVGPUCTRPERM); enabling them is an NVIDIA Control Panel setting on Windows (Ben's call).
- Other workers write scripts into the same scratch directory: name mine with a `gpu_` prefix.

## gpu2 (took over at 23:34 CST; hard stop 00:35)

Tree: /dev/shm/n29_gpu2 on backhouse only (source in src/, build in build/, outputs in runs/). Nothing on the Linux disk. Every run attached to my ssh session.

- 23:36 Read the step driver. **The supply face's bisection is already on the device** (`injectorFaceKernel`, one thread per ring, on the second stream). Its 0.75 ms per stage is serial device latency, not host work, and removing it needs the Newton in core/ and on the device together (it changes the arithmetic), which is not tonight's piece. So the brief's item 2 became the largest HOST item instead: the budgets' boundary download and host sums.
- 23:37 Baseline build of main 093f93f on the RAM disk: 0 errors, 2 minutes (the card at 48% and 2.3 GB from the other job).
- 23:40 G8 pre-registered (e2b50b0) before the counter or the change existed: derived baseline and target per C1 step.
- 23:40 **Baseline counted (measured, 8689b07, C1 64x12 to 0.1 ms device only, 985 steps, none rejected): per accepted step 12 device-to-host copies (8 into pageable memory), 1 host-to-device, 4 explicit synchronisations, 12 host waits, 6 host loops over face data.** Exactly the derived baseline. The samples' measurements add 3 pageable downloads per 2 us sample (153 for 51 samples), outside the step. gpu_port/g8_before_2026-11-29.txt.
- 23:40 to 23:44 G8's change built (7d0297d, the one pre-existing warning only): **per step 4 device-to-host copies (none pageable), 0 host-to-device, 4 synchronisations, 4 host waits, 0 host loops (measured), the target exactly.** gpu/checks.sh: G1 to G5 PASS on both builds, every D(n) line identical to the record (G5 to the 5 October table's record).
- 23:47 G6b (FMA-off, C1 to 6 ms) started on the changed build, attached. The lead reported the integrate worker's GPU checks shared the card with it from 23:48:21 to 23:48:45; counts and correctness do not depend on load, and nothing is timed.
- 23:48 G8b pre-registered (bd5be06): the first stage's status read with the second's, one synchronisation fewer per step; written (bf7f0f4), to be built after G6b exits (one run at a time; the build would relink the running binary).
- 23:54 to 00:02 G6b after G8 and after G8b: every line identical to the record (wall times aside), 4 then 3 copies and synchronisations per step over the 102,227 steps. **G8 PASS, G8b PASS** (count, G1 to G5 both builds, G6b).
- 00:03 G8c (pre-registered 9cf66de, built 7243c6d): a forced first-stage rejection, deferred path against serial, inviscid and SST: **PASS** (bitwise equal state, guesses, budgets). A probe with the temperature-guess restore deleted FAILS both cases, so the check has teeth; restored and rebuilt, PASS again. Lesson: `git archive` stamps files with the commit time, so a file edited in place on backhouse and then restored by a new archive is not recompiled; touch it.
- Integrate and implicit2 workers were building on backhouse at 00:04 (their trees /dev/shm/n29_integrate, /dev/shm/n29_implicit2); not touched.

### gpu2: state and next steps (00:07)

- Per C1 step the host now makes 3 device-to-host copies and 3 synchronisations (the stable step, the pair of stages, the projection), from 12 copies, 1 upload, 4 synchronisations and 6 host loops (measured by count). Nothing timed: gpu/bench.sh's `c1 64 12 6e-3 deviceonly` on a quiet machine gives the new floor.
- Next, in order: (1) the supply face's bisection, already on the device but one serial thread per ring and still most of the floor by the earlier profile: the safeguarded Newton in core/ and on the device together, with its own check (it changes core/'s `Flow::supplyFace`, so it is a next step for the gas step's owner, not tonight's; the lead agreed at 00:12); (2) the projection's synchronisation folded into the next step's first (project() would return the counts one step late, or the driver would sum them on the device); (3) the stable step kept on the device (dt, the event landing and the igniter power computed by a one-thread kernel), leaving one synchronisation per step for the status; (4) a forced rejection on a genuinely non-admissible state, beside G8c.
- 00:07 to 00:08 Rebased on main aa967e7 (main changed core/ and adapters/, not gpu/) and rebuilt from scratch on the RAM disk (28 units, the one pre-existing warning): G8c PASS on both cases, the count 3 copies and 3 synchronisations per C1 step, and checks.sh's G1 to G5 on both builds identical line for line to the G8b run (measured).
- 00:09 to 00:11 Rebased again on main 295bc23 (it changed only core/flow.hpp's implicit Anderson default, which the device path does not use), rebuilt from scratch: G8c PASS, the count 3 and 3, G1 to G5 identical line for line (measured). 00:11 nothing of mine runs on backhouse; the tree /dev/shm/n29_gpu2 (419 MB, source, build and runs/) is left for a rerun and may be deleted.
- SHAs after the rebases (commit messages and GPU_PORT.md name the pre-rebase ones; author times, kept by the rebase, show the order): G8 registered e2b50b0 = 9f1035a (23:38), counter 8689b07 = bbd9418 (23:39), change 7d0297d = 7aacf41 (23:41), G8b registered bd5be06 = 0f40488 (23:48), change bf7f0f4 = 9bc8fe5 (23:49), G8c registered 9cf66de = 497e605 (23:56), hooks 7243c6d = c461bb3 (23:57). Each registration precedes its code and its runs.

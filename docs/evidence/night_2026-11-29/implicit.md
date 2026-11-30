# Night of 29 November 2026: worker "implicit" (notes, kept current)

Brief: SPEED_PLAN.md section 5, item 6: samples from BDF2's interpolant, k and omega in the time error, the BDF2 history in the checkpoint, the measure, then (if time) a cheaper p0 sample. Criteria and results: `docs/evidence/IMPLICIT_TIER1.md`. Hard stop 00:35 CST.

## State at 22:35 CST

- **Nothing of mine runs on backhouse** (checked at 22:33:33 after the final rebase's build and K1: no process under `n29_implicit`). No ssh from here until the lead's all-clear. From 22:45 backhouse is off limits until the lead's all-clear (Ben's disk repair: `wsl --shutdown`, e2fsck, which wipes `/dev/shm`). Every result is copied into IMPLICIT_TIER1.md and committed.
- **Checks, all judged:** G1, G2 (explicit path unchanged), S2(a), S2(b), S1 on n40x (item 1), K1 (laminar unchanged), R1, R2 (restart): PASS. K2: the step is smaller with k and omega in the time error, as asked, but n40 stalled after 8.5 ms, so item 2 is off by default. M: counts only (no walls tonight, the lead's instruction): item 1 at a 40 μs cap gives 25% fewer steps on [0.5, 10] ms and as many inner iterations. Item 5: proposed, not built (p0 is 0.0 to 0.1% of the wall now).
- **Prepared, not launched:** `docs/evidence/implicit_tier1/timing.sh` (the wall-time measure, for a quiet machine; its criteria in IMPLICIT_TIER1.md, *The timing run*).

## What ran where (for the record)

- Old disk, `/home/greff/crucible_n29_implicit`, before it went read-only at 22:10: the base (3f42ed4, tier 1 md5 0f330b70) and new (e6726a0, 6547cee9) builds, the rebuild with the third amendment (f2780444, 22:09), b10, b40, G1, G2 (g2b, g2n), K1, n10x. The first n40 there (22:09:36) is void.
- RAM disk, `/dev/shm/n29_implicit`, from 22:13 (gone after the repair): `t1_new` (f2780444) and `t1_base` (0f330b70) copied from the old disk; n40 (stalled, stopped by PID 53255 at 22:22), n40x, r1a, r1b, r1c, r1d, r2b; the merged tree's build (b177aa10) and its smoke run m40 and K1.
- PIDs stopped tonight, all mine: lanes 34228, 34230 (21:59), 37065, 37067 (22:03), 43085 (22:07), 50512 with run 50807 and binary 50813 (22:13), 53246 with binary 53255 (22:22). The lanes after them (lane6, smoke) ended by themselves.
- Lesson: on backhouse, `nohup ... &` inside `bash -s` died at once; `setsid -f nohup ... < /dev/null` works. The scratchpad directory is shared with other workers: name scripts uniquely (`impl_*`).

## After 22:35 (the lead's part 2 and part 3; Mac only, nothing built, backhouse off limits from 22:45)

- Merged to main by the lead at 22:35: everything to bf18d5f (items 1 to 3 checked).
- **Part 2** on this branch, criteria first (e819414, 369dc58), then code, NOT built (7c9675b, 4ef4cd1): K2's stall diagnosed by reading (a per-cell floor from the inner loop's unconverged part; n40's error rose 2.1 times as its step fell 2.7 times) with fix F2 (mode rms) and check K2'; the probe for check P; I1 (pseudo-CFL schedule), I2 (second-order first iterate; checkpoint version 3, check R3); red-black and Jacobi smoothers (checks S-P, S-T). Runs prepared as `implicit_tier1/part2.sh` (8b442e8), not launched.
- **Part 3**: the passing samples' rates as period means of the interpolated integrals, for after runfail's period-mean port. Criteria 3fee7a8, amended 9f0c594 and 48e3ea2; code eba334c on branch `implicit-period-mean` (from runfail's 1640586), NOT built; runs prepared as `implicit_tier1/part3.sh` (edd3a94).
- The lead's word: part 2's code stays on this branch until built; part 3 rebases after runfail's port lands.
- 22:52 to 23:00 (the lead's 22:58 message): I3 (Anderson) and I4 (the turbulence's own relaxation) registered (d39366b) and coded (8b94a9f), NOT built; the smoothers and I2 read line by line against LU-SGS and the checkpoint path (d6a25bd: point Jacobi is not diagonally dominant at pseudo CFL 3, derived); part2.sh read again and fixed before any launch (ae6b787), `bash -n` clean on all three scripts.

## The all-clear (22:57) and part 2's runs

- backhouse repaired and read-write from 22:58 (the lead); my tree only on the RAM disk `/dev/shm/n29_implicit` (nothing written to the Linux disk), inputs read from `/home/greff`. WSL's keepalive is off, so part2.sh runs in the foreground of an attached ssh session (Mac background task), not detached.
- Before any part-2 run: rebased onto main 8b3a6cb; amended the references to main's own build (de17665: main's chemistry routes and transport floor move tier 1's series); part2.sh builds both trees (01bc2cc).
- 22:59: part2.sh started (`/dev/shm/n29_implicit/p2/started` holds its shell's pid; done-file `p2/done`; figures `p2/judge.txt`).
- 23:17: part2.sh finished (measured, IMPLICIT_TIER1.md *Part 2's results*): PASS I0, R3, I3 (Anderson, 0.667 of the inner iterations), S-P, S-T (red-black 0.986 of LU-SGS's); FAIL as registered P (the stall's diagnosis) and K2' (F2); no gain at the 20% bar I1 (0.829), I2 (0.964), I4 (1.000; 0.836 over-relaxed). Builds: part 2 1bdaadc2, main 8b3a6cb 6caa5e61, no warnings.
- 23:19: rebased onto main a45dad7 (runfail's period means and energy flows, 4808504); the checkpoint is version 3 and now names main's unbumped layout change (9eafb11). R1, R2, R3 and K1 rerun on that build by `rchecks.sh` in an attached session, 23:18 to 23:25: all PASS, bit for bit (tier 1 md5 4519d095). Nothing of mine runs on backhouse after 23:25.

## For the next owner (handed back at about 23:30 on 29 November; this worker is past its context budget)

**State:** all of items 1 to 3 and part 2 are on this branch and checked as above; nothing of mine runs on backhouse once rchecks.sh has ended (its session is attached, so it ends with it). The RAM disk `/dev/shm/n29_implicit` holds tonight's run directories (p2/runs, r/runs) until WSL restarts; every judged figure is copied into IMPLICIT_TIER1.md.

**Not yet done, in order:**
1. **Part 3**, the passing samples' rates as period means of the interpolated integrals: criteria in IMPLICIT_TIER1.md *Part 3* (3fee7a8, amended 9f0c594, 48e3ea2); code eba334c on branch `implicit-period-mean` (cut from runfail's 1640586, before its port reached main); runs `docs/evidence/implicit_tier1/part3.sh` (rf = main, pm = main with eba334c rebased; S2'(a), S2'(b), S1', P2'). Rebase eba334c onto main (expect a small conflict in tests/rl10_tier1.cpp's fields lambda, where runfail's previousComposite now sits after `io.field(ends)`), build, run part3.sh, judge, merge. Not built.
2. **Anderson on by default:** first its restart check (R2's kill and resume with `CRUCIBLE_T1_ANDERSON=4`; its history lives inside a step and restarts with each attempt, so it should be bit for bit; derived, not run), then I1 with I3 together (not run), then flip the default with check I0's comparison as the record.
3. **K2's question, left open:** with rho k and rho omega in the time error (either norm) the turbulence's transport increments vary over a 40 μs step 100 to 400 times the bulk's, in ordinary cells (check P: cells (36 to 38, 10) from 5 to 8 ms), not a thin-cell floor. Whether that is the turbulence's real time scale or the Strang-split sources interacting with the transport increment is not settled. A probe: the same cells' rho omega over a few steps at 10, 20 and 40 μs caps, transport increment and half sources printed apart.
4. **The timing run** on a quiet machine: `docs/evidence/implicit_tier1/timing.sh` (prepared, never launched).
5. **Item 5** (a cheaper p0 sample): proposed with its check in IMPLICIT_TIER1.md, not built; worth it only once the gas step is on the GPU.
6. **The device smoother:** red-black Gauss-Seidel matches LU-SGS's iterations on tier 1 (S-T); the GPU worker's wavefront-versus-red-black choice can start from it.

## implicit2 (the next owner, from 23:27 CST)

- 23:27: fast-forwarded this worktree to main ade40d4. Part 3's eba334c cherry-picked onto it with no conflict (f8b5d08). Its two new driver fields (`books`, `lastEmitted`) change tier 1's checkpoint layout, so the checkpoint is now **version 4** (7f86dca), with R4 (Anderson's restart, on the part-3 build, so the books restart too) and A (Anderson on by default) registered in IMPLICIT_TIER1.md before any build or run.
- Anderson's history needs no checkpoint field (derived from the code: `andersonX_`, `andersonG_` and `andersonWeight_` are assigned afresh at each attempt's start in `Flow::implicitStep`); R4 tests it.
- 23:32: `implicit_tier1/part3b.sh` started on backhouse's RAM disk `/dev/shm/n29_implicit2/p3` (nothing on the Linux disk), attached from a Mac background ssh (its shell pid 24578 in `p3/started`). Builds: rf (main ade40d4) tier 1 md5 4eb4fa15, pm (this branch) faf8703a, no warnings. Runs one at a time: pm40, pm10, rf10, a40, a40b (killed, then resumed), rf40, pmx.
- 23:32 to 23:40, part3b.sh (measured, IMPLICIT_TIER1.md *Part 3's results*): **part 3 PASSES** S2'(a), S2'(b) (identical on samples 1 to 329), S1' (worst RMS 1.10e-3, worst largest 2.87e-3, both q_wall) and P2' (0 and 2.1e-16; rf40, reported, 7.7e-5 and 2.4e-4). **R4 PASSES**: the restart with Anderson on is bit for bit (state 2,062,624 bytes), so Anderson's history needs no checkpoint field.
- 23:39: the default flipped after R4's result (38c0a48). 23:40 to 23:43, anderson_default.sh (build ad 3f35d703): **check A PASSES** (a) explicit, (b) Anderson off, (c) the default against I3's setting, each identical; K1(a) PASS on ad (reported).
- 23:43: nothing of mine runs on backhouse (checked with ps). The RAM disk `/dev/shm/n29_implicit2/p3` holds the three trees and the runs until WSL restarts; every judged figure is in IMPLICIT_TIER1.md and the two judge files.
- **Next, in order:** (1) the prototype's criteria and the chamber study's implicit mode re-run on the Anderson default (reported moves, not yet seen); (2) I1 with I3 together (the pseudo-CFL schedule on top of Anderson, check I's bars against ad40); (3) K2's open question (the probe of cells (36 to 38, 10) at 10, 20 and 40 μs caps, transport increment and half sources apart); (4) the timing run on a quiet machine (timing.sh); (5) item 5 and the device smoother as before.
- 23:44: rebased onto main 613bbe0, whose tier 1 driver gained the evaluation's per-sample records (`takeRecord`; one conflict where the first sample is taken, resolved by keeping both: the books first, then the record). Main's code changes since ade40d4 (the evaluation, the spray's implicit heating, mhd, antimatter) mean the checked builds are not the rebased ones, so **part3b.sh and anderson_default.sh run again unchanged** on the rebased trees (ROOT `/dev/shm/n29_implicit2/rb`: rf = main 613bbe0, pm = 43c6d92, ad = bb3f5da), from 23:45, in one attached session.
- 23:56: the reruns on the rebased trees PASS with the same figures, each series identical to its run before the rebase (IMPLICIT_TIER1.md). Nothing of mine runs on backhouse (checked with ps at 23:55:54). Checkpoint version 4.
- 23:57 to 00:07: main moved to 1378a7a; rebased (no conflict) and both scripts' checks rerun there: the same verdicts and figures (IMPLICIT_TIER1.md). Nothing of mine runs on backhouse after 00:07:12. The RAM disk holds `/dev/shm/n29_implicit2/{p3,rb,rb2}`, each with its runs (p3's build directories deleted at 23:57), until WSL restarts.

### State at hand-off (00:09 CST on 30 November; merged by the lead, main at 295bc23)

- **The checkpoint is version 4** (fa22d4d on main): tier 1's driver fields gain part 3's `books` and `lastEmitted`; a version 3 file is refused by name. Anderson adds nothing to it (R4).
- **Anderson acceleration (depth 4) is now the implicit step's default** (af2420d on main): `ImplicitControl::andersonDepth` 4, tier 1's `CRUCIBLE_T1_ANDERSON` 4, 0 turns it off. Check A passed (the explicit path, the Anderson-off path and the default against I3's setting, each bit for bit).
- **Part 3 is on main** (71fa8d1): the passing samples' rates are period means of the interpolated integrals; S2'(a), S2'(b), S1', P2' pass.
- The SHAs earlier in this section (f8b5d08, 7f86dca, 38c0a48, 43c6d92, bb3f5da) are from before the rebases; on main they are 71fa8d1, fa22d4d, af2420d, 167196f and 5c305ce. The judge outputs: `implicit_tier1/part3b_judge_2026-11-29.txt`, `anderson_default_judge_2026-11-29.txt`, `rebased_613bbe0_judge_2026-11-29.txt`, `rebased_1378a7a_judge_2026-11-30.txt`.
- **Next, in order:**
  1. The implicit prototype's criteria and the chamber study's implicit mode rerun on the Anderson default (they take it unchecked; report how far they move).
  2. I1 with I3 together: the pseudo-CFL schedule on top of Anderson, judged by check I's bars against ad40.
  3. K2's open question: the probe of cells (36 to 38, 10) at 10, 20 and 40 μs caps, with the transport increment and the half sources printed apart.
  4. The timing run on a quiet machine (`implicit_tier1/timing.sh`).
  5. Item 5 (a cheaper p0 sample), then the device smoother (red-black from S-T).

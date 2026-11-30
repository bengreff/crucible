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

## Next (in order, once backhouse is back)

1. Copy this branch's tree to backhouse and run `part2.sh` (one run at a time, about 25 min guessed): I0, P, K2', I1, I2, R3, S-P, S-T. Record and send "ready" only for what passed.
2. When runfail's port is on main: rebase `implicit-period-mean` onto it, run `part3.sh` (S2'(a), S2'(b), S1', P2').
3. The timing run on a quiet machine (`timing.sh`).
4. I3 (Anderson acceleration), if I1 and I2 leave the turbulence's contraction slow.
5. Item 5 when the gas step is on the GPU.

## The all-clear (22:57) and part 2's runs

- backhouse repaired and read-write from 22:58 (the lead); my tree only on the RAM disk `/dev/shm/n29_implicit` (nothing written to the Linux disk), inputs read from `/home/greff`. WSL's keepalive is off, so part2.sh runs in the foreground of an attached ssh session (Mac background task), not detached.
- Before any part-2 run: rebased onto main 8b3a6cb; amended the references to main's own build (de17665: main's chemistry routes and transport floor move tier 1's series); part2.sh builds both trees (01bc2cc).
- 22:59: part2.sh started (`/dev/shm/n29_implicit/p2/started` holds its shell's pid; done-file `p2/done`; figures `p2/judge.txt`).

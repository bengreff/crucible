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

## Next (in order)

1. A print-only probe of the cells that set item 2's turbulence error on tier 1's lead (n40's settings, to 8.5 ms), then a norm that does not stall, judged again by K2 to 10 ms.
2. The inner solver at steps over 10 μs (iterations grow with the step): more LU-SGS sweeps per iteration, the pseudo-time schedule, or a Krylov method preconditioned by LU-SGS, judged by inner iterations per simulated ms at 40 μs and over.
3. The timing run on a quiet machine (`timing.sh`).
4. Item 5 when the gas step is on the GPU (its design and check are in IMPLICIT_TIER1.md).

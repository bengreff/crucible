# Night of 29 November 2026: worker "implicit" (notes, kept current)

Brief: SPEED_PLAN.md section 5, item 6: samples from BDF2's interpolant, k and omega in the time error, the BDF2 history in the checkpoint, the measure, then (if time) a cheaper p0 sample. Criteria and results: `docs/evidence/IMPLICIT_TIER1.md`. Hard stop 00:35 CST.

## State

- 21:40 to 22:00: read the brief's files; code for items 1 to 3 written in the worktree (not built); criteria written in IMPLICIT_TIER1.md before any build of the new code.
- backhouse tree `/home/greff/crucible_n29_implicit`: `base` (3f42ed4, before this work) building since 21:55 (detached with `setsid -f nohup`; done-file `base/build_done`). A first launch with plain `nohup ... &` from `bash -s` died at once without starting (no output file): use `setsid -f` there.

- 21:55 to 21:58: criteria committed (1e2a2f3), code committed (e6726a0, not yet checked). Both trees built on backhouse, exit 0, no warnings: tier 1 md5 0f330b70 (base), 6547cee9 (new).

## Running on backhouse (all under `/home/greff/crucible_n29_implicit`, launched with `setsid -f nohup`)

- b10 (base, cap 10 us, to 10 ms): runner pid 32328, done-file `runs/b10/done`.
- b40 (base, cap 40 us, to 10 ms): runner pid 32330, done-file `runs/b40/done`.
- lane1.sh and lane2.sh (pids 34228, 34230) were stopped by PID at 21:59 while still waiting, for the amendment (S2 on n10x, n40x); no new-binary run had started.
- lane1b.sh, pid 37065 (done-file `runs/lane1_done`): waits for b10, b40; then G1 (`gate.sh`, result `runs/gate/result.txt`), K1 (`k1.sh`, `runs/k1/`), n10x, n10, R1 (r1a, r1b killed at sample 130 and resumed), the base control (r1c, r1d).
- lane2b.sh, pid 37067 (done-file `runs/lane2_done`): G2 (g2b, g2n), n40 (with STATE_OUT, beside lane 1's n10x), n40x, R2 (r2b; K in `runs/r2_K.txt`).
- 22:03, the lead (relaying Ben): no benchmarking, one run at a time, -j 4 builds. lane1b and lane2b stopped by PID (37065, 37067; lane 2 had run only G2's two 0.5 ms runs, lane 1 was inside G1's gate.sh, which went on). **lane3.sh, pid 43085** (done-file `runs/lane3_done`) now runs everything after the gate, one at a time: K1, n10x, n40, n40x, R1 (r1a, r1b), its base control (r1c, r1d), R2 (r2b). n10 dropped. The timing run is `docs/evidence/implicit_tier1/timing.sh`, not launched.
- 22:08: third amendment (passing samples only step ends that reach a sample); patched into backhouse's `new` tree and tier 1 rebuilt at -j 4 (md5 f2780444) at 22:09, by lane4.sh (pid 50512).
- **22:10: backhouse's WSL ext4 went read-only** (the lead: a bad block bitmap, first error 19:31; not to be repaired by workers). Built and checked on the old disk before 22:10, results copied into IMPLICIT_TIER1.md: both builds (base 0f330b70, new 6547cee9), the rebuild f2780444, b10, b40, G1, G2, K1, n10x (S2(a)). n40 (started 22:09:36) is void: its writes after 22:10 failed. Stopped by PID at 22:13: lane4 50512, run_t1 50807, the binary 50813.
- **From 22:13 on the RAM disk** `/dev/shm/n29_implicit` (vanishes if WSL restarts): `bin/t1_new` (f2780444) and `bin/t1_base` (0f330b70) copied from the old disk, no rebuild; `run_t1.sh` and `lane5.sh` there. **lane5.sh, pid 53246** (done-file `runs/lane5_done`): n40, n40x, r1a, r1b (killed at 130, resumed), r1c, r1d, r2b, one at a time. The references b10, b40 and n10x are read from the old disk (readable).
- 22:00: rebased onto main (1a98cdb plus the tables worker's 08d6f32); no conflicts. The backhouse trees are my commits over 3f42ed4, so the checks judge this work's diff alone.
- Each run: `runs/<name>/{<name>.log, pid, done}`; `run_t1.sh` holds the settings.

## Next

1. Judge as the runs finish (`compare.py` on backhouse), record in IMPLICIT_TIER1.md.
2. SPEED_PLAN.md lever I row and section 5 item 6.

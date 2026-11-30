# Night of 29 November 2026: worker "implicit" (notes, kept current)

Brief: SPEED_PLAN.md section 5, item 6: samples from BDF2's interpolant, k and omega in the time error, the BDF2 history in the checkpoint, the measure, then (if time) a cheaper p0 sample. Criteria and results: `docs/evidence/IMPLICIT_TIER1.md`. Hard stop 00:35 CST.

## State

- 21:40 to 22:00: read the brief's files; code for items 1 to 3 written in the worktree (not built); criteria written in IMPLICIT_TIER1.md before any build of the new code.
- backhouse tree `/home/greff/crucible_n29_implicit`: `base` (3f42ed4, before this work) building since 21:55 (detached with `setsid -f nohup`; done-file `base/build_done`). A first launch with plain `nohup ... &` from `bash -s` died at once without starting (no output file): use `setsid -f` there.

## Running on backhouse

- base build: done-file `/home/greff/crucible_n29_implicit/base/build_done`.

## Next

1. Commit the criteria; copy the new source to `new`; build.
2. G1, G2, K1, S2, S1, K2, R1, R2, M, in pairs (at most 2 runs of mine at once, one thread each).

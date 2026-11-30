# Night of 29 November 2026: worker "tables" (no CVODES in the march)

Running notes, updated as the work goes. The design, its gates and every result are in `docs/evidence/TABLE_ALL.md`.

## State

- 21:40 CST: started. Brief: measure the CVODES fallback in tier 1's H2 lead by reason, design the cover (TABLE_ALL.md, committed before code), build it with tests, measure again.
- 21:48: the fallback counters built on backhouse (c49b097 on main).
- 21:57: TABLE_ALL.md's design and gates committed before any code (08d6f32 on main).
- 22:00: the lead passed on Ben's direction: no benchmarking tonight, because the machines are busy. Counts, not wall shares. Gate runs go one at a time at no more than 2 threads, builds at -j 4. P3(d) is left as a script, unlaunched (`tables_p3d_wall.sh` beside this file).
- 22:06: routes I and P built. Pair-test run 1: I1 and P2(e) pass; P1 and P2(a), (b), (d) fail; the O2/O samples threw. Recorded, fixed, and P2' stated (2a8734e).
- 22:09: pair-test run 2: I1, P1, P2(c), P2(e) pass; P2(a), (b), (d) and P2' fail (TABLE_ALL.md section 4).
- 22:10: **backhouse's WSL root filesystem went read-only** (ext4: bad block bitmap checksum, journal aborted; the first ext4 error was at 19:31, per the lead). Reported to the lead and not touched: no remount, fsck or restart, which is Ben's call.
- 22:11: b0 (routes on, base mesh) had reached 1 ms on the old disk before its end-dump write failed. **P3 passes on the base mesh:** 0 CVODES updates against a0's 771,022, and the series within 6.6e-12 of a0 (bar 1e-5).

## What ran where

**On the old disk, before 22:10:**
- a0 and a1 (the before-runs);
- pair-test runs 1 and 2;
- the skip and reaction tests (0 failures each, with the route code built in and the routes off);
- b0's run to 1 ms (its log and series were read back whole; only its end dump failed).

**On the RAM disk, after 22:12:** everything else. The tree is `/dev/shm/n29_tables` (`src`, `build`, `tmp` as TMPDIR, `runs`). It is lost if WSL restarts, so every result comes back through ssh and is committed here.

| Run | What | Where | PID | done-file |
|---|---|---|---|---|
| a0 | before, base mesh, 0 to 1 ms, 4 threads | old disk `runs/a0` | done | `runs/a0/job_done` (exit 0) |
| a1 | before, 1 level, 0 to 1 ms, 4 threads | old disk `runs/a1` | done | `runs/a1/job_done` (exit 0) |
| b0 | routes on, base mesh, 2 threads | old disk `runs/b0` | exited 1 at the end dump | none (the disk) |
| b1 | routes on, 1 level, 0 to 1 ms, 2 threads | `/dev/shm/n29tables_b1` (started 22:12, before the lead's layout) | 52051 | `/dev/shm/n29tables_b1/job_done` |
| build | pair test, skip test, tier 1 | `/dev/shm/n29_tables/build`, tmux n29tables_build | | `/dev/shm/n29_tables/runs/build_done` |

## The counts (measured)

| Run | CVODES to 1 ms | no H or O | f_H 1 | route I | route P |
|---|---|---|---|---|---|
| a0 | 771,022 | 241,923 | 529,099 | | |
| a1 level 0 | 1,233,578 | 650,164 | 583,414 | | |
| a1 level 1 | 3,621,561 | 782,960 | 2,838,601 | | |
| b0 | **0** | | | 242,305 | 527,974 |

## Next

1. b1 against a1 (P3 at 1 level).
2. Pair-test run 3 on the RAM disk, with the rate and K_c check against Cantera, to find P2'(a)'s 1.5e-4.
3. Set tier 1's `CRUCIBLE_CHEM_ROUTES` default to 1 once P3 has passed at both meshes; SPEED_PLAN.md's table row and section 5 item 5.

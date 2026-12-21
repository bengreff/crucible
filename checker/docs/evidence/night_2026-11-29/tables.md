# Night of 29 November 2026: worker "tables" (no CVODES in the march)

The design, every gate and every result are in `docs/evidence/TABLE_ALL.md`. These notes are the state and the next steps.

## Where it stands (23:26 CST)

- **The H2 lead has no CVODES calls left** (measured by count, routes I and P, tier 1's default since 16ef4c3).
  - Base mesh, 0 to 1 ms: 771,022 updates became 0.
  - 1 level: 4,855,139 became 0.
  - 2 levels, 0 to 0.5 ms: lead2's 11,390,340 became 0.
  - The series agree with the fallback runs to 6.6e-12 (base) and 7.7e-13 (1 level), against a bar of 1e-5.
- **The hot window is not covered.** H0 (i10s's 21.18 ms checkpoint to 21.20 ms, base mesh) counted 33,714 CVODES updates: 98.8% rich mixing-layer gas off Table B's band (f_H 0.18 to 0.9998), 0.6% dY above dY_max, 0.6% off the curve.
  - Cover 1, Table B's f_H axis widened to 0.99, fails 2(a) on the N gate at 2 dense nodes, which are not decision (i)'s kind.
  - Written anyway, the widened table places 60.4% of that gas, and 34% of what it places is more than 3 K off CVODES.
  - **Recommended next cover:** a per-cell stiff integrator of our own.
- **The table builders now build on backhouse:**
  - fix 3' (CVODES first-step retries to 1e-27 s) and fix A1' (Table A's solver and start retries);
  - rl10_s on Linux passes every gate (md5 a7260407), and so does Table A (0 failed nodes against 297; md5 c016b72e);
  - the provenance lines name the platform.
- **Why the builds "drifted":** October's tables were built on the Mac, tonight's on Linux. The code and the libraries are ruled out by measurement (TABLE_ALL.md, "the platform, not the code").
- **Route C** (cold premixed H2 and O2) is built and passes C1 and C2. It is on by default with the routes, and H0 found no such class to take.
- **Route P's accuracy:** P2 and P2' FAIL as registered (hot, strongly coupled states). P2'' (route P's domain, a T change of at most 1e-3 K) passes but for P2''(a) on X2, which fails as worded: 2 ulp of 1.0, the bar below double precision.
- **Not mine, reported:** `crucible_reaction_tests` failed 6 transport checks at 22:28 (f2296f5). On the tree as rebased at 23:23 it shows 0 failures (80ee90d's correction).
- **Today's main cannot read format-1 checkpoints** (f21dbb6 moved the checkpoint to version 2). i10s's checkpoints need an older binary: H0 ran on ed529a0 with this worker's reacting_flow laid over it.

## What ran where

- On backhouse's old disk before 22:10: a0, a1, pair-test runs 1 and 2, b0 (to 1 ms; only its end dump failed).
- On the RAM disk from 22:12 (wiped by the 22:50 repair, and re-sent after the 22:58 all-clear): everything else.
- Every result kept is in TABLE_ALL.md and in the commits.

## Running now

| Job | What | PID | done-file |
|---|---|---|---|
| b3 | done 23:26:06 (exit 0): 3 levels, 0 to 0.1 ms, 0 CVODES updates at every level | 22757 (exited) | `/dev/shm/n29_tables/runs/b3/job_done` |
| keepalive | `ssh backhouse "wsl -d Ubuntu -- sleep 5400"` from the Mac (ends about 00:28) | Mac background task | |

## Prepared, not launched

- `tables_p3d_wall.sh`: P3(d)'s wall comparison, routes off and on together, for a quiet backhouse.
- `tables_build_widened.sh`: cover 1's build (it ran; see TABLE_ALL.md).
- `tables_hot_window.sh`: H0 (it ran on a format-1 binary).

## Next (in order)

1. **The hot window's cover:** a per-cell stiff integrator of our own (Rosenbrock or BDF on the 10-species mechanism, with our own rate and Jacobian code checked against Cantera's as route P's rates were), designed in TABLE_ALL.md with gates before code. It is what the GPU path needs too.
2. **The lead's decisions:**
   - move tier 1 to the Linux-built rl10_s (it carries TABLE_B.md's deferred 23 October fixes);
   - the widened table's 2 dense N-gate nodes;
   - whether 2(c) should cover nodes no RL10 state reaches.
3. **H0 again after any cover**, on a format-1 binary from i10s's checkpoint, or from a version-2 checkpoint near t_L once one exists.
4. **P3(d) on a quiet machine.**
5. **The 3-level lead past 0.1 ms** (b3 counted 0 CVODES updates at all four levels to 0.1 ms, where lever A had 1,723,525).

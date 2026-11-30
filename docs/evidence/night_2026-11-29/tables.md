# Night of 29 November 2026: worker "tables" (no CVODES in the march)

Running notes, updated as the work goes. The design, its gates and every result are in `docs/evidence/TABLE_ALL.md`.

## State

- 21:40 CST: started. Brief: measure the CVODES fallback in tier 1's H2 lead by reason, design the cover (TABLE_ALL.md, committed before code), build it with tests, measure again.
- 21:48: the fallback counters built on backhouse (c49b097 on main).
- 21:57: TABLE_ALL.md's design and gates committed before any code (08d6f32 on main).
- 22:00: the lead passed on Ben's direction: no benchmarking tonight, because the machines are busy. Counts, not wall shares. Gate runs go one at a time at no more than 2 threads, builds at -j 4. P3(d) is left as a script, unlaunched (`tables_p3d_wall.sh` beside this file).
- 22:06 to 22:22: routes I and P built, and pair-test runs 1 to 6. Their record is in TABLE_ALL.md section 4.
  - P2 and P2' fail as registered.
  - Route P's rate and equilibrium agree with Cantera's to 9 digits.
  - The stiff error was found and fixed (the θ corrector), and route P's domain stated before run 6 (1e-3 K).
  - P2'' passes but for X2 at 2 ulp of 1.0.
- 22:10: **backhouse's WSL root filesystem went read-only** (ext4: bad block bitmap checksum, journal aborted; the first ext4 error was at 19:31, per the lead). Reported and not touched. From 22:12 all work ran on the RAM disk `/dev/shm/n29_tables`.
- 22:11 to 22:25: **P3 passes on both meshes**, on the first binary (b0, b1) and on the final one (b0f, b1f, md5 a43d7817): 0 CVODES updates in the lead to 1 ms. Tier 1's routes are on by default (16ef4c3 on main).
- 22:28: on the rebased tree, `crucible_reaction_tests` FAILs 6 transport checks: viscosity 8.7%, conductivity 11%, D_km 9.8% against Cantera, tol 1e-12. This is not this worker's code; reported to the lead, who passed it to runfail (likely f2296f5, the transport floor). `chemistry_skip` passes (0 failures), and so does `chemistry_pair` but for P2''(a)'s X2.
- 22:30: the lead closed backhouse from 22:45 for the disk repair (`wsl --shutdown`, e2fsck), which wipes `/dev/shm`. No ssh at all until the all-clear.

## What ran where

**On the old disk, before 22:10:**
- a0, a1;
- pair-test runs 1 and 2;
- the first skip and reaction tests (0 failures each);
- b0's run to 1 ms (only its end dump failed).

**On the RAM disk after 22:12:** b1, pair-test runs 3 to 6, b0f, b1f, b2, and the regression on the rebased tree. The RAM disk is wiped by the repair. Everything kept is in TABLE_ALL.md and here.

| Run | What | Result |
|---|---|---|
| a0 | before, base mesh, 0 to 1 ms | CVODES 771,022 (no H or O 241,923; f_H 1 529,099) |
| a1 | before, 1 level, 0 to 1 ms | CVODES 1,233,578 + 3,621,561 |
| b0, b0f | routes on, base mesh | CVODES 0; series within 6.6e-12 of a0 |
| b1, b1f | routes on, 1 level | CVODES 0 at both levels; series within 8.1e-13 and 7.7e-13 of a1 |
| b2 | routes on, 2 levels, 0 to 1 ms (2 threads; PID 58112) | running; to be read and stopped before 22:45 |

## Prepared, not launched

- `tables_p3d_wall.sh`: P3(d)'s wall comparison (routes off and on together, base mesh, 4 threads each), for a quiet backhouse.
- `tables_hot_window.sh`: the hot window's fallback by reason, from i10s's 21.18 ms checkpoint, with the routes on, to 21.20 ms, 2 threads.

## Next (in order)

1. After the all-clear, the hot window's fallback count (`tables_hot_window.sh`): which classes remain past t_L (the mixing layer off Table B's band, route P's refused hot pairs).
2. Their cover, designed in TABLE_ALL.md before code: widen Table B's f_H axis, or a second table, with gates in TABLE_B.md's style.
3. The 2-level lead's count to 1 ms, if b2 did not finish; then 3 levels.
4. P3(d) on a quiet machine.

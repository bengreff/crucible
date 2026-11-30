# Night of 29 November 2026: worker "tables" (no CVODES in the march)

Running notes, updated as the work goes. The design and its gates are in `docs/evidence/TABLE_ALL.md`.

## State

- 21:40 CST: started. Brief: measure the CVODES fallback in tier 1's H2 lead by reason, design the cover (TABLE_ALL.md, committed before code), build it with tests, measure again.
- 21:48: the fallback counters built on backhouse (c49b097 on main).
- 21:57: TABLE_ALL.md's design and gates committed before any code (08d6f32 on main).
- 22:00: the lead's direction from Ben: no benchmarking tonight (the machines are busy). Report counts, not wall shares. Gate runs one at a time at no more than 2 threads, builds at -j 4. The wall comparison (P3(d)) is left as a script, unlaunched.
- 22:04: routes I and P coded (`core/manifold_runtime.*` PairRuntime, `adapters/reaction.*` pairReactions, `adapters/reacting_flow.*` setPairRoutes, `tests/chemistry_pair_tests.cpp`, tier 1 `CRUCIBLE_CHEM_ROUTES`, default 0 until P3 passes); building on backhouse.

## The before-runs (done; counts measured)

| Run | Mesh | CVODES updates to 1 ms | no H or O (negative traces) | f_H 1 (H2, H, N2) |
|---|---|---|---|---|
| a0 | base | 771,022 | 241,923 | 529,099 (201 to 1,261 K, Y_H at most 5.3e-16) |
| a1 level 0 | base under 1 level | 1,233,578 | 650,164 | 583,414 (200 to 1,858 K, Y_H at most 1.4e-12) |
| a1 level 1 | 1 level | 3,621,561 | 782,960 | 2,838,601 (200 to 2,345 K, Y_H at most 8.9e-12) |

Both ran at 4 threads and nice 10 under load 35 to 49, before the 2-thread rule. They finished on their own: a0 at about 21:52, a1 at 22:00:15 (`runs/a*/job_done`: exit 0).

## Running on backhouse (tree `/home/greff/crucible_n29_tables`; source in `src`, build in `build`, runs in `runs`)

| Job | tmux | done-file |
|---|---|---|
| build (routes I and P, the pair test) | n29tables_build | `runs/build_done` |

## Next

1. Run `crucible_chemistry_pair_tests` (gates I1, P1, P2), `chemistry_skip` and `reaction` on backhouse.
2. b0 (base mesh, routes on, 2 threads, 0 to 1 ms) against a0, then b1 (1 level) against a1, one at a time: gate P3(a) to (c).
3. The P3(d) wall-time script is to be written and left unlaunched.

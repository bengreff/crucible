# Night of 29 November 2026: worker "tables" (no CVODES in the march)

Running notes, updated as the work goes. The design and its gates are in `docs/evidence/TABLE_ALL.md`.

## State

- 21:40 CST: started. Brief: measure the CVODES fallback in tier 1's H2 lead by reason, design the cover (TABLE_ALL.md, committed before code), build it with tests, measure again.
- 21:48: the fallback counters built on backhouse (`adapters/reacting_flow.*`: `Stats::fallback` by reason with the refused states' ranges and CVODES thread time, `Stats::hOnly` binned by Y_H and T; not checkpointed; tier 1 prints `ReactingFlow::fallbackReport` per level after the skip line).
- backhouse is shared tonight: load 40 to 49 on 28 threads at 21:50 (another project's jobs). Every wall time below is under that load.

## Running on backhouse (tree `/home/greff/crucible_n29_tables`; source in `src`, build in `build`, runs in `runs`)

| Run | What | tmux | PID (binary) | done-files |
|---|---|---|---|---|
| a0 | before: base mesh (levels 0), lead to 1 ms, 4 threads, `rl10_s.bin` (md5 1be4531e) | n29tables_a0 | 16466 | `runs/a0/job_done`, `runs/a0/a0_DEVELOPMENT_done` |
| a1 | before: 1 level, lead to 1 ms, 4 threads | n29tables_a1 | 16587 | `runs/a1/job_done`, `runs/a1/a1_DEVELOPMENT_done` |

## Next

1. Read a0 and a1's fallback lines; write TABLE_ALL.md's design and gates; commit before code.
2. Build the cover with its test; rerun a0 and a1 as b0 and b1; judge against the bars.

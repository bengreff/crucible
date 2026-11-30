# Worker "mhd", night of 29 November 2026: running notes

Goal: the first working piece of milestone M: the MHD step as a module beside `Flow` (core/mhd.*), on the same mesh, medium, reconstruction rule, SSPRK2 update and budgets, with checks pre-registered in docs/evidence/MHD.md. Hard stop 00:35 CST.

## State

- 22:07 start; worktree rebased onto main (c978a03).
- 22:13 backhouse: its Linux disk is read-only since 22:10 (lead's message); tree on the RAM disk /dev/shm/n29_mhd (src, build, tmp), TMPDIR there. Load average 5 to 20 on 28 threads.
- MHD.md written with checks A0, A to G and S pre-registered, committed before any of core/mhd.* exists.
- Note on the required reading: docs/parked/ASTRA_PLASMA_MODEL_2026-09-30.md quotes published impulse values of pulsed magnetic-nozzle experiments. They were in the repository since September; I read past them, did not use them, and do not repeat them. docs/parked/VALIDATION_MAENO2013.md was not opened beyond its headings.

## Running on backhouse (PIDs)

- none

## Next

1. core/mhd.hpp/.cpp, tests/mhd_tests.cpp, CMake target crucible_mhd_tests.
2. Build on backhouse, run A0, A, F, C, E, B, D, G, S one at a time.
3. Driver.

# Integration check of main, night of 29 November 2026

Worker "integrate". Tonight eight workers each built and checked their own branch at their own base; this is the check of main's tip as a whole. Raw summary lines: [ctest_2026-11-29_main.txt](ctest_2026-11-29_main.txt). Every number here is measured on backhouse unless labelled.

**Where and how.** Backhouse, WSL Ubuntu 24.04, gcc 13.3.0, cmake 3.28.3, nvcc from /usr/local/cuda, Release, Cantera on, app off. Tree on the RAM disk `/dev/shm/n29_integrate` (source by `git archive`, extracted with fresh file times so every pass is a full rebuild). Two build directories: the default configuration (every target), and the same with `-DCRUCIBLE_GPU=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc` (every target again plus the GPU's five). Builds at `-j 8`. Then `ctest -LE slow -j 2 --timeout 600` (20 of the 23 tests; `core_slow_verification`, `turbulence_pipe_verification` and `pasr_verification` are labelled slow and were not run), then tonight's checks that are not ctests, one at a time, then `gpu/checks.sh`. No timing run was made; the test times in the raw file are ctest's own and were taken on a loaded machine (load average 7 to 15 on 28 threads).

**Not run:** the three slow ctests; `crucible_ledger_c1` (L4, L4b, L4c: about 8 to 13 minutes and Table A); the tier 1, Mascotte and chamber drivers beyond tier 1's selftest; the table builders' full builds; `crucible_table_dump_replay` (needs a dump); G6 and G7 (the device's end-to-end run) unless `gpu/checks.sh` runs them; the Mac build and the app.

## Classes

- **(a) long-standing:** on record before tonight (the four tests of `implicit_prototype/ctest_2026-11-04_late.txt`, and the two more lines known on backhouse: KH-RT's mass since `face_inlet/ctest_2026-10-22_backhouse.txt`, the AMR spray's dt in SPEED_PLAN.md and SPRAY_SPEED.md).
- **(b) registered tonight** as a failure by its owner, with the owner's record named.
- **(c) new:** in neither list.

## Pass 1: main at 30c6385 (23:21 to 23:36 CST)

**Builds: yes, both.** Default configuration: exit 0, 0 warnings, 0 errors (28 s at -j 8). GPU configuration: exit 0, 0 errors, 2 warnings, the same one in each of the two kernel builds (fma, nofma): `gpu/device_solver.cu(245): warning #128-D: loop is not reachable`, in `mixtureTransport<NS>` instantiated with NS = 1 (a loop over the other species that is empty for one species; harmless as read, the gpu worker's to silence or leave).

**Fast ctest: 11 of 20 pass, 9 fail.**

| Test | Class | Failing lines (measured) | On record in |
|---|---|---|---|
| amr_verification | (a) | 3: level 1, 2, 3 closure 1.912e-14, 3.943e-14, 8.024e-14 against 1e-14 | the same digits as backhouse's 22 October run |
| amr_subcycling_verification | (a) | 5: p against the uniform coarse run at 64, 128, 256 columns 5.503e-03, 3.856e-03, 1.440e-03 against 0.001; orders 1.591 and 1.529 against 1.8 | the same digits as `ctest_2026-10-24_low_t.txt` |
| transport_verification | (a) | 2: radial momentum order 1.218, and 4b's 1.444, against 1.8 | 6 October |
| spray_verification | (a) | 2: S0(b) 1.245e+03 J/kg against 1e+03; KH-RT's liquid mass 1.044e-12 against 1e-13 (backhouse only) | SPRAY.md; FACE_INLET.md |
| spray_amr_verification | (a) | 1: every step's dt within the limit, 1.087e-12 against 1e-12 (backhouse only) | SPEED_PLAN.md 7.6, SPRAY_SPEED.md |
| ledger_verification | (b) antimatter | 2: L6a's two lines at 8.291e-07 against 1e-09 | LEDGER.md (L6a fails as registered) |
| energetic_verification | (b) antimatter | 3: P4's ratios 0.8736 and 0.8544 against 3.5 to 4.5; P7a 2.529e-13 against 1e-13 | ANTIMATTER.md |
| chemistry_pair | (b) tables | 4: P2''(a)'s X2 for H2/H and O2/O, 4.430 and 3.331, then 5.340 and 3.331 times the bar | TABLE_ALL.md (fails as worded) |
| low_temperature_verification | **(c)** | aborts: `Temperature iteration did not converge.` (core/medium.cpp:129) in its test 4, after tests 1 to 3 print ok | nowhere |

By class: (a) 5 tests, 13 lines; (b) 3 tests, 9 lines; (c) 1 test.

**Tonight's checks that are not ctests** (each one thread, each under 300 s):

| Check | Result | Class |
|---|---|---|
| `crucible_mhd_tests` c, e, g, b2, h, a2, fd | 0 failed each | |
| `crucible_mhd_tests` b | B plateau rho at z 0.55: 3.179e-02 against 1e-02 | (b) mhd, MHD.md 7 |
| `crucible_mhd_tests` d | D order 200 to 400: 1.526 against 1.6 | (b) mhd, MHD.md 7 |
| `crucible_mhd_tests` d2 | D2(b) order 400 to 800: 1.711, registered band 1.4 to 1.6 | (b) mhd, MHD.md 16 |
| `crucible_mhd_tests` i | I: 3.666 against 1e-02; order 3.384e-03 against 1.8 | (b) mhd, MHD.md 16 (mis-designed, replaced by I2) |
| `crucible_mhd_tests` i2 | I2 largest at 64: 1.729e-02 against 1e-02 | (b) mhd, MHD.md 16 |
| `crucible_mhd_tests` k, and `--upwind k` | K upwind order 1.094 against 1.4; energy kept 0.3621 against 0.05 | (b) mhd, MHD.md 17 |
| `crucible_mhd_nozzle`, `crucible_mhd_pulse`, `crucible_beamed_core` (defaults) | exit 0 each (drivers, not judged) | |
| `crucible_energetic_tests --field` | 0 failed | |
| `crucible_rl10_tier1 selftest` | 0 check(s) failed | |
| `gpu/checks.sh` (G1, G2, G2c, G3, G4, G5 at 128x32, both kernel builds, 12 runs) | all 12 PASS | |
| Table A's builder, run by `gpu/checks.sh` at this SHA | criterion 1 (nodes) FAIL | (b) tables, TABLE_ALL.md (the Linux build fails 297 nodes) |

The card was shared (47% busy, 2.3 GB in use before the checks, no process of another worker's on it by name); the 12 GPU runs took 35 s in all and are correctness checks only.

By class outside ctest: (b) 6 MHD checks with 8 failing lines, and the table builder's criterion; (a) none; (c) none.

## The new failure: low_temperature_verification aborts on backhouse. Not tonight's, and not an integration break

- **What:** `crucible_low_temperature_tests` exits 134 with `Temperature iteration did not converge.` thrown by `Medium::temperature` (core/medium.cpp:129). Run unbuffered, it prints tests 1, 2 and 3 with every line ok, then the heading of test 4 ("Below 200 K: round trips from 20 to 199.99 K, cv > 0 from 1 K, the floor below e(20 K)") and aborts. So the inversion of e to T does not reach its 1e-13 relative step in 100 iterations for at least one state below 200 K on the lowest ranges.
- **Not tonight's change, by targeted rebuilds on backhouse:** the same abort, at the same place, on 3f42ed4 (main before tonight) and on 0a10259 (24 October, the commit that added the test and the lowest ranges). The test file has not changed since 0a10259, and tonight's one change to core/medium.cpp (f2296f5, the transport floor) does not touch `temperature`.
- **So it is the platform.** The test's passes on record (LOW_T_THERMO.md, `ctest_2026-11-04_late.txt`) are all from the Mac (AppleClang). No record of it run on backhouse was found (searched tonight's notes, LOW_T_THERMO.md, SPEED_PLAN.md and the handoff). This is the second platform difference found tonight (the first: the table builders, TABLE_ALL.md).
- **Why it matters:** tier 1 runs on backhouse, and its cold hydrogen sits below 200 K. A state that makes `Medium::temperature` throw there would stop a run that opts in to the lowest ranges. Which state, and whether a run can reach it, is not traced.
- **Owner:** nobody tonight owns core/medium's inversion; the lowest ranges are the 24 October work. Suggested: runfail (the cold lead) or tables (who traced the builders' platform difference). Not fixed here: it is neither tiny nor unambiguous.
- **Next step for the owner:** print the composition, T0 and guess at the throw (test 4's loop), and the last iterates; likely candidates by reading are a Newton and bisection pair that alternates across the 200 K join where `lowest` switches (the `above` rule is fixed at the first iterate below 200 K), or a bracket that cannot close to 1e-13 of T. Guessed, not measured.

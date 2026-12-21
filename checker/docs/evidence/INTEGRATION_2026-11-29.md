# Integration check of main, night of 29 November 2026

Worker "integrate". Tonight eight workers each built and checked their own branch at their own base; this is the check of main's tip as a whole. Raw summary lines: [ctest_2026-11-29_main.txt](ctest_2026-11-29_main.txt). Every number here is measured on backhouse unless labelled.

**Where and how.** Backhouse, WSL Ubuntu 24.04, gcc 13.3.0, cmake 3.28.3, nvcc from /usr/local/cuda, Release, Cantera on, app off. Tree on the RAM disk `/dev/shm/n29_integrate` (source by `git archive`, extracted with fresh file times so every pass is a full rebuild). Two build directories: the default configuration (every target), and the same with `-DCRUCIBLE_GPU=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc` (every target again plus the GPU's five). Builds at `-j 8`. Then `ctest -LE slow -j 2 --timeout 600` (20 of the 23 tests; `core_slow_verification`, `turbulence_pipe_verification` and `pasr_verification` are labelled slow and were not run), then tonight's checks that are not ctests, one at a time, then `gpu/checks.sh`. No timing run was made; the test times in the raw file are ctest's own and were taken on a loaded machine (load average 7 to 15 on 28 threads).

**Not run:** the three slow ctests; `crucible_ledger_c1` (L4, L4b, L4c: about 8 to 13 minutes and Table A); the tier 1, Mascotte and chamber drivers beyond tier 1's selftest; the table builders' full builds; `crucible_table_dump_replay` (needs a dump); G6 and G7 (the device's end-to-end runs, which `gpu/checks.sh` does not run); the Mac build and the app.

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
- **Which states (a print-only diagnostic, 23:39 CST, measured):** in a scratch copy of 3f42ed4's test on the RAM disk (not in the repository), the throw in test 4's loop was caught and printed instead of ending the program. Of the 76,992 inversions (64 compositions, 401 temperatures, 3 guesses; derived) 14 throw: 5 states, in 4 of the 54 random compositions (indices 30, 43, 53 and 56), at T0 of 21.35, 22.25, 23.15, 29.45 and 30.80 K, from whichever guess (4 of the 5 states from all three guesses, T0 itself included; the fifth from two of them). The first has e = 4.15e7 J/kg at 21.35 K: a mixture with a large formation energy (radical-rich, inferred from that energy), held near 20 K. With the throws skipped, every check of the test passes ("0 failures"): tests 5 and 6 as well, and test 4's largest round-trip error over the inversions that return is 3.76e-13 of T0.
- **The cause, as far as traced:** the inversion stops only when a Newton step is under 1e-13 of T (core/medium.cpp:124). For these states the round-off of e is worth more than that in T: the measured round trip already misses by 3.76e-13, and one ulp of 4.15e7 J/kg is 7.5e-9 J/kg (derived). So the step never settles under the tolerance and the loop runs out its 100 iterations. That the Mac's build converges on the same test is then a matter of its rounding (a different compiler and standard library; the random compositions come from `std::uniform_real_distribution` and `std::pow`, which are not the same across them either). The last sentence is inferred, not measured: nothing was run on the Mac tonight.
- **Why it matters, and how much:** `Medium::temperature` can throw on backhouse, where tier 1 runs, for a state whose energy is large against cv T. The five states found are cold and radical-rich, which a rocket's cold hydrogen is not, and the ten pure species (H2 among them) and the other 50 mixtures invert at every temperature. So no run tonight is called into question by this (inferred), but the stopping rule is below round-off for part of the state space and the test cannot pass on Linux as written.
- **Owner:** nobody tonight owns core/medium's inversion; the lowest ranges are the 24 October work. Suggested: runfail (the cold lead). Not fixed here: a change to the engine's inversion is neither tiny nor mine. The choice is the owner's, stated before code: for example accept when the bracket has closed to adjacent doubles, or when the residual is at e's round-off.

## Pass 2 (interim): main at 12db9f6 (23:36 to 23:49 CST)

Main moved by 66 commits while pass 1 ran (the gpu worker's G6 and G7 and the igniter on the device, the implicit worker's part 2, the table builders' Linux fixes, the MHD dual energy and plume fraction, the spray's implicit heating, the fitted-coil field), so the whole check was repeated on it, as a full rebuild.

**Builds: yes, both.** Default configuration: exit 0, 0 warnings, 0 errors, 50 executables. GPU configuration: exit 0, 0 errors, the same 2 warnings (now `gpu/device_solver.cu(249)`), and the GPU's 5 targets.

**Fast ctest: 12 of 20 pass, 8 fail.** Every failing line of pass 1 is printed again with the same digits, with one change of verdict:

- **spray_amr_verification now passes** (it was the long-standing backhouse failure at 1.087e-12 against 1e-12). The cause is 8a82b9e, the spray's implicit heating, and its owner recorded the change before this check saw it: SPRAY_SPEED.md 7.4, "one verdict changes, from FAIL to PASS", 1.087e-12 to 1.7e-15, kept there as a criterion missed as worded. Nothing went from pass to fail.

By class: (a) 4 tests, 12 lines (amr 3, amr_subcycling 5, transport 2, spray 2); (b) 3 tests, 9 lines (ledger L6a, energetic P4 and P7a, chemistry_pair P2''(a)); (c) 1 test, low_temperature_verification, as in pass 1.

**Outside ctest:** the same as pass 1 line for line: MHD B, D, D2(b), I, I2 and K fail as registered with the same digits (8 lines); c, e, g, b2, h, a2 and fd pass; the two MHD drivers and the beamed core exit 0; `crucible_energetic_tests --field` 0 failed; tier 1's selftest 0 check(s) failed; G1 to G5 pass on both kernel builds (12 runs, 24 s), G5 now on the 5 October Table A (`gpu/checks.sh` no longer rebuilds the table, so the builder's criterion-1 line is gone from this pass).

**One slip of mine, reported:** when pass 2's GPU checks started (23:48:21) the gpu worker's run `crucible_gpu_bench_nofma c1 64 12 6e-3` (PID 40489, 76 s old) was on the card. My script printed it and went on; it should have waited. The 12 checks shared the card with it for 24 s. Sharing the card does not change either program's numbers (no timing was taken by me); if that run reported a time, the time is not clean. The final pass waits for the card or skips the GPU checks.

## Pass 3 (interim): main at 6c8ae92 (23:50 to 00:03 CST)

The evaluation (core/evaluation.*, `evaluation_verification`, tier 1's driver, `ledger_c1`'s E3), the pulsed MHD driver's closed end and the ledger's liquid line landed after pass 2; full rebuild again.

**Builds: yes, both.** Default: exit 0, 0 warnings, 51 executables, 24 tests (21 fast). GPU: exit 0, the same 2 warnings.

**Fast ctest: 12 of 21 pass, 9 fail.** Pass 2's failing lines repeat with the same digits, and one test is new in the list:

- **evaluation_verification, class (b), owner evaluate:** E2's mass flow 3.620e-12 and thrust 5.032e-12 against 1e-12. Both are on record as failing (EVALUATION.md section 9: 3.6e-12 and 5.0e-12, "in the test's reference, as E2b shows").

By class: (a) 4 tests (amr, amr_subcycling, transport, spray); (b) 4 tests (ledger, energetic, chemistry_pair, evaluation); (c) 1 test, low_temperature_verification, still aborting at this SHA. Its fix (c4fad39, by the worker the lead gave it to) landed on main after 6c8ae92 and is judged in the final pass.

**Outside ctest:** as pass 2 line for line (MHD B, D, D2(b), I, I2, K as registered; the rest pass; drivers exit 0; tier 1's selftest 0 failed). G1 to G5 pass on both kernel builds; this time the script waited about 50 s for the card to be free before it started them.

## Pass 4 (interim): main at aa967e7 (00:04 to 00:15 CST, 30 November)

Route R (adapters/chem_integrator.*, `crucible_chem_integrator_tests`), the low-temperature fix (c4fad39), the beamed core's paper mode and the pulsed driver's closed end were on main by then; full rebuild.

**Builds: yes, both.** Default: exit 0, 0 warnings, 52 executables. GPU: exit 0, the same 2 warnings.

**Fast ctest: 13 of 21 pass, 8 fail.** One change from pass 3:

- **low_temperature_verification now passes on backhouse** (1.5 s). c4fad39 returns from `Medium::temperature` where bisection hands back the current iterate, and test 4 now prints the state that threw: composition 30 at 21.349925 K round-trips to 2.0102e-13 of T0 (tolerance 1e-09). Pass 1's class (c) failure is closed by the worker the lead gave it to ("lowt"; LOW_T_THERMO.md (f)).

By class: (a) 4 tests (amr, amr_subcycling, transport, spray), (b) 4 tests (ledger, energetic, chemistry_pair, evaluation), all with pass 3's digits; (c) none.

**Outside ctest:** the MHD checks as before, with de3 and ap added (both 0 failed); the drivers exit 0; tier 1's selftest 0 failed; `tools/assemble_band.py --selftest` exits 0; G1 to G5 pass on both kernel builds (12 runs, card free). New:

- **`crucible_chem_integrator_tests` (not a ctest) exits 1 with 10 failing lines, class (b), owner chem:** R1 fresh 1.050e+03 and 9.736e+02 against 100; R1 between 6.202e+02 and 5.966e+02; R3's refused shares 8.036e-02, 2.381e-02 and 2.262e-01 against 1e-02, on both mechanisms. These are the numbers of CHEM_INTEGRATOR.md's run with amendment A1 (1,050 / 974, 620 / 597, 8.0% / 2.4% / 22.6%), recorded there as FAIL; the test's default scheme is the one those rows were run on.

## FINAL pass: main at 6f0c894 (00:15 to 00:22 CST, 30 November)

The lead named 6f0c894 as main's final code tip (every worker stopped; only docs follow). Since pass 4: the implicit worker's part 3 (tier 1's passing samples as period means, checkpoint version 4, Anderson acceleration the default of the implicit step) and the gpu worker's G8, G8b and G8c. Full rebuild of both configurations. ctest ran at -j 2; the GPU build, the checks that are not ctests and the GPU checks ran beside it in a side lane, one at a time.

**Builds: yes, both.** Default configuration: exit 0, 0 warnings, 0 errors, 52 executables, 24 tests. GPU configuration: exit 0, 0 errors, 2 warnings (`gpu/device_solver.cu(249): warning #128-D: loop is not reachable`, once in each kernel build), the GPU's 5 targets.

**Fast ctest: 13 of 21 pass, 8 fail, and the failing lines are identical to pass 4's as sorted sets (31 lines, values included).**

| Class | Tests | Failing check lines |
|---|---|---|
| (a) long-standing | 4: amr_verification, amr_subcycling_verification, transport_verification, spray_verification | 12 (3, 5, 2, 2), pass 1's digits |
| (b) registered tonight | 4: ledger_verification (L6a; antimatter), energetic_verification (P4, P7a; antimatter), chemistry_pair (P2''(a) X2; tables), evaluation_verification (E2's two bars; evaluate) | 11 (2, 3, 4, 2) |
| (c) new | 0 | 0 |

Passing, among the 13: low_temperature_verification (on backhouse, with c4fad39), spray_amr_verification (with 8a82b9e), core, turbulence, reaction, thermo, mixture, face_inlet, chemistry_skip, mhd.

**Outside ctest** (class (b) where failing, none new):

- `crucible_mhd_tests`: B, D, D2(b), I (2 lines), I2 and K (2 lines, and again under `--upwind`) fail as registered with pass 1's digits; c, e, g, b2, h, a2, fd, de3 and ap exit 0.
- `crucible_chem_integrator_tests`: exit 1, the same 10 lines as pass 4 (route R's R1 fresh and between, R3's three refused shares, on both mechanisms), as CHEM_INTEGRATOR.md records them.
- `crucible_mhd_nozzle`, `crucible_mhd_pulse`, `crucible_beamed_core`: exit 0. `crucible_energetic_tests --field`: exit 0. `crucible_rl10_tier1 selftest`: exit 0. `tools/assemble_band.py --selftest`: exit 0.
- GPU, card free of other jobs by name (47% busy and 2.3 GB in use before the checks, as in the earlier passes): `gpu/checks.sh` G1, G2, G2c, G3, G4, G5 PASS on both kernel builds (12 runs). G8's count on C1 64x12 to 0.1 ms, device only, FMA-off build: 985 steps, 0 rejected, 3 device-to-host copies a step (none pageable), 0 host-to-device, 3 synchronisations, 0 host loops, which is GPU_PORT.md's figure after G8b. G8c PASS on both cases (inviscid and SST at 128x32, 20 steps, the rejection forced at step 5: bitwise equal, 1 rejection each).

**Verdict for 6f0c894:** builds: yes (default and GPU). Failures: (a) 4 tests; (b) 4 tests and, outside ctest, 6 MHD checks and route R's test; (c) 0. No integration break was found in any of the five passes: no failing line appeared that its owner had not registered, except pass 1's low-temperature abort, which predates tonight and was fixed tonight.

## What was not checked, and what to run first next session

1. The three slow ctests (`core_slow_verification`, `turbulence_pipe_verification`, `pasr_verification`) on main's tip. This check did not run them; whether a worker ran them on its own tree tonight was not looked up.
2. `crucible_ledger_c1` on the tip (L4 to L4c and the evaluation's E3 in one run, about 8 to 13 minutes with Table A), and a tier 1 development run through a checkpoint and restart at version 4: the checkpoint format moved to versions 2, 3 and 4 tonight under more than one worker, and this check ran tier 1's selftest only.
3. The Mac build (AppleClang) and the app: nothing was built on the Mac tonight, and two platform differences were found in the other direction.
4. The unreachable-loop warning in `gpu/device_solver.cu` (NS = 1) is the build's only warning.

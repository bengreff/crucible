# Worker "mhd", night of 29 November 2026: running notes

Goal: the first working piece of milestone M: the MHD step as a module beside `Flow` (core/mhd.*), on the same mesh, medium, reconstruction rule, SSPRK2 update and budgets, with checks pre-registered in docs/evidence/MHD.md. Hard stop 00:35 CST.

## State

- 22:07 start; worktree rebased onto main (c978a03).
- 22:13 backhouse: its Linux disk is read-only since 22:10 (lead's message); tree on the RAM disk /dev/shm/n29_mhd (src, build, tmp), TMPDIR there. Load average 5 to 20 on 28 threads.
- MHD.md written with checks A0, A to G and S pre-registered, committed before any of core/mhd.* exists.
- Note on the required reading: docs/parked/ASTRA_PLASMA_MODEL_2026-09-30.md quotes published impulse values of pulsed magnetic-nozzle experiments. They were in the repository since September; I read past them, did not use them, and do not repeat them. docs/parked/VALIDATION_MAENO2013.md was not opened beyond its headings.
- 22:24 core/mhd.*, tests/mhd_tests.cpp written; built on backhouse at 22:25 (no warnings in core/mhd.*).
- 22:25 to 22:28 all checks run (one at a time, one thread, each under 30 s): A0 FAIL then fixed (p* test) and PASS; A PASS bit for bit; B FAIL on one of eight plateau values (rho at z 0.55, 3.2% against 1%), its orders and budgets PASS; C, E, F, G, S PASS; D FAIL on the L1 order (1.53 against 1.6), its speed and split checks PASS. Results table in MHD.md section 7.
- 22:28 committed; rebased onto main with core/coil (CMakeLists conflict resolved: both library lists and both test targets kept).
- 22:30 switched mu0 to core/coil's field::kMu0 (CODATA 2018; one constant for both regimes), added appliedField(field::Field) and the driver tests/mhd_nozzle.cpp (core/coil's loop). Rebuilt; A0, A, F, S, C, E rerun, same verdicts.
- 22:31 two further ssh calls to run B, D, G and the driver were refused by the session's permission classifier; backhouse also closes at 22:45 for the disk repair (lead). So the driver has not run, and B, D, G were not rerun on the mu0 change.
- 22:33 lead merged to main (ae578ff). Asked, while backhouse is down: diagnose B and D by reading and register their corrections; the integration plan; the exit station's elements with ionization as the bound line. Rule from the lead: main takes only built code in core/ and tests/; docs-only commits are cherry-picked by name.
- 22:35 MHD.md sections 9 to 11 (on main): B's station sits 7.9 cells of nz 800 into the contact's smeared tail (contact near z 0.560 from the reference's u_z 0.599, derived); D's order is minmod's h^1.5 at a smooth extremum (heuristic). Amended checks B2 (plateaus by a fixed flatness rule) and D2 ((a) unlimited slopes, order at least 1.9; (b) the minmod pair 400 to 800 predicted in [1.4, 1.6]). Section 10: the integration plan (eight private pieces of Flow). Section 11: elements, ionization as the bound line via MhdDefinition::boundEnthalpy (hydrogen 1.516e9 J/kg, derived), the coil as the body line.
- 22:40 section 12 registered (on main): checks H (z-pinch equilibrium) and I (Ferraro isorotation) for the hoop terms, which A to G never exercise.
- 22:43 section 11 addendum (docs): with a conducting wall the coil also pushes on the wall's induced sheet, so the coil's own force is minus the open ends' cross stress (Field::coilForce); device thrust unchanged.
- 22:46 section 13 registered: species in the MHD step and check A2 (two-species Sod against Flow).
- The commits marked NOT BUILT (boundEnthalpy, unlimitedAxialSlopes, b2, d2, h, i, coilForce, the driver's storage, species with a2) were built and run at 22:58 (section 16).
- 22:57 all-clear: tree re-sent to /dev/shm/n29_mhd; the branch tip (all the formerly unbuilt commits) built with no warnings; every check run (MHD.md section 16): A2 bit for bit, B2, D2(a), H PASS; D2(b), I FAIL (I mis-designed: line-tied wall), I2 registered and run (largest 1.7e-2 against 1e-2 FAIL, converging); the nozzle driver ran 3,000 steps.
- 23:04 section 17 registered (upwinded EMF, check K); 23:06 K FAILS with the upwinded EMF (more dissipative than the mean); the default stays the mean.
- 23:09 to 23:11 the pulsed driver (section 18): with a coil field and a tenuous background it stops at step about 200 (low-beta positivity); without the field, 4,000 steps, budgets at round-off; the pulse ledger needs the plume fraction.
- 23:13 to 23:17 the core/flow integration (section 19): the patch applied to main 4808504, core/mhd on the shared reconstruction; FD digests identical, the core suite's output identical, A and A2 bit for bit.
- Candidate for the plan's "magnetic-nozzle limit check" (not registered): the low-beta paraxial limit, where a supersonic plasma follows its flux tube, A proportional to 1/B, and the on-axis Mach number follows the area-Mach relation. It needs the plasma-vacuum treatment: with the wall on the flux tube the wall, not the field, would do the confining, so the check would not test the field.

## Running on backhouse (PIDs)

- none (every run is a foreground ssh that returned). Scratch on the RAM disk: /dev/shm/n29_mhd/src, build, srcA, buildA, tmp (safe to clear).

## Next

1. Dual energy (section 8, item 5): the blocker for every magnetized low-beta case (C's strong loop, the pulsed driver with a field).
2. The elements carry the plume fraction, and the pulse ledger takes the pulse's share (section 18).
3. Section 10's steps 3, 7, 8 (the face-flux policy, stableDt's hooks, the field as a block of Flow's state).
4. MHD.md section 8, the rest in order.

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
- 23:18 to 23:21 dual energy (section 20) registered, built and run: DE1 to DE3 PASS (the strong loop now runs, budgets at round-off with the sync booked), and both magnetized pulsed runs that stopped near step 200 now complete 4,000 steps (DE4, reported).
- 23:22 section 21: the plume fraction for the pulse ledger defined (not built).
- Candidate for the plan's "magnetic-nozzle limit check" (not registered): the low-beta paraxial limit, where a supersonic plasma follows its flux tube, A proportional to 1/B, and the on-axis Mach number follows the area-Mach relation. It needs the plasma-vacuum treatment: with the wall on the flux tube the wall, not the field, would do the confining, so the check would not test the field.

## Running on backhouse (PIDs)

- none (every run is a foreground ssh that returned). Scratch on the RAM disk: /dev/shm/n29_mhd/src, build, srcA, buildA, tmp (safe to clear).

## Next

1. The plume fraction in code (section 21: Mhd::ledgerInputs weighted by a species), then rerun the pulsed driver with dual energy and read the pulse ledger.
2. Re-register the nozzle driver and the pulsed driver with dual energy on; look at the tenuous case's HLL fallbacks (4,706 in 4,000 steps).
3. I2's first-order largest value: locate it (axis, ends or wall row).
4. Section 10's steps 3, 7, 8 (the face-flux policy, stableDt's hooks, the field as a block of Flow's state).
5. MHD.md section 8, the rest in order (the vacuum region of section 14 with V1 to V4; the insulating wall; Hall).

## mhd2 (worker "mhd2", from 23:23 CST)

Took over at the previous owner's context limit. Worktree rebased onto main (e6d6e21). Tree on backhouse's RAM disk: /dev/shm/n29_mhd2 (src, build, tmp), TMPDIR there; nothing on the Linux disk. Every build and run a foreground ssh, one at a time, one thread.

- 23:30 MHD.md sections 22 to 24 registered and committed before the code (plume fraction with PF1 to PF3; applicability with AP1 to AP3 on hand values; both drivers re-registered with dual energy on, N-DE and P-DE).
- 23:32 built (no warnings) and run: AP1 to AP3 PASS (largest 2.3e-7 against the hand values); A, A2 bit for bit; F, S as before.
- 23:33 N-DE PASS (nozzle dual on is bit for bit the off run: sync 0, no entropy cells). P-DE PASS on both backgrounds (DE4's numbers to their digits, budgets at most 1.6e-14). PF1 2.3e-15, PF2 6.1e-15, PF3 1.9e-15 PASS.
- The applicability report (measured): the nozzle driver is OUTSIDE the resistive MHD range (70% of the domain's mass and 20% of the exit column's in outside cells; d_i / L up to 1.7). The pulsed driver is "marginal" everywhere because the Coulomb logarithm is at its floor in nearly every cell: the declared pulse is a cold gas (about 0.035 eV, derived), ionized only by declaration. The monitor needs an ionization-equilibrium (Saha) row; "marginal" understates this case.
- 23:34 found (derived): section 22's pulse-ledger storage counted the initially present pulse twice (residual 161%). Section 26 registered the amended storage before the code; then an addendum (upstream end) before the rerun.
- 23:37 to 23:39 rebuilt and rerun: amended residual 64%; the background's gain 36.6%; the upstream end z = 0 carries 25.5% (more pulse mass leaves there than at the exit); the rest 1.9%. The driver's open duct is the wrong control volume for a pulse ledger.
- 23:37 I2's location (print only, section 27): the largest error sits where the axis meets an end, but the interior's maximum is within 11% and also first order, so it is not one boundary row's; the wall row is second order.
- Messages: "ready" sent to main after 9f7965d and after f95e766 (rebased); the lead merged to f95e766.
- 23:41 section 28 registered (book both ends); set aside unbuilt at the lead's instruction (close the back instead).
- 23:44 section 29 registered: MhdDefinition::closedUpstream (a conducting end plate at z = 0) and the background's gain as its own pulse-ledger line; CE1 to CE3.
- 23:45 to 23:47 built and run: CE1 PASS (open driver identical, A, A2 bit for bit, ledger tests as before with L6a's registered FAIL unchanged), CE2 PASS (plate mass flow 0, budgets at most 6.7e-15), CE3 PASS: residual 0.68% of E with the background's gain (42.6%) as its line. Impulse 3.08e-3 N s, 0.45 of the pulse expelled, coupling 0.234 (a declared case, not a result). Default-path regression (nozzle, A0, C, E, F, G, H, S) unchanged.
- I2, left as recorded: first order in its largest value on the axis row, the end columns and the interior alike (0.95, 0.91, 0.86), second order only on the wall row, 1.66 in RMS. What it implies for the scheme (inferred): pointwise maxima of b_theta induced by rotation converge at first order wherever they sit, while volume integrals converge faster; a quantity read at a point (a local swirl or field maximum) should carry a first-order discretization band, an integral (torque, energy) a faster one. The cause is not located; the candidates are the minmod limiter (D's minmod order 1.5 to 1.7 and 2.0 without it), the cell-value hoop term near the axis, and the zero-gradient ends.

### Running on backhouse

- none (every run returned). Scratch: /dev/shm/n29_mhd2 (safe to clear).

### Next (in order)

1. Done at 23:47 (section 29): the back closed. Remaining for the pulse ledger: V4 (the background's influence: rho_bg and rho_bg / 4), since the background's gain is 43% of the energy; and the plate's force line named in the thrust ledger (it now sits in the inlet momentum flux line).
2. The applicability monitor's next rows: ionization equilibrium (Saha, so a cold "plasma" is reported outside), the ion gyroradius, the omitted Ohm's-law terms (VALIDITY_MONITOR.md rows 4 and 6), and the share of each reported integral from outside cells (the monitor's report rule, section 14) in place of tonight's mass shares.
3. I2: print the interior maximum's location, then rerun with a changed end treatment to separate the ends from the axis.
4. The closed-back pulsed driver at 1e-6 kg/m^3 and 1 Pa (not run tonight; the open one had not expelled any pulse by 1.06e-5 s).
5. The previous owner's items 4 and 5 (section 10's steps 3, 7, 8; the vacuum region V1 to V4; the insulating wall; Hall). Hall is what the nozzle driver's d_i / L says it needs.

# GPU port of the gas step: first step (29 November 2026)

SPEED_PLAN.md section 5, item 1: the one-level gas step in CUDA, FP64, with a measured cell-updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Labels as in SPEED_PLAN.md: **measured**, **derived**, **guessed**, **spec**.

## Verdict

- **The inviscid core of the explicit gas step is on the device and matches the CPU `Flow`** to 3.6e-15 after 100 steps with FMA off (bit for bit through step 10 on 256x64) and to 8.0e-15 with FMA on, against a pre-registered bound of 1e-11 (check G1, measured).
- **Molecular transport is on the device too** (laminar: mixture-averaged properties, least-squares gradients, stress, conduction and species diffusion, isothermal no-slip walls) and matches the CPU bit for bit in every cell for all 100 steps with FMA off, and to 7.0e-15 with FMA on, against the same bound (check G2, measured on the RAM disk after backhouse's disk went read-only at 22:10).
- **The transport floor** (main's cc91307, settled in 80ee90d: the fits' polynomials held below `TransportFits::floor` when the caller names one) is mirrored on the device; check G2c (a 150 K slug) passed at 1.9e-15 with FMA off and 3.5e-14 with FMA on, against 1e-11, under cc91307's rule (measured). G2, G2c (amended to name its 300 K floor) and G3 are to be rerun under 80ee90d's rule after backhouse's disk repair.
- **SST-2003 is on the device too** (wall-resolved: k and omega carried and diffused, the eddy viscosity with F1 and F2, the turbulent stress, conduction and species flux, the Strang-split MPRK22 sources): D(100) = 1.4e-15 with FMA off and 1.2e-14 with FMA on, over the bulk, the species, rho k and rho omega, against the same bound (check G3, measured).
- **Wall functions and Table A's lookup are on the device too** (written on the Mac while backhouse was off limits, then built at 22:58 without a compiler error): check G4 (wall functions) D(100) = 5.7e-15 with FMA off and 6.6e-15 with FMA on; check G5 (Table A, all 4,096 cells through the table at every step, none outside it) 7.5e-15 and 7.0e-15; bound 1e-11 (measured). gpu/checks.sh builds everything and runs G1 to G5 in one go.
- **The first end-to-end engine run on the device** (check G6, measured): C1 from t = 0 to 6 ms on 64x12 (valve ramp, igniter, light-off, Table A after every step), 102,227 steps on each side, none rejected, no cell outside the table. At every one of 3,000 samples the period-mean injector pressure agreed with the CPU's to 2.7e-15, the vacuum thrust to 1.1e-12 and the outlet flow to 2.8e-13 of its value (floored at 1e-3 of 0.4 kg/s), and the final period means to all ten printed digits (0.3999996641 kg/s, 3.277833323 MPa, 1679.829423 N). **G6 FAILS as registered, and as amended, on its balance-error bound**: the balance errors differed by up to 5.3e-12 against a registered 1e-12 (and, as registered, on the outlet's relative measure while the outlet carried only round-off). They are normalised by the initial mass, the 1000 Pa ambient fill, about a thousandth of the 2.3e-3 kg supplied (estimated), so 5.3e-12 is about 4e-15 of the throughput. That is a defect of the bound, my explanation; the FAIL stands as registered. **G6b**, a new check registered before its run, with the budgets over the throughput, on the FMA-off build: **PASS** (mass 2.4e-15, energy 4.3e-14 of the throughput; the history as G6's).
- **The host's traffic per step, counted** (checks G8 and G8b, measured on C1): from 12 device-to-host copies (8 into pageable memory), 1 host-to-device copy, 4 synchronisations and 6 host loops over face data per step to 3 copies (none pageable), 0, 3 and 0. The budgets' boundary sums now run on the device in the CPU's order without FMA, the reports come back in one pinned copy per synchronisation, and the first stage's status is read with the second's. G1 to G5 and G6b print the same lines as before. What this is worth in milliseconds is not measured (no timing tonight); the supply face's bisection, already on the device, is untouched and still the largest part of the small-mesh floor (read from the code and the earlier profile).
- **The ledger from the device state** (check G7, PASS, measured): thrust 1679.8305 N, Isp 428.238 s, efficiency and residual equal to the CPU's within 1.2e-15.
- Under main's settled floor rule (80ee90d) G1, G2, G2c (amended) and G3 reran on the same build: G1, G2 and G2c reproduced their lines exactly, and G3 returned to its first result's lines (D(100) 1.4e-15 with FMA off, 61% of cells bitwise), as expected once the default fits carry no floor.
- **Provisional rate (shared card and loaded CPU): 3.0e7 cell updates per second** in FP64 on 2.07M cells (FMA build, measured; 2.35e7 with FMA off). This is the inviscid step only. Each missing term (below) will lower it. Ben's instruction at about 22:05: timings tonight are unreliable because the machines are busy, so this one figure stays provisional, and SPEED_PLAN.md's verdict is not rewritten from it.
- Against `Flow::step` on the same case, mesh and state, at backhouse load average 34 to 39 on 28 threads (the CPU figures are therefore low): about 50 times one CPU thread and about 19 times four at 262k cells (measured both sides); about 66 and 25 at 2.07M cells (derived, with the CPU's 262k-cell rates). The plan guessed 50 to 400 against four threads, for the full step.
- Not yet measured: the FP64 instruction count. Nsight Compute is refused the counters on this driver (ERR_NVGPUCTRPERM: on Windows, counter access is admin-only until "Allow access to the GPU performance counters to all users" is set in the NVIDIA Control Panel, which is Ben's call). The bound below comes from the achieved FP64 peak instead.

## What is on the device, and what is not yet

On the device (gpu/device_solver.cu, each kernel a port of the `Flow` function it names, with the same operations in the same order):
- `Flow::refresh` (normalised mass fractions, the admissibility test, `Medium::temperature`'s safeguarded Newton with the lowest-range logic, the frozen sound speed, the primitives);
- `Flow::stableDt` with its diffusive bound (a device-wide minimum by `atomicMin` on the bits of the positive doubles);
- `Flow::axialSlopes` and `Flow::radialProfiles` (limited slopes, one-sided at the plate, exit and wall rows, r^2 curvature on the axis row, the pressure source);
- `Flow::radialFace` and `Flow::axialFace` with `hllc`, `faceThermal`, the slip side wall, the Chamber outlet (including the non-reflecting option and ambient backflow), and `Flow::supplyFace` on the injector rings (run on a second stream beside the other faces);
- `Flow::gather`, `rhs`'s finish, `firstStage` and `secondStage`'s updates, their admissibility checks, `Flow::step`'s up-to-14 halvings and its landing on the supplies' schedule events.

Also on the device since G2: `Medium::transport`, `Flow::transportProperties`, `Flow::transportGradients`, `transportFluxes`' faces and cell sums with the hoop stress. Since G3: `Flow::eddyViscosity` (F1, F2, mu_t, the eddy conductivity and diffusivities, the frozen source coefficients), `Flow::turbulenceSource` (MPRK22), the Strang halves of `firstStage` and `secondStage` with their admissibility checks, the rho k clip, the wall omega of the no-slip cells, k and omega in the reconstruction, the faces, the supply face and the outlet's ambient backflow.

Since G4: the wall functions (`Flow::wallSolve` with core/walls.cpp's law copied for the device, the law's flux at the wall faces, `Flow::prescribeCell` after each stage, the prescribed cells' turbulence equations off). Since G5: Table A (`EquilibriumTable::lookup` and `ReactingFlow::reactTable`'s table path, `Solver::project`; cells outside the table are counted and left for a host fallback the device does not yet have).

Not yet on the device, and refused by `gpu::unsupported` (gpu/device_flow.cpp):
- SST's property corrections and consistent flux; SST with slip walls; the printed wall-function derivative;
- Table A's Cantera fallback for cells outside it, Table B, and finite-rate chemistry (CVODES);
- with transport: the unity-Lewis discriminator; slip walls with transport are ported but not yet checked;
- open-area supplies, the low-Mach options, temperature reconstruction, the bounded-enthalpy options, Nozzle and other cases, species counts other than 1 and 10 (the kernels are templated on the count).

Since G6: the igniter (`Flow::gather`'s share, the power per attempt, its schedule events), and the budgets: `Flow::rhs`'s boundary rates and `Flow::accept`'s sums kept on the host from the device's boundary face fluxes in the CPU's order, with `Flow::measurements()` of the device state (`gpu::measurementsOf`) and the device's primitives for the ledger (`gpu::primitivesOf`). Not booked yet: the clipped and prescribed turbulent energies (reporting fields only, outside the energy balance).

Not on the device and not refused: body force, heating and `Flow::exchange` (a caller must not set them), AMR regions, checkpoints and the implicit step.

On the CPU, the viscous and SST step costs 3.1 times the inviscid per update (Mac, tests/step_cost.cpp, 5 October 2026, measured: 2.36e5 against 7.29e5 updates per second, frozen, one thread). If the device kept that ratio, the full step would run at about 1e7 per second (guessed).

Code: gpu/device_solver.hpp and .cu (the device step behind a plain-array `Setup`, so the .cu sees no core header), gpu/device_flow.hpp and .cpp (a `Flow`'s mesh, medium, definition and state as a `Setup`; core/ is unchanged), gpu/gpu_bench.cpp (G1 and the benchmark), gpu/fp64_peak.cu (the achieved FP64 rate), gpu/bench.sh (the benchmark to rerun on a quiet machine), gpu/checks.sh (G1 to G5 in one go, with Table A built first). CMake: `-DCRUCIBLE_GPU=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc` (default OFF); two builds of the kernels, `crucible_gpu_bench_fma` (nvcc's default contraction) and `crucible_gpu_bench_nofma` (`-fmad=false`).

## Check G1: the device step against the CPU `Flow` (pre-registered before the device code was built or run)

Written and committed on 29 November 2026 at about 21:55 CST, before any device code existed.

**The case.** The C1 chamber contour of tests/step_cost.cpp (copied into gpu/), h2o2.yaml's 10 species, inviscid with slip walls, second order, CFL 0.4, no low-Mach correction, the default reconstruction (rho, u_z, u_r, p and the mass fractions), one supply over the whole face (premixed H2/O2 at O/F 5, 0.4 kg/s, 300 K) open from t = 0 with a 1e-9 s ramp, ambient N2 at 1000 Pa and 300 K at the exit. The initial state is the quasi-1-D isentropic flow of complete-combustion products (mass fractions H2O 0.9375, H2 0.0625) at T0 = 3000 K and p0 = 2.8 MPa through the contour, subsonic before the throat and supersonic after, with the frozen ratio of specific heats at T0 (the same construction as `Flow`'s Nozzle fill). Frozen chemistry: the gas step alone. Meshes 128x32 and 256x64.

**The comparison.** The CPU `Flow` (1 thread; its result does not depend on the thread count) and the device step start from the same conserved state and the same temperature guesses and march freely, each taking its own stable step, for 100 steps. After n = 1, 10 and 100 steps:

- D(n) = the largest over cells and over the 4 bulk components and the 10 partial densities of |u_gpu - u_cpu| / S, where S is the largest |u_cpu| of that component over the field (the partial densities scaled by the largest density);
- the relative difference of the elapsed simulated time.

**What round-off can explain.** Built with `-fmad=false`, the device evaluates the same operations in the same order as the CPU (IEEE-correct +, -, *, / and sqrt on both; the CPU build has no FMA). Differences then enter only through:
1. `pow` (the supply face's characteristic, a subsonic outlet), within 2 ulp in CUDA's library and 1 in glibc's;
2. the stopping decisions these feed. The supply face's bisection on p stops at 1e-14 relative, and a 1-ulp change in its residual can flip one of its decisions, so the face pressure and flux can differ by up to about 1e-14 relative. The temperature Newton stops at 1e-13 relative change and is quadratically convergent there, so it adds a few ulp.

A face flux error of 1e-14 relative moves the first column's cells by about CFL × 1e-14, or 4e-15 relative, per step (derived); summed over n steps with no growth, 4e-15 n. Built with FMA contraction (nvcc's default), each fused multiply-add rounds once instead of twice: about 1e-16 per operation over 1e3 to 1e4 operations per update, a random walk of about 1e-14 per update per step (guessed), again additive.

**The bound.** PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100, on both meshes, for both builds (FMA off and on). A FAIL is a bug until shown otherwise. Also reported, not judged: the fraction of cells whose state is bitwise equal.

## Benchmark protocol (written before the runs)

- Updates per second = cells × steps / wall, as tests/step_cost.cpp counts them (one update is one two-stage step of one cell). Device timings by CUDA events around whole steps (stable step, both stages, the admissibility checks and their host round trips), after 5 untimed warm-up steps; each size timed 3 times.
- `nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv` recorded immediately before and after every timing run.
- The CPU side: the same case, mesh and state, `Flow::step` (the existing code) on 1 and 4 threads on backhouse.
- Device memory kept under 4 GB.

## Check G2: molecular transport on the device (pre-registered before its device code was written or run)

Written and committed on 29 November 2026 at about 22:08 CST.

**The case.** G1's case and initial state with h2o2.yaml's mixture-averaged transport (`thermo::transportFits`), no-slip walls, the side wall and the plate isothermal at 600 K (tests/step_cost.cpp's viscous configuration without SST), no turbulence. Mesh 128x32 only (one small run per build; no sweeps, Ben's instruction tonight).

**On the device for G2**: `Medium::transport` per cell (Wilke viscosity, the mean conductivity, mixture-averaged D_km, mole fractions), `Flow::transportGradients` over the four-neighbour least-squares stencil (the stencil and its inverse matrices computed on the host with `prepareTransport`'s arithmetic, `neighbours()` copied into gpu/device_flow.cpp), `transportFluxes`' laminar face fluxes (stress, conduction, species diffusion with the correction flux and its enthalpy flux; the isothermal walls; the zero-gradient outlet; no flux at the supply rings), the cell sums with the hoop stress, and the diffusive bound in the stable step.

**The comparison and the bound**: as G1 (D(n), the time difference, n = 1, 10, 100, 100 free steps, both builds). Besides G1's sources, `log` now enters every cell's properties (CUDA's within 1 ulp, glibc's correctly rounded in nearly all cases): a 1-ulp change in a property moves a diffusive flux by about 1e-16 relative, again additive over the steps. **PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100**, for both builds.

## Check G2c: the transport floor on a cold state (pre-registered before the device floor was built or run)

Written and committed on 29 November 2026 at about 22:27 CST, after main's cc91307 changed `Medium::transport` to hold the fits' polynomials below `TransportFits::floor` (Cantera's lowest phase temperature, recorded by `thermo::transportFits`).

**The case.** G2's case, with the first quarter of the columns (i < nz / 4) refilled at t = 0 with the supply's premixed H2/O2 at 150 K and the isentropic state's local pressure and velocity, so that those cells' transport properties are evaluated below the floor (the driver prints the floor and the coldest cell). 128x32, 100 free steps, both builds. G2 itself is rerun unchanged on the same build.

**On the device**: `log(max(T, floor))` in `Medium::transport`'s polynomials, as main's.

**The bound**: as G2. **PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100** for both builds, on G2 and on G2c.

## Check G3: SST-2003 on the device (pre-registered before its device code was written or run)

Written and committed on 29 November 2026 at about 22:17 CST.

**The case.** G2's case with SST-2003 on, as tests/step_cost.cpp's viscous configuration: the supply's inflow turbulence I = 0.05 and viscosity ratio 10; the ambient k = 9e-9 a0^2 and omega = 1e-6 rho0 a0^2 / mu0 (step_cost's Spalart-Rumsey values at 1000 Pa and 300 K N2); every cell starting from k = 3/2 (0.05 |u|)^2 + ambient k and omega = rho k / (10 mu) (`Flow::setTurbulence`). Wall-resolved: no wall functions, no property corrections, not the consistent flux. 128x32, 100 free steps, both builds.

**On the device for G3**: k and omega carried by the mass flux like the species (reconstructed, upwinded, the supply's k and omega fluxes, ambient k and omega drawn in at the exit), k inside the energy and the admissibility test, the eddy viscosity and its diffusivities (`Flow::eddyViscosity` with F1 and F2), the turbulent stress, conduction and species flux, the k and omega diffusion, the wall omega of the no-slip cells, the hoop stress with mu_t and 2/3 rho k, the eddy terms of the stable step, and the Strang halves of the sources (`Flow::turbulenceSource`, MPRK22) with the clip of negative rho k.

**The bound**: as G1 and G2. `tanh` (F1, F2) joins the library functions whose last ulp may differ; its result enters the sources and the diffusivities linearly, so a 1-ulp difference moves them by about 1e-16 relative, again additive. **PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100**, for both builds, with D(n) now also over rho k and rho omega (each scaled by its own largest value).

## Check G4: wall functions on the device (pre-registered before their device code was written or run)

Written and committed on 29 November 2026 at about 22:29 CST.

**The case.** G3's case with `Turbulence::wallFunctions` on (Nichols and Nelson's law on the 600 K isothermal side wall, at the model's own kappa 0.3697 and B 3.752; the corrected derivative, not the printed one). 128x32, 100 free steps, both builds.

**On the device for G4**: `Flow::wallSolve` per wall face (the layer's mixture-averaged properties at T_w, its mean cp, `wallLaw::solveIsothermal`'s bracketed Newton, the eddy ratio, the wall omega), its traction and heat flux in place of the resolved wall flux, and the prescription of the first cells' rho k and rho omega after each stage (`Flow::prescribeCell`, with its admissibility checks), those cells' turbulence equations off (no source, no transport derivative), their mu_t = rho k / omega, and the cell's own k and omega at the wall in the gradients. The wall cells and faces, and which face governs each cell, are built on the host as `prepareTransport` builds them (copied into gpu/device_flow.cpp).

**The bound**: as G3. The law adds `exp`, `expm1`, `log1p`, `atan`, `atan2`, `cbrt` and `hypot`, each within an ulp or two in CUDA's library; the law's Newton stops at a step of 1e-13 u+, where its quadratic convergence leaves the root a few ulp from the exact one whichever iterate stops it. **PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100**, for both builds, over the bulk, the species, rho k and rho omega.

## Amendment to G2c, and the reruns after main's 80ee90d (written about 22:37 CST, before any rerun)

Main's 80ee90d settled the floor rule: `TransportFits::floor` is recorded only when the caller names the fits' lowest temperature (`thermo::transportFits(mechanism, T)`), and the default fits carry 0, evaluated exactly as before tonight. `Medium::transport`'s formula, `log(max(T, floor))`, did not change, and the device's is the same (`dmax(T, floor)`, so a zero floor holds nothing). No device code changes. G2c's first result below was measured under cc91307, when the default fits carried h2o2.yaml's 300 K floor.
- **G2c amended**: its fits are now `transportFits("h2o2.yaml", 300)`, so that a floor is recorded (the driver prints it) and the 150 K slug lies below it. The case, the bound and the builds are otherwise as registered. It is judged only if the printed coldest cell is below the printed floor.
- **Reruns after the all-clear**: G2 and G3 unchanged (their default fits now carry no floor, so G3 should return to its first result's lines), G2c as amended, both builds.

## Check G5: Table A's lookup on the device (pre-registered before its device code was built or run)

Written and committed on 29 November 2026 at about 22:37 CST; the device code was written on the Mac while backhouse was off limits and is not yet built.

**The case.** G1's case and state (inviscid, the 10 h2o2.yaml species) under LocalEquilibrium chemistry from Table A: h2o2.yaml's table rebuilt in my tree by `crucible_build_equilibrium_table` (its provenance line recorded with the result). The CPU side is `thermo::ReactingFlow` (1 thread, LocalEquilibrium, `useEquilibriumTable(table, 0)`, no audit), stepped by `ReactingFlow::step`; the device side is the device step followed by its projection (`Solver::project`, a port of `EquilibriumTable::lookup` and of `ReactingFlow::reactTable`'s table path). 128x32, 100 free steps, both builds.

**What else can differ**: `log` in the lookup's ln rho_r, and `ReactingFlow::step`'s extra `stableDt` before each flow step, which refreshes the CPU's temperature guesses (the device step has no such refresh), so the energy inversion may end a few ulp apart. Both are additive at round-off.

**The bound**: as G1. **PASS if D(n) ≤ 1e-13 × n and the time difference ≤ 1e-13 × n at n = 1, 10 and 100**, for both builds. It is judged only if no cell leaves the table on either side (the device's outside count and the CPU's `tableFallbacks` both zero at every step), since the device has no Cantera fallback; otherwise it is reported as not judged, with the counts.

## Checks G6 and G7: the first end-to-end engine run on the device, and its ledger (pre-registered before their device code was written or run)

Written and committed on 29 November 2026 at about 23:05 CST.

**G6, the case.** tests/chamber_study.cpp's C1 in its `eqt` mode, explicit: the C1 contour and supply (premixed H2/O2 at O/F 5, 0.4 kg/s, 300 K), the valve opening from 0 over a 5e-4 s ramp, the igniter's 0.5 J over 0.2 ms from 0.2 ms in the 10 mm by 10 mm core 5 mm off the injector face, the ambient N2 fill at rest at 1000 Pa and 300 K (Flow's own Chamber start), inviscid with slip walls, CFL 0.4, LocalEquilibrium chemistry from Table A (G5's table file) after every flow step, 64x12, from t = 0 to 6 ms. Samples every 2 us, each side advanced to the same targets as chamber_study does. The CPU side is `thermo::ReactingFlow` (1 thread) with `advanceTo`. The device side is the device step and its projection, looped to each target, with the igniter on the device and the boundary budgets of `Flow::rhs` and `Flow::accept` kept on the host from the device's boundary face fluxes.

**G6, the comparison.** At every sample: the period means (`periodMean`) of the outlet mass flow, the injector-face pressure and the vacuum thrust (device thrust plus the ambient's axial force), and the mass and energy balance errors.

**G6, what round-off can explain.** G1 to G5 grew about linearly, at about 4e-17 relative per step (D(100) a few 1e-15). Over about 105,000 steps (6 ms at about 5.7e-8 s per step) that is about 4e-12 (derived). Light-off and the starting transient can amplify a round-off difference beyond linear growth, by an amount not known in advance.

**G6, the bound.** PASS if, at every sample to 6 ms, the relative differences of the three period means are at most 1e-8 (a factor of about 2,500 over linear growth), and the balance errors' absolute differences at most 1e-12. It is judged only if no cell leaves the table on either side at any step (device outside count and CPU fallbacks both zero); otherwise it is reported as not judged. If the run cannot reach 6 ms before tonight's hard stop, the samples reached are reported, and the check is not judged. Reported beside it: each side's settled drift over its last 1 ms (CHAMBER_C1.md criterion 1).

**Amendment before the G6 run (about 23:09 CST).** The short trial run to 0.1 ms stopped on the CPU side: `Flow::setMassFractions` threw "Composition gives a non-admissible state" inside `ReactingFlow`'s table path, on tonight's rebuilt table (the one whose builder reported 297 failed nodes). G6 and G7 therefore use the 5 October build of h2o2.yaml's Table A, which TABLE_A.md records with 0 failures (/home/greff/crucible_wf/table_a.bin, read-only), on both sides. Nothing else changes.

**Second amendment before the G6 run (about 23:10 CST), after the 0.1 ms trial on the 5 October table.** The trial showed the registered relative measure is undefined while a quantity is round-off noise: before any gas reaches the exit the outlet's period-mean flow is -4.9e-16 kg/s on the CPU, and its relative difference read 4.8, although the difference itself was 1.3e-17 of 0.4 kg/s. The registered criterion is still judged and stays on record as registered. Beside it, judged too: **G6 amended**, the same bound (1e-8 and 1e-12) on each difference divided by the larger of the CPU value's magnitude and 1e-3 of the quantity's scale (0.4 kg/s, 1 MPa, 1 kN). The trial's other lines: p_inj 6.1e-16, F_vac 1.6e-14, balance errors 1.8e-14, 985 steps on each side, none rejected, no cell outside the table. Its ledger stopped with "the efflux carries no mass" (no flow at the exit yet, expected at 0.1 ms).

**G7, the ledger.** At 6 ms, `ledger::evaluate(ledger::ofChamber(flow, mean, 0, true))` from the CPU flow and its last period mean, against the same from an evaluation `Flow` loaded with the device's final state (`setInitialState` from the device's primitives and mass fractions; its schedule replaced by its state at 6 ms, valve fully open and igniter off, since `setInitialState` restarts the clock) and the device's last period mean. **PASS if thrust, exhaust speed, specific impulse, efficiency and the residual line agree to relative 1e-8** (the residual's difference over the available power). Loading through `setInitialState` re-derives the conserved state from the primitives at round-off (about 1e-15), inside that bound.

## Check G6b: the budgets against the throughput (a new check, pre-registered before its run; G6 stays failed)

Written and committed on 29 November 2026 at about 23:22 CST, before the run it judges.

**Why the ambient fill was the wrong scale.** `Flow::measurements()` divides the mass and energy residuals (content less initial content less the integrated boundary exchange) by the initial content. In a chamber started from a 1000 Pa ambient fill, that is about a thousandth of the mass the supply delivers by 6 ms (estimated), so a residual of round-off size in the throughput reads a thousand times larger. G6's registered 1e-12 on the normalised errors therefore asked for about 1e-15 of the throughput, near double precision's floor for a 100,000-step sum. G6's FAIL stays as registered.

**G6b.** G6's case, end time, samples and comparison of the three history quantities (bound 1e-8, the amended floor), run on the **FMA-off build** (not run before; G6 ran the FMA build). The budgets are compared in physical units: at every sample, the difference between the device's and the CPU's mass residual [kg] over the mass throughput so far (the integrated inlet plus outlet mass), and of the energy residual [J] over that throughput times the gas's mean specific energy |E / M| at the sample. **PASS if the three history quantities agree to 1e-8 (relative, floored at 1e-3 of their scales) and both budget differences to 1e-12 of the throughput, at every sample to 6 ms**, judged only if no cell leaves the table.

## Check G6b: the result (measured, 29 November, 23:23 to 23:31 CST, RAM-disk build, FMA-off build, the 5 October Table A)

**PASS** (gpu_port/g6b_2026-11-29.txt). C1 from t = 0 to 6 ms on 64x12: 102,227 steps on each side, none rejected, no cell outside the table, no CPU fallback; both settled (drift 9.0e-6, 7.3e-6, 7.3e-6 over the last 1 ms).
- The budgets over the throughput, largest over the 3,000 samples: mass 2.4e-15 and energy 4.3e-14, against 1e-12.
- The history (floored as amended), largest over the samples: outlet flow 2.8e-13, injector pressure 2.4e-15, vacuum thrust 1.1e-12, against 1e-8.
- The final period means are equal in all ten printed digits.
- On this build too, G6 as registered and as amended fails on its old balance bound (5.3e-12, normalised by the ambient fill); that FAIL stays on record.
- G7 again PASSES on this build (thrust 5.4e-16, Isp 8.0e-16, efficiency 1.2e-15, residual 1.7e-16).

## Checks G6 and G7: the results (measured, 29 November, 23:11 to 23:17 CST, RAM-disk build, FMA build, the 5 October Table A)

Raw output: gpu_port/g6_g7_2026-11-29.txt. One run, both sides in lockstep in one process (not a timing).

**The run.** C1 eqt on 64x12 from t = 0 to 6 ms: valve ramp over 0.5 ms, igniter 0.2 to 0.4 ms, light-off, then settling. 102,227 steps on the CPU and 102,227 on the device, none rejected on the device. At every step every cell took the table (no cell outside it, no CPU fallback). Both sides settled by CHAMBER_C1.md criterion 1: the drift over the last 1 ms was 9.0e-6 (outlet), 7.3e-6 (injector pressure) and 7.3e-6 (vacuum thrust) on each side, against 1e-3.

| measure over 3,000 samples | outlet flow | injector pressure | vacuum thrust | balance errors (mass, energy), absolute |
|---|---|---|---|---|
| relative, as registered | 4.8 (at 0.098 ms, where the outlet is -4.9e-16 kg/s) | 2.7e-15 | 1.1e-12 | 5.3e-12 |
| relative, floored at 1e-3 of the scale (amended) | 2.8e-13 | 2.7e-15 | 1.1e-12 | 5.3e-12 |
| difference over the scale (0.4 kg/s, 1 MPa, 1 kN), reported only | 2.7e-13 | 8.8e-15 | 1.8e-12 | |
| bound | 1e-8 | 1e-8 | 1e-8 | 1e-12 |

**Verdict: G6 FAILS as registered, and as amended**, on the balance-error bound (5.3e-12 against 1e-12). As registered, the outlet's relative measure also fails while the outlet carries only round-off.
- The three history quantities agree four or more orders of magnitude inside their 1e-8 bound, and the final period means agree in all ten printed digits: outlet 0.3999996641 kg/s, injector pressure 3.277833323 MPa, vacuum thrust 1679.829423 N on both sides.
- The balance errors are `Flow::measurements()`'s, divided by the initial mass and energy, here those of the 1000 Pa ambient fill. That fill is about a thousandth of the 2.3e-3 kg the supply delivers over the run (estimated: the fill's density 0.011 kg/m3 times a chamber volume of about 1.5e-4 m3, guessed from the contour). So a budget difference of round-off size in the throughput, about 4e-15 of it, reads 5.3e-12 here. The registered 1e-12 did not allow for that normalisation. This is my explanation, not a re-judgement; the FAIL stands. A rerun would register the bound on the budgets against the throughput.

**G7: PASS.** The ledger from the evaluation Flow loaded with the device's final state, against the CPU flow's: thrust 1679.830507 N on both (relative difference 1.2e-15), exhaust speed equal (0), Isp 428.2379618 s on both (0), efficiency 1.2e-15, residual 2.6e-16 of the available power. Every ledger line printed agrees to the digits shown (gpu_port/g6_g7_2026-11-29.txt). Run plus evaluation is therefore one path from the device's state, through `gpu::primitivesOf` and `ledger::ofChamber`.

**G5 rerun on the 5 October table** (the tables worker: do not rebuild Table A on backhouse; tonight's build there fails 297 nodes, TABLE_ALL.md): PASS, D(100) 7.0e-15 with FMA off and 6.2e-15 with FMA on, no cell outside the table (gpu_port/g5_october_table_2026-11-29.txt). gpu/checks.sh now reads that file and never rebuilds the table.

## Checks G4 and G5, and the reruns: the results (measured, 29 November, 22:59 CST, RAM-disk build of e81d436 on main ed02062)

All built at the first compile and **all PASS** (gpu_port/checks_2026-11-29.txt; one run per check and build, 128x32, 100 free steps, bound 1e-13 n). The card was busy with another job (90 to 97% use before the runs), which does not affect a correctness check.

| check | build | D(1) | D(10) | D(100) | of which rho k, rho omega at 100 | time difference at 100 | identical at 1, 100 |
|---|---|---|---|---|---|---|---|
| G4 wall functions | FMA off | 6.6e-15 | 3.2e-15 | 5.7e-15 | 5.7e-15, 4.8e-15 | 0 | 97.7%, 0% |
| G4 wall functions | FMA on | 5.5e-15 | 5.5e-15 | 6.6e-15 | 6.1e-15, 4.7e-15 | 1.6e-16 | 20%, 0% |
| G5 Table A | FMA off | 3.3e-16 | 1.6e-15 | 7.5e-15 | | 1.6e-16 | 74%, 0% |
| G5 Table A | FMA on | 5.0e-16 | 1.7e-15 | 7.0e-15 | | 0 | 2.5%, 0% |
| G1 rerun | FMA off, on | 0, 2.6e-16 | 3.3e-16, 2.0e-15 | 3.6e-15, 7.4e-15 | | 0, 1.6e-16 | as first run |
| G2 rerun | FMA off, on | 0, 2.6e-16 | 0, 1.8e-15 | 0, 7.0e-15 | | 0, 0 | as first run |
| G2c (amended) | FMA off, on | 0, 2.6e-16 | 0, 1.9e-15 | 1.9e-15, 3.5e-14 | | 0, 1.6e-16 | as first run |
| G3 rerun | FMA off, on | 0, 5.0e-16 | 1.2e-16, 2.0e-15 | 1.4e-15, 1.2e-14 | 1.3e-15, 1.1e-15 (off) | 0, 1.6e-16 | as first run |

- **G4**: the wall functions are active on both sides. The wall cells' rho k is prescribed from the law at every stage (D(1) 6.6e-15 in rho k with FMA off, where the law's `exp`, `expm1`, `log1p`, `atan`, `cbrt` and `hypot` meet), and the step is G3's only at step 1 (2.692215e-8 s against G3's 2.715802e-8 s at step 10).
- **G5**: every cell (4,096 of 4,096) took the table at every step, none clamped, none outside it, and the CPU took no Cantera fallback, so the check is judged. The projection moves the complete-combustion start to its dissociated equilibrium, a change far above the bound, so a device step without it could not agree. Its first differences at step 1, with FMA off, are the pre-registered ones: `log` in the lookup, and `ReactingFlow::step`'s extra refresh of the CPU's temperature guesses.
- **G2c** printed its floor as 300.000 K and its coldest cell as 150.000 K, so it is judged under the amendment. G3 returned exactly to its first result's lines.
- **The table** for G5 was rebuilt in my tree by `crucible_build_equilibrium_table` from h2o2.yaml with TABLE_A.md's grid. Its builder reported 297 failed nodes and "criterion 1 (nodes): FAIL", where the 5 October build reported none. G5 does not depend on it (both sides read the same table), but the table itself is not tonight's check. I flagged it to the lead for the tables worker; not investigated.

## Check G2c: the result (measured, 29 November, about 22:29 CST, RAM-disk build of main's cc91307 plus the device floor)

**PASS** (gpu_port/g2c_2026-11-29.txt). h2o2.yaml's floor is 300 K (Cantera's lowest phase temperature, printed by the driver), and the slug's cells start at 150 K.

| check | build | D(1) | D(10) | D(100) | bound at 100 | time difference at 100 | identical at 10, 100 |
|---|---|---|---|---|---|---|---|
| G2c | FMA off | 0 | 0 | 1.9e-15 | 1e-11 | 0 | 100%, 99.3% |
| G2c | FMA on | 2.6e-16 | 1.9e-15 | 3.5e-14 | 1e-11 | 1.6e-16 | 0.5%, 0% |
| G2 rerun | FMA off | 0 | 0 | 0 | 1e-11 | 0 | 100%, 100% |
| G2 rerun | FMA on | 2.6e-16 | 1.8e-15 | 7.0e-15 | 1e-11 | 0 | 0.9%, 0% |

- G1 and G2 reproduced their earlier lines exactly on this build.
- G3 rerun (FMA off) still passes, but is not unchanged: D(100) is 3.3e-15 (it was 1.4e-15) and 50% of the cells are bitwise equal at step 100 (it was 61%). The supply's static temperature lies just below 300 K, so the floor now acts in some cells on both sides; that is a guess, not traced.

## Check G3: the result (measured, 29 November, about 22:25 CST, RAM-disk build)

**PASS** (gpu_port/g3_2026-11-29.txt), 128x32, 100 free steps. D now runs over the bulk, the species, rho k and rho omega (each scaled by its own largest value); "identical" counts the cells equal in all 16 values (a lower bound).

| build | D(1) | D(10) | D(100) | of which rho k, rho omega at 100 | bound at 100 | time difference at 100 | identical at 10, 100 |
|---|---|---|---|---|---|---|---|
| FMA off | 0 | 1.2e-16 | 1.4e-15 | 1.3e-15, 1.1e-15 | 1e-11 | 0 | 99.9%, 61% |
| FMA on | 5.0e-16 | 2.0e-15 | 1.2e-14 | 1.2e-14, 2.9e-15 | 1e-11 | 1.6e-16 | 0.3%, 0% |

- SST is active on both sides: its eddy terms move the first step from G2's 2.772052e-8 s to 2.755474e-8 s. And with omega about rho k / (10 mu), of order 1e7 per second here, the sources change rho omega by a few percent per step (derived), so a device step without them could not agree to 1e-16.
- With FMA off the first differences (1.2e-16 in rho omega at step 10) are where `tanh` (F1, F2) and `log` (the properties) can differ in their last ulp, as registered.
- G1 and G2 at 128x32 reran on the same build and reproduced their lines exactly, so templating the kernels on the turbulence count left the laminar and inviscid paths unchanged.

## Check G2: the result (measured, 29 November, about 22:14 CST, RAM-disk build)

**PASS** (gpu_port/g2_2026-11-29.txt), 128x32, 100 free steps:

| build | D(1) | D(10) | D(100) | bound at 100 | time difference at 100 | identical at 10, 100 |
|---|---|---|---|---|---|---|
| FMA off | 0 | 0 | 0 | 1e-11 | 0 | 100%, 100% |
| FMA on | 2.6e-16 | 1.8e-15 | 7.0e-15 | 1e-11 | 0 | 0.9%, 0% |

- With FMA off the device's state is the CPU's bit for bit in every cell at every step reported (1, 10, 50, 100): on this trajectory neither `log` nor `pow` nor the bisection's decisions differed.
- Transport is active on both sides: the diffusive bound moves the first step from G1's 2.776801e-8 s to 2.772052e-8 s, and the wall shear and the 600 K walls change the wall cells' momentum far above the bound within the 100 steps (about 3e-4 of the field's largest rho u_z, derived from tau_w about mu u / (dr / 2)), so a device without the transport could not agree bit for bit.
- The rerun of G1 at 128x32 on the RAM-disk build (same tree plus transport) reproduced its earlier lines exactly.

## Check G1: the result (measured, 29 November, about 21:56 CST)

**PASS** on both meshes and both builds (gpu_port/g1_2026-11-29.txt). D(n) is the largest field-scaled difference; "identical" the fraction of cells whose 14 conserved values are bitwise the CPU's.

| build | mesh | D(1) | D(10) | D(100) | bound at 100 | time difference at 100 | identical at 10, 100 |
|---|---|---|---|---|---|---|---|
| FMA off | 128x32 | 0 | 3.3e-16 | 3.6e-15 | 1e-11 | 0 | 99.85%, 88.8% |
| FMA off | 256x64 | 0 | 0 | 2.7e-15 | 1e-11 | 0 | 100%, 94.0% |
| FMA on | 128x32 | 2.6e-16 | 2.0e-15 | 7.4e-15 | 1e-11 | 1.6e-16 | 0.8%, 0% |
| FMA on | 256x64 | 3.6e-16 | 1.8e-15 | 8.0e-15 | 1e-11 | 0 | 1.4%, 0% |

- With FMA off the first differences appear between steps 10 and 50, a few cells at a time, as the pre-registration expected from `pow` and the supply face's bisection. No step was rejected on either side.
- The measured differences sit three to four orders of magnitude inside the bound and grow about linearly in n (about 2e-15 at 50 steps, 3e-15 to 8e-15 at 100), as an additive round-off would.
- One deviation from the registered case: the supply opens at t = 0 with no ramp (ramp 0), not a 1e-9 s ramp, so that the first step is not a 1e-9 s landing on the ramp's end. Both sides run the same definition, so the comparison is unaffected.

## The benchmark (measured; provisional, shared card and loaded CPU)

Protocol as registered above: FMA build unless stated, 5 untimed steps, then 3 timed repetitions, timed by wall clock around whole steps (each step synchronises 3 times). Raw outputs: gpu_port/bench_gpu_2026-11-29.txt, bench_cpu_2026-11-29.txt, profile_2026-11-29.txt.

**The card was shared.** `nvidia-smi` before and after each run read 11 to 50% use and 2,220 MiB held by another job (50% before our first run, then 11 to 20% through the rest). Our runs held at most 2.2 GB. The device figures are therefore lower bounds on the card's rate for this code. **The CPU was loaded**: load average 34 to 39 on 28 threads during the CPU runs, so the CPU figures are low and the ratios high-biased.

| mesh | cells | device memory | GPU, FMA [updates/s] | GPU, FMA off | wall per step (FMA) | CPU 1 thread | CPU 4 threads | GPU / 1 thread | GPU / 4 threads |
|---|---|---|---|---|---|---|---|---|---|
| 128x32 | 4,096 | 4.4 MiB | 1.47e6 to 1.64e6 | 1.28e6 to 1.34e6 | 2.5 to 2.8 ms | | | | |
| 256x64 | 16,384 | 17.4 MiB | 5.5e6 to 6.1e6 | 4.8e6 to 5.1e6 | 2.7 to 3.0 ms | 4.18e5 | 6.76e5 | 13 to 15 | 8 to 9 |
| 512x128 | 65,536 | 70 MiB | 1.29e7 to 1.35e7 | 1.09e7 to 1.14e7 | 4.9 to 5.1 ms | 4.25e5 | 1.00e6 | 30 to 32 | 13 |
| 1024x256 | 262,144 | 278 MiB | 2.21e7 to 2.29e7 | 1.74e7 to 1.80e7 | 11.5 to 11.9 ms | 4.50e5 | 1.19e6 | 49 to 51 | 19 |
| 2048x512 | 1,048,576 | 1,112 MiB | 2.81e7 to 2.90e7 | 2.23e7 to 2.27e7 | 36 to 37 ms | | | 62 to 64 (derived) | 24 (derived) |
| 2880x720 | 2,073,600 | 2,200 MiB | 2.96e7 to 2.98e7 | 2.34e7 to 2.36e7 | 70 ms | | | 66 (derived) | 25 (derived) |

- The CPU rows are `Flow::step` (the existing code) on the same case, mesh and state. tests/step_cost.cpp's frozen path adds a third refresh per step (`ReactingFlow::step` calls `stableDt` before `Flow::step`), so its figures would sit a little lower. The derived ratios use the CPU's 262k-cell rates; the CPU's rate per update is nearly flat in mesh size (4.2e5 to 4.5e5 on one thread from 16k to 262k cells).
- The device rate saturates above about 1M cells. Up to about 16k cells a floor of about 2.5 ms per step holds, set by the injector rings' supply-face solves: up to about 47 bisection halvings, each a Newton solve over 10 species, one thread per ring, about 0.75 ms per stage in the serialised profile. On the second stream they overlap the other faces at large meshes (4% of the serialised time at 1M cells, 38% at 65k).
- Where the time goes at 1M cells (serialised profile, measured): refresh 26% (3 per step, as on the CPU), radial faces 22%, axial faces 21%, slopes 18%, update 8%, injector faces 4%, stable step 2%.
- 4 GB of device memory holds about 3.6M cells at the measured 1,112 B per cell (derived); the 16 GB card about 14M.

**FP64 flops per update** (the counters being refused, derived from rates):
- The card's achieved FP64 rate, measured once at 22:03 by gpu/fp64_peak.cu on the shared card (independent DFMA chains): 4.66e11 to 4.87e11 flops per second, 68 to 70% of the 0.69e12 spec (gpu_port/fp64_peak_2026-11-29.txt).
- At 2.97e7 updates per second the step can contain at most 4.87e11 / 2.97e7 = **16,400 FP64 flops per update** (derived upper bound, reached only if the FP64 units ran at that peak throughout). The plan's guessed 5,000 to 20,000 brackets it; a measured count needs the counters.
- Memory traffic does not bind: the kernels read and write about 540 to 650 doubles per update (derived from the arrays each reads and writes once), 4.3 to 5.2 kB, or 128 to 155 GB/s at the measured rate, 19 to 23% of the 672 GB/s spec. So the FP64 units or their latency bind, as the plan guessed.
- Occupancy is a lever not yet pulled: the face and refresh kernels use 112 to 138 registers per thread, and the face kernels keep both sides' 10 mass fractions in a 352-byte stack frame (`--resource-usage` in the build log); no spills.

**What the provisional rate allows in 20 minutes.** The bar as Ben restated it tonight: one full engine run plus evaluation in well under an hour on one desktop with one consumer GPU (backhouse class, CUDA; the Mac runs the same code slower on CPU). When the hour and resolution conflict, resolution gives and its error is stated in the band.
- 20 minutes at 2.97e7 is 3.6e10 cell updates (derived). The central run at today's resolution needs 2e11 to 3e11 (SPEED_PLAN.md section 2), so the inviscid device step alone holds 12 to 18% of it.
- An explicit 2-D step's updates scale as cells^1.5 (the step shrinks with the cell size). The mesh that fits in 20 minutes therefore has 24 to 32% of today's 384,568 cell updates per base step (93,000 to 123,000), each cell 1.8 to 2.0 times larger in each direction (derived, inviscid rate).
- At the guessed full-step rate of about 1e7 (the CPU's viscous-to-inviscid cost ratio carried over), 20 minutes is 1.2e10 updates and the cells must be 2.6 to 3.0 times larger in each direction (guessed).
- With D (two finer levels, 7 to 9) and B (CFL 0.8, 2), if both pass their accuracy tests, the run at today's resolution needs 1.1e10 to 2.1e10 updates: 6 to 12 minutes at the inviscid rate, 19 to 36 minutes at the guessed full-step rate (derived from guesses). The chemistry and the spray must leave the CPU's critical path for either (SPEED_PLAN.md section 4).

## Design for the rest

**Data layout.** One allocation per level: each field a structure of arrays (component c of cell q at c N + q), species as their own components, axial and radial face arrays apart (fluxes, then the transported species), the mesh's geometry as flat arrays, the species' NASA coefficients and the supplies in constant memory. Kernels run one thread per cell or per face, every cell and face computed alone and summed per cell in the serial order, as `Flow` does for its threads, so a device step can be checked bit for bit with FMA off (G1's method). Next layout steps: keep a face's 10 mass fractions in registers (select by index, not by pointer, to drop the stack frame); fuse refresh into the slopes kernel's reads; skip the first stage's repeated refresh once a bitwise check is not needed (one refresh in three).

**The missing terms, in order**, each with a short pre-registered check against the CPU `Flow` as G1:
1. Molecular transport: `transportProperties` (Wilke viscosity, conductivity, mixture-averaged D_km: O(n^2) per cell, one thread per cell), the least-squares gradients over the 4-neighbour stencil (per cell, the inverse matrix precomputed on the host as `prepareTransport` does), the viscous, heat and species-diffusion face fluxes (one thread per face), the diffusive step bound.
2. SST: the eddy viscosity and sources per cell (the Strang halves around the step are per-cell kernels), k and omega carried like the species.
3. Wall functions: one thread per wall face (`wallLaw` is a scalar Newton), then the prescription of the first cells.
4. Table A: a per-cell lookup kernel over the table in global memory (read-only cache), after the step.

**AMR on the device**: the plan is the next section.

**The sequential LU-SGS smoother** (the implicit step). On a structured (i, j) mesh its lower sweep at (i, j) reads only (i-1, j) and (i, j-1), and the upper sweep the mirror. A wavefront ordering (all cells with i + j = const at once) therefore performs exactly the CPU's operations in the CPU's order: bit-for-bit checkable as G1, but with nz + nr - 1 wavefronts of at most min(nz, nr) cells (2,559 of at most 512 cells on 2048x512), which underfills the card. If its occupancy limits it, red-black symmetric Gauss-Seidel (two colours on the 5-point stencil, all cells of a colour at once) keeps LU-SGS's scalar diagonal with full parallelism, at some cost in convergence per sweep, to be measured against the wavefront on the same steps. Recommendation: the wavefront first (exact), red-black second (a measured choice).

## Toward Ben's bar: a load-independent accounting (written 29 November, about 23:25 CST)

The bar: one full engine simulation and evaluation in well under an hour on one desktop GPU. Below, the work each run needs, counted without any timing, and the rate each needs for 20 minutes. **The only measured device rate is still the provisional one** (3.0e7 cell updates per second, inviscid step, shared card, 2M cells), and the small-mesh floor of 2.5 to 3.0 ms per step (measured at 4k to 16k cells).

| run | cell updates | label | steps (level-steps) | rate for 20 min [updates/s] |
|---|---|---|---|---|
| C1, 64x12, 0 to 6 ms (G6) | 102,227 steps x 768 cells = 7.85e7 | measured | 102,227 | 6.5e4 |
| tier 1, three finer levels, central case (lead plus 85 ms) | 2e11 to 3e11 | derived (SPEED_PLAN.md 2: 525,000 base steps x 384,568 updates per base step, and the second route) | 525,000 base steps, 7.9e6 level-steps (1 + 2 + 4 + 8 per base step) | 1.7e8 to 2.5e8 |
| tier 1, two finer levels | 2.2e10 to 2.9e10 | derived (SPEED_PLAN.md D: 7 to 9 times fewer; also 14% of 384,568 per base step at 1.3 times the step: 2.2e10) | about 404,000 base steps, 2.8e6 level-steps (1 + 2 + 4) | 1.8e7 to 2.4e7 |
| tier 1, one finer level, or the base mesh alone | not on record | | | |

- **C1** needs no speed-up. Even at the small-mesh floor its 102,227 steps take about 4 to 5 minutes on the device (derived from the floor measured at 4k cells; the 768-cell mesh is smaller still). Its run plus evaluation (G6, G7) is the first engine run and evaluation done on the GPU.
- **Tier 1 with three finer levels** needs 6 to 8 times the provisional inviscid rate for 20 minutes, before the full step's extra cost (guessed at about 3 times, from the CPU's viscous-to-inviscid ratio).
- **With two finer levels** (lever D, if it passes its accuracy test) the work fits the provisional inviscid rate. At the guessed full-step rate of about 1e7 it is 1.8 to 2.4 times short.
- **The step count binds too.** At the measured small-mesh floor of 2.5 ms per step, 2.8e6 level-steps take 7,000 s, and 7.9e6 take 20,000 s (derived). On AMR the coarse levels are small, so they sit at that floor. For 20 minutes the floor per level-step must fall to about 0.4 ms (two levels) or 0.15 ms (three) (derived). Most of it is the supply face's bisection (about 0.75 ms per stage, measured) and three host round trips per step. So the supply face's Newton and fewer synchronisations are as necessary as the update rate.
- **Lever I (the implicit step)** cuts the steps 7 to 11 times in the lead on the CPU (measured, SPEED_PLAN.md 7.4). It addresses the step count directly, if its smoother runs well on the device.

## What the hour needs on the device next, in order (written 29 November, about 23:25 CST)

1. **The per-step latency floor**: the supply face's bisection replaced by a safeguarded Newton (in core/ and on the device together, with its own check), and the status and stable-step round trips kept on the device. (The round trips in part, 30 November: checks G8 to G8c take a C1 step from 12 device-to-host copies, 4 synchronisations and 6 host loops to 3, 3 and 0. Left: the stable step's and the projection's synchronisations, and the bisection.) Every multi-level or implicit run pays this floor at every level-step.
2. **The implicit step's smoother.** The implicit worker wrote red-black and Jacobi forms of LU-SGS tonight, on its branch. On the device the red-black form is the natural one: two colours on the 5-point stencil, each a full-width kernel, the scalar diagonal as now. The exact wavefront form stays the bit-for-bit reference for a check like G1. Then BDF2's dual-time loop on the device: the residual is the device step's right-hand side (on the device now), the defect norm a device reduction, and the time-error control on the host.
3. **AMR's fill, reflux and regrid**, as planned in the next section, with the region lists first.
4. **The spray's parcel kernel**: one thread per parcel with the drop law's sub-steps, the exchange summed per cell (atomics, or a sort by cell to keep the CPU's order for a bitwise check). Left on the CPU it caps the run's gain at 2.4 to 3 times (SPEED_PLAN.md 4).
5. **The chemistry beyond Table A**: Table B's lookup (as Table A's), and the cells outside both (CVODES on the host at first, a device integrator later).

## Check G8: the host traffic per step, counted (pre-registered before its code was written or run)

Written and committed on 29 November 2026 at 23:38 CST (author time), before the counter or the change existed.

**What the floor is made of, from the code (read, not measured).** The supply face's bisection is already on the device: `injectorFaceKernel`, one thread per injector ring, on the second stream beside the other faces. Its 0.75 ms per stage is device latency of one serial thread per ring, not host work or a round trip. Removing it needs a different solver (the safeguarded Newton of item 1 above), which changes the arithmetic and core/'s `Flow::supplyFace` with it; that is not tonight's piece (core/ is not mine tonight). The host's own share of each step is the round trips and host loops of `Solver::Impl::step`, `stage`, `stableDt` and `project`. For C1 (inviscid, Table A, no transport, no SST), per accepted step with no rejection:
- `stableDt`: the stable step's reset copied up (1 host-to-device), its result copied down (1 device-to-host, into pageable memory), the status copied down (1, pinned) and a stream synchronisation.
- each of the two stages: the boundary faces' fluxes copied down for the budgets (3 two-dimensional copies into pageable memory: the plate row, the exit row, the side wall; 7 with transport), the status copied down and a synchronisation, then `rates()` sums them on the host (3 loops over face data; 5 with transport).
- `project`: the table's counts copied down (pageable) and the status (pinned), with a synchronisation.

A device-to-host copy into pageable memory blocks the host until the stream has drained, so each is a synchronisation in its own right. Expected baseline (derived from the code): **12 device-to-host copies (8 of them pageable), 1 host-to-device copy, 4 explicit synchronisations, 12 host waits (the explicit synchronisations plus the pageable copies), 6 host loops over face data.**

**The change.** The largest host item is the budgets' boundary download and its host sums (6 of the 12 copies and all 6 loops). They move to the device: one single-thread kernel per stage sums the same boundary faces in the CPU's order (`Flow::rhs`'s order, as `rates()` does now), with `__dmul_rn`, `__dadd_rn` and `__dsub_rn` so that neither build contracts them into FMAs. Its 12 rates, the status, the stable step's bits and the table's counts share one small device block mirrored in pinned host memory, so each synchronisation point brings everything back in one copy, and the stable step's reset is done on the device. **Target (derived): 4 device-to-host copies (none pageable), 0 host-to-device, 4 explicit synchronisations, 4 host waits, 0 host loops per step.** The four remaining synchronisations (the status after each stage, the stable step, the projection) are step 3's subject, not this one.

**G8, the count.** A counter in `Solver` of each device-to-host copy (and which are pageable), each host-to-device copy, each explicit synchronisation and each host loop over face or cell data, inside `step` and `project`, printed per accepted step at the end of the c1 run; the downloads for the 2 us samples' measurements are counted apart. Run on C1 64x12 (`c1 64 12 1e-4 deviceonly`) before and after the change. **PASS if the before counts equal the derived baseline and the after counts equal the target.** Counts do not depend on load, so this runs on the shared card.

**The correctness bar.** The change must leave every number the same. (a) gpu/checks.sh (G1 to G5, both builds): every verdict and every printed D(n) line identical to the record (gpu_port/checks_2026-11-29.txt, G5 aside, which reads the 5 October table now: compared with gpu_port/g5_october_table_2026-11-29.txt). G1 to G5 compare the state only, so they show that nothing else moved. (b) G6b on the FMA-off build, which compares the budgets: every line it prints identical to gpu_port/g6b_2026-11-29.txt (wall times aside), its verdict PASS. If G6b cannot finish before 00:30, the lines printed by then are compared, and the check is reported as not judged past them. Any difference in (a) or (b) is a FAIL of the change, kept on record.

**Not measured tonight.** What the four removed waits and six loops are worth in milliseconds: no timing runs tonight (shared machines). gpu/bench.sh's `c1 64 12 6e-3 deviceonly` line on a quiet machine re-measures the floor.

## Check G8: the result (measured, 29 November, 23:40 to 23:44 CST, RAM-disk builds /dev/shm/n29_gpu2, the 5 October Table A)

**The count: PASS.** C1 64x12 to 0.1 ms on the device alone, 985 steps, none rejected, on the FMA-off build:

| per accepted step | before (8689b07) | after (7d0297d) | derived target |
|---|---|---|---|
| device-to-host copies | 12 | 4 | 4 |
| of them into pageable memory | 8 | 0 | 0 |
| host-to-device copies | 1 | 0 | 0 |
| explicit synchronisations | 4 | 4 | 4 |
| host waits (synchronisations plus pageable copies) | 12 | 4 | 4 |
| host loops over face or cell data | 6 | 0 | 0 |

Both match the derived numbers exactly (gpu_port/g8_before_2026-11-29.txt, gpu_port/g8_after_2026-11-29.txt). The 2 us samples' measurements add 153 pageable downloads over the run's 51 samples (3 per sample), unchanged, outside the step. The run's final period means print the same ten digits before and after (outlet -4.889748692e-16 kg/s, p_inj 1.148851907e+05 Pa, F_vac 6.721720671e+01 N).

**The correctness bar (a): PASS.** gpu/checks.sh on the changed tree: G1 to G5 PASS on both builds, and every printed D(n) line is identical to the record: G1, G2, G2c, G3 and G4 to gpu_port/checks_2026-11-29.txt, G5 to gpu_port/g5_october_table_2026-11-29.txt (the record's own G5 ran on tonight's rebuilt table, so its lines differ, as expected). Output: gpu_port/checks_g8_2026-11-29.txt. The build has the same one warning as before (device_solver.cu line 249, an unreachable loop).

**The correctness bar (b), G6b on the FMA-off build: PASS** (23:47 to 23:54, gpu_port/g6b_g8_2026-11-29.txt). Every line it prints is identical to gpu_port/g6b_2026-11-29.txt, wall times aside: the twelve progress lines, the drift, the final means, the worst differences, G6b PASS (mass 2.363e-15, energy 4.274e-14), G6 and G6 amended FAIL as before, both ledgers, G7 PASS. So the device's budget sums equal the host's bit for bit over 102,227 steps. One line is new, the count over the whole run: 4 device-to-host copies, 4 synchronisations, 0 pageable, 0 host-to-device, 0 host loops per step (408,908 of each over 102,227 steps), and 9,006 pageable downloads for the 3,002 samples' measurements. The integrate worker's checks shared the card from 23:48:21 to 23:48:45; that cannot change a count or a bit.

**G8: PASS** (the count, and both bars).

## Check G8b: the first stage's status read with the second's (pre-registered before its code was written or run)

Written and committed on 29 November 2026 at 23:48 CST (author time), before its code.

**The change.** Of the four synchronisations left per step, the one after the first stage exists only to decide whether to run the second. It goes: the first stage writes its status bits and rates into their own report slots, the second stage is launched behind it without waiting, into slots of its own, and one copy after the second stage brings both back. Only where nothing else synchronises between the stages (no wall functions, whose prescription checks its own status between them; that path is unchanged).

**Why a rejected step is still caught, with the CPU's decisions (the proof registered).** Each stage's kernels write only their own status slot (the slot pointer is set before a stage's launches, and kernels take it by value; the main stream orders all first-stage kernels, and the side stream's injector face waits on an event of its stage, before any second-stage kernel). After the one copy the host applies `Flow::step`'s decisions in its order: the first stage's error bits, if any, are thrown with the same message; else, if the first stage was not admissible, the attempt is rejected and halved, whatever the second stage's slot holds (its work on a non-admissible state is discarded: it writes only the stage buffers U[2], P[2], K[2], the face and cell scratch fields, which the next attempt recomputes before reading, and the temperature guesses, which are restored from a device copy taken just before the second stage, so the retry starts from the same guesses as the CPU's); else the second stage's bits are treated as now. Every combination of the two slots' bits therefore leads to the same accept, reject or throw as the serial order, with the same state after it.

**Target (derived).** C1 per accepted step: 3 device-to-host copies, 0 pageable, 0 host-to-device, 3 synchronisations, 3 host waits, 0 host loops (from 4, 0, 0, 4, 4, 0).

**PASS if** the count meets the target, and G1 to G5 (both builds) and G6b (FMA-off) print the same lines as before (as G8's bars (a) and (b)). No check of tonight's set has a rejected step, so the rejection path is covered by the argument above, not by a run; a forced-rejection test is the next owner's.

## Check G8b: the result (measured, 29 November, 23:54 CST on, RAM-disk build of bf7f0f4)

- **The count: PASS.** C1 64x12 to 0.1 ms, device only, 985 steps, none rejected: per accepted step 3 device-to-host copies (none pageable), 0 host-to-device, 3 synchronisations, 3 host waits, 0 host loops, the target exactly (gpu_port/g8b_after_2026-11-29.txt); the final period means print the same ten digits as before.
- **G1 to G5: PASS on both builds, and checks.sh's whole output is identical to G8's run** (nvidia-smi lines aside), which was itself identical to the record (gpu_port/checks_g8b_2026-11-29.txt). G4 (wall functions) runs the unchanged serial path; G1, G2, G2c, G3 and G5 run the new one.
- **G6b** on the FMA-off build (23:55 to 00:02, gpu_port/g6b_g8b_2026-11-29.txt): **every line identical to the record**, wall times aside (G6b PASS, G6 FAIL as before, both ledgers, G7 PASS); over the whole run 3 device-to-host copies and 3 synchronisations per step (306,681 of each over 102,227 steps), 0 pageable, 0 host-to-device, 0 host loops.
- **G8b: PASS** (the count, G1 to G5, G6b).
- Not run by these checks: a rejected attempt on the new path (none of them rejects a step). G8c below forces one.

## Check G8c: a forced rejection on G8b's path against the serial path (pre-registered before its code was written or run)

Written and committed on 29 November 2026 at 23:56 CST (author time), before its code.

**The test.** A test hook in `Solver` forces the first stage of attempt 0 of one chosen step to read as non-admissible (a one-thread kernel ORs the bit into that stage's status slot after its launches), and another selects the serial stages (G8's path) instead of G8b's. Two device solvers from the same setup, one on each path, both forced at step 5, march 20 steps each: G1's case (inviscid) and G3's (SST, which also restores k and omega at each attempt), at 128x32, FMA-off build. Each forced attempt is rejected and halved on both paths; on G8b's path the second stage has run behind the first and the temperature guesses are restored.

**PASS if**, after each of the 20 steps, the two solvers' time, step and rejected counts are equal (1 rejection each from step 5), and after the 20th their conserved state, partial densities, k and omega, temperature guesses and the booked budgets (the integrated mass, energy and momentum fluxes) are equal bit for bit. It shows the deferred decision and the restore reproduce the serial path's rejection exactly; it does not exercise a genuinely non-admissible first stage (the forced stage's state is admissible), which the registered argument of G8b covers.

## Check G8c: the result (measured, 30 November, 00:03 to 00:06 CST, RAM-disk build of 7243c6d, FMA-off build)

- **PASS on both cases** (gpu_port/g8c_2026-11-29.txt). Inviscid and SST at 128x32: the step sizes equal to all 17 digits at every one of the 20 steps on the two paths, the forced step halved on both (step 6's dt 1.377e-8 inviscid and 1.368e-8 SST, against about 2.75e-8 either side of it), 1 rejection each; after step 20 the state, partial densities, k and omega, temperature guesses and budgets bitwise equal.
- **The check can fail (a probe, not registered, run once).** With the restore of the temperature guesses deleted from the RAM-disk source (the one line `copy(F.T, Tsave, ...)`), both cases FAIL: state, guesses and budgets differ after 20 steps. So the restore is needed, and G8c sees its absence. The source was restored and rebuilt, and both cases PASS again (00:05:53). On the first try the rebuild did not recompile the restored file, because git archive stamps files with the commit time and the mutated object was newer; touching the file fixed it. Every build used for a result above changed a printed count or added a mode, so each was really rebuilt.
- With the count of G8b (3 copies, 3 synchronisations per C1 step) rerun on this build: unchanged.

## The device step inside AMR: the plan (written 29 November, about 22:42 CST; nothing of it is built)

`Amr` (core/amr.hpp, docs/evidence/AMR.md) holds levels 0..L as full-domain `Flow`s on (nz 2^l) x (nr 2^l) cells, ratio 2 in space and time, Berger and Colella's recursive subcycling with refluxing. In step B2, a level above the base runs its kernels over region lists, fills the children of its ghosts' parents from the level below before each stage, and keeps its other cells fixed. In step C, tags move the active cells with the flow. The device keeps that structure and Amr's arithmetic, so that each piece can be checked bit for bit against the CPU `Amr` with FMA off, as G1 to G5 were against `Flow`.

**1. Levels and memory.** One device `Solver` per level, each over its full level, as the CPU allocates them, so the indexing is the CPU's. At the measured 1,112 B per cell for the inviscid step and about 2,330 B with transport and SST (measured: G3's 9.1 MiB for 4,096 cells), a hierarchy whose top level has 400k cells takes about 0.9 GB for that level and 1.2 GB with the levels below it (derived: the levels below add a quarter, a sixteenth, and so on). Storing only the active cells is a later saving, not a first step.

**2. Region lists.** `within_[k]` (N_0 to N_g), `filled_`, `faces_` (axial, then radial) and `columns_` are built on the host by `Flow::setRegions` at each regrid and uploaded as index arrays. Each kernel gains an indirect form that takes q (or f) from a list instead of from its thread index, as `Flow::eachCell` does on the CPU. Refresh runs over N_2, the slopes over N_1, the faces over `faces_`, the update over N_0. Off cells are never touched. A level without regions (the base, or B1) runs as now.

**3. Fill** (`Amr`'s fill, before each stage of a level above the base). A kernel over `filled_`, one thread per filled child: its parent p = (i / 2, j / 2) on level l - 1. The parent's values, and its face neighbours' (`Level::values`), at the coarse level's old and new states, linear in time at the fraction theta of the coarse step, conservative linear in space. The child's temperature guess becomes its parent's. Each level keeps a copy of its state at the start of its own step (one more state buffer), which the fill reads as the old state.

**4. Reflux and average-down.** The registers are `recordFaceIntegrals`' per-face sums of dt (F(u^n) + F(u^(1))) / 2 times the area, convective and viscous, over `faces_`: one per-face kernel after each stage, adding into a face-integral array. After a fine level's two sub-steps, a kernel over the coarse cells beside the coarse-fine faces applies the difference between the two fine faces' integrals and the coarse face's, with the side's sign. The coarse-fine face map (each coarse face's two fine faces) is built on the host at the regrid. Then the rho k clip at zero, as Amr's amendment does. Average-down is a kernel over the covered coarse cells: the volume-weighted mean of the four children, summed in the CPU's child order. The wall functions and the SST property corrections stay refused under AMR, as on the CPU.

**5. Regrid** (step C, every interval-th accepted base step). A kernel evaluates the tags per cell and writes one byte per cell. The host downloads the bytes (400 kB for 400k cells), runs `Amr`'s pattern logic (the tags, the nesting, the new active sets, top down) and `setRegions`, and uploads the new lists. The cells that become active are filled bottom up by the fill's spatial part (a kernel over those cells). Regrids are rare and cost under 1% of the CPU's wall (measured on the CPU), so the host's share is affordable at first.

**6. The base step and its redo.** The subcycling loop stays on the host, as `Amr::step`: the base's dt as the smallest of 2^l times each level's stable step over its active cells (a device minimum per level), each level's stages with their status flags, the after-step hook per level (Table A's projection is per cell and runs on the device; CVODES and the spray stay host hooks until they move). A non-admissible stage anywhere redoes the whole base step from saved states at half the step: a device-to-device copy of every level's state at the base step's start.

**7. Budgets.** The composite budget needs each level's boundary rates over its owned cells. Those are a few hundred boundary faces per level, so the device writes the boundary face fluxes and the host sums them in the CPU's serial order (a small download per stage); `Measurements` then match the CPU's to the bit.

**8. What could cap it** (each guessed until measured on a quiet card):
- **The supply-face latency, multiplied by subcycling.** On one level, the injector rings' supply-face solve costs about 0.75 ms per stage (measured in the serialised profile): up to about 47 bisection halvings, each a 10-species Newton, one thread per ring. Every level that covers the plate repeats it at every stage of each of its sub-steps. With 4 levels that is 1 + 2 + 4 + 8 = 15 level-steps per base step and 30 stages, about 22 ms per base step (derived), against about 13 ms for the 384,568 updates of a base step at the provisional rate. The fix is numerical, not a GPU trick: replace the bisection on p by a safeguarded Newton on the same residual, in core/ and on the device together (a model-neutral change with its own check against the bisection's answer to 1e-14), which should cut the 47 residual evaluations to about 4 (guessed). The second stream already hides it where a level has enough other work.
- **Host round trips.** About two per stage per level (the status, and the stable step's minimum): about 30 per base step for 4 levels. At the 10 to 20 microseconds each that WSL's synchronisations cost (guessed), that is under 1 ms per base step, a few percent. They can later move on device (deferred status checks, the dt kept on the device).
- **Small coarse levels.** At 16k cells a level runs at about a fifth of the card's rate, and at 4k cells at about a twentieth (measured: 5.5e6 and 1.5e6 updates per second, against 3.0e7 at 2M). The coarse levels hold few of the updates (level 3 holds 86% of them in the lead, SPEED_PLAN.md D), so their low rate costs little, but their latency per stage adds up with the stage count above.

**9. Order of work and checks.** (a) The indirect kernels with the region lists on a single level with B1's regions, checked bit for bit against `Flow` with regions set. (b) The fill and average-down, checked on Amr's two-level case against the CPU `Amr` (tests/amr_tests.cpp's cases). (c) The registers and reflux, checked on the same case through the composite budget (AMR.md criterion 2) and against the CPU state. (d) The regrid with the host pattern logic, checked on a moving front (Step C's cases). (e) The supply face's Newton, in core/ and on the device together, with its own check. Each check is pre-registered as G1 was.

## To rerun on a quiet machine

`gpu/bench.sh <build dir> <output file>` runs the same sizes, steps and repetitions on both builds, then the CPU at 1 and 4 threads and the FP64 peak, with `nvidia-smi` and `uptime` before and after each run. Each GPU line reads `gpu <nz>x<nr> rep <r>: <steps> steps, mean dt <s>, wall/step <s>, cell updates/s <rate>`; each CPU line `cpu <nz>x<nr> (<cells> cells) threads <t>: <steps> steps, mean dt <s>, wall/step <s>, cell updates/s <rate>`. About 4 minutes of wall, at most 2.2 GB of device memory. Run it with the card idle (`nvidia-smi` listing no other process) and backhouse's load average under 4, then replace this section's table.

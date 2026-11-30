# GPU port of the gas step: first step (29 November 2026)

SPEED_PLAN.md section 5, item 1: the one-level gas step in CUDA, FP64, with a measured cell-updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Labels as in SPEED_PLAN.md: **measured**, **derived**, **guessed**, **spec**.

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

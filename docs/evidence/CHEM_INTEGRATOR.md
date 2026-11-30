# Our own per-cell stiff integrator: route R (29 November 2026)

Status (29 November 2026, 23:35 CST): the design and its checks, stated before any of the code is written, built or run. Nothing here is measured yet. Every number is labelled measured, derived or guessed.

## 1. Why

H0 (TABLE_ALL.md section 5, measured) counted 33,714 CVODES updates in 0.02 ms of the hot window past t_L, 98.8% of them rich mixing-layer gas (f_H 0.18184 to 0.9998, T 200 to 3,413 K, rho 1.5e-4 to 2.96 kg/m³). A widened Table B does not fit that gas (cover 1 failed its gates). The march calls CVODES there, a CPU library integrator; on the GPU path a CPU fallback caps the device step's gain (SPEED_PLAN.md section 4). Route R replaces that call with an integrator of our own, written so it can become a device kernel.

## 2. The design

**What is held.** The engine's reaction substep (ReactingFlow::react) advances each cell at fixed density and fixed internal energy: ReactionSource::rates gives dT/dt = -Σ u_k ω_k / (ρ c_v) and dY_k/dt = ω_k W_k / ρ on z = [T, Y_1..Y_K], the closed adiabatic constant-volume parcel. Route R integrates the same system over the same dt, from the same start (T from the flow, Y clipped as the CVODES path takes it), and writes back exactly as the CVODES path does (clipped at 0 and normalised; the flow then recomputes T from its conserved energy).

**The scheme: RODAS3** (Sandu, Verwer, Blom, Spee, Carmichael and Potra, "Benchmarking stiff ODE solvers for atmospheric chemistry problems II: Rosenbrock solvers", Atmospheric Environment 31 (1997) 3459-3472; the coefficients as KPP's Rosenbrock integrator lists them for its method 4, Rodas3). A linearly implicit Rosenbrock method, 4 stages, order 3 with an embedded order-2 estimate, L-stable and stiffly accurate, one γ = 1/2 for every stage (one LU per step), 3 rate evaluations per step. In KPP's form (stage vectors K_i carry the factor h):
- (I/(hγ) - J) K_i = F_i + Σ_{j<i} (c_ij / h) K_j, with F_1 = F_2 = f(z), F_3 = f(z + Σ a_3j K_j), F_4 = f(z + Σ a_4j K_j);
- a_21 = 0; a_31 = 2, a_32 = 0; a_41 = 2, a_42 = 0, a_43 = 1;
- c_21 = 4; c_31 = 1, c_32 = -1; c_41 = 1, c_42 = -1, c_43 = -8/3;
- z_new = z + 2 K_1 + K_3 + K_4; the error estimate is K_4 (E = 0, 0, 0, 1).
- Checked by hand on y' = λy before the code (derived): with x = hλ the step gives 1 + x + x²/2 + x³/6 + x⁴/48, so the local error is x⁴/24 - x⁴/48 (order 3), and K_4 = x³/24 + O(x⁴) (the order-2 estimate). The nonlinear order conditions are checked by R0 below.

**The Jacobian:** ReactionSource::jacobian, the mechanism's own analytic derivatives (Cantera's net-production derivatives with third bodies and falloff, the NASA-7 heat capacities; checked in TABLE_B.md, "The analytic Jacobian"), evaluated once per sub-step at its start and kept through a rejected attempt from the same start.

**The linear algebra:** a dense LU with partial pivoting of the (K + 1) system, written inline on fixed arrays (the H2/O2 mechanisms have 9 or 10 species; the arrays hold up to 16 unknowns). No library. A zero pivot is a refusal.

**Step control:** the weighted RMS norm of K_4 with weights atol + rtol max(|z_i|, |z_new,i|), the species at the ReactingFlow's atol and T at an absolute rtol kelvin, as ReactionStep gives CVODES (tier 1: rtol 1e-6, atol 1e-12). A step is accepted at norm ≤ 1; the next h is h · min(6, max(0.2, 0.9 norm^(-1/3))), not grown right after a rejection, and the last sub-step lands on dt. The first h is Hairer and Wanner's estimate 0.01 ||z|| / ||f(z)|| in the same norm, at most dt.

**Bounded work and the refusal:** at most 500 attempted sub-steps per cell update (guessed bound). A refusal names its cause (the sub-step cap, a non-finite state, h below 1e-30 s, a zero pivot, the energy projection not converging, or a rate evaluation that threw) and the cell goes to CVODES exactly as without route R. Refusals and sub-steps are counted.

**Conservation, exact by projection after every accepted sub-step:**
- *Elements.* Every element row c of the element mass-fraction matrix B (b_mk = n_mk W_m / W_k) has c·f = 0 for every z, so c·J = 0, and by induction over the stages c·K_i = 0: a Rosenbrock step keeps linear invariants in exact arithmetic (derived). Round-off is then projected out: Y ← Y + Bᵀ (B Bᵀ)⁻¹ (Z₀ - B Y), the smallest change in Y that restores the start's element mass fractions Z₀, with B Bᵀ (one row per element, at most 6) solved inline. Σ Y is the sum of the element rows, so it is kept too.
- *Energy.* The held internal energy u(T, Y) is a nonlinear invariant, which the method does not keep. After each accepted sub-step T is reset by Newton's iteration on u(T, Y) = u₀ (u₀ the start's, ReactionSource::internalEnergy and cv on the CPU; the NASA-7 polynomials on a device), at most 20 iterations to |u - u₀| ≤ 1e-13 c_v T; not converging is a refusal.

**No allocation, no library in the integrator.** The integrator is a function template over a system (rates, Jacobian, energy and c_v at z), with every array a fixed-size member of a work struct each worker owns. On the CPU the system is ReactionSource, whose rates and Jacobian are Cantera's (and Cantera's sparse Jacobian allocates). A device kernel needs the same template over our own rate, Jacobian and NASA-7 code; that system is NOT part of this step.

**The route.** Off by default. On with `CRUCIBLE_CHEM_STIFF=1` (read by ReactingFlow's constructor; a CRUCIBLE_* variable, so it is in a restart's signature, as a switch that changes results must be) or ReactingFlow::setStiffRoute(true). With FiniteRate chemistry and no PaSR closure, a cell the skip, the cold limit and routes I, P and C leave to CVODES is first given to route R; a refusal goes on to CVODES. The CVODES fallback's tally (Stats::fallback, the dump) then counts only what CVODES still takes; route R's updates, sub-steps, rejections and refusals by cause are counted in Stats (not checkpointed) and printed in fallbackReport.

## 3. The checks, stated before the code

All on backhouse's RAM disk, in a new executable `crucible_chem_integrator_tests` (tests/chem_integrator_tests.cpp), on tier 1's mechanism (tools/mechanisms/h2o2_highT.yaml) and h2o2.yaml.

**R0, the coefficients:** RODAS3's one-step local error on the scalar nonlinear problem y' = -y² (y(0) = 1, exact 1/(1 + t); for scalar problems the order conditions up to order 4 are all distinct), at h = 0.1, 0.05, 0.025, 0.0125. PASS if the observed local order log2(err(h)/err(h/2)) of z_new is within 3.7 to 4.3 at the last two halvings, and that of the estimate K_4 within 2.7 to 3.3.

**The sampled states (R1 to R3).** The rich mixing-layer class as H0 recorded it: f_H = Z_H / (Z_H + Z_O) at 0.2, 0.3, 0.5, 0.7, 0.9, 0.99 and 0.9998; rho 1.5e-4, 0.03, 0.5 and 3 kg/m³; Y_N2 = 0 (the class has inert species, at amounts not recorded; guessed at 0). Three kinds per (f_H, rho):
- *fresh:* H2 and O2 at 300, 700, 1,000 and 1,300 K (the ignition-delay states);
- *burnt:* the constant-(T, v) equilibrium at 1,500, 2,500 and 3,400 K (a hot radical pool);
- *between:* the mass-weighted mean of the fresh and burnt compositions at 1,000 and 2,000 K, every species present and out of equilibrium.
Each over dt = 1e-7, 1e-6 and 1e-5 s (the implicit step's cap is 1e-5 s).

**R1, agreement:** route R at the working tolerances (rtol 1e-6, atol 1e-12) against the reference, ReactionStep (CVODES) at rtol 1e-10, atol 1e-20 over the same dt. PASS if on every sample |T_R - T_ref| ≤ 100 rtol T_ref, and |Y_k,R - Y_k,ref| ≤ 100 (rtol |Y_k,ref| + atol) for every species (the floor is 100 atol, 1e-10). The multiple 100 is a stated bar (guessed: local control at rtol over up to hundreds of sub-steps). Reported beside it: the working CVODES route (ReactionStep at 1e-6, 1e-12) by the same measure, the largest ratios over the samples, and their median.

**R2, conservation:** on route R's unclipped end state, PASS if every element mass fraction is within 1e-14 of the start's and |u_end - u₀| ≤ 1e-12 c_v T₀. The working CVODES route's errors by the same measures are reported, not gated.

**R3, counts:** the sub-steps per update (median and largest), the rejections, and the refusals by cause. PASS if refusals are at most 1% of the samples. Each refused sample is excluded from R1 and R2 and listed.

**R4, the replay on H0's dumped states:** H0's dump survived the 22:50 wipe (it was written at 23:01 after the all-clear: `/dev/shm/n29_tables/runs/hot/refused_0.csv`, 4,203 states, read-only to this worker and copied into its own tree). Every row is advanced over its own dt by route R and by the working CVODES, both against the reference, with R1's, R2's and R3's bars on every row. The dump's rows hold the cell's flow T, which the CVODES path starts from, so both start there.

**R5, the default path unchanged:** `crucible_chemistry_skip_tests` and `crucible_chemistry_pair_tests` built with route R's code print the same lines as built from main's reacting_flow.* (an incremental rebuild of the same tree with the two files swapped back), compared with diff.

**R6, the route in the engine:** a duct as chemistry_pair's I1 with columns that go to CVODES (rich H2 and O2 at 1,500 K), one substep of 1e-6 s with route R on and off: on, route R takes every such column and CVODES none; the partial densities on against off within 100 (rtol + atol) of the cell's density.

Counts and accuracies only, no wall times.

## 4. Results

### Run 1 (23:39 CST, backhouse's RAM disk, 21fd62b built, test md5 9dedd808; Linux x86_64, gcc 13.3.0): measured

Every bar as registered. 21 failures.

| Check | h2o2_highT (tier 1) | h2o2.yaml | Verdict |
|---|---|---|---|
| R0, observed order | z_new exact to round-off at every h (0 to 1.1e-16), K_4 0 to 5e-18 | | **FAIL** (see below) |
| R1 T, largest over 100 rtol T | fresh 1.6e-3, burnt 8.6e-2, between 5.2e-3 (of the bar's unit; bar 100) | 2.8e-3, 0.35, 6.7e-3 | pass |
| R1 Y, largest over (rtol Y + atol) | fresh 1,304, burnt 1,571, between 850 (bar 100) | 1,206, 8,030, 817 | **FAIL** |
| R1 Y, median of the same | fresh 1.1e-5, burnt 2.4e-6, between 9.5e-2 | 1.0e-5, 2.2e-6, 0.13 | reported |
| working CVODES, largest Y by the same measure | fresh 82, burnt 6.2e-5, between 23 | 82, 6.0e-5, 11 | reported |
| R2 elements, largest change (1e-14) | 3.3e-16 to 4.4e-16 | 2.2e-16 to 3.3e-16 | pass |
| R2 energy, largest over c_v T_0 (1e-12) | 7.6e-14 to 9.9e-14 | 8.7e-14 to 9.7e-14 | pass |
| R3 refused share (1%) | fresh 8.0%, burnt 2.8%, between 22.6% (all by the 500-attempt cap) | the same | **FAIL** |
| R6 counts | route R 32, CVODES 0; off CVODES 32 | the same | pass |
| R6 gap over rho (1e-4) | 5.6e-11 | 5.6e-11 | pass |

**R4, H0's 4,203 dumped states** (tier 1's mechanism; every row's own dt):

| Reason | Rows | Refused (cap) | Attempts per update, median / largest | R1 T largest | R1 Y largest (median) | R2 |
|---|---|---|---|---|---|---|
| f_H above the axis (the rich class) | 3,801 | 819 (21.5%) | 119 / 500 | 9.4 | 4,500 (1.27) | pass (3.3e-16, 1.0e-13) |
| dY above dY_max | 212 | 207 (97.6%) | 447 / 496 | 3.1e-4 | 1.23 (0.58) | pass |
| off the curve in s | 190 | 0 | 36 / 172 | 7.5e-4 | 8.3 (0.80) | pass |
| **all** | **4,203** | **1,026 (24.4%)** | 102 / 500 | 9.4 | **4,500** (1.12) | pass |

Working CVODES on the same rows, by the same measure: T 0.36, Y 51 at the largest.

**R5 passes:** `crucible_chemistry_skip_tests` (0 failures) and `crucible_chemistry_pair_tests` (4 failures, P2''(a) as in TABLE_ALL.md runs 6 and 7) print the same lines, 65 and 109, built with route R's reacting_flow.* and with main's (ade40d4), compared by diff: 0 lines differ.

**What the failures say (inferred, not traced):**
- *R0 is a bad test problem, not a bad scheme.* For y' = -y², any linearly implicit step with γ = 1/2 and the exact Jacobian is exact: one stage gives y/(1 + h y), the exact solution (derived). So the registered problem shows nothing about the order. R0' below replaces it, stated before it is run.
- *R3: the work per update is large.* An order-3 method at rtol 1e-6 needs of order (1e6)^(1/3) ≈ 100 steps per chemical time scale (derived, guessed constant), and the rich class's median is 119 attempts over one flow step, about 22% of them rejected. The 500 cap refuses a quarter of the class. CVODES, at variable order up to 5 and reusing its Jacobian, needs fewer steps (its count is not yet measured here).
- *R1 Y:* the medians are at or below the tolerance's unit, the largest are 10 to 100 times the working CVODES's own largest. Which species and at what Y is not yet printed.

### R0' and two diagnostics, stated before they are built or run (23:43 CST)

- **R0':** the same bars on y' = -y³ from y(0) = 1, exact (1 + 2t)^(-1/2), whose step is not exact for a linearly implicit method (derived: one stage gives 1 - h/(1 + 3h/2), not the exact series 1 - h + 3h²/2).
- **Reported, not gated:** for R1 and R4, the species, its Y_ref and its |dY| at the largest R1 Y ratio, and the working CVODES's internal steps per update (median and largest) beside route R's attempts.

### Run 2 (23:42 CST, test md5 e267f113): R0' passes, the rest as run 1 (measured)

- **R0' passes:** z_new's observed local order 3.73 and 3.86 at the last two halvings (bar 3.7 to 4.3), K_4's 2.73 and 2.87 (bar 2.7 to 3.3). Errors 1.3e-5 to 6.0e-9 for z_new, 5.8e-5 to 2.2e-7 for K_4, h 0.1 to 0.0125.
- R1, R2, R3, R4 print as in run 1, bit for bit. 17 failures.
- *The diagnostics:* the largest R1 Y ratio is HO2 in every sampled kind (fresh: Y_ref 1.9e-6, dY -3.8e-9 at f_H 0.99, 1,300 K, rho 0.5, dt 1e-5; burnt: Y_ref 2.4e-7, dY 1.9e-9 at f_H 0.7, 3,400 K, rho 0.5, dt 1e-6, in **one** sub-step) and O2 at Y 3.2e-6 on the dump's worst row (f_H above the axis, 2,398 K).
- *Working CVODES's internal steps per update:* median 76, largest 388 on the dump (route R's attempts: median 102, largest 500); on the sampled states median 3 to 33, largest 5 to 726.

### The diagnosis (23:45 CST, `--diagnose`, 4a2e392; measured)

Route R's variants on R1's worst single states (h2o2_highT), against the reference:

| State | As built | No element projection | No energy projection | Neither | First h 1e-12 s |
|---|---|---|---|---|---|
| burnt, f_H 0.7, 3,400 K, rho 0.5, dt 1e-6 | 1 sub-step; HO2 1,571 units | 1; worst 0.28 (O2) | 1; HO2 1,571 | 1; 0.28 | capped (278 + 222) |
| fresh, f_H 0.99, 1,300 K, rho 0.5, dt 1e-5 | 103 + 12 rejected; HO2 1,304 | 105 + 10; 1,050 | 103 + 12; 1,304 | 105 + 10; 1,050 | 109 + 11; 1,304 |
| burnt, f_H 0.3, 2,500 K, rho 3, dt 1e-5 | 135 + 123; 0.81 (O2) | 20 + 29; 1.9 (OH) | 133 + 144; 7.9 | 9 + 6; 1.1 | capped |

What it says:
- **The element projection is wrong as designed.** The unweighted minimum-norm correction moves every species that carries an element by about the same amount, so a drift that is small for H2O is large for HO2 at 2.4e-7. That gives the burnt state's 1,571 units in one sub-step, and at 2,500 K it multiplies the sub-steps by 5 to 15 (the next step's error estimate sees the perturbation). The drift itself must be well above round-off (a correction of 1e-16 cannot move HO2 by 1.9e-9), so the linear solves lose elements by more than the design's derivation assumed: inferred, round-off amplified by the badly scaled (T, Y) system, not traced.
- **The ignition state's error is the integration's own** (all variants 1,050 to 1,304 units, HO2 0.2% off after about 105 sub-steps): RODAS3's error estimate at rtol 1e-6 lets HO2's global error grow 1,000 times past the tolerance's unit there. Inferred: the stiff order reduction of a method built for atmospheric tolerances, not traced.

### Amendment A1, stated before it is built or run (23:47 CST)

- **The element projection weighted by the species' amounts:** Y ← Y + W Bᵀ (B W Bᵀ)⁻¹ (Z₀ - B Y) with W = diag(|Y_k| + atol), so each species takes a share of the correction in proportion to its amount (a species at zero at most atol's). B W Bᵀ (at most 6 by 6) is factored inline after every accepted sub-step. Everything else as registered.
- R1 to R4 rerun with the same bars; R5 and R6 rerun as registered. If R1 still fails on the ignition states, the next cover is a scheme of higher stiff order (Hairer and Wanner's RODAS, order 4 with stiff order conditions) or an internal tolerance below the route's, each registered here before its code.

### Run 3: amendment A1 (23:46 CST, de7fe62 built, test md5 049f365a; measured)

| Check | Run 2 | Run 3 (A1) | Verdict |
|---|---|---|---|
| R0' | pass | pass (unchanged) | pass |
| R1 Y, burnt, h2o2_highT / h2o2 | 1,571 / 8,030 | **1.03 / 10.8** | pass |
| R1 Y, fresh | 1,304 / 1,206 | 1,050 / 974 | **FAIL** |
| R1 Y, between | 850 / 817 | 620 / 597 | **FAIL** |
| R1 T, every kind | at most 0.35 | at most 0.51 | pass |
| R2, elements / energy | at most 4.4e-16 / 1.0e-13 | at most 3.3e-16 / 1.0e-13 | pass |
| R3 refused share, fresh / burnt / between | 8.0% / 2.8% / 22.6% | 8.0% / 2.4% / 22.6% | **FAIL** |
| R4 rows refused (cap), all / rich class | 1,026 (24.4%) / 819 | **476 (11.3%) / 269 (7.1%)** | **FAIL** |
| R4 attempts per update, median / largest | 102 / 500 | 110 / 500 (CVODES's internal steps 76 / 388) | reported |
| R4 R1 Y largest (median) | 4,500 (1.12) | 958 (8.86) | **FAIL** |
| R4 R1 T largest (median) | 9.4 (6.8e-5) | 61 (4.3e-3): 0.074 K at 2,691 K | pass |
| R5 | pass | pass (both outputs the same as main's) | pass |
| R6 | pass | pass (32 by route R, 5.6e-11) | pass |

The medians of R4 are over different rows (3,177 integrated in run 2, 3,727 in run 3), so they do not compare one to one. Worst R4 row: the rich class at 2,691 K, rho 0.21, dt 1e-6, Y_O 1.06e-4 off by 1.0e-7 after 443 attempts.

**Not registered, reported only (23:48 CST):** whether RODAS3 can meet R1 by a tighter internal tolerance. The test's `--tighten 10` runs route R at rtol 1e-7, atol 1e-13 against the same bars, and the attempts and refusals are reported. It changes no default.

### Run 4: `--tighten 10`, reported only (23:48 CST, f3210e9 built, test md5 2715dc4e; measured)

Route R at rtol 1e-7, atol 1e-13, against the unchanged bars (rtol 1e-6, atol 1e-12):

| | At the working tolerance (run 3) | Tightened 10 times (run 4) |
|---|---|---|
| R1 Y largest, fresh / between (h2o2_highT) | 1,050 / 620 | 150 / 36 |
| R1 Y largest on H0's dump (median) | 958 (8.86) | 107 (0.10) |
| R1 T largest on the dump | 61 | 7.1 |
| H0's dumped rows refused by the cap | 476 (11.3%) | 1,202 (28.6%) |
| Attempts per update on the dump, median | 110 | 135 |

So the error falls about 9 to 17 times for 10 times the tolerance, and the cap refuses 2.5 times as many rows (derived from the rows above). An order-3 method cannot buy R1 within the cap.

## 5. Where it stands (23:50 CST)

- **Built and checked, off by default:** rodas3::integrate (adapters/chem_integrator.hpp), StiffIntegrator (adapters/chem_integrator.cpp), route R in ReactingFlow::react behind `CRUCIBLE_CHEM_STIFF=1` or setStiffRoute, tests/chem_integrator_tests.cpp. R5: the default path prints the same lines as main's (chemistry_skip 65 lines, chemistry_pair 109 lines; measured).
- **Passes:** R0' (order 3 with an order-2 estimate, measured), R2 (elements within 4.4e-16, energy within 1.0e-13 c_v T on every sample and every dumped row), R6 (the route in a duct), R1 on equilibrium states (after A1) and on the dump's two in-band classes, R1's T bar everywhere.
- **Fails, on record:** R0 (a bad problem), R1's Y bar on ignition and mixed states and on the rich class (worst 958 units, HO2 and O at 1e-6 to 1e-4; the CVODES route's own worst is 51), R3 (11.3% of H0's dumped rows and 2.4 to 22.6% of the samples refused by the 500-attempt cap).
- **What the device needs and this is not yet:** our own rates, analytic Jacobian and NASA-7 energy as a rodas3 system (the CPU system is Cantera's, which allocates in its sparse Jacobian).
- **A restart cannot turn route R on:** `CRUCIBLE_CHEM_STIFF` is a CRUCIBLE_* variable, so it is in a checkpoint's signature (the reason H0 could not set the routes either). H0 with route R needs a fresh run to t_L, a checkpoint written with the switch set, or a switch outside the signature, which is the lead's call.

## 6. Next steps, in order

1. **A scheme of higher stiff order:** RODAS4 (Hairer and Wanner, *Solving ODEs II*, section VI.4; 6 stages, order 4(3), stiffly accurate, stiff order conditions for index-1 problems), its coefficients typed from the published `rodas.f` source and not from memory, R0' at order 4, then R1 to R4 as registered. At rtol 1e-6 an order-4 method needs about (1e6)^(1/4) ≈ 32 steps per time scale where order 3 needs about 100 (derived, guessed constants).
2. **Scale the linear system** (T against Y differ by 1e3 to 1e10): the element drift that A1 now projects is inferred to come from round-off in the unscaled LU. Measure the drift before projection first.
3. **Our own rate and Jacobian system** for the device (route P's pattern: checked against Cantera's rates and ReactionSource::jacobian), so rodas3::integrate runs with no library at all.
4. **H0 with route R**, once R1 and R3 pass on the dump, by a path the lead chooses (section 5's last bullet).

### Amendment A2, stated before it is built or run (23:54 CST): RODAS4 beside RODAS3

- **The scheme:** Hairer and Wanner's RODAS (*Solving ODEs II*, section VI.4; their rodas.f, coefficient set 1), 6 stages, order 4 with an embedded order-3 estimate, stiffly accurate, γ = 1/4, one LU and 6 rate evaluations per step. The coefficients are copied from Boost 1.83's `boost/numeric/odeint/stepper/rosenbrock4.hpp` (`default_rosenbrock_coefficients`, read-only on backhouse, file md5 e6ae7f5c), whose step is the same K form as section 2: (I/(hγ) - J) K_i = f(z + Σ a_ij K_j) + Σ (c_ij / h) K_j, stage 6 at z + Σ a_5j K_j + K_5, z_new = that + K_6, the estimate K_6. rodas.f itself (unige.ch) refused the fetch (HTTP 403).
- **Step control** as RODAS3's with the exponent 1/4. Projections, cap (500 attempts), refusals and tolerances unchanged.
- **The switch:** rodas3::Control::scheme (3 or 4; 3 stays the default); `CRUCIBLE_CHEM_STIFF=4` turns route R on with RODAS4, `=1` with RODAS3 as before; the test's `--scheme 4`.
- **R0' at order 4:** z_new's observed local order 4.7 to 5.3 and K_6's 3.7 to 4.3 on y' = -y³, at the last two halvings of h = 0.1 to 0.0125 (a step of h 0.0125 may reach round-off: then the halvings 0.2 to 0.025 are used and said).
- **R1 to R4, R6 with RODAS4:** the bars as registered. R5 needs no rerun if the default path's code is untouched (it is: the switch reads the environment only in ReactingFlow's constructor, as before).

### Run 5: amendment A2, RODAS4 (23:54 CST, 845ed9d built on main dc1cf60, test md5 44dfac33; measured)

RODAS3's path first: with `--scheme 3` (the default) every R1 to R6 line prints as in run 3 (diff, the wall-time line aside), and chemistry_skip and chemistry_pair print the same lines as main's (R5 again).

| Check (h2o2_highT; h2o2.yaml alike) | RODAS3 + A1 (run 3) | RODAS4 + A1 (run 5) | Verdict for RODAS4 |
|---|---|---|---|
| R0', z_new's local order (4.7 to 5.3) | | 5.28 and **5.34** | **FAIL** as worded: above the band at the last halving (errors 2.6e-7 to 5.6e-12, h 0.1 to 0.0125) |
| R0', the estimate's order (3.7 to 4.3) | | 3.71 and 3.86 | pass |
| R1 Y, fresh / burnt / between | 1,050 / 1.03 / 620 | **232** / 1.29 / 14.7 (h2o2: 197 / 2.5 / 14.2) | **FAIL** on fresh only |
| R1 on H0's dump: Y largest (median), T largest | 958 (8.86), 61 | **51.4 (0.27), 3.3** | **pass** |
| R1 by dump class: rich / dY above dY_max / off the curve | 958 / 2.98 / 13.4 | 51.4 / 0.16 / 3.6 | pass |
| R2, elements / energy | 4.4e-16 / 1.0e-13 | 3.3e-16 / 9.9e-14 | pass |
| R3 refused, fresh / burnt / between | 8.0% / 2.4% / 22.6% | 6.5% / 3.2% / 17.3% | **FAIL** |
| R3 on the dump: refused (rich class) | 476, 11.3% (269) | 559, 13.3% (363) | **FAIL** |
| Attempts per update on the dump, median / largest | 110 / 500 | **89** / 500 (CVODES's internal steps 76 / 388) | reported |
| R6 | pass | pass (5.2e-11) | pass |

- *The fresh failure* is one state, f_H 0.9998 at 1,300 K, rho 3, dt 1e-5: H2O at 6.1e-7 off by 3.7e-10 after 60 attempts (232 units).
- *The dump's refusals* are the hard rows: 196 of the 212 "dY above dY_max" rows (their CVODES needs 270 internal steps at the median) and 363 of the 3,801 rich rows.
- The test's R0' header line still says "RODAS3" when run with `--scheme 4` (a print slip; the step lines name the scheme).

**So RODAS4 meets R1 on every one of H0's 3,644 integrated dumped rows,** at the working tolerance, and is 20% cheaper per update than RODAS3 by attempts (89 against 110, median). What still fails: R3, the 500-attempt cap, on 13.3% of the dumped rows, and R1 on one ignition sample.

**Reported only, stated before it runs (23:58 CST):** how many attempts H0's refused rows need. The test's `--cap N` sets route R's attempt cap (default 500 as registered); run with RODAS4 at `--cap 2000`, the same bars, reporting the refusals, the attempts (median, largest) and R1 on the rows the larger cap takes. It changes no default and decides nothing by itself: a cap is a per-cell work bound for the device, the lead's and the next owner's choice.

### Run 6: RODAS4 at a 2,000-attempt cap, reported only (23:56 CST, c6656d1 built, test md5 dd6105d1; measured)

| H0's dumped rows | Cap 500 (run 5) | Cap 2,000 (run 6) |
|---|---|---|
| The rich class (98.8% of H0's CVODES updates): refused | 363 of 3,801 | **0 of 3,801** |
| The rich class: attempts per update, median / largest | 99 / 500 | 127 / 1,559 |
| The rich class: R1 Y largest, T largest | 51.4, 3.3 | 51.4, 3.3 (pass) |
| "dY above dY_max": refused | 196 of 212 | 70 of 212 (median 1,340 attempts; CVODES 270 internal steps) |
| All rows refused | 559 (13.3%) | 70 (1.7%) |

On the sampled states the cap of 2,000 still refuses 3.3% (fresh), 1.6 to 2.0% (burnt) and 7.7% (between); fresh still fails R1 on the one sample (232 units). A third of the attempts on the "dY above dY_max" rows are rejections (58,616 of 170,809), which points at the step-size controller there (inferred, not traced).

## 7. Where it stands at the hand-over (00:00 CST), and what it means for the march

- **Route R stays OFF in the march.** It is built, checked and conserving (R2: elements within 4.4e-16, energy within 1.0e-13 c_v T, on every sample and dumped row), and the default path is unchanged (R5). It does not yet meet R3, the bounded-work bar: at the registered cap of 500 attempts RODAS4 sends 13.3% of H0's dumped hot-window rows back to CVODES, so switching it on would not remove the CPU fallback the GPU path needs to lose. RODAS3 fails R1 (accuracy) as well.
- **What R1 and R3 failing mean, plainly:** R1 failing (RODAS3; RODAS4 on one ignition sample) means its answer can differ from a converged integration by more than 100 times the tolerance's unit. That is a trace species at the 1e-9 level, well inside Table B's 3 K and 0.01 bars but over this route's own stated bar. R3 failing means the per-cell work bound does not hold: some cells need more than 500 sub-step attempts, and the route then hands them to CVODES. Neither failure is a wrong answer delivered: a refused cell is integrated by CVODES as before.
- **The next owner should try first:** RODAS4 (A2) with a PI step-size controller (Gustafsson's, as in Hairer and Wanner's rodas.f and CVODES) and a scaled (T, Y) linear system, both registered here before their code, then R3 again on H0's dump at the cap of 500. At a cap of 2,000 RODAS4 already takes the whole rich class with R1 met (run 6), so the gap is the work per cell, not the accuracy. After that: our own rate, Jacobian and NASA-7 energy as a rodas3 system for the device kernel (the CPU system is Cantera's), and H0 with route R on by a path the lead picks (CRUCIBLE_CHEM_STIFF is in the restart signature).

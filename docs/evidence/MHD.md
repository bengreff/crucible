# The MHD step (milestone M, first piece)

Started 29 November 2026, worker "mhd". This file is written before `core/mhd.*` and `tests/mhd_tests.cpp` exist; the checks in section 5 and their bars are pre-registered here and committed before the code they judge. Results go in section 7, below the bars, without moving them.

The owner's rule (Ben, 29 November): "consistent assumptions and methods across regimes, if not similar computational algorithms". So this is one engine: the same mesh, the same `Medium`, the same conserved gas state with the field added, the same reconstruction and limiter, the same two-stage update, the same budgets and thrust ledger, the same shared ledger. Where the algorithm must differ, section 3 says why.

## 1. What the parked spike proved, and where it stopped

From `docs/parked/MHD_SPIKE.md` (September 2026; all its numbers measured then, on `spike/mhd_rz.cpp`):

- **Proved.** The body-fitted RZ mesh carries fields. Constrained transport through the nodal flux function psi = r A_theta keeps the face divergence at 1e-17 by construction, needs one scalar per node, and has a trivial axis (psi = 0). HLLD (Miyoshi and Kusano 2005) in a rotated face frame works unchanged on sloped faces, and reduces to the gas solver at zero field (device thrust within 2e-6 of the gas core). The split field B = B0 + B1 (Tanaka 1994) makes a static coil field exactly static and puts the coil's reaction in `bodyAxialForce` with the momentum ledger closed to 5e-16. The resistive term on psi (two linear triangles per cell, lumped mass, 1/r at the cell centre) decays diffusion eigenmodes at second order, with the Joule integral matching the magnetic loss.
- **Stopped at.** (1) Axis reconstruction on r-weighted averages (fixed in the gas core on 30 September: centroid slopes, r^2 curvature on the axis row). (2) GLM and no cleaning fail; only CT is usable. (3) Ideal flux freezing sweeps the coil flux out and empties the wall region; low-beta pressure recovery failed until a dual energy was added. (4) Magnetic wall conditions are physics: a transparent wall is unphysical; conducting and insulating walls agree within 1 to 8% once resistivity is in. (5) Ideal MHD is the wrong model for a coil around a flowing gas; resistive first (Director default, RESEARCH.md), Hall next. (6) The spike was a private solver: its own grid, its own reconstruction (midpoint minmod), its own budgets.
- **Found while porting (derived, tonight).** The spike's swirl and b_theta sources in split mode used the induced b_r alone; the hoop terms of the theta momentum and of the b_theta induction need the total b_r = b0_r + b1_r. Every spike case had b_theta = u_theta = 0, so none of its numbers is affected. The port uses the total.

## 2. The equations, in the engine's notation

The field is carried in b = B / sqrt(mu0) [sqrt(Pa)], so magnetic pressure is b^2 / 2 and (curl b) x b is the SI force density. The public interface speaks tesla.

Per cell q, the gas `Conserved` exactly as `Flow` holds it, U = (rho, rho u_z, rho u_r, E), plus rho u_theta and b_theta. Per mesh node, psi1 = r A1_theta / sqrt(mu0), the induced field's flux function. The cell's induced poloidal field (b1_z, b1_r) is the exact volume average of curl(psi1 / r theta) over the cell (the spike's `cellB`; psi bilinear in the right variables so that psi ~ r^2 near the axis is exact). The applied (coil) field b0 is steady and curl-free inside the domain; it is taken from a field function at face centres and cell centroids.

The energy slot (Tanaka's split form): E = rho e(T, Y) + rho (u_z^2 + u_r^2 + u_theta^2) / 2 + (b1_z^2 + b1_r^2 + b_theta^2) / 2. e(T, Y) is `Medium`'s internal energy; p = rho R(Y) T. So b0^2 never enters the pressure recovery.

Resistive MHD, scalar resistivity eta, magnetic diffusivity eta_m = eta / mu0:

- d rho/dt + div(rho u) = 0
- d(rho u)/dt + div(rho u u + p I - T(b1)) = f0, with T(b) = b b - b^2 I / 2 and the coil's force density f0 = div C = J1 x b0, C = b0 b1 + b1 b0 - (b0 . b1) I. (T(b0) is dropped: its divergence is J0 x b0 = 0.)
- dE/dt + div(F_E) = 0: F_E is the total-energy flux of the total field less (e x b0), with e = -u x b + eta_m (curl b1) the electric field in b units; ideal part from the Riemann solver, resistive part the Poynting flux of e_res with b1.
- d psi1/dt = r (u x b)_theta - r eta_m J1_theta, with J1_theta = -div((1/r) grad psi1) in the meridional plane (b units).
- d b_theta/dt + d_z(u_z b_theta - u_theta b_z) + d_r(u_r b_theta - u_theta b_r) = 0 (ideal; the resistive diffusion of b_theta is not in tonight and is declared).
- Hoop sources per unit volume (cylindrical): r momentum (rho u_theta^2 + p + b1^2 / 2 - b_theta^2) / r plus the C part (b0 . b1) / r inside f0; theta momentum -(rho u_r u_theta - b_r b_theta) / r; b_theta (u_r b_theta - u_theta b_r) / r, with the total b_r.

Energy ownership (derived): with eta J1^2 moved from b1's energy to the gas's, and the Lorentz work u . (J1 x b) moved from b1's energy to the flow's, E as defined above has no volume source at all; it changes only by face fluxes. The coil field's energy and the interaction energy W = integral of b0 . b1 dV belong to the coil and its driver (held at fixed current), not to E. Joule heating is therefore booked inside E's budget by construction, and its integral eta_m J^2 V is reported beside it as a diagnostic. The power the coil's driver must supply is d W / dt plus the coil field's share of the boundary Poynting flux; it is reported as a line, and it is not yet the shared ledger's "field work" power in (section 6).

Resistivity: a declared closure, scalar. Options: off (ideal), constant eta_m (a stated scan parameter, not a property), or transverse Spitzer as the first **candidate**: eta = 1.03e-4 Z lnLambda T_e^-1.5 ohm m (T_e in eV; NRL Plasma Formulary 2019, p. 34), with the Formulary's electron-ion Coulomb logarithm (24 - ln(sqrt(n_e[cm^-3]) / T_e) above 10 Z^2 eV, else 23 - ln(sqrt(n_e) Z T_e^-1.5), floored at 2), full ionization at a stated Z, n_e = Z rho / m_i, and one temperature T_e = T. Its validity (collisionality, magnetization, ionization) is not checked by the step; that is the validity monitor's job (docs/parked/VALIDITY_MONITOR.md), not built tonight.

## 3. What is shared with the gas step, and what differs and why

Shared (the same code path or the same rule, stated per item):

| Piece | How |
|---|---|
| Mesh | `crucible::Mesh` from a `Definition`: the same nodes, volumes, centroid radii, face area vectors, pressure measure and r^2 moments |
| Medium | `crucible::Medium`: e(T, Y), the temperature inversion, R, cv and the frozen sound speed; the energy floor as the admissibility test |
| Conserved gas state | `crucible::Conserved` (rho, rho u_z, rho u_r, E), the same layout; the field is added beside it |
| Reconstruction and limiter | the gas step's rule, variable by variable: primitive minmod; axial one-sided limited slopes at the end columns with rho and p face values kept at least half the cell's; radial slopes between centroids evaluated at the faces' reference radii; on the axis row r^2 curvature for even quantities and s r for odd ones (u_r, u_theta, b_theta, b_r); the wall row's one-sided slope with rho and p kept at least half. Even: rho, u_z, p, b_z. Odd: u_r, u_theta, b_r, b_theta. |
| Pressure hoop source | the gas step's exact integral of p / r dV over the reconstructed profile (well-balanced for a pressure gradient against a body force) |
| Time update | SSPRK2 as `Flow::step`: u1 = u + dt R(u), u^(n+1) = (u + u1 + dt R(u1)) / 2, the same admissibility test after each stage and the same halving (at most 14 times) |
| Stable step | `Flow::stableDt`'s rule with the sound speed replaced by the fast speed, plus the explicit resistive bound dt <= 0.25 / (eta_m (1/dz^2 + 1/dr^2)) |
| Zero-field face | where both sides and the face carry exactly zero field, the face flux is `crucible::hllc`, the gas step's own kernel |
| Budgets | `Measurements`' definitions: mass, energy and axial momentum balance errors against booked boundary rates, the RK-weighted rates (the average of the two stages) |
| Thrust ledger | `Measurements`' convention: device thrust = inlet momentum flux + wall axial force + body axial force - ambient force. The coil's reaction is the body axial force line: the discrete integral of (J1 x b0)_z, from the same face cross stresses that move the cells |
| Shared ledger | `ledger::Inputs` from the exit column's cells, as `ledger::ofChamber` does for gas; `ledger::evaluate` and `ledger::table` unchanged |

Differs, and why:

- **Riemann solver: HLLD, not HLLC.** HLLC has three waves and cannot carry the Alfven and slow waves; a gas flux on a magnetized state is not consistent (TECHNICAL_PLAN section 6). HLLD (Miyoshi and Kusano 2005, five waves) is written with the engine's `Thermal` (e, a, floor) at the face, so it takes `Medium`'s equation of state, and with the same wave-speed form as `hllc` (S_L = min(v_L - c_L, v_R - c_R), S_R likewise) with c the fast speed; at zero field it is HLLC to round-off (check A0). An HLL fallback is used where a star state is not admissible, and counted.
- **Induction: constrained transport on the nodal flux function, not a cell variable.** A cell-centred b with cleaning failed in the spike (GLM blew up on every coil case). psi1 at nodes makes the face fluxes 2 pi (psi_b - psi_a), which sum to zero around every cell identically; the axis is psi = 0. The node EMF is the mean of the adjacent faces' Riemann EMFs (u x b)_theta. The face's normal field in the Riemann problem is the CT face flux over its area, the same on both sides.
- **Resistive operator: nodal, on psi.** J_theta comes from the two-triangle finite-element Laplacian of the spike (lumped mass, 1/r at the cell centre), so the resistive EMF lives where psi lives.
- **Split field.** The coil field is not evolved; only b1 is (section 2). The gas step has no analogue.

Not shared yet (the integration steps, in order):

1. **Reconstruction is a copy of the rule, not a call.** `Flow::axialSlopes` and `Flow::radialProfiles` are private and act on `Flow`'s own arrays, so `core/mhd.cpp` holds the same rule written again for the MHD variables. The integration step is to hoist them into one free function over a column of values (rho, u_z, u_r, p plus any extra even and odd fields) that both steps call. Until then check A judges the copy against `Flow` itself.
2. **Composition is fixed.** The MHD step carries one composition y (uniform), not partial densities; the gas step's upwind species flux is the next piece to add.
3. **Boundaries.** The gas step's reservoir inlet and characteristic outlet (`Flow::inlet`, `Flow::outlet`) are private. The MHD step has transmissive ends (as `Case::ShockTube` and `UniformDuct`), a fixed supersonic inflow state for the driver, and a supersonic outflow. The side wall is a slip wall for the gas and a perfectly conducting wall for the field (psi1 frozen at its nodes, the ghost's normal b1 reflected): the spike's insulating wall needs the exterior vacuum solve and is not ported tonight.
4. **No transport, turbulence, AMR, threads, checkpoint or implicit step** in the MHD step yet. Molecular transport and SST act on the gas part and would be called, not copied, once the pieces above are shared.
5. **No dual energy and no vacuum treatment.** Low-beta pressure recovery (spike case 6) and near-vacuum regions are open; a run that needs them fails by name (admissibility), it is not floored.
6. **One step object.** Ultimately `Flow` should own the field as an optional block of its state, so that `Flow::step` is the MHD step when a field is present. That needs `core/flow.*`, which another worker owns tonight.

## 4. The applied-field interface

Until `core/coil.*` (worker "antimatter", exact elliptic-integral loop fields with A_theta) is on `main`, the MHD step takes the applied field as a small interface: `AppliedField { flux(z, r) -> r A_theta [T m^2]; field(z, r) -> (B_z, B_r) [T] }`. Tests use analytic fields (uniform, the linear vacuum field psi = r^2 (B0 / 2 - c z), whose B_z = B0 - 2 c z and B_r = c r are curl-free and divergence-free). When `core/coil` lands, the driver takes its fields through the same interface. No second coil module is written.

## 5. Checks, pre-registered

All runs on backhouse, one thread, Release. "Relative" means divided by the stated scale. A check that cannot be run tonight is reported as not run, not as passed.

- **A0, HLLD at zero field against hllc.** 10,000 random face pairs (rho 0.1 to 10, |u| up to 3 a, p 0.1 to 10, gamma 1.4 perfect gas through `Medium`) with zero field: the HLLD flux against `crucible::hllc`. Pass: every component within 1e-12 of the flux scale (rho a, rho a^2, rho a^3).
- **A, zero field reproduces the gas step.** `Case::ShockTube` (Sod, 100 x 4, the duct of radius 0.035 m, 200 steps of the stable step, CFL 0.4) run by `Flow` and by the MHD step with no field. Pass: every conserved component of every cell within 1e-12 relative of `Flow`'s (scale: that component's largest magnitude), and the same step sizes to 1e-12 relative. Expected bit for bit, since the zero-field face calls `hllc`; whether it is bit for bit is reported.
- **B, Brio-Wu on the duct mesh.** gamma = 2, left (rho, p, b_theta) = (1, 1, 1), right (0.125, 0.1, -1), normal b_z = 0.75 from psi1 = 0.75 r^2 / 2, at rest, t = 0.1 on a duct of length 1 and radius 1e6 m (the slab limit of the same mesh: hoop terms of order L / R = 1e-6), nr = 2. The compound wave has no closed form; the reference is the same step at nz = 3200 (a self-convergence reference, as the spike's). Pass: (i) L1 error of rho at nz = 200, 400, 800 falls with observed order at least 0.6 between each pair (discontinuous solution: first order at best); (ii) the plateau values of rho, u_z, p, b_theta at the stations z = 0.55 (between the contact and the right slow shock) and 0.30 (left of the compound wave, after the left fast rarefaction) at nz = 800 within 1% of the reference's at the same stations (relative to the reference value, or to 1 for b_theta and u_z when the reference is below 0.1 in magnitude); (iii) mass and energy balance errors at most 1e-12; (iv) HLL fallbacks reported.
- **C, div B at round-off over a long run with a moving field.** The induced field of a uniform b_z plus a field loop (psi1 bump) advected by uniform flow u_z through the duct mesh with a cosine wall (`Case::Nozzle` geometry, 80 x 12), 2,000 steps, ideal. The discrete divergence of a cell is the sum of its four CT face fluxes 2 pi (psi_b - psi_a). Pass: its largest magnitude over all cells and steps, divided by (largest |B| times the cell's total face area), at most 1e-13.
- **D, the Alfven wave.** Slab-limit duct (radius 1e6 m, nr = 2), uniform rho = 1, p = 1, guide field b_z = 1 (so v_A = 1), gamma 5/3, a Gaussian pulse b_theta = eps exp(-((z - 0.3) / 0.05)^2), u_theta = -b_theta / sqrt(rho), eps = 1e-3, run to t = 0.4 on length 1 at nz = 100, 200, 400. Exact: the pulse moves at +v_A unchanged. Pass: (i) the pulse's b_theta-weighted centroid speed within 0.5% of v_A at nz = 400; (ii) L1 error of b_theta against the shifted pulse falls with observed order at least 1.6 between 200 and 400 (second-order scheme; minmod clips the pulse's extremum, so not the full 2 is required); (iii) the same case with the guide field supplied as the applied field b0 instead of b1 matches the b1 run's b_theta to 1e-10 of eps (the split form's consistency).
- **E, budgets with the Lorentz force and Joule heating booked.** A resistive case with the applied linear vacuum field (B0 = 0.5 T, c chosen so B_z falls by half over the duct), a flowing gas (supersonic inflow state, outflow at the exit) through the cosine nozzle mesh 80 x 12, constant eta_m = 1 m^2/s, 500 steps. Pass: the mass, energy and axial momentum balance errors (in `Measurements`' definitions: change of the content less the integrated booked boundary rates and body force, over the content or the gross exchange) each at most 1e-12; the coil line (body axial force) is printed. 
- **F, a static applied field stays static.** Gas at rest at uniform p in the applied linear vacuum field (1 T) on the cosine nozzle mesh 80 x 12, conducting wall, closed ends taken as transmissive at rest, 1,000 steps. Pass: largest speed at most 1e-10 of the Alfven speed and the largest |b1| at most 1e-12 of |b0|'s largest.
- **G, resistive diffusion against the analytic solution.** A full cylinder (straight duct, R = 1, length 0.25, nz = 4) with a conducting wall, heavy gas at rest (rho = 1e4, p = 1), b_z = b J0(alpha r), alpha R the first zero of J1, b = 0.01, eta_m = 0.01, run one e-folding time 1 / (eta_m alpha^2). Exact: psi ~ exp(-eta_m alpha^2 t). Pass: (i) the decay rate's relative error at nr = 16, 32, 64 falls with observed order at least 1.8 and is below 1e-3 at 64; (ii) the energy balance error at most 1e-12; (iii) the Joule integral equals the magnetic energy lost within 1e-2 at nr = 64 (the diagnostic quadrature is second order, not exact).
- **S, Spitzer against the Formulary's hand values.** n_e = 1e20 m^-3, Z = 1: at T_e = 100 eV, eta = 1.287e-6 ohm m; at 1 eV, 7.09e-4 (derived by hand from the Formulary in September, docs/parked/MHD_SPIKE.md case 7). Pass: within 0.1%.

The nozzle-like driver (section 6) is not a check and has no bar.

## 6. The first nozzle-like case (a driver, not a claim)

A plasma expanding through a diverging applied field: hydrogen-like plasma (one species, gamma 5/3, a stated molar mass), a supersonic inflow at the throat of the cosine nozzle mesh, the applied field of a current loop from `core/coil` once it is on `main` (the linear vacuum field until then), conducting wall, constant eta_m (stated), run a short time. It prints the thrust ledger's lines (inlet momentum flux, wall axial force, the coil line, ambient, device thrust, exit-plane thrust), the budgets, div B, the coil driver's power line, and the shared ledger's table. No physics conclusion is drawn from it; detachment is an open question in the literature, and nothing here settles it. No magnetic-nozzle measurement is read or reported (blind protocol).

## 7. Results

(Entered below as checks run; the bars above do not move.)

29 November 2026, backhouse (WSL Ubuntu, gcc 13, Release, one thread, built on the RAM disk /dev/shm because the Linux disk was read-only), `crucible_mhd_tests <check>`. Every number measured unless labelled. Two builds: the first at 2853dcf's code (mu0 = 4 pi 1e-7) ran all checks at 22:25 to 22:28 CST; the second, on main with core/coil (mu0 taken from `field::kMu0`, CODATA 2018, a relative change of 5.5e-10), reran A0, A, F, S, C and E at 22:30 with the same verdicts. B, D and G were not rerun on the second build (backhouse was closed for a disk repair from 22:45).

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| A0 HLLD against hllc at zero field, worst component (first run) | 4.0 | 1e-12 | FAIL |
| A0 after the fix below | 1.6e-14 (2,744 of 10,000 pairs took the HLL fallback, as hllc takes HLLE) | 1e-12 | PASS |
| A Sod, MHD step against Flow after 200 steps, largest relative difference | 0 (1,600 of 1,600 conserved values bit for bit; t equal to the last digit) | 1e-12 | PASS, bit for bit |
| A step sizes | 0 | 1e-12 | PASS |
| B L1 rho order, 200 to 400 / 400 to 800 (L1 7.15e-3, 3.97e-3, 1.97e-3) | 0.85 / 1.01 | 0.6 | PASS |
| B plateau rho at z = 0.55, nz 800 against 3200 (ref 0.69244) | 3.2e-2 | 1e-2 | FAIL |
| B plateau u_z, p, b_theta at z = 0.55 | 1.5e-3, 8.2e-4, 3.7e-4 | 1e-2 | PASS |
| B plateau rho, u_z, p, b_theta at z = 0.30 | 4.6e-5, 8.3e-5, 9.3e-5, 5.6e-5 | 1e-2 | PASS |
| B mass, energy balance at nz 800 (at 3200: 1.0e-13, 1.5e-13) | 2.4e-14, 1.0e-14 | 1e-12 | PASS |
| B HLL fallbacks | 0 at every nz | reported | |
| C CT divergence, largest over 80 x 12 cells and 2,000 steps (first state 1.3e-17) | 2.3e-17 | 1e-13 | PASS |
| D centroid speed / v_A - 1 at nz 400 (centroid 0.300000 to 0.700005) | 1.3e-5 | 5e-3 | PASS |
| D L1 b_theta order, 200 to 400 (L1 2.02e-2, 6.78e-3, 2.35e-3 of eps at 100, 200, 400; 100 to 200 gives 1.57) | 1.53 | 1.6 | FAIL |
| D guide field as b0 against b1, largest b_theta difference / eps | 5.3e-15 | 1e-10 | PASS |
| E mass, energy, axial momentum balance (500 steps, coil field, resistive, supersonic inflow) | 7.7e-16, 4.4e-17, 7.8e-16 | 1e-12 | PASS |
| F static applied field: largest speed / v_A; largest b1 / b0 (1,000 steps, v_A 825 m/s, 1 T) | 3.5e-14; 2.8e-14 | 1e-10; 1e-12 | PASS |
| G decay-rate error order, 16 to 32 / 32 to 64 (errors -4.8e-3, -1.2e-3, -3.0e-4) | 2.00 / 2.00 | 1.8 | PASS |
| G decay-rate error at nr 64 | 3.0e-4 | 1e-3 | PASS |
| G energy balance, worst of three | 1.0e-15 | 1e-12 | PASS |
| G Joule integral / magnetic loss - 1 at nr 64 | 5.8e-4 | 1e-2 | PASS |
| S Spitzer at 100 eV and 1 eV against the hand values (code 1.28617e-6, 7.08836e-4 ohm m; lnLambda 12.4871, 6.8819) | 6.5e-4, 2.3e-4 | 1e-3 | PASS |

What the failures say:

- **A0's first FAIL was a defect, fixed.** The HLLD star states did not test the star total pressure; hllc falls back to HLLE when p* <= 0 (strong rarefactions), HLLD went on with a star state of negative pressure. The test (pts > 0, else HLL) was added; A0 then passes. The bar did not move.
- **B's rho at z = 0.55 lies at or next to the contact, within its smeared width (inferred, not yet shown: the diagnostic print of rho across 0.50 to 0.61 was added but not run before backhouse closed).** The description in section 5 of what lies at z = 0.55 ("between the contact and the right slow shock") was a guess written before any run; the reference's rho there is 0.692, the dense side's value, so the station is not right of the contact, and nz = 800 is 3.2% off. The bar stands and the check fails as registered. u_z, p and b_theta, which are continuous across the contact, pass at the same station by factors of 7 to 27. A plateau check needs its stations placed from the reference's wave positions (next item in section 8).
- **D's L1 order 1.53 is the shared limiter's (inferred).** The scheme is the gas step's minmod reconstruction; minmod flattens the pulse's peak, which lowers the L1 order of a smooth extremum below 2. The bar (1.6) was set allowing for that and the result is below it. The speed of the pulse, and the split form's agreement with the unsplit one (5e-15), are not affected. An extremum-preserving limiter would be a change to the shared rule, for both steps together.

Also found (measured, not a check): a first attempt at C with a stronger field loop (psi bump amplitude 2e-4 T m^2, about 2.7 T in the loop against p = 1e5 Pa) could not advance its first step after 14 halvings; at 2e-6 T m^2 (the run judged above; the amplitude was not part of the registration) it ran with no fallback. That is the low-beta positivity limit the spike found (no dual energy here), reached by a loop that is far from force-free, and is recorded as such, not diagnosed further tonight. In the run judged above the largest induced field grew from about 0.1 T (the uniform 0.05 T plus the loop, derived) to 0.163 T in 1.47 ms (measured); where and why was not looked at, so no reading of it is offered.

The nozzle-like driver (`tests/mhd_nozzle.cpp`, section 6, core/coil's loop field through `appliedField`) is written and was sent to backhouse for building at 22:30, but it was not run before backhouse closed: no output of it exists yet.

## 8. Next, in order

1. Run the driver (`crucible_mhd_nozzle 3000 60 12`) and record its lines; rerun B, D and G on the build with core/coil's mu0.
2. Hoist `Flow::axialSlopes` and `Flow::radialProfiles` into one free function over a column of values with declared even and odd extra fields, called by both steps (needs core/flow, another worker's tonight). Check A then compares two calls of one function.
3. Species: the gas step's upwind partial-density flux in the MHD step, so a plasma carries the same composition state as the gas.
4. The insulating wall (the spike's exterior vacuum solve), which with resistivity matched the conducting wall to 1 to 8%; the plasma-vacuum and open-boundary treatment (RESEARCH.md: expansion into vacuum is a model decision).
5. Dual energy with the synchronisation booked (the spike's case 6), for low beta.
6. The coil driver's power (dW/dt plus the coil field's share of the boundary Poynting flux) as the shared ledger's "field work" line; a cross-check of the coil line against `field::Field::axialForceOnRing` on the plasma's induced field at the coil.
7. B's plateau stations from the reference's wave positions, pre-registered again before rerunning.
8. Then `Flow` owning the field as an optional block of its state, so one step object serves both regimes.
9. The node EMF is the plain mean of the four adjacent face EMFs (as the spike's). Gardiner and Stone (JCP 205, 2005) showed that this average lacks the upwind dissipation the face fluxes carry and fails their field-loop advection test; their corner-integrated, upwinded EMF is the known remedy, on the same nodal layout. Check C measures only the divergence, which CT holds whatever the EMF, so a field-loop accuracy check belongs with that change.

## 9. B and D diagnosed by reading, and the amended checks B2 and D2

Written 29 November, about 22:35 CST, on the Mac while backhouse was closed, before the code for B2 and D2 exists and before either is run. B's and D's failures above stay on record as registered; B2 and D2 are new checks, not new bars for B and D.

**B: which bar, by how much, why (derived from the measured values, not from a new run).** Bar (ii), rho at z = 0.55: 3.2% against 1%. A contact moves with the flow, and u_z is continuous across it; the reference's u_z at z = 0.55 is 0.59891 (measured), so in the self-similar solution the contact sits near z_c = 0.5 + 0.1 x 0.599 = 0.560 (derived). The station is 0.0099 to its left: 7.9 cells at nz = 800 and 32 at 3200. A contact is a linearly degenerate wave: nothing steepens it, and the limited scheme's numerical diffusion widens it with every step (1,551 steps at nz = 800), so the coarse run's density is still in the contact's smeared tail 8 cells away, while u_z, p and b_theta, which do not jump at a contact, are within 0.15% there (measured). The scheme is behaving as a minmod MUSCL scheme does at a contact (inferred); the fault is the station, which was placed by a guess about the wave pattern.

**B2 (amended): plateaus found from the reference by a rule fixed now.** Same runs as B (nz = 200, 400, 800 and the 3200 reference, t = 0.1). In the reference, a cell is flat when each of rho, u_z, p, b_theta differs from both neighbours by at most 1e-3 of that variable's range over the domain. A plateau is a maximal run of flat cells at least 0.02 long (64 cells); the two runs that touch the ends (the initial states) are excluded. Pass: (i) at least two interior plateaus are found; (ii) on each, the mean of each variable over the cells of nz = 800 whose centres lie in the plateau's central half is within 1% of the reference's mean over the same interval (relative to the reference mean, or to 1 for u_z and b_theta when that mean is below 0.1 in magnitude). Each plateau's extent is reported.

**D: which bar, by how much, why (derived).** Bar (ii), L1 order of b_theta between 200 and 400: 1.53 against 1.6 (and 1.57 between 100 and 200, measured). At the pulse's peak the limiter sets the slope to zero, so the peak cell is advanced to first order: each step loses O(h^2) there (the curvature times h^2), and over the O(1/h) steps to t = 0.4 the peak's error grows to O(h). Numerical diffusion spreads that error over a width of order sqrt(h t), so its L1 contribution is O(h) x O(sqrt h) = O(h^1.5), which dominates the O(h^2) error of the smooth flanks (heuristic, inferred). The asymptotic L1 order of the limited scheme on this pulse is therefore 1.5, and the measured 1.57 and 1.53 approach it. The 1.6 bar was set above what this limiter gives at a smooth extremum; that is the registration's error, and D stays failed as registered. The limiter is the gas step's, shared by rule; changing it (for example to an extremum-preserving limiter) is a change to both steps together and is not made here.

**D2 (amended): the order with and without the limiter.** The D pulse, t = 0.4, slab-limit duct, nz = 100, 200, 400, 800.
- (a) Axial slopes unlimited (central differences (c_(i+1) - c_(i-1)) / 2 at interior columns; a test-only option, not a supported scheme): this measures the second-order accuracy of the MHD flux, CT, the sources and SSPRK2 apart from the limiter. Pass: L1 order of b_theta at least 1.9 between 200 and 400 and between 400 and 800, and the centroid speed within 0.5% of v_A at nz = 800.
- (b) The scheme as it is (minmod): a prediction from the diagnosis above, for the one pair not yet measured. Pass: L1 order between 400 and 800 at least 1.4 and at most 1.6 (predicted 1.45 to 1.55).

## 10. What core/mhd still needs from core/flow to become one engine

Every private piece of `Flow` the MHD step had to work around, what it did instead, and the change to core/flow that removes the workaround, in the order to do them. Each step keeps `Flow`'s own regression suite bit for bit (the zero-field cases unchanged, the milestone's condition) and turns check A into a comparison of two calls of the same code.

| # | Private in Flow | The MHD step's workaround | Integration step |
|---|---|---|---|
| 1 | `axialSlopes`, `radialProfiles` (reconstruction, and the pressure measure's integral `pressureSource_`) | the same rule written again in `Mhd::reconstruct` for eight variables | one free function, for example `reconstructColumn(const Mesh&, int i, values, parity, positive, Faces& out, double* pressureSource)`, over a column of cell values with each variable declared even or odd and whether its face value is kept within the cell's (rho, p); Flow calls it for (rho, u_z, u_r, p) and its mass fractions, Mhd for its eight |
| 2 | `refresh` (primitive recovery, the temperature guesses), `faceThermal`, `admissible` and the anonymous `admissibleBulk` | rewritten in `Mhd::refresh`, `Mhd::admissible` and the face lambda, with the extra energies (rho u_theta^2 / 2, b1^2 / 2) subtracted | `refresh` and `admissible` take a per-cell "other energy" density to subtract before the inversion (zero for gas, identical arithmetic); `faceThermal` public or free |
| 3 | `axialFace`, `radialFace`, `gather` (the face flux and its sum) | its own face loops; `hllc` called where the field is zero | a face-flux policy chosen at construction: `hllc` (or `hllcLm`) for gas, HLLD with the split field for a magnetized medium, with the extra conserved fields' fluxes and the EMF returned beside the gas flux; `gather` sums the extra fields in the same order |
| 4 | the species state (`species_`, the upwind face fractions and their reconstruction) | one fixed composition | follows from 1 and 3: the plasma carries partial densities exactly as the gas does |
| 5 | `inlet`, `outlet` (reservoir inlet, characteristic and non-reflecting outlet, backflow), `supplyFace` (chamber supplies) | transmissive ends and a fixed supersonic inflow | the boundary models take the extra fields: a supply's or the reservoir's magnetization (b1 = 0 for an unmagnetized source), the outlet's treatment of the field (zero gradient), so a plasma can be fed through the same supply faces as a propellant |
| 6 | `firstStage`, `secondStage`, `accept`, `BoundaryRates` (SSPRK2, the RK-weighted rates, the compensated sums) | the same arithmetic written again in `Mhd::step`; a `Rates` struct mirroring `BoundaryRates`; no compensation | the stages carry the nodal flux function psi1 as one more stage array (u1 = u + dt R, (u + u1 + dt R1) / 2, the same weights), and `BoundaryRates` gains the Joule diagnostic; the coil's force is already its `bodyAxial` |
| 7 | `stableDt` | copied with the fast speed and the resistive bound | the signal speed and an extra explicit bound as hooks of the medium's model |
| 8 | the pool (`eachCell`), transport, SST, wall functions, AMR regions, checkpoint, the implicit step | none of these in the MHD step (serial, inviscid, one level) | all follow once the MHD step is a configuration of `Flow` (steps 1 to 7): the field is an optional block of `Flow`'s state, and `Mhd` becomes the field's model (its face policy, its nodal update, its resistive operator, its measurements) |

What stays the MHD model's own after integration, because the physics differs: the HLLD flux and its split-field corrections, the CT update of psi1 at the nodes and its EMF averaging, the nodal resistive operator, the field's boundary conditions (conducting; later insulating, with the exterior vacuum solve), and the field diagnostics.

## 11. The exit station's efflux elements in the shared ledger

`Mhd::ledgerInputs` builds LEDGER.md's elements from the exit column, as `ledger::ofChamber` does for gas: per ring, the mass flow rho u_z A, the axial velocity u_z, the transverse speed sqrt(u_r^2 + u_theta^2) (swirl is transverse motion, LEDGER.md section 3), the pressure force p A, and the thermal enthalpy h(T) - h(0) from `Medium`. Unmixed is zero (one working gas).

**The bound line (ionization).** The working medium is the fully ionized plasma that Spitzer's resistivity assumes; its composition is frozen (the step has no recombination model), and its dead state is the neutral ground-state gas (LEDGER.md: for hydrogen, H2 at 0 K). The medium's own enthalpy, a constant-cp gas of ion-electron pairs, carries no ionization energy, so the difference is declared: `MhdDefinition::boundEnthalpy` [J/kg], the working medium's enthalpy at 0 K above its dead state. For hydrogen: the ionization energy 13.598 eV plus half the H2 dissociation energy, 4.478 / 2 eV, per atom of 1.6735e-27 kg: 15.837 eV per atom, 1.516e9 J/kg (derived from standard constants). It enters both sides: each element's bound enthalpy, and the available power, whose supplied enthalpy is the inflow's h + u^2 / 2 plus boundEnthalpy above the dead state. With a frozen composition the bound line is then exactly mdot boundEnthalpy, the frozen-flow loss. An ionization and recombination model, when added, replaces the declared constant with the composition's own h(0, Y) - h(0, Y_dead).

**The coil's reaction.** The thrust ledger's body line (`Measurements::bodyAxialForce`) is the discrete integral of (J1 x b0)_z, and device thrust = inlet + wall + body - ambient as for gas (LEDGER.md section 4: "reaction on the coil"). The shared ledger's thrust F = M + A_p is the exit plane's; the two agree when the run is settled (dP_z/dt = 0), which the driver's start-up transient is not.

**The coil's line and the conducting wall (derived, 29 November about 22:43 CST).** The body line is the coil field's force on the plasma's currents: by the discrete identity of the split form, the sum over cells of the face cross stresses is the cross stress C = b0 b1 + b1 b0 - (b0 . b1) I through the domain's boundary, the two open ends and the side wall (interior faces cancel). A perfectly conducting wall carries induced surface currents of its own, K = n x (b1 outside - b1 inside); with the exterior induced field taken as zero (a closed perfectly conducting shell; the open ends make this an approximation), the coil field's force on that sheet is minus the wall faces' share of the boundary integral. So:
- the force on the coil from all the induced currents (plasma and wall) is minus the cross stress through the open ends alone, `Field::coilForce` = -(bodyAxial - the wall faces' share);
- the force between the coil and the wall's sheet is internal to the device (coil and wall are both structure), so device thrust = inlet + wall + body - ambient is unchanged by it; what it changes is how the reaction divides between the coil's mount and the wall's;
- the shared ledger's body line stays the coil's force on the medium, as LEDGER.md section 4 defines it; `coilForce` is reported beside it for the structure.
A cross-check for later (not registered yet): the same force from `field::Field::axialForceOnRing` on the coil, with the induced field at the coil computed by Biot-Savart from the plasma's nodal J_theta rings and the wall's sheet currents.

Still open (section 8, item 6): the coil driver's power (dW/dt of the interaction energy W, which the step reports, plus the coil field's share of the boundary Poynting flux) as the ledger's "field work" power in.

## 12. Checks H and I: the hoop terms (registered before their code, 29 November about 22:40 CST)

Checks A to G never exercise the axisymmetric hoop sources of the swirl and the toroidal field: every case so far has u_theta b_r = 0 and b_theta^2 / r negligible (B and D are in the slab limit). Section 1 records that the spike's split mode had the wrong b_r in two of them. These two checks test them on the full cylinder, with the axis. Both run on `Case::UniformDuct` (radius 1, ends transmissive, the state uniform in z), gamma 5/3, gas constant 1, at nr = 16, 32, 64. All initial values are exact cell averages (the centroid radius `Cell::r` and `Cell::radialSecondMoment`), so the discrete error is the scheme's.

- **H, the z-pinch equilibrium (the b_theta hoop term).** Length 0.5, nz = 4, rho = 1, uniform axial current: b_theta = c r with c = 1 (b units), p = p0 - c^2 r^2 with p0 = 2 (so p = 1 at the wall), at rest, no applied field, ideal; run to t = 1 (about one fast crossing of the radius). Exact: nothing moves. Prediction (derived, section 3): the radial momentum's magnetic hoop term uses cell values, not the reconstructed profile's integral that the pressure term uses; in the axis row (b_theta ~ r) that term is off by an O(1) fraction, a local force error of O(h), so the largest speed should converge at first order and the volume-weighted RMS speed faster. Pass: (i) the largest speed over c_f = sqrt(gamma p0 / rho + c^2) falls with observed order at least 0.9 between 32 and 64 and is below 1e-2 at 64; (ii) the volume-weighted RMS speed's order between 32 and 64 is at least 1.4; (iii) mass and energy balance errors at most 1e-12.
- **I, Ferraro's isorotation (the b_theta induction with the total b_r).** Length 1, nz = nr = 16, 32, 64, rho = 1, rigid rotation u_theta = Omega r with Omega = 0.1, p = p0 + rho Omega^2 r^2 / 2 with p0 = 1, in the applied linear vacuum field with B0 = 1 and c = 0.25 (b units: b_z from 1 at z = 0 to 0.5 at z = 1, b_r = c r), ideal, run to t = 1. Exact: a rigid rotation along any poloidal field induces no b_theta (Ferraro 1937). The spike's split-mode term with b1_r alone would have made b_theta grow at the rate Omega c r, so the scale is S = Omega c R t = 0.025. Pass: the largest |b_theta| over S is below 1e-2 at 64 and falls with observed order at least 1.8 between 32 and 64.

## 13. Species in the MHD step, and check A2 (registered before the code, 29 November about 22:46 CST)

Integration step 4 of section 10, inside core/mhd alone: the MHD step carries partial densities rho Y_k per cell exactly as `Flow` does, by the gas step's rules (copied, as the bulk reconstruction is, until both are hoisted): mass fractions from the clipped and normalised partial densities; their axial slopes minmod inside and one-sided at the end columns, kept within [-Y, Y]; their radial profile with the axis row's r^2 curvature and the wall row's one-sided slope, each bounded so the face value stays within half the cell's; the face composition normalised; each species' face flux the mass flux times the upwind face composition (Larrouturou), so the species fluxes sum to the mass flux; the inflow's composition at the z = 0 face (as `Flow` takes its inlet composition there); `Medium`'s properties at the cell's or the face's own composition; the stage test on the clipped partial densities (`Medium::energyFloorOfClipped`). A single-species medium follows the same arithmetic as before, so checks A to I are unchanged by construction.

- **A2, two species against Flow.** `Case::ShockTube` (100 x 4, CFL 0.4), a medium of two constant-cp species (gamma 1.4; molar masses 28 and 4 kg/kmol), Sod's pressures and densities with the left half pure species 1 and the right half pure species 2, set through `Flow::setInitialState(cells, massFractions)` and the MHD step's equivalent, no field, 200 steps. Pass: every conserved bulk value and every partial density of every cell within 1e-12 relative of `Flow`'s (scale: each component's largest magnitude), the step sizes within 1e-12; whether it is bit for bit is reported (expected bit for bit).

## 14. The vacuum region (registered before its code, 29 November about 22:53 CST)

TECHNICAL_PLAN row M asks for "a declared vacuum-region treatment", and section 5 of the plan: "Empty regions do not become conducting fluid through an unreported density floor." A magnetic nozzle's plume expands into near vacuum, where a collisional fluid stops describing the matter while the field still exists. The treatment below keeps one conservative state everywhere, so nothing is clipped or floored, and makes every place where the model is stretched visible in the numbers it affects.

**What is evolved.** The same MHD state in every cell, including the region outside the plume. That region holds a declared background: a density rho_bg and pressure p_bg given as inputs, printed with every result, of the same working gas carried as a second, passive species ("background"; section 13's partial densities), so the plume's own matter and the background's are told apart exactly. Nothing is added or removed to keep a cell admissible: a cell that cannot be advanced fails the step by name (as now), it is not repaired.

**What is held.** The field in the tenuous region is meant to be the vacuum field (no current). It is approached by a declared vacuum resistivity: in a cell whose plume fraction (the plume species' mass fraction) is below Y_v (default 0.01), the resistivity is eta_v, chosen so the cell magnetic Reynolds number u h / eta_v is at most 0.1; currents there then decay within a fraction of a crossing time and b1 relaxes toward curl-free. The spike ran this form (`rhoPlume`, `etaCap`). Its cost is the explicit resistive bound, dt <= 0.25 h^2 / eta_v, 16 to 32 times below the CFL step at that Reynolds number (derived: 0.025 h / u in one direction, 0.0125 h / u in two, against about 0.4 h / u); an implicit or super-time-stepped resistive operator is the remedy if it binds. The exact alternative, solving div((1/r) grad psi1) = 0 in the vacuum cells each step with the plume's boundary values, is the second candidate; check V1 compares the two.

**Budgets across the edge.** Exact by construction: the background is evolved by the same conservative update, so the mass, momentum and energy budgets close to round-off as in checks E and G, and the plume and background tracer masses each close separately. What the treatment adds is booked by name, never hidden in the residual:
- the vacuum Joule heat, the integral of eta_v J^2 dV over cells below Y_v (energy the declared vacuum resistivity turns into background heat): a numerical-model line, reported as a fraction of the jet power;
- the background's share of every efflux and thrust line, from the tracer: the shared ledger's elements carry the plume fraction, and the background's mass flow, momentum flow and energy flow through the exit station are printed beside the plume's, so thrust is never credited with background that the device did not expel;
- the coil's line is unchanged (the force of b0 on all induced currents in the domain, plume or background).

**Where the fluid closure stops applying (reported, not hidden).** The validity monitor of docs/parked/VALIDITY_MONITOR.md, its rows computed per cell from the state with the NRL Plasma Formulary (2019) formulas and the Coulomb logarithm the Spitzer resistivity uses: electron collisionality Kn_e = lambda_e / L (lambda_e = v_te tau_e); magnetization omega_ce tau_e (reported; anisotropic transport needed above 1); the Hall scale d_i / L; the ion gyroradius rho_i / L; the omitted Ohm's-law terms; resolution L / h; and "at the background" (plume fraction below Y_v). Thresholds are the monitor's (marginal, outside). For each reported integral (device thrust, the coil line, the exit's energy flow) the share of its |contributions| from cells outside the model is accumulated over the run and printed with the number; above 10% the number is not reported as a prediction (the monitor's report rule). The monitor reads the state and never changes it.

Two inputs of the driver (section 6), derived by hand from the Formulary for its inflow (n_e = 1e20 m^-3, T_e = 2 eV, 0.03 T at the coil, throat radius 0.02 m as L): lnLambda = 7.92, tau_e = 1.23e-9 s, lambda_e = 7.3e-4 m so Kn_e = 0.036 (marginal), omega_ce tau_e = 6.5 (magnetized electrons: anisotropic heat flux missing), d_i = 0.0228 m so d_i / L = 1.1 (outside: the Hall term is not negligible there). The driver's conditions are therefore outside resistive MHD's applicability by the Hall criterion already at the inflow, which is one more reason it is a driver and not a result.

**Checks (registered now; the code is not written).**
- **V1, the vacuum field.** A current-carrying b1 (the Bessel mode of check G) in a cylinder whose cells are all below Y_v, eta_v set for u h / eta_v = 0.1 at a declared u: after five e-folding times the largest |J| is below 1e-3 of its initial value, and the field matches the elliptic vacuum solve's (zero, inside a conducting wall) to 1e-3 of the initial field. Then a plume-shaped case: the resistive-vacuum field and the elliptic-vacuum field in the background cells agree within 5% (guessed bar) at nz = 80, and the difference falls with refinement.
- **V2, budgets and tracers across the edge.** A synthetic hot plume (the pulse of PULSE.md's U5, through section 15's interface) expanding into rho_bg = 1e-6 kg/m^3, p_bg = 1 Pa in the linear vacuum field, 1,000 steps: mass, energy and axial momentum budgets at most 1e-12; the plume and background tracer masses each conserved to 1e-12 against their booked fluxes; the vacuum Joule heat printed.
- **V3, the monitor's numbers.** For the state above (n_e = 1e20 m^-3, T_e = 2 eV, B = 0.03 T, Z = 1, protons): lnLambda 7.92, tau_e 1.23e-9 s, lambda_e 7.28e-4 m, omega_ce tau_e 6.49, d_i 0.0228 m, each within 0.5% of the hand values (the Formulary's three-digit constants).
- **V4, the background's influence (reported, not judged).** Device thrust and the coil line at rho_bg and rho_bg / 4, both printed; the difference enters the band as the "vacuum treatment" model contribution (LEDGER.md section 5).

## 15. The interface with the pulsed regime (PULSE.md, worker "antimatter")

Read from PULSE.md on the antimatter worker's branch (3093e5d, 22:50 CST); this is the MHD side of it.

1. **Initial state.** `ledger::Pulse` produces per-cell primitives (rho, u_z, u_r, p) on the MHD step's mesh (built from the same `Definition`), swirl 0, b_theta 0, no induced flux. That is `Mhd::setInitialState(cells, zeros, zeros, {})`, already in the step. With the tracer: `Mhd::setInitialState(cells, zeros, zeros, {}, massFractions)` with two species of the same constant-cp gas, "pulse" and "background" (section 13's overload, not built), so the expelled pulse mass, and with it the frozen ionization line, is exact (PULSE.md section 5, item 4).
2. **Elements per step.** `Mhd::ledgerInputs` every step, with the step's dt, as PULSE.md proposes. The ionization: `MhdDefinition::boundEnthalpy` (section 11) is per mass of the whole medium; for a pulse with a background it must become per species (a vector over the medium's species, so the pulse species carries E_ion / M and the background its own or zero). That is the one change this side needs, and it replaces PULSE.md's proportional booking E_ion min(1, m / M) by the exact one.
3. **Storage.** The energy inside is `Measurements::energy`, which already includes the induced field's energy b1^2 / 2 (section 2: E holds it). Adding `Field::magneticEnergy` to it, as PULSE.md section 5 item 3 lists, would count that energy twice. Storage is E plus the bound part (boundEnthalpy times the mass inside) plus the interaction energy W (item 4).
4. **The coil's power.** In the split form the medium's E has no volume source from the coil: the Lorentz work u . (J1 x b0) and the Joule heat are exchanges inside E (section 2). The coil's driver exchanges energy with the interaction energy W = integral of b0 . b1 dV, which the step reports (`Field::interactionEnergy`). Inside the domain W changes only by the flux of e x b0 through the open ends (derived: d W / dt = - the boundary integral of (e x b0) . n, zero through a perfectly conducting wall), so the coil's power is d W_all / dt, with W_all including the interaction energy beyond the open ends, which the step does not hold. Tonight's line: P_coil = d W / dt from the step's W between steps (exact for the domain; it misses the exterior's share, exact when b1 vanishes outside the domain). With a fixed coil current and a pulse that leaves completely, b1 returns to zero and the net coil energy over the window is zero; the two gross lines (in and out) are what the pulse ledger shows. Consistently, storage includes W (item 3), so the pulse ledger's residual closes.
5. **A near-vacuum background.** Section 14's treatment: declared rho_bg and p_bg, the background as its own species, the vacuum resistivity, fallbacks and rejected steps counted (`Field::fallbacks`, `Measurements::rejectedSteps`), and the monitor's outside share with every integral. PULSE.md's U5 background (1e-6 kg/m^3 at 1 Pa) would, in a 1 T coil field, have an Alfven speed of about 8.9e5 m/s, so the step's CFL limit on the default 160 x 24 mesh would be about 1.5e-10 s at the throat rings (both derived): workable for a short window, and the first thing to measure.

## 16. Results after the all-clear, and check I2 (29 November, 22:58 to 23:05 CST)

The branch tip (core/mhd with species, coilForce, boundEnthalpy, the test-only unlimited slopes; tests b2, d2, h, i, a2; the driver's storage) was built on backhouse at 22:58 on the RAM disk (gcc 13, Release, no warnings in core/mhd.* or the tests), and every check run one at a time on one thread, 22:58:25 to 22:59:29. All values measured. The earlier checks give the same numbers as at 22:30 to the printed digits (A0 1.6e-14, A bit for bit, F 3.5e-14 and 2.8e-14, S, C 2.3e-17, E 7.7e-16, 4.4e-17, 7.8e-16), and B, D and G on core/coil's mu0 give the 22:25 to 22:28 values (B's rho at z 0.55 still FAILS at 3.2e-2; D's order still FAILS at 1.53; G PASSES with 2.00, 2.00, 3.0e-4, 9.0e-16, 5.8e-4).

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| A2 two species against Flow, largest relative difference after 200 steps | 0 (2,400 of 2,400 bulk and partial-density values bit for bit) | 1e-12 | PASS, bit for bit |
| A2 step sizes | 0 | 1e-12 | PASS |
| B2 interior plateaus found | 4 (z 0.4175 to 0.4684, 0.4869 to 0.5541, 0.5644 to 0.6419, 0.6450 to 0.8306) | at least 2 | PASS |
| B2 means on the plateaus' central halves, nz 800 against 3200 (16 values) | largest 8.8e-3 (u_z on the fourth, ref -0.239); rho 6.0e-4, 5.6e-3, 1.0e-6, 5.9e-4 | 1e-2 | PASS |
| D2(a) unlimited, L1 order 200 to 400 / 400 to 800 (L1 9.88e-3, 2.61e-3, 6.52e-4, 1.62e-4 of eps) | 2.001 / 2.005 | 1.9 | PASS |
| D2(a) unlimited centroid speed / v_A - 1 at nz 800 | 2.6e-9 | 5e-3 | PASS |
| D2(b) minmod L1 order 400 to 800 (L1 2.35e-3, 7.19e-4) | 1.71 | in [1.4, 1.6] | FAIL |
| H largest speed / c_f at nr 64 (1.25e-3, 3.30e-4, 8.45e-5 at 16, 32, 64) | 8.5e-5 | 1e-2 | PASS |
| H largest speed order 32 to 64 | 1.97 | 0.9 | PASS |
| H RMS speed order 32 to 64 | 2.19 | 1.4 | PASS |
| H mass and energy balance, worst | 8.5e-16 | 1e-12 | PASS |
| I largest b_theta / (Omega c R t) at 64 (3.78, 3.68, 3.67 at 16, 32, 64) | 3.67 | 1e-2 | FAIL |
| I order 32 to 64 | 0.003 | 1.8 | FAIL |

What these say:

- **B's diagnosis is confirmed by the diagnostic print** (measured): the reference's rho is 0.692 at z 0.55, 0.418 at 0.56 and 0.235 at 0.57, so the contact lies between 0.55 and 0.57, at the 0.560 derived in section 9; nz 800 reads 0.670 at 0.55. On plateaus found by the rule (B2) every value passes.
- **D: the limiter, not the scheme.** With the limiter off (D2(a)) the MHD step is second order on the Alfven pulse to three digits, and the pulse moves at v_A to 3e-9. With minmod the order is 1.57, 1.53, 1.71 over the three pairs: section 9's h^1.5 heuristic predicted the last pair at 1.45 to 1.55 and was wrong (D2(b) FAILS). The minmod scheme's L1 order on this pulse is between 1.5 and 1.7 over these meshes and not yet asymptotic; no further claim is made about it.
- **H: the hoop term of b_theta is second order**, better than section 12's prediction (first order in the largest speed, from the axis row's cell-value hoop term): the axis row's error did not dominate. The prediction was wrong in the favourable direction; the bars hold.
- **I fails because the check was mis-designed (inferred).** The applied linear field has b_r = c r, which is c R at the wall: its field lines cross the side wall, and the side wall is a stationary perfect conductor, which line-ties them (the step sets E_t = 0 there). A rigid rotation then twists every field line between the rotating plasma and its non-rotating footpoint, which is physical b_theta generation, not a defect; Ferraro's theorem holds only for field lines that do not end on a non-rotating conductor. The evidence (measured): the largest b_theta is 3.7 S at every resolution, a resolved response rather than a discretization error. I stays failed as registered.
- **I2 (amended, registered here before its code and run).** The same rigid rotation, cylinder and resolutions, in an applied vacuum field whose field lines do not reach the side wall: psi0 = B0 r^2 / 2 + eps r J1(k r) cosh(k (z - 1/2)), with k R = 3.8317 (the first zero of J1, so the wall r = R is itself a field line: b0_r(R) = 0 and psi0(R) is constant along it), B0 = 1, eps = 0.05 (b units; B_z between about 0.73 and 1.67, derived). Its field: b0_z = B0 + eps k J0(k r) cosh(k (z - 1/2)), b0_r = -eps k J1(k r) sinh(k (z - 1/2)); curl-free and divergence-free (derived: r J1(k r) e^(k z) solves the vacuum flux equation). Scale S = Omega max|b0_r| R t = 0.1 x 0.370 = 0.0370 (derived: J1's largest value 0.5819, sinh(1.916) = 3.32). Pass: the largest |b_theta| / S at 64 below 1e-2 and its order between 32 and 64 at least 0.9; the volume-weighted RMS order at least 1.4.
- **The driver ran** (`crucible_mhd_nozzle 3000 60 12`, 22:59:28, a few seconds; measured): 3,000 steps to t = 6.1e-6 s, 0 rejected, 2 HLL fallbacks, budgets at most 9.5e-16 (mass, energy, momentum) at every sample, div B at most 3.5e-18. At the end: inlet momentum flux 0.424 N, wall 0.064 N, coil (body) -0.111 N, ambient 7.9e-6 N, device thrust 0.377 N, exit plane 0.582 N; the coil's own force from plasma and wall currents -2.2e-3 N; the interaction energy W -1.1e-7 J and its rate 4e-4 W over the last interval; Joule 1.2e-2 J; the shared ledger's table with storage -1.9e4 W (the initial fill still draining: exit mass flow 1.28e-5 kg/s against 6.6e-6 in) and a residual of 21% of the available power. It is a start-up transient of a case outside resistive MHD's applicability (section 14: d_i / L = 1.1 at the inflow), so none of these numbers is a result about magnetic nozzles; they show that the lines are produced, booked and closed.

**I2's result** (backhouse, 23:01:42 CST, one thread; measured). Largest |b_theta| / S: 6.41e-2, 3.34e-2, 1.73e-2 at 16, 32, 64; volume-weighted RMS / S: 1.12e-2, 3.81e-3, 1.21e-3; budgets at most 4.9e-15.

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| I2 largest b_theta / S at 64 | 1.73e-2 | 1e-2 | FAIL |
| I2 largest order 32 to 64 | 0.95 | 0.9 | PASS |
| I2 RMS order 32 to 64 | 1.66 | 1.4 | PASS |

The induced b_theta falls toward zero with refinement, first order in its largest value and 1.66 in RMS, so the b_theta induction with the total b_r is consistent with Ferraro's theorem in the limit; the spike's omitted b0_r term would have left an O(1) b_theta at the scale S. The largest value is still 1.7% of S at 64 cells, above the registered 1%, and converges at first order only; where it sits (the axis row, the transmissive ends, or the wall row) was not looked at tonight, so no cause is offered.

## 17. The upwinded corner EMF, and check K (registered before the code, 29 November about 23:06 CST)

**What it can and cannot change (derived by reading).** The node EMF only moves the poloidal field psi1. In B (Brio-Wu) and D, D2 (the Alfven pulse) the poloidal field is the uniform guide field b_z, whose EMF is zero at every node for the whole run (u_r = 0, b_r = 0 there), and the failing quantities are cell-centred (rho at a contact, b_theta's order under minmod). So the EMF change cannot move B, D or D2(b); they are the limiter's and the contact's, and stay as recorded. What the plain mean of four face EMFs does lack is the upwind dissipation for the transport of a two-dimensional poloidal field: Gardiner and Stone (JCP 205, 509, 2005) show that it does not reduce to the one-dimensional solver for grid-aligned flow and fails their field-loop advection. The change and its judgement are therefore a field-loop test of psi1 itself (K), plus the existing checks as a regression.

**The change.** At each interior node (both indices away from the axis, the wall and the ends) the EMF becomes Gardiner and Stone's E^contact: the mean of the four adjacent face EMFs plus, along each of the four faces, a quarter of the difference between the face EMF of the crossing face and the upwind cell's centred EMF (u x b)_theta = u_z b_r - u_r b_z (total field), upwind by the sign of that face's mass flux (the mean of the two cells' terms where the mass flux is zero). The axis (psi = 0), the conducting wall (frozen), and the end nodes keep their present treatment. It is an option, `MhdDefinition::emf` = Mean (the present scheme, default until K is judged) or Upwind.

- **K, field-loop advection.** Cylinder R = 1, length 2, nz = 2 nr (cells about square), nr = 16, 32, 64; uniform gas rho = 1, p = 1, u_z = 1, gamma 5/3, ideal, no applied field; an induced flux ring psi1 = eps r^2 exp(-((z - 0.5)^2 + (r - 0.5)^2) / 0.1^2) with eps = 1e-3 (b units; beta about 1e6, so the field is passive to 1e-6, derived); t = 1. Exact: psi1(z, r, t) = psi1(z - t, r, 0) (dpsi/dt = r u_z b_r = -u_z dpsi/dz). Measured: the node-weighted L1 error of psi1 against the shifted ring, over the ring's L1 norm, and the induced magnetic energy at t over its initial value. Pass, with `emf` = Upwind: (i) the L1 error order between 32 and 64 at least 1.4 (a limited second-order scheme on a smooth profile, as D's 1.5 to 1.7); (ii) the magnetic energy kept to within 5% at nr = 64 (guessed bar); (iii) div B at round-off throughout (as C, 1e-13). With `emf` = Mean the same numbers are reported beside them, not judged.
- **K-regression.** With `emf` = Upwind: A and A2 bit for bit (no field at all: every EMF is zero either way), F and G unchanged to their bars (u = 0: every EMF zero), C's divergence at most 1e-13, E's budgets at most 1e-12, I2's numbers reported. The default switches to Upwind only if K passes and the regression holds.

Check I's redesign (the lead's item 2) is already I2 (section 16): registered and run at 23:01, the old I kept on record as mis-designed.

**K's result** (backhouse, 23:06 CST, one thread; measured). L1 error of psi1 over its norm, and the induced magnetic energy at t = 1 over its initial value:

| nr | Mean: L1, energy | Upwind: L1, energy |
|---|---|---|
| 16 | 1.11, 0.396 | 0.805, 0.259 |
| 32 | 0.427, 0.557 | 0.481, 0.398 |
| 64 | 0.148, 0.781 | 0.225, 0.638 |

| Check (Upwind) | Measured | Bar | Verdict |
|---|---|---|---|
| K L1 order 32 to 64 | 1.09 (Mean: 1.53, reported) | 1.4 | FAIL |
| K energy kept at nr 64, abs(ratio - 1) | 0.36 (Mean: 0.22, reported) | 0.05 | FAIL |
| K largest divergence | 4.8e-17 | 1e-13 | PASS |

What it says: on this ring, carried along the axis, the upwinded EMF is more dissipative than the plain mean and less accurate (its L1 error is larger at 32 and 64 and falls at order 1.09 against the mean's 1.53). Both lose much of the ring's magnetic energy (the ring's 1/e radius 0.1 spans 6.4 cells at nr = 64, and its field, the derivative of the Gaussian, is narrower), so the 5% bar was optimistic for either; the mean's loss is the minmod reconstruction's at this resolution (inferred, not separated). The implementation was checked by hand to reduce to the one-dimensional face EMF for grid-aligned flow in each direction (derived), but it was not checked against Gardiner and Stone's own field-loop numbers, which use oblique advection on a Cartesian grid. As registered, the default stays the plain mean, and the upwinded EMF stays an option that did not earn adoption. The order and smoothness failures of B, D and D2(b) are not the EMF's (section 17, first paragraph) and are unchanged.

## 18. The first pulsed case (a driver; written before it is built or run, 29 November about 23:10 CST)

`tests/mhd_pulse.cpp` (`crucible_mhd_pulse [steps] [nz] [nr]`): PULSE.md's declared synthetic pulse through section 15's interface. A uniform sphere (`ledger::Pulse`: 1e-6 kg, radius 0.02 m at z = 0.1 m; thermal 10 J, directed 30 J, ionization 5 J, as PULSE.md's U5) in a declared background (1e-6 kg/m^3 at 1 Pa) of one gas of hydrogen ion-electron pairs (gamma 5/3, R = R_u / 0.504), carried as two species "pulse" and "background" (the tracer), in a straight duct of radius 0.1 m and length 0.4 m (80 x 20 by default), with one current loop from core/coil (radius 0.15 m at z = 0.05 m, outside the wall and behind the pulse, 0.1 T at its centre), a conducting wall, transmissive ends and a constant magnetic diffusivity of 10 m^2/s (a stated scan parameter, not a property of this gas). Per step: the exit column's elements (`Mhd::ledgerInputs`) and the coil's power dW/dt go to `ledger::PulseAccumulator`; the tracer's efflux gives the expelled pulse mass for the frozen ionization line. At the end: the pulse ledger with storage = (E + W) at the end less at the start. It prints the budgets, div B, the coil's lines and the tracer's efflux at four times.

What it is not: a pulsed magnetic nozzle (the geometry is a duct, the loop is arbitrary, the short window ends with most of the pulse still inside), a prediction (the closure and the background are declared, the conductivity assumed), or a comparison with any experiment (none is read). No bar is set; it shows that the pieces meet and the ledgers close.

**The pulsed driver's runs** (backhouse, 23:09 to 23:11 CST, one thread; measured; 80 x 20, up to 4,000 steps):

| Background (kg/m^3, Pa) | Coil centre field | Outcome |
|---|---|---|
| 1e-6, 1 | 0.1 T | stopped at step 188, t = 6.7e-7 s: a stage not admissible after 14 halvings |
| 1e-4, 100 | 0.1 T | stopped at step 218, t = 6.8e-6 s, the same way |
| 1e-6, 1 | 0 | 4,000 steps; pulse ledger formed (its residual 139% of the available energy) |
| 1e-4, 100 | 0 | 4,000 steps to t = 3.1e-4 s; budgets at most 3.7e-15; expelled pulse 2.6e-7 kg, background 8.1e-7 kg; coupling I^2 / (2 m E_pulse) 0.44; residual 134% |
| 1e-2, 1e4 | 0.1 T | 4,000 steps to 4.2e-4 s; budgets at most 7.2e-15, div B 8e-19, min beta 1.07; the pulse has not reached the exit (expelled pulse 2e-24 kg), all the efflux is background; coil in 0.423 J, out 0.415 J |

What they say (inferred unless marked): the pieces meet (Pulse's state into the MHD step with its tracer, the step's elements and dW/dt into the pulse ledger) and the conservation budgets close to round-off in every run. Two things are not yet right, and both were foreseen: (1) with a coil field and a tenuous background (beta about 1e-3 to 1e-4 there, derived) the step cannot keep the pulse's front admissible: the spike's low-beta positivity limit, which needs the dual energy (section 8, item 5); without the field the same pulse runs. (2) The pulse ledger takes every element's mass, background included, while its available energy is the pulse's alone, so its residual is of the order of the background's energy and the run with a dense background is meaningless as a pulse ledger. The elements must carry the plume fraction (section 14) and the pulse ledger take the pulse's share; that is the next change on this side. None of these numbers is a result.

## 19. The core/flow integration, steps 1, 2, 5 and 6 (registered before the build, 29 November about 23:16 CST)

docs/evidence/mhd_integration/flow_expose.patch applied to main at 4808504 (runfail's branch landed; it applied cleanly): core/reconstruction.hpp holds the gas step's reconstruction once; Flow::axialSlopes and Flow::radialProfiles call it for the bulk and the fractions; admissibleBulk and normaliseFractions are public free functions; faceThermal, inlet, outlet and BoundaryRates are public. core/mhd now calls the same reconstruction and the same normaliseFractions, so its copy of the rule is gone.

- **FD, the explicit gas path is unchanged.** The digests of check fd (five Flow cases: Sod 100 x 4; the nozzle 80 x 12 second order, with temperature reconstruction, and first order; two-species Sod; 200 to 300 steps each) from a build of main plus this branch without the patch, against the same with the patch. Pass: all five digests and times identical (bit for bit).
- **The suites.** `crucible_tests` (the core suite, ctest `core_verification`) on the patched build: 0 failed, as before. The MHD checks A and A2 bit for bit (they now compare two calls of one reconstruction, so FD is what shows Flow unchanged), and A0, C, E, F, G, H at their bars.

**Results** (backhouse, RAM disk, gcc 13 Release, one thread; measured, 23:13 to 23:17 CST). Build A: this branch at 393a675 (main 4808504 plus the MHD work, without the patch). Build B: e084cd4 and 7a63931 (the patch, and core/mhd on the shared reconstruction). Both built with 0 compiler warnings.

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| FD Sod 100 x 4, 200 steps | b4615e4ee00656c8 in A and in B; t 0.11328802484974347 in both | identical | PASS |
| FD nozzle 80 x 12, 300 steps | 112060bc01ff9d6f in both | identical | PASS |
| FD nozzle, temperature reconstruction | 00e81855fb59f7ed in both | identical | PASS |
| FD nozzle, first order | cdc6794d794067e3 in both | identical | PASS |
| FD two-species Sod | 0c53d759f4fce65a in both | identical | PASS |
| core suite (`crucible_tests`) on B | exit 0, "All core verification checks passed"; its 31-line output identical to A's | 0 failed | PASS |
| A, A2 on B | bit for bit (1,600 and 2,400 values) | 1e-12 | PASS |
| A0, F, S, C, E, G, H, B2, D2(a) on B | the same numbers as before the switch to the shared reconstruction, to every printed digit | as registered | PASS |
| I2, D2(b) on B | 1.73e-2 and 1.71, unchanged | as registered | FAIL, as before |

So the gas step's explicit path is unchanged bit for bit on these five cases, the core suite's output is unchanged line for line, and the gas step and the MHD step now run one reconstruction. Of section 10's table, steps 1, 2 (the admissibility and normalisation; refresh's other energy is not yet shared), 4 (the species rule, through step 1), 5 (inlet and outlet public, not yet called by the MHD step) and 6 (BoundaryRates public, not yet used by it) are done; 3 (the face-flux policy), 7 and 8 remain.

## 20. Dual energy for low beta (registered before the code, 29 November about 23:20 CST)

Every magnetized low-beta failure tonight is a stage that is not admissible: C's first, stronger loop (about 2.7 T against 1e5 Pa) and the pulsed driver's front in a tenuous magnetized background (section 18). The spike found the same and fixed three of four such runs with a dual energy (docs/parked/MHD_SPIKE.md case 6). Its form, ported:

- **The auxiliary variable.** Per cell rho s with s = p / rho^gamma (an entropy function), carried as its own conserved field with stages like the partial densities, advected with the mass flux at the upwind face's s = p / rho^gamma of the reconstructed face state, and given the Joule heating's share (gamma - 1) eta_m J^2 / rho^(gamma - 1). It needs one gamma for the whole medium, so it is offered only when every species is a constant-cp species of the same gamma (checked at construction; otherwise refused by name). Option `MhdDefinition::dualEnergy` (default off), threshold 1e-3 (the spike's).
- **Pressure recovery.** Where the thermal energy from E is at most 1e-3 of E's own value (or below the floor), the pressure is taken from rho s instead, and the stage is admissible if rho s is positive.
- **Synchronisation, booked.** After each accepted step, where E is reliable rho s is reset from it; elsewhere E is reset from rho s and the change is summed as the sync energy, a named line in the energy budget (Measurements' energy balance includes it, and it is reported), never hidden in the residual.

Checks:
- **DE1, off is unchanged.** With the option off, A and A2 bit for bit and the FD digests (Flow is untouched).
- **DE2, on and unused is unchanged.** With the option on, Sod (A's case, no field, E reliable everywhere) is still bit for bit against Flow: the sync resets only rho s there.
- **DE3, the strong loop.** C's case with the first loop amplitude (2e-4 T m^2), dual energy on: it advances 2,000 steps (it could not advance one without); the largest divergence at most 1e-13; mass and axial momentum balances at most 1e-12, the energy balance with the sync energy booked at most 1e-12; the sync energy and the share of cells on the entropy branch reported.
- **DE4, the pulsed driver** with the 0.1 T coil and the 1e-6 kg/m^3 background, dual energy on: reported, not judged (how far it runs, the sync energy, the budgets).

**Results** (backhouse, RAM disk, one thread, 23:20 CST; measured):

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| DE1 off: A, A2 bit for bit; FD digests | 1,600 and 2,400 of all values; the five digests as in section 19 | identical | PASS |
| DE2 on and unused: A, A2 against Flow | bit for bit (1,600 and 2,400) | 1e-12 | PASS |
| DE3 the strong loop, steps advanced | 2,000 (none without) | 2,000 | PASS |
| DE3 largest divergence | 5.9e-17 | 1e-13 | PASS |
| DE3 mass, axial momentum balance | 1.7e-15, 1.0e-16 | 1e-12 | PASS |
| DE3 energy balance with the sync booked | 6.5e-16 (sync energy 0.548 J of the content's 345 J) | 1e-12 | PASS |

DE4, the pulsed driver with the 0.1 T coil and dual energy on (reported, not judged): with the 1e-6 kg/m^3, 1 Pa background it now runs all 4,000 steps (it stopped at 188 without) to t = 1.06e-5 s, budgets at most 1.6e-14, div B at most 2.2e-17, min beta 5e-6, sync energy 0.40 J, 4,706 HLL fallbacks, no pulse mass at the exit yet; with 1e-4 kg/m^3 at 100 Pa all 4,000 steps (stopped at 218 without) to t = 1.08e-4 s, budgets at most 7.9e-15, sync 0.085 J, 82 fallbacks, expelled pulse 2.2e-7 kg and background 5.8e-7 kg. So the low-beta positivity that stopped both magnetized pulsed runs is lifted by the dual energy with its synchronisation booked, and the conservation budgets stay at round-off. The many HLL fallbacks in the tenuous case say the star states are often inadmissible there; that, the pulse ledger's plume fraction (section 18) and the background's influence (V4) remain before any pulsed number means anything. The default stays off until the nozzle and pulse cases are re-registered with it.

## 21. The plume fraction for the pulse ledger (a definition for the next owner; not built, 29 November about 23:22 CST)

In PULSE.md's terms the pulse ledger must sum only what the device expelled of the supplied pulse, against E_pulse. With the tracer (section 13) each exit ring's cell carries the pulse species' mass fraction Y_p. The definition:
- **The plume fraction of an element** phi = Y_p of the exit ring's cell (the same cell whose values make the element, so the half-cell offset is the elements' own). The pulse's element is the gas element with its mass flow and its pressure force multiplied by phi (the pulse's partial pressure is X_p p, and X_p = Y_p here since the two species share one molar mass; with different molar masses, X_p, stated); its velocities and specific enthalpies are the mixture's (one fluid, one velocity, one temperature). The background's element is the same with 1 - phi, reported beside it, never added to the pulse's.
- **Storage** for the pulse ledger: the pulse's share of the energy inside, the sum over cells of Y_p times the cell's E (and of its share of W: W is the coil's, so all of W stays in the coil's account, section 15), at the window's end less its start. Mixed cells make this a convention (one fluid has one energy per cell), stated with the ledger.
- **The frozen ionization** is then exact: E_ion times the expelled pulse mass over M (PULSE.md's min(1, m / M) with m the tracer's own).
- **In code** (the next step, on this side): `Mhd::ledgerInputs(storage, species)` with an optional species index: the elements weighted by that species' fraction; the pulsed driver calls it with the pulse species, and once more with the background for the report. `ledger::Element` itself is unchanged.

## 22. The plume fraction built, and checks PF1 to PF3 (registered before the code, 29 November about 23:32 CST, worker "mhd2")

Section 21's definition, built as stated there: `Mhd::ledgerInputs(storage, species)` with an optional species index (default -1: the elements as before, bit for bit). With an index k, each exit element's mass flow and pressure force are multiplied by the exit cell's Y_k (its velocities and enthalpies are the mixture's), and the available power (the inflow's) by the inflow's Y_k. The pulsed driver keeps three accumulators over the window: the mixture (no index, as before), the pulse (index 0) and the background (index 1). The pulse ledger is formed from the pulse's, against E_pulse, with storage = the sum over cells of Y_p E V at the end less at the start, plus all of W's change (the coil's net lines are in the pulse ledger's available energy, so W's change is in its storage, section 15 item 4), and with the frozen ionization E_ion min(1, m_p / M), m_p the pulse accumulator's own mass. The background's lines (mass, impulse, energy flows) are printed beside it and never added to it.

The check section 21 implies (stated first): the split is exact. Because phi + (1 - phi) = 1 in every element and every element sum is linear in the mass flow and the pressure force, the pulse's and the background's sums must add to the mixture's; the tracer's mass out must be the pulse accumulator's mass; and the coil's two lines must telescope to W's change.
- **PF1, the split adds up.** At every step and over the window, for each element sum (mass, momentum, pressure, bound, thermal, transverse, axial kinetic): |pulse + background - mixture| at most 1e-12 of |mixture| (where the mixture's sum is not zero).
- **PF2, the tracer's mass out.** The pulse accumulator's mass equals the driver's own sum of rho Y_p u_z A dt over the exit column (from `partialDensities`, as the driver computed the expelled pulse before) within 1e-12 relative, when it is positive.
- **PF3, the coil's lines telescope.** coil in - coil out equals W(end) - W(start) within 1e-12 of (coil in + coil out + |W(start)|).
- **Reported, not judged:** the pulse ledger (impulse, expelled pulse mass, available energy, I^2 / (2 m E), the coupling I^2 / (2 m E_pulse), the coil's lines, its residual). Its residual is expected not to close (inferred): one fluid with one velocity lets the pulse do work on the background, and that energy leaves the pulse's share; the ends' Poynting flux and the elements' half-cell offset are also outside the elements. The mixture's ledger is printed beside it for comparison.

Run: the pulsed driver, background 1e-4 kg/m^3 at 100 Pa, 0.1 T, dual energy on, 4,000 steps on 80 x 20 (the case of DE4 whose pulse reached the exit).

## 23. Applicability reported with every ledger, and checks AP1 to AP3 (registered before the code, 29 November about 23:32 CST)

Section 14's monitor, its first piece: from the state, per cell, the dimensionless numbers the resistive single-fluid closure rests on, aggregated per region, with a plain verdict that both drivers print with every ledger. It reads the state and changes nothing.

**Per cell** (NRL Plasma Formulary 2019; T_e = T, the one temperature; n_e = Z rho / m_i; L = the duct's wall radius at the cell's column, stated as the scale; B the total |b0 + b1| including b_theta):
- the Coulomb logarithm, the same function the Spitzer resistivity uses (floored at 2);
- tau_e = 3.44e5 T_e^1.5 / (n_e[cm^-3] lnLambda) s; v_te = 4.19e5 T_e^0.5 m/s; lambda_e = v_te tau_e; **Kn_e = lambda_e / L**;
- **the Hall parameter** omega_ce tau_e, omega_ce = 1.76e11 B[T] rad/s;
- **d_i / L**, d_i = 2.28e5 Z^-1 (m_i / m_p)^0.5 (n_i[cm^-3])^-0.5 m, n_i = n_e / Z;
- **Rm** = |u| L / eta_m with eta_m the step's own resistivity at the cell (infinite when ideal);
- **beta** = 2 mu0 p / B^2 (infinite without field).

**Per cell verdict**, with VALIDITY_MONITOR.md's thresholds (docs/parked): outside if Kn_e > 0.3 or d_i / L > 1; marginal if Kn_e > 0.03, d_i / L > 0.1, omega_ce tau_e > 1 (magnetized electrons: the step's scalar resistivity and absent heat flux are the wrong closure) or the Coulomb logarithm at its floor of 2 (strongly coupled: the rates above do not hold); otherwise inside. Rm and beta are reported, not judged (a resistive model holds at low Rm; low beta is a numerical matter, section 20). The ion gyroradius and the omitted Ohm's-law terms (the monitor's rows 4 and 6) are not built.

**Per region**: the domain, the exit column (the cells the ledger's elements come from), and with a tracer the plume (the plume species' fraction at least Y_v = 0.01) and the background (below it). Each region prints its cell count and mass, the largest Kn_e, omega_ce tau_e and d_i / L, the ranges of Rm and beta, and the mass shares of its outside and marginal cells. **Region verdict** (the monitor's 1% and 10% report rule applied to mass, a simplification of its integral shares, stated): "outside the resistive MHD range" if the outside share exceeds 10%; "marginal" if it exceeds 1% or the outside and marginal shares together exceed 10%; otherwise "inside".

Checks (hand values derived from the formulas above, to about six digits):
- **AP1, the numbers.** `mhd::plasmaNumbers` at n_e = 1e20 m^-3, T_e = 2 eV, B = 0.03 T, Z = 1, m_i = m_p, L = 0.02 m, |u| = 3e4 m/s, eta_m = 100 m^2/s, p = 64 Pa: lnLambda 7.921625, tau_e 1.228257e-9 s, lambda_e 7.278103e-4 m, Kn_e 3.639051e-2, omega_ce tau_e 6.485196, d_i / L 1.14, Rm 6, beta 0.1787217; verdict outside. At n_e = 1e24 m^-3 (the rest equal, p = 6.4e5 Pa): lnLambda 3.316455, tau_e 2.933792e-13 s, Kn_e 8.692172e-6, omega_ce tau_e 1.549042e-3, d_i / L 1.14e-2; verdict inside. Pass: each within 1e-4 relative; both verdicts as stated.
- **AP2, from the state.** A uniform state in a straight duct of radius 0.02 m (rho = 1e20 m_p, T = 2 eV, u_z = 3e4 m/s, uniform applied B_z = 0.03 T, constant eta_m = 100 m^2/s): the domain's and the exit column's largest Kn_e, omega_ce tau_e, d_i / L and Rm equal AP1's first values within 1e-4 relative, beta equals 2 mu0 p / B^2 of the state's p within 1e-4, and both regions are "outside" with outside share 1.
- **AP3, regions by the tracer.** The same duct with two species: the first half of the columns plume (Y_p = 1, rho = 1e24 m_p), the second background (Y_p = 0, rho = 1e20 m_p), T = 2 eV everywhere: the plume region "inside", the background and the exit column "outside", and the domain "inside" with an outside mass share of 1e-4 / (1 + 1e-4) = 9.9990e-5 (derived) within 1e-6 relative: tenuous cells that hold almost no mass do not condemn the domain, as the monitor intends.

## 24. Both drivers re-registered with dual energy on (registered before the runs, 29 November about 23:32 CST)

Both drivers now set `dualEnergy` on by default (an argument turns it off); MhdDefinition's default stays off.
- **N-DE, the nozzle driver** (`crucible_mhd_nozzle 3000 60 12`, on against off). Derived prediction: no cell's thermal part falls to 1e-3 of E (the inflow's thermal share of E is about 0.44 at Mach 1.5, and about 0.1 at Mach 4), so the entropy branch is never used and the run is bit for bit the off run (DE2's case). Pass: every printed line of the on run identical to the off run's, sync energy 0 and 0 entropy cells; budgets at most 1e-12 and div B at most 1e-13 as before. The applicability report is printed with its ledger (reported; section 14 derived d_i / L = 1.1 at the inflow, so "outside" is expected).
- **P-DE, the pulsed driver** (4,000 steps, 80 x 20, 0.1 T, dual on), at 1e-6 kg/m^3 with 1 Pa and at 1e-4 kg/m^3 with 100 Pa. Pass: all 4,000 steps; mass, energy (sync booked) and momentum budgets at most 1e-12; div B at most 1e-13; and the step's own numbers (end time, fallbacks, sync energy, expelled masses) equal DE4's (section 20) to their printed digits, since the weighting and the report only read the state. PF1 to PF3 on the second. The pulse ledger and the applicability report are reported, not judged.

## 25. Results of sections 22 to 24 (backhouse, RAM disk, gcc 13 Release, one thread, 23:32 to 23:34 CST; measured)

Built at e14eda3's tree with no compiler warnings. A, A2 bit for bit and F, S at their earlier numbers (3.5e-14, 2.8e-14; 6.5e-4, 2.3e-4) after the change.

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| AP1 tenuous state, largest relative difference from the hand values | 2.3e-7 (lnLambda 7.9216251, tau_e 1.2282567e-9 s, Kn_e 3.6390513e-2, omega_ce tau_e 6.4851955, d_i / L 1.14, Rm 6, beta 0.1787217) | 1e-4 | PASS |
| AP1 tenuous verdict | outside | outside | PASS |
| AP1 dense state | 1.5e-7; verdict inside | 1e-4; inside | PASS |
| AP2 uniform state, domain and exit column | 7.8e-8; both outside, share 1 | 1e-4 | PASS |
| AP3 verdicts (domain, exit column, plume, background) | inside, outside, inside, outside | as stated | PASS |
| AP3 the domain's outside mass share against 9.999e-5 | 2.2e-16 | 1e-6 | PASS |
| N-DE nozzle, dual on against off | every printed line identical except the line naming the option; sync 0 J, 0 entropy cells | identical | PASS |
| N-DE budgets, div B (both runs) | at most 2.1e-15; at most 2.7e-18 | 1e-12; 1e-13 | PASS |
| P-DE 1e-4 kg/m^3, 100 Pa | 4,000 steps to 1.0792e-4 s, 82 fallbacks, sync 8.469e-2 J, expelled pulse 2.164e-7 kg, background 5.843e-7 kg (DE4: 1.08e-4, 82, 0.085, 2.2e-7, 5.8e-7); budgets at most 7.9e-15, div B at most 1.0e-17 | as DE4; 1e-12; 1e-13 | PASS |
| P-DE 1e-6 kg/m^3, 1 Pa | 4,000 steps to 1.0558e-5 s, 4,706 fallbacks, sync 0.403 J, no pulse at the exit (DE4: 1.06e-5, 4,706, 0.40, none); budgets at most 1.6e-14, div B at most 2.2e-17 | as DE4; 1e-12; 1e-13 | PASS |
| PF1 pulse + background sums against the mixture's, worst over the steps and the window | 2.3e-15 | 1e-12 | PASS |
| PF2 the pulse accumulator's mass against the tracer's (2.164180e-7 kg) | 6.1e-15 | 1e-12 | PASS |
| PF3 coil in less out (2.837725e-2 J) against W's change | 1.9e-15 | 1e-12 | PASS |

The nozzle driver's budgets are at most 2.1e-15 now against 9.5e-16 in section 16's run at 22:59; the off and on runs agree with each other, and the difference from 22:59 came with the commits between (sections 19 and 20), not traced.

**The pulse ledger, 1e-4 kg/m^3 at 100 Pa, 0.1 T, over 1.08e-4 s (reported, not a result):** impulse 1.394e-3 N s; expelled pulse mass 2.164e-7 kg (0.216 of M); available energy 45.03 J (the pulse's 45 J, coil in 1.201 J, out 1.172 J); I^2 / (2 m E) 0.0998, coupling 0.0998; bound line 1.08 J (frozen ionization, exact through the tracer); storage -34.69 J; residual 72.7 J, 161% of the available energy. The background's share beside it: 5.84e-7 kg, 3.37e-3 N s, 13.07 J out (more mass and impulse than the pulse's, in this window). The mixture's ledger (whole elements against the pulse's energy) has residual 125%.

**Why the pulse ledger's residual is so large (derived from the definitions, a defect in section 22's storage, not in the code):** the pulse is the initial state, so its energy is inside at t0. PULSE.md's available energy counts E_pulse as supplied during the window, and section 22's storage subtracts the content at t0, which already holds that energy (E_th + E_dir = 40 J, less the background's share of mixed cells). The identity then counts the pulse's flowing energy twice; and the frozen ionization still inside at t1 (5 - 1.08 = 3.92 J, derived) is in the available energy but in no line. So about 44 J of the 72.7 J residual is the definition's (inferred, from these two terms; the t0 content was not printed). Section 26 amends the storage before it is rerun; this result stays on record as registered.

**What the applicability report says (measured):**
- **The nozzle driver** at 6.1e-6 s: the domain is OUTSIDE the resistive MHD range (70.4% of its mass in outside cells, the rest marginal; d_i / L up to 1.7, Kn_e up to 0.12, omega_ce tau_e up to 10.4); the exit column, where the ledger's elements are taken, is OUTSIDE too (20% of its mass outside, 80% marginal; d_i / L up to 1.11). Rm 1.6 to 5.4. So the nozzle driver's ledger is a ledger of a state outside the model, as section 14 derived by hand at the inflow, now stated by the engine with the numbers.
- **The pulsed driver**, both backgrounds: every region "marginal", for one reason above all: the Coulomb logarithm is at its floor of 2 in nearly every cell (1,600 of 1,600 cells at 1e-4 kg/m^3; 1,482 of 1,600 at 1e-6). The declared pulse is cold: 10 J of heat in 1e-6 kg of this gas is about 404 K, 0.035 eV (derived), and the background at 100 Pa and 1e-4 kg/m^3 starts at about 61 K (derived). At such temperatures the Formulary's rates do not apply, and a real hydrogen gas would not be ionized at all; the gas is an ion-electron fluid only by declaration (its ionization frozen in the ledger's bound line). d_i / L stays below 0.16 and Kn_e below 0.03, and at 1e-6 kg/m^3 the plume's omega_ce tau_e reaches 97. The monitor has no row for ionization equilibrium (Saha); that row is what this case needs next, and the report's "marginal" understates the problem.

## 26. The pulse ledger's storage amended (registered before the code and the rerun, 29 November about 23:37 CST)

The pulse is supplied at t0 (PULSE.md's available energy holds it), so the pulse ledger's storage is the pulse's energy still inside at t1, not its change: **storage = the sum over cells of Y_p E V at t1 + the frozen ionization still inside (E_ion - E_ion min(1, m_p / M)) + W(t1) - W(t0)**. The background's own energy at t0 stays outside the pulse ledger (it is not supplied by the device). The section 22 form stays printed beside it, labelled as registered.

What is left in the residual with this storage (derived): the pulse's work on the background (one fluid: the background's energy gain is taken from the pulse's share), the difference between E_th + E_dir and the pulse's share of E at t0 (the mixed cells' convention; PULSE.md's U5 sets the energies on the pulse's own state), and the ends' Poynting flux and the elements' half-cell offset. Reported beside it, from the background's accumulator and content: the background's energy gain G = (its energy out) + (its share of E at t1) - (its share at t0), and the pulse's share at t0 against 40 J.
- **PF4 (reported, not judged; a bar would be a guess):** the amended residual, G, and the residual less G as fractions of the available energy, on the same run as section 25 (1e-4 kg/m^3, 100 Pa, 0.1 T, 4,000 steps).

Addendum before the rerun (23:40 CST): the duct's upstream end z = 0 is transmissive and the pulse, centred 0.1 m from it and expanding at about 1e4 m/s, reaches it within about 8e-6 s (derived), so part of it leaves there, where no line looks. The driver also prints (print only, no bar) the mass, the pulse's mass and the gas energy flow (E + p) u_z leaving through z = 0 from the first column's cell values, and the residual less G less that whole upstream energy (G holds the exit's efflux only, so the background's upstream share is in the residual too).

**Results** (backhouse, 23:37 and 23:39 CST, the same run as section 25 rebuilt; measured; every step line identical to the 23:33 run, and PF1 to PF3 unchanged):

| Line | J | Share of E (45.03 J) |
|---|---|---|
| the pulse's share of E at t0 (against E_th + E_dir = 40 J) | 39.946 (-0.054) | |
| storage amended: the pulse's share of E at t1, frozen ionization inside, W's change | 5.230 + 3.918 + 0.028 = 9.177 | 20.4% |
| PF4 residual with the amended storage (section 22's: 72.7 J) | 28.81 | 64.0% |
| G, the background's energy gain (13.07 out at the exit, its share of E 1.94 at t0 and 5.36 at t1) | 16.49 | 36.6% |
| gas energy (E + p) u_z out through the upstream end z = 0 (cell values); the pulse's share of it | 11.46; 9.61 | 25.5%; 21.3% |
| residual less G less the upstream energy | 0.86 | 1.9% |

Mass through z = 0: 3.53e-7 kg, of which 2.74e-7 kg pulse, more than the 2.16e-7 kg of pulse at the exit (measured).

What it says: with the amended storage, the pulse ledger closes to 1.9% of its available energy once two things it does not yet see are counted: the energy the pulse hands the background (one fluid, 36.6%) and what leaves through the duct's upstream end (25.5%), which in this driver carries more pulse than the exit does. The 1.9% left is within what the cell-value upstream estimate, the ends' Poynting flux and the elements' half-cell offset could hold (guessed, not separated). So the pulse ledger's arithmetic and the plume fraction are right, and this driver is the wrong control volume for a pulse ledger: an open duct with two exhaust planes, where only one is booked. The next owner's choice (an engineering one): close the upstream end (a reflecting end: a pusher plate, whose force is then the device's) or book both ends as efflux stations, impulse with sign. The pulse-to-background transfer is the declared background's influence on the result (section 14's V4), not an error.

## 28. Both ends of the open duct as efflux stations, and checks PB1 to PB3 (registered before the code, 29 November about 23:44 CST)

Of section 26's two choices, the one that keeps tonight's geometry: book the upstream end too. `Mhd::ledgerInputs(storage, species, upstream)` with `upstream` (default false: the elements as before, bit for bit) also gives one element per ring of the first column, from its cell values: mass flow -rho u_z A (positive leaving), axial velocity u_z, transverse speed as at the exit, pressure force -p A (the outward normal is -z), the same enthalpies and the same species weighting. So the impulse is the exit's less the upstream end's momentum flux, the reaction the step's own thrust ledger already books through its inlet momentum flux, and the energy leaving backwards falls in the non-uniform line (a loss, as it should). Refused with an inflow (the upstream end is then the supply).

The pulsed driver forms a third pulse ledger with both ends: the pulse's share at both ends, storage as section 26 with the frozen ionization inside from the both-ends pulse mass, and G with both ends (the background's efflux at both ends plus its content change).
- **PB1, the pulse ledger closes but for the background.** On section 25's run: |residual - G| at most 3% of E. Prediction: about 1.9%, the residual of section 26's print, which used (E + p) u_z for the upstream energy; the elements leave out only the advected b1^2 / 2 (guessed small); the bar is guessed.
- **PB2, the tracer at both ends.** The both-ends pulse mass equals the tracer's exit and upstream pulse masses together (2.164e-7 + 2.744e-7 kg in section 26) within 1e-12 relative.
- **PB3, the default unchanged.** Every line the driver printed at 23:39 prints identically (the both-ends lines are added after them).

## 29. The pulsed driver closed upstream, with the background's gain as a named line (registered before the code, 29 November about 23:45 CST)

At the lead's instruction section 28 is set aside (registered, not built): a pulse ledger means something only on a control volume the pulse cannot leave by the back. The back is now a wall.

**The closed end.** `MhdDefinition::closedUpstream` (default false; refused with an inflow): the face at z = 0 is an impermeable, perfectly conducting end plate, the side wall's treatment turned through 90 degrees. Its ghost state is the first cell's face state with u_z reversed (and that cell's composition); the face sets the mass, energy and b_theta fluxes to zero (no mass, no Poynting, no E_r); no resistive energy flux crosses it; its nodes carry no E (psi1 frozen there, as on the side wall); its cross stress is booked as wall cross stress (so `coilForce` stays the open exit's). The plate's normal stress stays in the step's inlet momentum flux line, so the device thrust includes the plate's push. Stated: in the pulsed driver the back plate sits at z = 0, 0.05 m behind the loop's plane and 0.1 m behind the pulse's centre; it is a declared conducting wall, not a model of any device.

**The background's gain as a line.** `PulseAccumulator::result(pulseEnergy, storage, frozenBound, backgroundGain)` with backgroundGain (default 0: unchanged) booked as its own loss line (Result::backgroundGain, J): the energy the pulse hands the declared background (one fluid), taken out of the residual. The driver passes G = the background's exit efflux energy plus its share of E at t1 less at t0, and prints the line beside the shared table. Storage as section 26.

Checks:
- **CE1, off unchanged.** With closedUpstream off, the pulsed driver's step lines and ledgers print as at 23:39 (bit for bit); A, A2 bit for bit; U1 to U4 of crucible_ledger_tests unchanged (backgroundGain defaults to 0).
- **CE2, the plate holds.** The pulsed driver (1e-4 kg/m^3, 100 Pa, 0.1 T, dual on, 4,000 steps) with the closed end: all 4,000 steps; the step's mass flow through z = 0 zero at every sample; mass, energy and momentum budgets at most 1e-12; div B at most 1e-13; PF1 to PF3 at their bars.
- **CE3, the pulse ledger's residual with G as a line (reported, with a guessed bar).** The residual at most 5% of the available energy (section 26 left 1.9% with the upstream end open and estimated from cell values; the Poynting flux at the exit and the elements' half-cell offset remain). The impulse, the expelled pulse mass, I^2 / (2 m E), the coupling, the coil's lines and G are reported.

**Results** (backhouse, RAM disk, gcc 13 Release, no warnings, one thread, 23:45 to 23:47 CST; measured; 1e-4 kg/m^3 at 100 Pa, 0.1 T, dual energy on, 80 x 20, 4,000 steps):

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| CE1 the open driver against its 23:39 output | identical, every line | identical | PASS |
| CE1 A, A2; crucible_ledger_tests | bit for bit; U1 to U5 PASS, L1 to L5 PASS, L6a's registered FAIL unchanged (8.291e-7, LEDGER.md) | as before | PASS |
| CE2 steps; largest mass flow through the plate over all steps | 4,000; 0 kg/s exactly | 4,000; 0 | PASS |
| CE2 mass, energy, momentum budgets; div B | at most 4.9e-15, 6.7e-15, 2.4e-15; at most 1.2e-17 | 1e-12; 1e-13 | PASS |
| CE2 PF1, PF2, PF3 | 5.1e-15, 1.1e-14, 1.2e-15 | 1e-12 | PASS |
| CE3 the residual with the background's gain as its line, over E | 6.8e-3 (0.306 J of 44.99 J) | 5e-2 (guessed) | PASS |

Regression on the default path (23:46): the nozzle driver's output identical to 23:33's; A0, C, E, F, G, H, S PASS. E's budgets print 8.1e-16, 4.4e-17, 6.1e-16 against section 16's 7.7e-16, 4.4e-17, 7.8e-16; tonight's mhd2 changes leave the default path unchanged by construction (and A, A2 and the nozzle are bit for bit), so the difference came with earlier commits (not traced).

**The pulse ledger with the back closed (reported; a declared synthetic pulse in a declared background in a duct, over 1.32e-4 s; not a result about any device):** impulse 3.079e-3 N s; expelled pulse mass 4.496e-7 kg (0.450 of M; none can leave by the back now); available energy 44.99 J (the pulse's 45 J, coil in 7.8e-3 J, out 1.42e-2 J); I^2 / (2 m E) 0.234 and the coupling 0.234. Its lines: jet 10.55 J (23.4%), bound (frozen ionization out) 2.25 J (5.0%), thermal 11.36 J (25.2%), transverse 0.03 J, non-uniform 0.50 J (1.1%), storage 9.15 J (20.3%; the pulse's energy still inside, its frozen ionization included), pressure credit -8.29 J (as the table prints it), **background gain 19.15 J (42.6%)**, residual 0.31 J (0.68%). The plate's normal stress at the end is 25.3 N and the device thrust 12.8 N (the step's thrust ledger; reported only). The applicability report: every region "marginal" (the Coulomb logarithm at its floor in all 1,600 cells: a cold gas, section 25), d_i / L at most 0.022, Kn_e at most 7e-8.

What it says: with the back closed and the background's gain as its own line, the pulse ledger closes to 0.68% of its available energy, so the pulse ledger's arithmetic, the plume fraction and the storage of section 26 hold on a control volume the pulse cannot leave by the back. The largest single loss in this window is the energy handed to the declared background (43%), the size of the background's influence that V4 is meant to measure; the coupling's value depends on that declared background and on the plate, so it is not a property of the pulse or the coil.

## 27. Where I2's largest error sits (a print-only diagnostic, written before it is run, 29 November about 23:38 CST)

I2's verdicts are not changed (section 16: FAIL on the largest value, 1.73e-2 against 1e-2; PASS on both orders). The check now also prints, at each resolution, the cell holding the largest |b_theta| and the largest |b_theta| / S over four sets of cells: the axis row (j = 0), the wall row (j = nr - 1), the end columns (i = 0 and nz - 1, off those rows) and the interior. No bar. What would follow (stated before the run): if the largest value sits on one of the boundary sets and the interior's falls at second order, the first-order largest value is a boundary treatment's (the axis's hoop term, the line-tied wall's EMF, or the transmissive ends), and the interior converges as the RMS says.

**Results** (backhouse, 23:37 CST, one thread; measured; I2's numbers and verdicts unchanged: largest 1.729e-2 FAIL, orders 0.95 and 1.66 PASS):

| n | largest at (column, ring) | axis row | wall row | end columns | interior |
|---|---|---|---|---|---|
| 16 | (0, 0): z 0.031, r 0.042 | 6.41e-2 | 8.79e-3 | 5.57e-2 | 4.82e-2 |
| 32 | (0, 0): z 0.016, r 0.021 | 3.34e-2 | 2.73e-3 | 2.99e-2 | 2.79e-2 |
| 64 | (63, 0): z 0.992, r 0.010 | 1.73e-2 | 7.43e-4 | 1.59e-2 | 1.54e-2 |
| order 32 to 64 | | 0.95 | 1.88 | 0.91 | 0.86 |

What it implies: the largest error sits where the axis meets an end, at every resolution. But the prediction above does not hold: the interior's largest value is within 11% of it and also falls at first order (0.86), so the first-order maximum is not one boundary row's; only the wall row converges at second order. With the RMS at 1.66, the large errors are local (inferred). The interior's largest cell was not located (the print gives its value only), so whether it sits next to the ends, next to the axis, or elsewhere is open; that print is the next step, then I2 rerun with the end treatment changed to tell the ends from the axis.

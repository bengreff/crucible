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

Also found (measured, not a check): a first attempt at C with a stronger field loop (psi bump amplitude 2e-4 T m^2, about 2.7 T in the loop against p = 1e5 Pa) could not advance its first step after 14 halvings; at 2e-6 T m^2 (the run judged above; the amplitude was not part of the registration) it ran with no fallback. That is the low-beta positivity limit the spike found (no dual energy here), reached by a loop that is far from force-free, and is recorded as such, not diagnosed further tonight.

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

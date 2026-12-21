# The antimatter regime, milestone A: charged products in a coil's field

Started 29 November 2026 (worker "antimatter"). TECHNICAL_PLAN.md, *Dated plan to January*, row A: annihilation products as particle populations in the shared engine, a relativistic pusher in the coil field, decay, escape, thrust from escaping momentum plus the coil's reaction, orbit checks, and a blind comparison with the published Geant4 antimatter-nozzle study (Keane and Zhang, arXiv:1205.2281, not opened).

This file states the design and the checks before the code they judge (project rule). Results are entered in section 6 as they are measured, each labelled measured, derived or guessed.

## 1. What is shared with the chemical regime, and what is not

Shared (Ben, 29 November: "consistent assumptions and methods across regimes, if not similar computational algorithms"):
- **The control volume and the ledger.** A particle that leaves the device's boundary becomes an efflux element of `ledger::Inputs`, the same kind of element as an exit-plane gas ring or a spray parcel leaving. Thrust, effective exhaust speed, efficiency and every loss line come from `ledger::evaluate`, with the relativistic extension of LEDGER.md (check L6). The band of any reported number is `ledger::Band`, the same rule and source classes.
- **The population's form.** Like the spray's parcels (core/spray.hpp), a macro-particle carries a weight (real particles per macro-particle, the parcel's `count`), its own random stream (splitmix64, as the parcel's), and its exchange with the device is booked in running totals (mass, energy, momentum: born, escaped, absorbed, decayed, given by the field).
- **The sign convention.** +z is the exhaust direction; thrust is the force on the device against it, as `Measurements` (core/flow.hpp).
- **The momentum cross-check.** Device thrust is computed twice and compared, never summed: from the device side (the source's reaction, the coil's reaction, the walls' absorbed momentum) and from the efflux (the ledger's F). The gas regime does the same with `deviceThrust` against `exitPlaneThrust`.

Not shared yet (stated, not hidden):
- The particles do not exchange with a `Flow` tonight: there is no medium in the beamed-core case. Deposition into the medium (`Flow::exchange`, the spray's path) is the next step; the population's tallies already have its form.
- The field is applied and static: the particles' own currents do not change it (a dilute-population approximation, untested here), and no coil circuit or induction is modelled. TECHNICAL_PLAN section 5 asks this to be labelled: these are prescribed-field test problems that neglect backreaction.
- The particles' charge does not enter any field equation.

## 2. Design

**The applied field (`core/coil.*`).** Coaxial circular current loops in (r, z): A_theta, B_r and B_z from the exact elliptic-integral formulas (Smythe; Jackson 5.37), with K(m) and E(m) by the arithmetic-geometric mean. The near-axis cancellations are removed: with c_n the AGM's sequence (c_0^2 = m, c_{n+1} = c_n^2 / (4 a_{n+1})), K - E = K sum_{n>=0} 2^(n-1) c_n^2 and D = (1 - m/2) K - E = K sum_{n>=1} 2^(n-1) c_n^2, so every bracket is formed from positive series. A finite solenoid is a stack of loops at the midpoints of equal slices. A paraxial field defined by its on-axis profile b(z) (B_z = b, B_r = -(r/2) b') is the second kind; with b linear it is an exact vacuum field (curl and divergence zero), the idealized nozzle of section 5. Both are a `Field`: the interface takes (r, z) and returns (B_r, B_z), so the magnetic nozzle (worker "mhd") uses the same module. The force on a coaxial current ring of current I at (r, z) is F_z = -2 pi r I B_r (the coil feels the opposite).

**The population (`core/energetic.*`).** Per macro-particle: Cartesian position (x, y, z) and momentum per rest mass u = gamma v (three components), rest mass, charge, weight, proper-time age, the proper age at which it decays (drawn at birth from exp(-tau'/tau), infinity if stable), species. Cartesian state keeps the three momentum components and the true trajectory, as TECHNICAL_PLAN section 5 asks; the field is read at r = hypot(x, y) and rotated, so the ensemble stays axisymmetric while each particle's orbit is not confined to a plane.

**The pusher.** The relativistic Boris rotation as the kick of a drift-kick-drift step: x += (dt/2) u / gamma; u rotated by the field at the new x (pure magnetic field: |u| and gamma unchanged); x += (dt/2) u / gamma. Each part preserves phase-space volume, so the step does; |u| is preserved to round-off; positions and momenta are at the same times, so escape is booked with a momentum at the escape time. In a uniform field the synchronized positions lie exactly on the analytic gyro-circle (derived: the drift-kick-drift position is the chord midpoint of the leapfrog's polygon), and the phase advance per step is 2 atan(Omega dt / 2), Omega = qB / (gamma m).

**Decay.** Optional, with time dilation as an option: the proper age advances by dt / gamma (or dt with dilation off). When it passes the drawn decay age, the particle decays at the end of that step. Pi+ -> mu+ nu_mu (and its charge conjugate): the two-body kinematics, isotropic in the pion's rest frame, boosted to the lab; the muon continues as a charged particle (stable tonight: its 2.197 us lifetime is long against the nozzle transit, guessed), the neutrino leaves the device carrying its energy and momentum (booked as radiated). Masses and lifetime: m_pi 139.57039 MeV, m_mu 105.6583755 MeV, tau_pi 26.033 ns (PDG values as the brief).

**Boundaries.** The control volume is z_min <= z <= z_max, r <= R, each of the three faces declared open (an escaping particle becomes an efflux element) or absorbing (its momentum and energy go to the device's structure). A particle is tested after each step; a crossing is booked at the end of that step with the step's state (escape position resolved to one step, declared).

**Into the ledger.** Each escaped macro-particle is one element: dm = weight times rest mass per unit time of the period (for a steady source, the birth rate times the weight), u_z and u_t (= hypot(u_x, u_y)), no pressure force, no enthalpy lines (a free particle has no internal energy above its rest mass). Absorbed kinetic power is the "wall heat" line; kinetic energy still in flight is "storage"; the neutrino's energy flow is "radiated". The available power for the nozzle case is the born charged products' kinetic power plus the kinetic energy decays release (the rest-mass difference).

**Nozzle efficiency** (the brief's definition): the fraction of the charged particles' momentum magnitude at birth that ends up as axial thrust, eta_n = (sum over escaped charged particles of p_z) / (sum over born charged particles of |p|). Backward escapes count against it; absorbed particles add nothing. The numerator is the ledger's momentum flow M.

## 3. Units and constants

SI throughout. c = 299,792,458 m/s; e = 1.602176634e-19 C; mu_0 = 1.25663706212e-6 N/A^2 (CODATA 2018); 1 MeV/c^2 = 1.78266192e-30 kg.

## 4. Checks, pre-registered

Written on 29 November 2026 before 22:18 CST (the commit time; first written here as 22:20 by mistake), before core/coil.*, core/energetic.* or tests/energetic_tests.cpp exist. Binary: `crucible_energetic_tests` (ctest `energetic_verification`). The ledger's own check L6 is in LEDGER.md section 6.

**The field (core/coil).**
- **C0, the elliptic integrals.** K(0.5) = 1.8540746773013719 and E(0.5) = 1.3506438810476755 within 1e-14; Legendre's relation E(m) K(1-m) + E(1-m) K(m) - K(m) K(1-m) = pi/2 within 1e-13 at 200 random m in [1e-6, 1 - 1e-6].
- **C1, on the axis.** One loop, a = 1.5 m, I = 1e6 A, 101 points z in [-5a, 5a]: at r = 0, B_z = mu_0 I a^2 / (2 (a^2 + z^2)^(3/2)) within 1e-14 relative; at r = 1e-7 a (the elliptic path), B_z within 1e-12 relative of the same and B_r within 1e-10 relative of the paraxial value -(r/2) dB_z/dz (the dropped terms are O((r/a)^2) = 1e-14, derived). A solenoid of radius a, length 2.5a, as N loops: on the axis at 21 points in [z1 - a, z2 + a] against the continuous closed form mu_0 n I / 2 [(z - z1)/sqrt((z - z1)^2 + a^2) - (z - z2)/sqrt((z - z2)^2 + a^2)], the largest relative error at N = 400 at most 1e-4, and the error ratio N = 100 over N = 200 between 3.5 and 4.5 (midpoint rule, second order).
- **C2, B = curl A.** Three coaxial loops of different radii and currents; 1,000 random points with r in [0.05a, 3a], z in [-3a, 3a], at least 0.25a from every wire: B_r = -dA/dz and B_z = (1/r) d(r A)/dr by fourth-order central differences with h = 2e-3 a, each within 1e-7 of |B| (truncation about (h/d)^4, derived).
- **C3, div B = 0.** The same points and stencil: (1/r) d(r B_r)/dr + dB_z/dz within 1e-7 of |B| / a.
- **C4, the far field.** One loop at polar angle 30 degrees from the axis: the vector difference from the dipole field of m = I pi a^2 at R = 100a within 1e-3 of the dipole's magnitude, and the ratio of that error at 100a over 200a between 3.5 and 4.5 (the next multipole falls as (a/R)^2).
- **C5, the reaction.** Two coaxial loops (radii 1.5 and 1.0 m, currents 1e6 and -4e5 A, 0.7 m apart): the force on loop 2 from loop 1's field and the force on loop 1 from loop 2's field are equal and opposite within 1e-12 relative (mutual-inductance symmetry, a test of B_r away from the axis that does not reuse its formula's symmetry).

**The particles (core/energetic).**
- **P1, gyration.** A pi+ with beta = 0.81 perpendicular to a uniform 2 T field along z, born on the axis (its orbit crosses the axis once a period), Omega dt = 0.01, 10 periods: the distance of every synchronized position from the analytic gyro-centre within 1e-10 relative of r_g = gamma m v / (e B); the mean phase advance per step within 1e-10 relative of 2 atan(Omega dt / 2); the period's relative error against 2 pi gamma m / (e B) below 1e-4 and within 1% of its predicted value (Omega dt)^2 / 12 = 8.33e-6 (derived).
- **P2, energy.** 1e6 steps in a two-loop magnetic bottle (loops a = 1.5 m at z = +-1.5 m, 1e6 A each), a pi+ at beta = 0.81 born at r = 0.05 m, z = 0 with a pitch angle of 85 degrees, Omega dt about 0.05 at birth: the largest relative change of gamma - 1 over the run at most 1e-10 (round-off: |u| is changed only by rounding in each rotation, derived). Whether it stays trapped is reported.
- **P3, the magnetic moment and the mirror.** The linear paraxial field b(z) = b0 (1 + z / l), b0 = 10 T, l = 50 m (r_g / l about 1e-3); a pi+ at beta = 0.81 born on the axis at z = 0 moving forward at a pitch angle of 60 degrees. Guiding-centre prediction: it reflects where b = b0 / sin^2(60 degrees), z_m = l / 3 = 16.67 m. Pass: the largest z reached within 1% of z_m; the magnetic moment p_perp^2 / B (perpendicular to the local field) within 1% of its initial value along the whole bounce; back at z = 0 its p_z within 1% of minus the initial p_z.
- **P4, second order.** A pi+ in the three-loop field of C2 over a fixed time of about 20 gyro-periods, at Omega dt = 0.2, 0.1 and 0.05 at birth, against a reference at Omega dt = 0.2 / 64: the position error ratios 0.2 over 0.1 and 0.1 over 0.05 between 3.5 and 4.5.
- **P5, the zero-field source.** No field, 1e5 pi+ at beta = 0.81 born at the origin, isotropic in antithetic pairs (each direction drawn uniformly on the sphere, then its opposite). (a) All faces open: the net axial momentum of the escaped particles within 1e-14 of their summed |p|. (b) Born on an absorbing back face (z = 0 absorbing, the side and the exit open): eta_n within 4 sigma of 1/4, sigma = sqrt(1 / (24 N)) = 6.5e-4 for the paired draw (derived). (c) In (b), the device-side thrust (source reaction plus the absorbed momentum; no field) equals the ledger's F within 1e-12 of the summed |p|.
- **P6, decay.** No field, 1e5 pi+ at beta = 0.81 (gamma = 1.70523), a control volume too large to leave, dt = 1e-3 gamma tau. With dilation on, the surviving fraction at lab times gamma tau times 0.5, 1 and 2 within 4 binomial sigma of exp(-t / (gamma tau)); with dilation off, of exp(-t / tau). Every decay conserves energy and momentum within 1e-12 relative, and each muon's invariant mass is m_mu within 1e-12 relative.
- **P7, the ledger on the escaped population.** The idealized nozzle of section 5 (central geometry), 1e4 pi+, followed until none is left. (a) The ledger's mdot, M and kinetic power equal the population's own escape tallies within 1e-13 relative. (b) Decay off: with P_av the born kinetic power, wall heat the absorbed kinetic power and storage zero, the residual within 1e-10 of P_av. (c) The device-side thrust (source, coil and walls) equals the ledger's F within 1e-10 of the born summed |p|. (d) Decay on: with the decays' released kinetic energy in P_av and the neutrinos' energy flow in the radiated line, the residual within 1e-10 of P_av.

**Added at 22:31 CST, after the first run of P1 to P7 (P4 failed, section 6) and before the checks below were built or run:**
- **P4b, second order in a bounded field.** P4 in P2's bottle instead (the orbit stays trapped, so the field along it stays bounded): the same pion as P2 over 20 gyro-periods at the birth field, at Omega dt = 0.2, 0.1 and 0.05 against Omega dt = 0.2 / 64; the error ratios 0.2 over 0.1 and 0.1 over 0.05 between 3.5 and 4.5. P4 itself stays FAIL as registered.

## 5. The beamed-core case and the blind prediction

Inputs supplied by the lead from the study (the only ones used): an idealized solenoid about 3.8 m long and 1.5 m in radius; peak field about 12 T falling linearly along the axis to zero at the exit; no fringe field outside; annihilation point on the axis; charged pions with mean speed 0.81 c treated as independent particles. The paper itself is not opened and its results are not looked up.

Declared here (the lead does not hold these inputs; 22:15 CST message): the field is the exact linear vacuum field b(z) = B0 (1 - z / L) for 0 <= z <= L and r <= R, zero outside; the annihilation point at z_a on the axis; the back face z = 0 open or absorbing; the side r = R open (no structure is described there); the exit z = L open. The prediction is a table over z_a in {0, L/4, L/2, 3L/4} and over the back face (open, absorbing), and one entry is named the central case with its reason. Particles leaving backward count against the thrust (the lead, 22:15).

Free inputs of the driver (geometry as a free variable): L, R, B0, the exit field B_exit (linear between them), z_a, the face treatments, the pion speed or spectrum, decay on or off.

The band follows LEDGER.md section 5: discretization (Omega dt halved; the particle count's statistical error, as plus and minus 2 standard errors), model (decay on against off), input (L, R and B0 at the stated values' last digits: 3.7 and 3.9 m, 1.4 and 1.6 m, 11.5 and 12.5 T; the pion spectrum, monoenergetic against a synthetic spread). Any spectrum not supplied is labelled synthetic.

## 6. Results

**C0 to C5: PASS** (29 November 2026, about 22:21 CST, backhouse, gcc 13 Release, 0 warnings, tree on the RAM disk /dev/shm/n29_antimatter; all measured; output in antimatter/field_checks_2026-11-29.txt).

| Check | Measured | Bar |
|---|---|---|
| C0 K(0.5), E(0.5) | 2.2e-16, 2.2e-16 | 1e-14 |
| C0 Legendre's relation, worst of 200 m | 1.8e-15 | 1e-13 |
| C1 loop B_z at r = 0 | 0 | 1e-14 |
| C1 loop B_z at r = 1e-7 a (elliptic path) | 7.6e-15 | 1e-12 |
| C1 loop B_r at r = 1e-7 a against the paraxial value | 1.9e-14 | 1e-10 |
| C1 solenoid, N = 400 loops | 3.3e-6 | 1e-4 |
| C1 solenoid error ratio, N = 100 over 200 | 4.0001 | 3.5 to 4.5 |
| C2 B_r = -dA/dz, B_z = (1/r) d(r A)/dr, worst of 1,000 | 6.7e-9, 7.2e-9 | 1e-7 |
| C3 div B, worst of 1,000 | 1.2e-8 | 1e-7 |
| C4 dipole limit at 100 a | 1.0e-4 | 1e-3 |
| C4 error ratio, 100 a over 200 a | 3.9999 | 3.5 to 4.5 |
| C5 two loops' forces, equal and opposite (4.187e5 N, repelling) | 1.4e-16 | 1e-12 |

**P1 to P7: 12 of 14 pass; P4 and P7a FAIL as registered; P4b, registered after P4's failure, PASSES** (backhouse, gcc 13 Release, 0 warnings, one thread, about 22:29 and 22:33 CST; all measured unless labelled; output in antimatter/particle_checks_2026-11-29.txt).

| Check | Measured | Bar | |
|---|---|---|---|
| P1 positions on the analytic gyro-circle (r_g 0.3215 m, orbit through the axis every period) | 9.3e-15 | 1e-10 | PASS |
| P1 phase per step against 2 atan(Omega dt / 2) | 8.4e-14 | 1e-10 | PASS |
| P1 period error (predicted 8.333e-6) | 8.333e-6 | 1e-4, and within 1% of the prediction (6.7e-6 off) | PASS |
| P2 largest change of gamma - 1 over 1e6 steps (trapped: z within +-0.122 m) | 4.1e-14 | 1e-10 | PASS |
| P3 turning point 16.666771 m against 16.666667 m | 6.3e-6 | 1e-2 | PASS |
| P3 magnetic moment's largest excursion | 3.1e-6 | 1e-2 | PASS |
| P3 p_z back at z = 0, against minus its start | 9.1e-4 | 1e-2 | PASS |
| P4 error ratios (three-loop field) | 0.874, 0.854 | 3.5 to 4.5 | FAIL |
| P4b error ratios (the bottle; errors 4.49e-2, 1.14e-2, 2.84e-3 m) | 3.956, 4.005 (derived from the errors) | 3.5 to 4.5 | PASS |
| P5a all faces open: net axial momentum, of sum abs(p) | 0 | 1e-14 | PASS |
| P5b back face absorbing: eta_n 0.250046 against 1/4 | 4.6e-5 (0.07 sigma) | 2.6e-3 (4 sigma) | PASS |
| P5c device-side thrust against the ledger's F | 8.4e-16 | 1e-12 | PASS |
| P6 survival at 0.5, 1, 2 gamma tau, dilation on and off (six) | all within 1.6 sigma | 4 sigma | PASS |
| P6 decays conserve momentum, energy; the muon's invariant mass | 2.4e-16, 4.0e-16, 1.8e-14 | 1e-12 | PASS |
| P7a ledger mdot, M, kinetic power against the tallies | 0, 0, 2.5e-13 | 1e-13 | FAIL |
| P7b decay off: residual, of P_av | 2.5e-13 | 1e-10 | PASS |
| P7c device-side thrust against the ledger's F | 6.2e-16 | 1e-10 | PASS |
| P7d decay on: residual (neutrinos 9.3% of P_av in the radiated line) | 2.4e-13 | 1e-10 | PASS |

The two failures:
- **P4.** The position errors are about 100 m and do not fall with the step. The pion (r_g about 1.6 m in 0.35 T at birth, derived) leaves the three loops' region, and over the 20 periods (9.5e-7 s) it travels about 230 m (derived), so the endpoint is set by its exit direction; that direction depends on the steps taken near the wires, where the field and Omega dt grow without bound. This is the check's design, not the pusher's order: P4b, the same comparison on an orbit that stays in a bounded field, gives ratios 3.956 and 4.005. P4 stays FAIL as registered.
- **P7a.** The 2.5e-13 is in the kinetic power alone (mdot and M agree exactly). The tallies add 10,000 identical terms (monoenergetic pions, |u| kept by the rotation; the born and escaped tallies agree to 0), while the ledger adds per-element terms through its split formula. Naive summation of 10,000 equal terms rounds systematically, up to (N - 1) eps = 1.1e-12 (derived), so a round-off bar of 1e-13 was too tight for this sum; not demonstrated by a compensated sum yet. P7b, which closes the same energy against the born energy to 2.5e-13, shows no energy is lost or made.

**L6: (b), (c), (d) and (e) PASS; (a) FAILS as registered** (LEDGER.md section 7).

**An unregistered consistency (derived, not a pre-registered check).** In the table below, the fraction leaving by the open back is the adiabatic loss cone of the mirror between the birth point and the peak: (1 - sqrt(1 - B(z_a) / B0)) / 2 = 0.5, 0.25, 0.1464 and 0.0670 for z_a = 0, L/4, L/2, 3L/4 (derived); measured 0.5004, 0.2508, 0.1485, 0.0697 (within 2.2 standard errors of a paired draw).

## 7. The blind prediction (beamed-core case)

Run 29 November 2026, 22:31 to 22:33 CST, on backhouse (one thread, 40,000 pi+ per entry, the same random draws in every entry; all measured); source as committed in ce904fb; output in antimatter/beamed_core_2026-11-29.txt. The paper has not been opened and none of its result values has been looked up. The pions are the brief's: every pion at beta = 0.81 (the brief's mean speed taken as every pion's; the spread entry is synthetic). Decay on (pi -> mu nu with time dilation; muons stable).

**Nozzle efficiency eta_n** (escaped charged axial momentum over the born pions' summed |p|; backward escapes count against it):

| Annihilation point z_a | Back face open | Back face absorbing |
|---|---|---|
| 0 (at the 12 T peak) | **0.197 +- 0.004** (central) | 0.447 +- 0.002 |
| L/4 = 0.95 m | 0.511 +- 0.003 | 0.663 +- 0.002 |
| L/2 = 1.90 m | 0.659 +- 0.003 | 0.751 +- 0.002 |
| 3L/4 = 2.85 m | 0.769 +- 0.002 | 0.812 +- 0.001 |

(+- one statistical standard error, treating the antithetic pairs as independent, so conservative.)

**Central entry: z_a = 0 with the back face open, eta_n = 0.197, band [0.189, 0.247]** by LEDGER.md's rule. Why this entry: it is the literal reading of the inputs. The field is described from its peak to the exit, so the only distinguished point upstream of the exit is the peak itself, at the upstream end; "no fringe field outside" leaves nothing behind it to reflect or stop the pions going backward; and in a Geant4 geometry a particle leaving the solenoid's volume backward simply leaves, which the lead's rule counts against the thrust. If the study placed the annihilation point downstream of the peak, or closed the back, the matching row of the table is the prediction for it: the whole table is pre-registered here, not only the central entry.

The central entry's band (deviations of eta_n; the same draws in every run):

| Source | Class | Ends | Deviations |
|---|---|---|---|
| step | discretization | Omega dt 0.025, 0.1 | +0.00001, 0.00000 |
| pion count | discretization | -2, +2 standard errors | -0.0073, +0.0073 |
| decay | model | off | +0.0396 |
| length | input | 3.7, 3.9 m | +0.0007, -0.0007 |
| radius | input | 1.4, 1.6 m | 0.0000, 0.0000 |
| peak field | input | 11.5, 12.5 T | -0.0002, -0.0001 |
| speed spread | input | synthetic, beta uniform with sd 0.08 | +0.0027 |

Band [0.1885, 0.2471] (quadrature 0.0074 below, 0.0403 above). The central entry's ledger: thrust ratio 0.220, eta 0.066, axial fraction of the escaped 0.205, transverse 31.5% and non-uniform 54.2% of P_av, neutrinos 9.3%, residual 3e-13 of P_av.

What the numbers say, physically. At 12 T the pions' gyroradius is about 5 cm (derived: 192.8 MeV/c at 90 degrees), 30 times smaller than the bore, so they follow the field lines; as the field falls to zero at the exit their perpendicular momentum turns into axial momentum (the magnetic moment's invariance), and of the pions that leave forward almost all their momentum is axial (axial fraction of the escaped 0.97 with the back absorbing at z_a = 0). So eta_n is set by where the pions are born relative to the peak (the loss cone of the mirror behind them), by what happens to those that go backward, and by the 9% of the energy the neutrinos take; the field's exact length, radius and strength move it by less than 0.001 across the stated brackets. The input that matters most, the annihilation point's position, is the one the brief does not give.

Not modelled (and so not in the band): any material (the solenoid's windings, structure), the pions' own fields, neutral pions and gammas, pi- (the same field gives pi- the mirror image orbit and the same eta_n in an axisymmetric field, guessed), muon decay, a field with fringes or built from coils.

## 8. Deposition into the medium, and one container with the spray (designed 22:40 CST; code not built)

The lead's next items (22:38): the corrections section 6 names, with amended checks registered first; the products' energy deposited into the medium through `Flow::exchange`, the spray's interface; and how this population and the spray's parcels become one container. Everything in this section was written before its code existed. The code is on the worktree branch only, and stays NOT BUILT until backhouse's all-clear.

**Deposition model (declared).** A charged particle inside a `Flow`'s mesh loses kinetic energy at the Bethe mean rate (PDG, *Passage of particles through matter*, eq. 34.5, with no density-effect or shell corrections): -dE/dx = K z^2 (Z/A) rho (1 / beta^2) [ln(2 m_e c^2 beta^2 gamma^2 W_max / I^2) / 2 - beta^2], with K = 0.307075 MeV cm^2/mol and W_max = 2 m_e c^2 beta^2 gamma^2 / (1 + 2 gamma m_e / M + (m_e / M)^2). The cell's Z/A and I come from its mass fractions: each species' atoms (H, He, C, N, O, Ar) with I of 19.2, 41.8, 78.0, 82.0, 95.0 and 188.0 eV per atom, combined by Bragg's rule (ln I weighted by electrons). A medium without species names (the calorically perfect gas) takes a declared Z/A and I. Over a step the loss is the rate at the step's end position times the path |v| dt; the momentum falls along the particle's direction with the energy. Below beta gamma = 0.1, where the formula fails, the particle is stopped: its remaining kinetic energy and momentum are deposited and it is removed (its rest energy and decay at rest are not followed; tallied as stopped). The lost energy, and the lost momentum's axial and radial parts in the particle's meridional plane, go to the cell through `Flow::exchange` (stride ns + 3, no mass), at the end of each `advance`, as the spray does. The azimuthal part has no place in a swirl-free gas: its energy is still deposited, and its magnitude is tallied, as the spray's droppedSwirl. No multiple scattering, no delta rays leaving the cell, no straggling: mean loss only.

**Accounting.** The population's energy identity gains the deposited line: born kinetic + decays' release = escaped + absorbed + radiated + in flight + deposited. For a particles-only ledger, `efflux` books the deposited energy as storage (it stays inside the control volume, in the medium); a combined ledger of gas rings and particles takes the gas's own storage instead and must not add the deposition again.

**Checks, pre-registered (22:40 CST):**
- **P7e, P7a's diagnosis.** In P7's decay-off run, the escaped kinetic energy summed from the escape records with a compensated (Neumaier) sum, once by the tally's formula and once by the ledger's split formula: the two within 1e-14 relative of each other, and the naive tally sum's distance from its compensated sum at least half of P7a's 2.5e-13. If both hold, P7a's failure is summation round-off over 10,000 equal terms. P7a stays FAIL as registered.
- **D1, conservation through the exchange.** The default `Definition` (the 0.6 m cosine nozzle, 160 x 24), the calorically perfect gas set uniform at rest at rho = 100 kg/m^3 and p = 1e7 Pa (no gas step is taken), declared Z/A = 0.49919 mol/g and I = 85.7 eV (air, PDG), no field: 1,000 pi+ of weight 1e11 born on the axis at z = 0.05 m moving along +z at beta = 0.5. Pass: after the run, the Flow's booked exchanged energy and axial momentum equal the population's deposited energy and momentum within 1e-12 relative; the gas's total energy rose by the deposited energy within 1e-12 relative; the population's energy identity closes within 1e-12 of the born kinetic energy.
- **D2, the range.** The same with one pion and dt set so the first step loses 0.1% of its kinetic energy: the path length at which it stops within 1% of the continuous-slowing-down range from beta gamma = 0.577 (beta 0.5) to 0.1, integrated by Simpson's rule on 2,000 intervals of the same Bethe function (a check of the stepping against the model, not of the model).
- **D3, no medium, no change.** With stopping off and a `Flow` attached, P7's decay-off tallies are bit for bit those without a `Flow`.
- A check of the Bethe values against PDG's tables (for example the minimum of the mass stopping power in hydrogen and oxygen gas) is the next model check, and is not registered tonight because the tabulated values have not been read.

**One container with the spray (a plan, not done).** What the two populations already share: a weight per macro-particle (the parcel's count), a private splitmix64 stream, running tallies of what came in, what went to the medium, what left and what the walls took, and the exchange with the gas through `Flow::exchange` in the same layout. What differs is the state each model carries (diameter, temperature, breakup clocks against rest mass, charge, proper age) and the force and exchange over a step (drag, evaporation and implicit loads against the Lorentz force, decay and stopping). The container is therefore one array of the shared kinematic state with a model per kind:
1. The shared state: Cartesian position and momentum per rest mass u (for a drop u = v; the spray's meridional (z, r, u_z, u_r, u_t) is the same state with the azimuth set to 0, so Cartesian is the superset), weight, stream, cell, owning AMR level and AMR clock phase.
2. The shared machinery, taken from the spray (which already has it on AMR): locating a cell on the finest mesh and its owner, the AMR ownership and clock, the redo snapshot, checkpointing, packing deposits for `Flow::exchange`, the walls' and faces' accounting, and the efflux as ledger elements (the spray's outflow becomes ledger elements the same way as escaped particles).
3. Per kind, a model that advances its members across a step and returns their deposits: the drop model (the spray's present integrator, unchanged) and the charged-particle model (the Boris step, decay, stopping).
4. Order of work: (a) move the spray's locate, owner and exchange packing into a shared helper with no change in behaviour, judged by the spray's checks printing the same lines; (b) the energetic population adopts it and gains AMR ownership; (c) both emit ledger elements through one `efflux`; (d) one container with the two models, after the spray worker's present changes have landed, so as not to edit spray.cpp under them.

## 9. A field built from coils, as a sensitivity after the prediction (registered 22:46 CST; code not built)

Section 7's prediction uses the idealized field the brief describes (no fringe). Real coils cannot make that field: B_z cannot jump to zero at the ends. To see how much the idealization matters, the same case runs in the field of real loops fitted to the same axial profile. This comes after the prediction and does not change its band; it is reported beside it.
- **C6, the fit.** `Coils::fitAxial`: 48 loops of radius 1.6 m (just outside the 1.5 m bore) at equal spacing from z = -1.2 m to 4.0 m; their currents by least squares, with a Tikhonov weight of 1e-6 times the normal matrix's largest diagonal, to b(z) = 12 (1 - z / 3.8) T at 191 points on the axis in [0, 3.8] m. Pass: the largest on-axis deviation over [0.2, 3.6] m at most 2% of 12 T; the solved currents satisfy the normal equations within 1e-8 relative. The on-axis field at z = -0.5, 0, 3.8 and 4.5 m is printed (the fringes).
- **B1, the central entry in the fitted field** (a measurement, no bar): z_a = 0, the faces as the central entry (0 <= z <= 3.8 m, r <= 1.5 m, all open), the fringe fields included inside the control volume, decay on. Amended at 22:46 CST, before any of it was built or run: the fitted field evaluates 48 loops per step, so B1 takes 4,000 draws, run in both fields on the same draws, and prints the paired difference.

## 10. Results of sections 8 and 9 (measured on backhouse after the disk repair, 22:58 to 23:00 CST)

All built with 0 warnings and run one at a time on one thread; output in antimatter/run_2026-11-29_2258.txt. Every earlier line printed identically (C0 to C5, P1 to P7, L1 to L6, and the beamed-core table, central ledger and band), so neither the deposition code nor the ledger's split into sums and lines moved a digit.

| Check | Measured | Bar | |
|---|---|---|---|
| P7e compensated sums by the two formulas | 0 | 1e-14 | PASS |
| P7e the naive tally sum's drift from its compensated sum | 2.52e-13 | at least 1.26e-13 | PASS |
| D1 Flow's exchanged energy, axial momentum against the deposited | 1.8e-14, 2.4e-13 | 1e-12 | PASS |
| D1 the gas's energy rise against the deposited (345.9 J) | 4.5e-14 | 1e-12 | PASS |
| D1 the population's energy identity with deposition | 3.9e-14 | 1e-12 | PASS |
| D2 path to stopping 0.250652 m against the CSDA range 0.250204 m | 1.8e-3 | 1e-2 | PASS |
| D3 a Flow attached, stopping off: tallies bit for bit | identical | identical | PASS |
| C6 the fit's largest on-axis deviation over [0.2, 3.6] m, of 12 T | 6.8e-4 | 2e-2 | PASS |
| C6 the normal equations' residual | 1.8e-16 | 1e-8 | PASS |

P7a's failure is therefore explained, as P7e set out to show. Both formulas give the same compensated sum to the last bit, and the tally's naive sum of 10,000 equal terms is the one that drifts, by 2.5e-13. P7a stays FAIL as registered; its bar should have been the naive sum's bound, N eps.

D1's 1,000 pions (21.59 MeV, Bethe loss 49.26 MeV/m at 100 kg/m^3, declared air Z/A and I) all stopped inside the duct, and 14,000 of their steps lost more than 5% of their kinetic energy (the last steps before stopping, where the loss rate rises as 1 / beta^2). The Bethe values themselves are not yet checked against PDG's tables (section 8).

**B1 (a measurement, no bar).** The fitted coils reproduce the profile to 6.8e-4 of 12 T over [0.2, 3.6] m. Outside it they have fringes: 11.99 T at z = 0, 13.14 T at z = -0.5 m behind the annihilation point (the fit's free region rises behind the peak), 0.019 T at the exit and -1.05 T at 4.5 m beyond it. On the same 4,000 draws, eta_n is 0.19881 in the fitted field against 0.19889 in the idealized one, a difference of -0.00008. Read with care: the central entry's control volume starts at z = 0 with the back face open, so a pion crossing z = 0 backward is booked as escaped before it can meet the field behind. B1 therefore tests the field's shape and fringe inside the nozzle and at the exit, and finds them negligible, but not a mirror behind the annihilation point. That would need the control volume extended behind z = 0, which is a change of the declared case, not of the field.

## 11. The mirror rows: the fitted coils' own field behind the annihilation point (registered 29 November 2026, committed in 64a9fa1 at 23:10 CST, first written here as 23:15 by mistake; worker "compare")

Written before the code that runs these rows exists, and before any of them is run. The paper (Keane and Zhang, arXiv:1205.2281) has not been opened by this worker, and none of its result values has been looked up or read in any summary. Nothing in this section uses a value from it beyond section 5's brief.

**Why.** Every row of section 7 has its back face at z = 0 or the field cut to zero there, and B1 (section 10) started its control volume at z = 0 too. So no case yet lets the field behind the annihilation point turn backward-going pions around. In the fitted coils' field (C6) the field keeps rising behind z = 0 (13.14 T at z = -0.5 m, measured in section 10): a pion born downstream of the true peak and going backward climbs a converging field, and unless it lies inside the loss cone it reflects and leaves forward. The rows below measure that.

**The case (case M).**
- Field: `Coils::fitAxial` as in C6 and B1, with the fit redone whenever an input below moves the target: 48 loops of radius R + 0.1 m at equal spacing from z_c = -1.2 m to L + 0.2 m, currents by least squares with a Tikhonov weight of 1e-6 to b(z) = B0 (1 - z / L) at 191 axis points in [0, L]. The whole field is used, fringes included, with no cut. Where the field peaks behind z = 0, and how high, is set by the fit's free region (the loops behind z = 0 have no target there), not by the brief: it is a design choice, bracketed below.
- Control volume: z from z_min = -5.0 m to z_max = L, r <= R; all three faces open. z_min lies 3.8 m behind the last loop, where the on-axis field has fallen to a few per cent of its peak (guessed from a solenoid's end field; the run prints it), so a backward escape is booked with nearly its momentum at infinity. Beyond the exit face the fitted field's reversed fringe (-1.05 T at 4.5 m, section 10) is not followed, as in B1.
- Rows: the annihilation point on the axis at z_a = 0, L/4, L/2 and 3L/4, all downstream of the field's maximum (which lies behind z = 0). Every pion pi+ at beta = 0.81, 40,000 per row as antithetic pairs, the same seed and draws as section 7; decay on (pi -> mu nu with time dilation, muons stable); Omega dt 0.05 at 12 T. L = 3.8 m, R = 1.5 m, B0 = 12 T.
- Named central mirror entry: z_a = 0, the same declared point as section 7's central entry, now with the coils' own field behind it.

**The field tabulated (the fitted field is slow: 48 loops per evaluation).** B_r, B_z and A_theta of the fitted coils sampled on a uniform (r, z) grid of spacing 0.01 m over r in [0, R + 0.05] and z in [-8.05, L + 0.05] m, read by bilinear interpolation; outside the grid, the direct sum. Bilinear interpolation is exact for B_r's leading term (linear in r). Two checks, judged before any row is reported:
- **T1, the table against the direct sum.** 2,000 random points with r in [0, R] and z in [-8, L]: the largest |B_tab - B_direct| at most 1e-3 of B0. (The interpolation error is about h^2 |B''| / 8; at the bore's edge, 0.1 m from the wires, about 4e-4 of B0, derived roughly.)
- **T2, the table in a run.** The z_a = L/2 row on its first 4,000 draws, run in the tabulated field and in the direct one: the paired difference of eta_n at most 0.003 (guessed: about one standard error of a 40,000-pion row).

**Printed per row.** eta_n with its standard error (section 7's), the thrust ratio, eta, the axial fraction, the fractions leaving by the back, the exit and the side (the side split into behind z = 0 and ahead of it), and the adiabatic loss-cone fraction (1 - sqrt(1 - B(z_a) / B_max)) / 2 from the direct on-axis field, B_max its largest value on the axis between z_min and z_a (sampled every 1 mm). Also the on-axis field at z = -8, -5, -3, -1.5, -1.2, -0.5, 0, L/2 and L, and the maximum with its position.

**The band, for every row** (LEDGER.md section 5, the entries of section 7 plus two that belong to this case; the same draws in every run):

| Source | Class | Ends |
|---|---|---|
| step | discretization | Omega dt 0.025, 0.1 |
| pion count | discretization | -2, +2 standard errors |
| decay | model | off |
| back face (efflux booked at a finite face, not at infinity) | model | z_min = -3.0, -8.0 m |
| length | input | 3.7, 3.9 m (refit) |
| radius | input | 1.4, 1.6 m (loops at R + 0.1 m; refit) |
| peak field | input | 11.5, 12.5 T (refit) |
| speed spread | input | synthetic, beta uniform with sd 0.08 |
| coils' start behind the peak (sets the mirror ratio) | input | z_c = -0.6, -1.8 m (refit; guessed bracket, not from the brief) |

The bands are computed in the order z_a = 0, L/4, L/2, 3L/4; a row whose band is not run by the night's stop is reported with its standard error only, and says so.

**M1, a consistency of the case's physics (not of the prediction).** On each row's decay-off run, the fraction leaving backward (by the back face, plus by the side behind z = 0) within 4 standard errors of the loss-cone fraction, the standard error sqrt(q (1 - q) / N_pairs) / 2 with q twice the fraction (one member of each antithetic pair goes backward). A failure means the pions do not follow the adiabatic mirror, and is reported as such.

**Expected, derived roughly before the run (not a bar).** With decay off, a pion that leaves forward carries about 0.97 of its |p| axially (section 7), and one that passes the mirror leaves backward almost fully axial in the weak field behind the coils, so eta_n is about 0.97 (1 - f) - 0.98 f with f the loss-cone fraction. If B_max is about 13.2 T: f is about 0.35 at z_a = 0, giving eta_n about 0.29 with decay off and, less section 7's decay effect (0.04), about 0.25 with decay on. At z_a = L/4, f is about 0.22 and eta_n about 0.50 with decay on. These are guesses from the guiding-centre picture, written down so the run can disagree with them.

## 12. Results of section 11: the mirror rows (measured on backhouse, 23:13 to 23:21 CST)

Built from 3b85628 with 0 warnings (gcc 13 Release, RAM disk /dev/shm/n29_compare), run as `crucible_beamed_core mirror checks 0 0.25 0.5 0.75`, one thread, ssh attached throughout; output in antimatter/mirror_2026-11-29.txt. All values measured unless labelled. The paper still not opened.

**The field.** The fitted coils' on-axis field peaks at 13.216 T at z = -0.634 m, behind the declared peak (11.994 T at z = 0); it is 11.75 T at the first loop (z = -1.2 m), 10.01 T at -1.5 m, 2.81 T at -3.0 m, 0.645 T at the back face (-5.0 m) and 0.152 T at -8.0 m. So the mirror behind z = 0 has a ratio of 13.216 / 11.994 = 1.102 (derived), set by the fit's free region.

| Check | Measured | Bar | |
|---|---|---|---|
| T1 table against the direct sum, worst of 2,000 points, of B0 | 4.4e-4 | 1e-3 | PASS |
| T2 eta_n, tabulated minus direct, z_a = L/2, the same 4,000 draws | -0.00000 (0.64975 in both) | 0.003 | PASS |
| M1 z_a = 0: left backward, decay off, against the loss cone | 0.3479 against 0.3480 (0.0 SE) | 4 SE | PASS |
| M1 z_a = L/4 | 0.2188 against 0.2176 (0.7 SE) | 4 SE | PASS |
| M1 z_a = L/2 | 0.1320 against 0.1305 (1.0 SE) | 4 SE | PASS |
| M1 z_a = 3L/4 | 0.0624 against 0.0603 (1.8 SE) | 4 SE | PASS |

**The mirror rows** (fitted coils, back face at -5.0 m, all faces open, decay on, 40,000 pi+ at beta 0.81; +- one standard error as section 7), beside section 7's back-open rows (idealized field, back face at z = 0):

| z_a | Section 7, back open | Mirror row eta_n | Band (LEDGER.md rule) | Left backward | Loss cone (decay off M1) |
|---|---|---|---|---|---|
| 0 (central mirror entry) | 0.197 +- 0.004 | **0.2648 +- 0.0043** | **[0.1721, 0.3555]** | 0.3487 | 0.3480 |
| L/4 = 0.95 m | 0.511 +- 0.003 | **0.4959 +- 0.0037** | [0.4569, 0.5693] | 0.2188 | 0.2176 |
| L/2 = 1.90 m | 0.659 +- 0.003 | **0.6483 +- 0.0031** | [0.6191, 0.7088] | 0.1322 | 0.1305 |
| 3L/4 = 2.85 m | 0.769 +- 0.002 | **0.7613 +- 0.0022** | [0.7416, 0.8083] | 0.0628 | 0.0603 |

The bands' entries (deviations of eta_n; the same draws in every run):

| Source | z_a = 0 | L/4 | L/2 | 3L/4 |
|---|---|---|---|---|
| step (Omega dt 0.025, 0.1) | +0.00003, 0.00000 | -0.00003, -0.00013 | 0.00000, -0.00011 | +0.00002, -0.00016 |
| pion count (2 SE) | -+0.00858 | -+0.00743 | -+0.00610 | -+0.00446 |
| decay off | +0.02601 | +0.03947 | +0.04131 | +0.03594 |
| back face -3.0, -8.0 m | +0.00774, +0.00639 | +0.00472, +0.00347 | +0.00267, +0.00166 | +0.00132, +0.00069 |
| length 3.7, 3.9 m (z_a the same fraction of L) | +0.00495, -0.00556 | +0.00294, -0.00284 | +0.00124, -0.00189 | +0.00039, -0.00019 |
| radius 1.4, 1.6 m (loops at R + 0.1) | -0.00765, +0.00296 | -0.00335, +0.00165 | -0.00202, +0.00051 | -0.00059, -0.00014 |
| peak field 11.5, 12.5 T | -0.00058, -0.00050 | +0.00006, +0.00166 | -0.00181, -0.00041 | -0.00114, +0.00138 |
| speed spread (synthetic) | +0.00360 | -0.00062 | -0.00304 | -0.00788 |
| coils' start -0.6, -1.8 m | -0.07033, +0.03688 | -0.02463, +0.01552 | -0.01421, +0.00868 | -0.00530, +0.00345 |

**What the numbers say, physically.**
- At z_a = 0 the coils' own field behind the annihilation point turns part of the backward half around. In section 7 every backward pion left (0.50 by the back); here 0.349 leave, which is the loss cone of the 1.102 mirror to 0.0 standard errors (M1). The reflected pions leave forward and nearly axial, so eta_n rises from 0.197 to 0.265 (+0.068). The rough guess written before the run was 0.25.
- Downstream (z_a = L/4 to 3L/4) a mirror was already there in section 7 (the idealized field's 12 T at z = 0). The coils' higher peak shrinks the loss cone a little (0.25 to 0.218 at L/4), but the pions that pass it now run on into the weak field behind the coils and leave nearly fully axial, so each counts more against the thrust than in section 7, where it was booked at z = 0 inside 12 T with part of its momentum still perpendicular. The two effects nearly cancel: eta_n is 0.015, 0.011 and 0.008 lower than section 7's rows.
- The field's length, radius and strength move eta_n by less than 0.008 at every row. What moves it is the field behind the annihilation point: starting the coils at -0.6 m instead of -1.2 m lowers the mirror (back fraction 0.389) and eta_n by 0.070 at z_a = 0; starting them at -1.8 m raises it by 0.037. The brief does not give this, so it is a design input of the case, and it dominates the central mirror entry's band.
- Both ends of the back face's bracket raise eta_n. At -3.0 m the backward escapes are booked in 2.8 T, still partly perpendicular. At -8.0 m more of the backward pions decay before they leave; the neutrino's share of their backward momentum is not charged efflux, so eta_n (charged only) rises while the thrust ratio (neutrinos in F) falls, 0.2614 to 0.2569 at z_a = 0 (measured; the mechanism is a reading of those two lines, not traced).
- Decay costs 0.026 to 0.041 of eta_n, as in section 7 (0.040 at its central entry).

These rows are registered and blind, like section 7's: nothing in them was chosen or changed after a value was seen, and the paper was not opened before they were committed.

## 13. The comparison with the paper (after sections 7 and 12 were committed)

In ANTIMATTER_COMPARISON.md. The paper's geometry (L_annih 75% from the strong end, the same linear field with no fringe, 3.8 m by 1.5 m, an open forward end) is section 7's z_a = 3L/4 back-open row: predicted 0.769 +- 0.002 against about 0.855 published, a miss of -0.086 outside every band registered there. Runs after the reading, labelled not blind, put the paper's moving source (a 10 MeV antiproton) at +0.031 of it; the rest is unexplained.

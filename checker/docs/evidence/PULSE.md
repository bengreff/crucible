# The pulsed regime, first piece: the shared ledger over a pulse, and a declared supplied pulse

Started 29 November 2026, 22:50 CST (worker "antimatter", at the lead's request). TECHNICAL_PLAN.md, *Dated plan to January*, row P: "a declared supplied pulse (mass, species, energy partition; from a published source, or labelled synthetic) expands through a pulsed magnetic nozzle; integrated impulse per pulse and coupling efficiency with the coil energy in the budget".

This file defines the pulse ledger and the supplied pulse, and registers their checks before the code exists. The code (additive in core/ledger.*) is on the antimatter worker's branch and is NOT BUILT tonight, because backhouse is off limits for its disk repair. Results go in section 6 once measured.

## 1. What is shared with the steady ledger

Everything except the time integral. The control volume, the efflux elements, the dead-state rule, the loss lines and their definitions, the relativistic option, and the band rule (LEDGER.md sections 2, 3, 5) are unchanged. A steady run reports rates averaged over a sample period. A pulse reports totals over a window [t0, t1] that covers the whole pulse: each line is the time integral of the same rate, so masses are in kg, impulses in N s and every loss line is an energy per pulse in J.

In code, the steady `evaluate` becomes two steps: the element sums (mass flow, momentum flow, pressure force, the three enthalpy flows, transverse and axial kinetic power, scalar momentum flow), then the lines formed from them. The pulse accumulator adds each step's element sums times dt and forms the lines from the totals with the same function. So the arithmetic of every line is the steady ledger's, and the only new operation is the sum over steps.

## 2. The pulse ledger

Totals over the window, with sums over the steps n and the elements e of each step:
- expelled mass m = sum dm dt; momentum impulse I_M = sum dm u_z dt; pressure impulse sum p dA dt; **impulse** I = I_M + the pressure impulse (+ the radiated impulse with relativistic elements);
- the loss lines as energies: unmixed, bound, thermal (sum dm h dt), transverse (sum dm u_t^2 / 2 dt), **non-uniform** (sum dm u_z^2 / 2 dt - I_M^2 / (2 m)), wall heat (sum of the wall heat flow times dt), storage (the energy still inside at t1 less that at t0, given by the regime), pressure credit (I^2 / (2 m) - I_M^2 / (2 m));
- **jet energy** I^2 / (2 m), and the effective exhaust speed c = I / m (Isp = c / g0);
- **the coil's lines**: the energy the coil's driver puts into the medium and field over the window, and the energy it takes back, each as its own line in J (the sums of the positive and negative parts of the coil's power times dt). With a prescribed coil current these are the work of the applied field's force on the medium as the regime books it (section 5);
- **available energy** E = E_pulse + E_coil,in - E_coil,out, with E_pulse the supplied pulse's energy above its dead state (section 4);
- **efficiency** eta = I^2 / (2 m E) = (jet energy) / E. For a steady efflux held for a time T, every total is the rate times T, so eta is the steady eta: the same definition. The **coupling efficiency** I^2 / (2 m E_pulse), against the pulse's own energy alone, is printed beside it;
- residual = E - jet energy - (the seven losses) + credit, as in the steady ledger.

The non-uniform line now also carries the cost of an exhaust speed that changes during the pulse: two equal masses leaving at u1 and then at u2 give a non-uniform energy of (m / 8) (u1 - u2)^2 (derived), which a steady ledger at either speed would not show.

## 3. The supplied pulse (declared)

`ledger::Pulse`: a uniform sphere of radius a centred on the axis at z0, of mass M of one working gas, its energy split into thermal E_th, directed E_dir and ionization E_ion, with a label ("synthetic" unless it names a published source). Tonight's gas is the calorically perfect gas of the mesh's `Definition` (gamma, R); a species medium is the next step.
- The directed part is a self-similar expansion u = U s / a from the centre (s the distance from it), so its axial and radial components are U (z - z0) / a and U r / a; for the continuous sphere E_dir = 3 M U^2 / 10 (derived).
- On the mesh, each cell's fraction of volume inside the sphere is taken from n x n sub-cells weighted by r (n = 8 by default). The cell's pulse density is M f / (sum of f V), so the mesh holds exactly M. The cell takes the mass-weighted mixture of pulse and background in density, momentum and pressure. U is then scaled so the mesh's directed kinetic energy is exactly E_dir, and the pulse pressure so its internal energy is exactly E_th.
- **The background.** MHD cannot hold a vacuum, and an unreported floor would be a hidden assumption (TECHNICAL_PLAN section 5). The background's density and pressure are declared inputs, reported with the state, and the background's own mass and energy are reported. The pulse's energies above are the pulse's alone: the background's internal energy is subtracted when E_th is set.
- **Ionization.** The working gas has no ionization model yet, so E_ion never enters the flow. It is held as frozen ionization and booked in the pulse ledger's bound line in proportion to the expelled mass, E_ion min(1, m / M), with the rest in storage. That is exact only if the expelled mass is the pulse's own; a passive tracer of the pulse's material (section 5) makes it exact.
- The state is what `Mhd::setInitialState` takes: per-cell primitives (rho, u_z, u_r, p), swirl 0, b_theta 0, and no induced flux (the pulse is unmagnetized at t0; the coil field threads it).

## 4. The available energy

E_pulse = E_th + E_dir + E_ion: the supplied pulse's energy above its dead state. For a perfect gas the dead state is that gas at T = 0 at rest, so E_th is all thermal. The background's energy is not part of E_pulse, and its share of the efflux is reported by mass.

## 5. What the pulsed regime needs from core/mhd (core/mhd.* is the mhd worker's; nothing here edits it)

1. Per step, the exit face's elements as rates. `Mhd::ledgerInputs` exists; for a pulse, call it every step and pass it to the accumulator with the step's dt.
2. **The coil's power per step** [W]: the rate at which the applied field's circuit gives energy to the medium and the induced field, positive in, negative out, booked consistently with the mhd step's energy budget (the work of the J1 x b0 force on the gas and the rate of change of the interaction energy, as that worker's split defines them). The accumulator sums its positive and negative parts into the coil's two lines.
3. The energy inside at t0 and t1 (gas plus induced field, `Measurements::energy` and `Field::magneticEnergy`) for the storage line, and the wall heat per step if walls take any.
4. Optionally, a passive tracer of the pulse's material, so that the expelled pulse mass, and with it the frozen ionization line, is exact rather than proportional.
5. A step that accepts a near-vacuum background at the declared floor, with its admissibility and fallback counts reported (Field::fallbacks exists).

**Amended 29 November, 22:55 CST, to agree with MHD.md section 15 (the mhd worker's side of this interface), before any pulse code is built or run.** Items 2 to 4 above are replaced by:
- **Storage (replaces item 3).** In the MHD step `Measurements::energy` already holds the induced field's energy b1^2 / 2, so adding `Field::magneticEnergy` would count it twice. The energy inside is E (`Measurements::energy`) plus the bound part (the frozen ionization held by the mass inside) plus the interaction energy W = integral of b0 . b1 dV (`Field::interactionEnergy`). The storage line is that sum at t1 less at t0.
- **The coil's power (replaces item 2).** In the split form the Lorentz work u . (J1 x b0) and the Joule heat are exchanges inside E, so the coil exchanges energy only with W. The coil's power per step is dW/dt, taken from the step's W before and after it: P_coil = (W(t + dt) - W(t)) / dt. That is exact for the domain, and misses only the interaction energy beyond the open ends, which is zero once b1 vanishes outside. With a fixed coil current and a pulse that leaves completely, the net coil energy is zero and the two gross lines are what the ledger shows. Because storage includes W, the residual closes.
- **The tracer (replaces item 4).** `ledger::Pulse` also gives the cell-major mass fractions of two species of the same gas, "pulse" and "background", for `Mhd::setInitialState`'s overload with mass fractions (MHD.md section 13, not yet built). With the per-species bound enthalpy MHD.md section 15 item 2 describes (the pulse species carrying E_ion / M), the exit elements hold the frozen ionization themselves. The proportional booking E_ion min(1, m / M) of section 3 is then dropped (`frozenBound` = 0), and that booking is used only without the tracer.
- In section 6, U5 also checks the tracer: the mass fractions sum to 1 in every cell, and the pulse species' mass over the mesh equals M within 1e-12 relative.

## 6. Checks, pre-registered (22:50 CST, before any of the code exists)

- **U1, a top-hat pulse.** A random steady element set (L1's generator, one set) held over a window T = 1e-3 s cut into 1,000 steps of random dt summing to T. Pass: the pulse ledger's mass, impulse and every energy line equal the steady ledger's rate times T, and its eta the steady eta, each within 1e-12 relative of the largest line's scale.
- **U2, a two-speed pulse.** Mass m1 = 2 kg at u1 = 3,000 m/s over the first 0.4 ms, then m2 = 1 kg at u2 = 1,000 m/s over 0.6 ms (one element per step, no pressure, no transverse speed, 100 steps each), with E the kinetic energy expelled. Closed form: I = m1 u1 + m2 u2 = 7,000 N s, non-uniform = m1 m2 (u1 - u2)^2 / (2 (m1 + m2)) = 1.3333e6 J, eta = I^2 / (2 m E) = 1 - non-uniform / E = 0.8596... (derived from E = 9.5e6 J). Pass: each within 1e-12 relative.
- **U3, the identities on accumulated pulses.** 1,000 random pulses of 1 to 50 steps, each step a random set as in L1 with random dt and random coil power of either sign: kinetic energy = momentum energy + non-uniform + transverse, and jet = momentum energy + credit, each within 1e-12 of the scale; non-uniform and transverse never below -1e-12 of the kinetic energy; the residual equals E less the lines within 1e-12; the coil's two lines are each never negative, and E = E_pulse + in - out exactly.
- **U4, the refactor changes nothing.** `crucible_ledger_tests` prints L1 to L6's lines exactly as before the split of `evaluate` into sums and lines (diff against the 22:33 output).
- **U5, the supplied pulse on a mesh.** (Amended at 22:51 CST, before any code: the default `Definition` is the cosine nozzle, whose ring boundaries are not symmetric about z0, so U5 uses its straight duct, `Case::UniformDuct`, radius 0.035 m.) The `Definition` mesh of `Case::UniformDuct` (0.6 m, radius 0.035 m, 160 x 24), a synthetic pulse of M = 1e-6 kg, a = 0.01 m at z0 = 0.3 m, E_th = 10 J, E_dir = 30 J, E_ion = 5 J, background 1e-6 kg/m^3 at 1 Pa. Pass: the mesh's pulse mass equals M within 1e-12 relative; its directed kinetic energy equals E_dir and its internal energy above the background's equals E_th, each within 1e-12 relative; the axial momentum within 1e-10 of M U (the sphere is symmetric about z0, which lies on a column boundary at 0.3 m); U within 5% of sqrt(10 E_dir / (3 M)) (the mesh resolves the radius with about 2.7 columns and about 10 rings, so the discrete sphere differs from the continuous one; the 5% is guessed).

## 7. Results (measured on backhouse after the disk repair, 22:58 CST)

Built with 0 warnings and run on one thread; output in docs/evidence/antimatter/run_2026-11-29_2258.txt. **U1 to U5: all PASS.**

| Check | Measured | Bar |
|---|---|---|
| U1 top-hat: every line against the steady line times T; eta | 8.9e-16; 2.0e-15 | 1e-12 |
| U2 impulse 7,000 N s; non-uniform 1.333333e6 J; eta 0.859649122807 | 0; 4.1e-14; 6.7e-15 | 1e-12 |
| U3 kinetic identity, jet identity, residual | 6.6e-17, 4.6e-17, 0 | 1e-12 |
| U3 lowest non-uniform, lowest transverse | -1.3e-16, 0 | -1e-12 |
| U3 coil lines never negative; E = E_pulse + in - out exactly | yes, yes | exact |
| U4 L1 to L6 lines after the split of evaluate | identical, digit for digit | identical |
| U5 pulse mass, directed energy, thermal energy | 2.2e-16, 4.4e-16, 0 | 1e-12 |
| U5 axial momentum, of M U | 5.1e-17 | 1e-10 |
| U5 U 10,114.5 m/s against the continuous sphere's 10,000 m/s | 1.1e-2 | 5e-2 |
| U5 tracer: fractions sum to 1; pulse species' mass against M | 0; 2.2e-16 | 1e-15; 1e-12 |

U5's background (1e-6 kg/m^3 at 1 Pa over the duct) holds 2.30e-9 kg and 5.77e-3 J (measured), 0.23% of the pulse's mass and 0.06% of its thermal energy: small, and reported, as section 3 requires. Not yet done: the pulse run through core/mhd (the mhd worker's step, with the interface of section 5 as amended).

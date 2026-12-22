# The shared performance ledger

> Paths below such as `core/ledger.*` and `docs/evidence/` are now under `checker/` (moved 21 December 2026).

Started 29 November 2026. Ben's direction that night: one full engine simulation and its evaluation in well under an hour on one workstation, and for the regimes past chemical, "consistent assumptions and methods across regimes, if not similar computational algorithms". He chose the shared ledger as the first step of the generalization, before the magnetic nozzle or antimatter.

This file defines what every regime reports, in the same words and by the same arithmetic. The definitions are fixed here before the code (`core/ledger.*`) and before the checks at the end are built or run.

## 1. Why a ledger comes first

Mission analysis compares engines through a few numbers, above all the efficiency eta in P_jet = F c / 2 = eta P. Each engine family today produces eta with its own model and its own definition of P. If CRUCIBLE's four regimes each reported their own eta, a difference between two engines would again be partly a difference of definitions. So the definition is written once, against quantities every regime has: mass, momentum and energy crossing the device's boundary.

## 2. The control volume

The device from its supply faces to its exit station. Everything is a rate averaged over a sample period (`periodMean`), so a settled run's ledger does not carry the landing-step error (PERIOD_MEAN.md).

What crosses the boundary:
- **Efflux elements.** Each carries a mass flow dm [kg/s], an axial velocity u_z, a transverse speed u_t (radial and swirl together), a pressure force p dA on the exit station (zero for particles), and a specific enthalpy split into unmixed, bound and thermal parts (below). A gas ring of the exit plane is one element. A spray parcel leaving, a plasma ring, and a bundle of pions are elements of the same kind. This is what makes the ledger the same in every regime: it never asks what the element is.
- **Power in**, by name: the supplies' total enthalpy flow, the igniter, any declared external heating, and the work of body forces on the medium (the field's work in the plasma regimes).
- **Wall heat**, the net heat leaving the medium through walls [W]. Negative when the walls heat the gas.
- **Storage**, dE/dt of the medium inside [W]. Zero when settled; reported, not assumed.

## 3. Definitions (the same in every regime)

For an element with temperature T and composition Y:
- **Dead state.** The lowest-enthalpy composition its elements can form, at T = 0: Y_dead. For H/O gas that is H2O plus the left-over H2 or O2. For a plasma it is the neutral ground-state gas. Its enthalpy is h_dead = h(0, Y_dead).
- **Bound enthalpy** h_b = h(0, Y) - h(0, Y_dead): energy held in the composition (unrecombined radicals, ionization). Never negative.
- **Unmixed enthalpy** h_u = h(0, Y_dead) - h_dead,in, with h_dead,in the dead-state enthalpy of all the supplied elements taken together. It is the energy an element cannot release because the partner it would react with left in another element. Never negative: the elements' dead states, taken together, are one composition the whole supply could form.
- **Thermal enthalpy** h_t = h(T, Y) - h(0, Y): energy held as heat at the exit's own composition.
- Kinetic energy per mass: u_z^2 / 2 axial and u_t^2 / 2 transverse.

Totals, with sums over the elements:
- mdot = sum dm. Momentum flow M = sum dm u_z. Pressure force A_p = sum p dA.
- **Vacuum thrust** F = M + A_p. **Effective exhaust speed** c = F / mdot. Isp = c / g0, g0 = 9.80665 m/s^2.
- **Available power** P_av = P_in - mdot_in h_dead,in: the power an ideal conversion could turn into directed kinetic energy (expansion to zero pressure at the dead composition). P_in is the power in of section 2, and h_dead,in the dead-state enthalpy of the supplied elements.
- **Jet power** P_jet = F^2 / (2 mdot).
- **Efficiency** eta = P_jet / P_av. With c_max = sqrt(2 P_av / mdot), eta = (c / c_max)^2. This is the eta of mission analysis, with P defined.

The loss lines, all in watts, each also quoted as a fraction of P_av:

| Line | Definition | What it means |
|---|---|---|
| unmixed | sum dm h_u | reactants that left side by side without meeting |
| bound | sum dm h_b | energy leaving in the composition: frozen dissociation, ionization |
| thermal | sum dm h_t | heat not expanded out by the exit station |
| transverse | sum dm u_t^2 / 2 | motion not along the axis: divergence, swirl |
| non-uniform | sum dm u_z^2 / 2 - M^2 / (2 mdot) | an uneven axial profile; never negative (Cauchy-Schwarz) |
| wall heat | net heat out through the walls | |
| storage | dE/dt inside | zero when settled |
| pressure credit | P_jet - M^2 / (2 mdot) | thrust the exit pressure adds beyond the momentum flow; subtracts from the losses |
| residual | P_av - P_jet - (the seven losses) + credit | closes to round-off if every input is exact; otherwise it is the ledger's own error and is reported |

The identity the code must satisfy to round-off, given its inputs: the kinetic power sum dm (u_z^2 + u_t^2) / 2 equals M^2 / (2 mdot) + non-uniform + transverse, and P_jet = M^2 / (2 mdot) + credit.

The **thrust ledger** is the momentum counterpart and already exists in `Measurements`: device thrust = supply-face momentum flow + wall axial force + body axial force - ambient force. The ledger carries those lines unchanged. The body force line is where a coil's reaction enters.

Not yet covered: relativistic elements. For them the kinetic line becomes (gamma - 1) c^2 and the momentum gamma u; the definitions above are the low-speed limit. That extension is made with the antimatter regime, with its own check.

### Relativistic elements (added 29 November with the antimatter regime, check L6)

Set `Inputs::relativistic`. Each element's axialVelocity and transverseSpeed are then the components of its momentum per rest mass, u = gamma v, and dm is its rest-mass flow, so M = sum dm u_z is the momentum flow exactly. Kinetic energy per rest mass is (gamma - 1) c^2 = u^2 / (gamma + 1), gamma = sqrt(1 + u^2 / c^2). Every line keeps its meaning, and each formula below becomes the one above as u / c -> 0:
- kinetic power: sum dm u^2 / (gamma + 1);
- transverse: sum dm c^2 (gamma - gamma_z) = sum dm u_t^2 / (gamma + gamma_z), gamma_z = sqrt(1 + u_z^2 / c^2): the energy of the motion off the axis at the element's own axial momentum;
- momentum power: the kinetic power of a uniform collimated beam with the same momentum flow and mass flow, mdot u_M^2 / (gamma_M + 1), u_M = M / mdot;
- non-uniform: sum dm u_z^2 / (gamma_z + 1) less the momentum power; never negative (gamma_z is convex in u_z, Jensen's inequality, as Cauchy-Schwarz at low speed);
- jet power: the kinetic power of a uniform collimated beam with the same thrust and mass flow, mdot u_F^2 / (gamma_F + 1), u_F = F / mdot; the pressure credit is jet power less momentum power, as before;
- **efficiency** eta = P_jet / P_av: the share of the available power that a perfect collimated beam with the same thrust and the same mass flow would need. At low speed it is F^2 / (2 mdot P_av), the definition above. The energy arithmetic of the loss lines is unchanged.
- **thrust ratio** F / F_max, with F_max = mdot c sqrt(gamma*^2 - 1), gamma* = 1 + P_av / (mdot c^2): the thrust per unit of energy flow compared with the ideal collimated beam of the same energy flow and mass flow. At low speed F_max = sqrt(2 mdot P_av) = mdot c_max, so the thrust ratio is sqrt(eta). Relativistically the two differ, and the thrust ratio is the one that compares thrust for a given power (a photon rocket has F / P = 1 / c and thrust ratio 1 in the limit of vanishing mass flow). Both are printed.
- c = F / mdot is then a momentum per rest mass and may exceed the speed of light; Isp = c / g0 keeps its definition through the rest-mass flow.

Two lines are added for every regime and change nothing above: the **scalar momentum flow** sum dm |u| (the thrust if every element were turned onto the axis) with the **axial fraction** M / (sum dm |u|), and the **radiated** line, the energy flow [W] leaving in massless products (photons, neutrinos), with their axial momentum flow added to F. Both inputs default to zero; the radiated momentum enters F only when `relativistic` is set, so the nonrelativistic arithmetic is bit for bit what it was.

### The liquid line (added 29 November with tier 1's evaluation step; docs/evidence/EVALUATION.md, section 2)

A supplied liquid that leaves the exit unevaporated (the chemical engine's LOX parcels) is an element whose energy is not gas energy: a cold liquid lies below the gas at 0 K by its latent heat less its sensible heat, so its thermal share would be negative and not heat, and its composition is its own dead state, so it has no bound share. Its energy above the supply's dead state, less its axial kinetic energy u_z^2 / 2, is the line **liquid** = sum dm h_l, with h_u, h_b and h_t of that element zero. Its kinetic energy and momentum stay in the kinetic lines and the thrust like any element's. The line is printed with two parts beside it, not judged: "as unmixed gas" (dm (h(0, Y_dead) - h_dead,in), what the liquid would carry as an unmixed gas of its own composition at 0 K) and the rest (the phase, its own heat, and any kinetic energy the element's axial speed does not hold). It is kept apart from unmixed because the protocol reads atomisation and evaporation as a mechanism apart from mixing. The line is zero for every element that is not liquid, is subtracted from the residual and printed only when not zero, and enters `totalEnergyFlow`, so every check above keeps its lines. This is not the condensation of the exhaust (section 4), which stays outside the ledger.

## 4. What each regime fills in

| Line | Chemical (built) | Magnetic nozzle | Pulsed fusion | Antimatter |
|---|---|---|---|---|
| elements | exit-plane gas rings; liquid parcels leaving | exit-station plasma rings | the same, integrated over a pulse | charged products as particles; the heated medium as rings |
| power in | supply enthalpy, igniter | source plasma enthalpy, field work | the supplied pulse's energy | energy deposited by products in the medium, and the charged products' own |
| dead state | H2O + left-over reactant at 0 K | neutral gas at 0 K | neutral gas at 0 K | the same for the medium |
| unmixed | fuel-rich and oxidizer-rich streaks at the exit | none (one working gas) | none | none |
| bound | unrecombined species | ionization (the "frozen flow" loss) | ionization | ionization |
| transverse | radial velocity | plume divergence | plume divergence | product divergence |
| wall heat | conduction to walls | plasma to walls | radiation and neutrons to structure | gammas and neutral products to structure |
| body force | none | reaction on the coil | reaction on the coil | reaction on the coil |

The assumptions shared by all four: the same control volume, the same dead-state rule, the same period mean, the same split of the energy, the same band rule (section 5). The gas is taken as a gas at the dead state: condensation of the exhaust is outside the medium's model and outside the ledger. What may differ is the model that produces the elements.

## 5. Uncertainty by source

Every reported number carries its contributions by named source. The source classes are the same in every regime:
- **discretization**: mesh, time step, parcel or particle count, from a run pair at two resolutions (Ben, 29 November: when the hour and the resolution conflict, resolution gives, and its error is stated here);
- **settling**: the scatter of the period means over the judged window;
- **model**: one entry per closure, named (turbulence, wall function, chemistry table, spray, and later resistivity or detachment);
- **input**: one entry per measured input's bracket;
- **closure**: the ledger's residual.

The band rule is the validation protocol's (RL10A33A_PROTOCOL.md): the judged band is the central value plus and minus the sum of the absolute one-at-a-time deviations on each side. The quadrature sum is printed beside it, not judged.

In code (`ledger::Band`, added 29 November after L1 to L3): a contribution is a source class, a name, and the two signed deviations of the quantity from its central value at the two ends of that source's bracket. Its share of the lower side is the largest fall among the two ends (zero if neither falls), and of the upper side the largest rise. So a bracket whose two ends both raise the quantity adds its larger rise once to the upper side and nothing to the lower. The band's lower edge is the central value less the sum of the lower shares, and its upper edge the central value plus the sum of the upper shares. The quadrature sums of the same shares are carried beside them. Each class's subtotal can be read on its own, which is what "uncertainty by source" means here.

## 6. Checks, pre-registered

Written on 29 November 2026 before `core/ledger.*` and `tests/ledger_tests.cpp` exist.

- **L1, the identity.** 1,000 random sets of 1 to 40 elements (dm > 0, u_z of either sign up to 5 km/s, u_t up to 2 km/s, p dA at least 0, h_u, h_b and h_t at least 0), with random power in, wall heat and storage. Pass: the two identities of section 3 hold to 1e-12 of P_av's scale in every set; non-uniform and transverse are never below -1e-12 of the kinetic power; the residual equals P_av minus the lines to 1e-12.
- **L2, the conical source flow.** A cold source flow of uniform speed u through a spherical cap of half-angle alpha = 15 degrees, sampled by N elements equal in polar angle with dm proportional to the cap's ring area, zero pressure, and P_av set to the kinetic power. Analytic: lambda = (1 + cos alpha) / 2; eta = lambda^2; transverse fraction = 1 - <cos^2>; non-uniform fraction = <cos^2> - lambda^2, with <cos^2> = (1 - cos^3 alpha) / (3 (1 - cos alpha)). Pass: at N = 400 each of the three within 1e-5 of the analytic value, and the error falls at least 3.5 times from N = 100 to N = 200 (second order).
- **L3, the ideal nozzle.** One element of a calorically perfect gas (gamma 1.4, R 287.05) expanded isentropically from rest at T0 = 3,000 K to exit Mach 3, with P_av = mdot cp T0, built through `Medium::perfectGas`. Analytic: thermal fraction = T_e / T0; eta = (1 - T_e / T0) (1 + 1 / (gamma M^2))^2; credit fraction = eta - (1 - T_e / T0). Pass: each within 1e-12, and the residual within 1e-12.
- **L4, the chemical engine (a first measurement).** The C1 chamber, settled, with the elements taken from the exit column's cells and the power in from the supplies. Pass: mdot and F rebuilt from the elements agree with the booked period-mean outlet mass flow and exit-plane thrust within 1%, and the residual is within 1% of P_av. The 1% bars are guesses, stated in advance: the elements are cell values one half-cell upstream of the exit face. The lines' values are reported, not judged. The turbulent kinetic energy the exit carries is not an element quantity yet and falls in the residual.

- **L5, the band rule** (written 29 November before `ledger::Band` exists). Central value 100 with four contributions: discretization (-2, +3); model "a" (+1, +4); model "b" (-5, -1); settling (-0.5, +0.5). Expected by the rule of section 5: lower edge 92.5, upper edge 107.5; quadrature shares sqrt(4 + 25 + 0.25) = 5.408326913 below and sqrt(9 + 16 + 0.25) = 5.024937811 above; the model class's subtotals 5 below and 4 above. Pass: each within 1e-12.

- **L6, the relativistic extension** (written 29 November before 22:18 CST, the commit time, and before the extension exists; docs/evidence/ANTIMATTER.md). (a) The low-speed limit: L1's 1,000 random sets (the same seed) evaluated with `relativistic` set: every line within 1e-9 of the set's scale of its nonrelativistic value (the corrections are of order (u / c)^2, about 3e-10 at 5 km/s; derived). (b) The identities on 1,000 random relativistic sets (u_z of either sign and u_t up to 10 c, power in, wall heat, storage and radiated random): kinetic = momentum power + non-uniform + transverse and P_jet = momentum power + credit, each within 1e-12 of the scale; non-uniform and transverse never below -1e-12 of the kinetic power; the residual equals P_av less the lines within 1e-12. (c) The relativistic cone: L2's cap (15 degrees, N equal polar slices) with every element at proper speed u = gamma beta c, beta = 0.81, P_av the kinetic power: the axial fraction and the thrust ratio both equal lambda = (1 + cos alpha) / 2, and eta = (gamma_F - 1) / (gamma - 1) with gamma_F = sqrt(1 + (lambda u / c)^2); each within 1e-5 at N = 400, and each error ratio N = 100 over 200 at least 3.5. (d) L1 to L3 and L5 print the same lines as before the extension (docs/evidence/antimatter/ledger_before_2026-11-29.txt, the same machine). **L6e** (added at 22:31 CST after L6a's first run failed, before L6e was built or run): L6a's sets with every pressure force set to zero, so that every speed in them, F / mdot included, is at most 5.4 km/s: every line within 1e-9 of the scale of its nonrelativistic value, and eta within 1e-9. L6a stays as registered; its premise (speeds up to 5 km/s) missed that a set's F / mdot is dominated by its random pressure forces, and the run prints the fastest (u_F / c)^2 among the sets.

## 7. Results

**L1 to L3: PASS** (29 November 2026, backhouse, gcc 13, `/home/greff/crucible_n29_ledger`; all measured; `crucible_ledger_tests`, ctest name `ledger_verification`, 0 compiler warnings).

| Check | Measured | Bar |
|---|---|---|
| L1 kinetic identity, worst of 1,000 sets | 6.0e-16 | 1e-12 |
| L1 jet identity | 1.1e-16 | 1e-12 |
| L1 residual closes the lines | 0 | 1e-12 |
| L1 lowest non-uniform, of the kinetic power | -2.1e-16 | -1e-12 |
| L1 lowest transverse | 0 | -1e-12 |
| L2 eta at N = 400, error against 0.966216089 | 1.0e-7 | 1e-5 |
| L2 transverse fraction, error against 0.033687157 | 1.0e-7 | 1e-5 |
| L2 non-uniform fraction, error against 0.000096754 | 1.2e-9 | 1e-5 |
| L2 error ratios, N = 100 over 200 (eta, transverse, non-uniform) | 4.000, 4.000, 4.000 | at least 3.5 |
| L3 thermal fraction, error against 0.357142857143 | 5.6e-17 | 1e-12 |
| L3 eta, error against 0.748947197927 | 1.1e-16 | 1e-12 |
| L3 pressure credit fraction, error against 0.106090055070 | 1.7e-16 | 1e-12 |
| L3 residual fraction | 9.5e-17 | 1e-12 |

**L5: PASS** (same machine and binary; measured). The six values (lower edge 92.5, upper edge 107.5, the two quadrature sums, the model class's two subtotals) all match to 0 in the last place printed, against 1e-12.

**L4: FAIL on two of its three bars** (C1 eqtt, 64x12, to 8 ms, one thread, 12 min 33 s of wall on a loaded backhouse, 135,447 steps; all measured; period mean over the last millisecond).

| Bar | Measured | Bar |
|---|---|---|
| mass flow, elements against the booked outlet (0.4000000 kg/s) | 2.26% high | 1% |
| vacuum thrust at the exit, elements against the booked 1,675.58 N | 1.52% high | 1% |
| residual over the available power | 0.38% | 1% |

The cause is the one named when the bars were guessed: the elements are cell values half a cell upstream of the exit face, where the gas is denser. The first-order offset is larger than the guess allowed. The ledger's lines on those elements (reported, not judged; fractions of the available 5.343 MW): jet 66.19% (eta 0.662), thermal 41.10%, transverse 2.12%, non-uniform 0.02%, wall heat 0.63%, bound 0.06%, unmixed 0 (the supply is premixed), storage 0, pressure credit 9.74%, residual -0.38%. They are the right size for a nozzle of area ratio 10, whose exhaust leaves hot, but they carry the 2% offset, so they are not quoted as C1's ledger yet.

**L4b, pre-registered** (29 November, after L4's result and before the change it judges). The elements are taken at the exit face: each ring's density, velocities, pressure, temperature and mass fractions extrapolated linearly from the last two columns' cells (1.5 times the last less 0.5 times the one before; mass fractions floored at 0 and renormalised). Same run, same three bars at 1%. Expected: the mass and thrust errors fall by several times, since the offset is first order in the cell size and the extrapolation removes that order. The driver prints both forms from the same final state. If L4b also fails, the next step is to take the elements from the outlet faces' own fluxes inside `Flow`, which makes the two sums equal by construction.

**L4b: two of three bars pass, the residual fails** (same case, built and run on backhouse's RAM disk `/dev/shm/n29_ledger` after its Linux disk went read-only at 22:10 CST; measured; the run reproduces L4's cell-value numbers to every digit printed).

| Bar | L4 (cells) | L4b (exit face) | Bar |
|---|---|---|---|
| mass flow against the booked outlet | 2.26% | 0.025% | 1% |
| vacuum thrust against the booked 1,675.58 N | 1.52% | 0.65% | 1% |
| residual over the available power | -0.38% | +1.94% | 1% |

- The extrapolation does what was expected for mass (89 times closer) and thrust (2.3 times closer).
- The residual fails, and L4's pass on it was a cancellation. In both forms the efflux carries about 13.02 to 13.03 MJ per kg of total enthalpy above the dead state (derived from the lines over the elements' mass flow), against 13.36 MJ/kg supplied less 0.08 MJ/kg of booked wall heat: 1.9% of the supply is not in the elements. L4's 2.3% excess of mass flow hid it.
- Lines at the exit face (reported, fractions of 5.343 MW): jet 64.84% (eta 0.648), thermal 39.87%, transverse 2.09%, non-uniform 0.03%, wall heat 0.63%, bound 0.06%, pressure credit 9.45%, residual 1.94%. Isp from the elements 424.5 s; from the booked thrust and flow 427.2 s (derived: 1,675.58 / 0.4 / 9.80665).
- **Not yet explained.** Candidates, none checked: (1) the turbulent kinetic energy the exit carries, with its 5/3 factor as in the supply's total enthalpy, which is not an element quantity yet (it would need a mass-weighted k of about 1.5e5 m2/s2, a turbulence intensity near 8%, which is high for a nozzle core: guessed); (2) the energy the turbulence correction and the k clip book as sources (`correctionEnergy`, `clippedTurbulentEnergy`); (3) the exit's diffusive energy flux; (4) the second-order error of extrapolating T and the velocities separately. C1 runs without wall functions, so its booked wall heat (33.4 kW into the walls) is the whole conduction.
- **Next (L4c, to be registered before it is built):** carry rho k at the exit as its own line; print the three booked source energies beside the lines; and have `Flow` expose the outlet's booked energy flow so the elements' total can be compared with it directly, as mass and thrust are. That last step touches core/flow.cpp, which another worker owned tonight.

**L4c, pre-registered** (29 November, about 22:46 CST, by the runfail worker, before its code in `core/ledger.*` and `tests/ledger_c1.cpp` is written; nothing of it is built, backhouse being closed). The same run as L4 and L4b (C1 64 x 12 to 8 ms, the period mean over the last millisecond, elements at the exit face).
- **What changes, all additive.**
  - `Element` gains `turbulentEnthalpy` [J/kg], 5/3 k: the engine's total enthalpy is h + u^2 / 2 + 5/3 k (`core/flow.hpp`, the supply's definition). `Ledger` gains the line `turbulent` [W], the sum of dm times it, and the residual subtracts it. With no turbulence the line is zero and is not printed, so L1 to L3, L5 and L6 keep their lines and digits.
  - `ofChamber` fills it from the exit's rho k (`Flow::turbulence()`), extrapolated to the face as the other fields are and floored at zero.
  - `Inputs` gains `enthalpyZero`, the supply's dead-state enthalpy on the medium's own zero, and `totalEnergyFlow(inputs)` returns the efflux's total energy flow on that zero: the sum of dm (enthalpyZero + unmixed + bound + thermal + turbulent + (u_a^2 + u_t^2) / 2).
  - `Flow` books the inlet's and the outlet's total energy flows (`Measurements::inletEnergyFlow`, `outletEnergyFlow`, with integrals; `night_2026-11-29/runfail.md`), so the driver has their period means.
- **Judged, each at 1%, on the exit-face elements:**
  1. mass flow against the booked outlet (L4b: 0.025%);
  2. vacuum thrust against the booked (L4b: 0.65%);
  3. **the elements' total energy flow against the booked period-mean outlet energy flow, their difference over the available power;**
  4. the residual over the available power, now with the turbulent line.
- **Reported beside them, not judged:** the turbulent line; the booked inlet energy flow plus the igniter against the power the ledger takes from the supplies (their difference over the available power: the supply side's own check); the booked budget's closure, inlet + igniter + wall heat - outlet - storage over the available power, which is the engine's and should be at round-off but for the turbulence correction's energy; and the three booked source energies as mean powers over the window (`correctionEnergy`, `clippedTurbulentEnergy`, `prescribedTurbulentEnergy`).
- **What each outcome would say.** If 3 passes and 4 fails, the elements carry what the engine sends out and the 1.9% is on the supply side or in a booked source: the reported lines say which. If 3 fails by about the residual, the elements miss energy the outlet carries (the exit's conduction and viscous work, or the extrapolation). If the turbulent line is about 1.9% of the available power, candidate (1) was the cause.
- **Expected:** 1 and 2 pass as before. No firm prediction for 3 and 4: candidate (1) needs a mass-weighted k near 1.5e5 m2/s2 (guessed high for a nozzle core), so 4 is more likely to fail again, with 3 and the reported lines locating the rest.

**L4c: all four bars PASS; the missing 1.9% was the exit's turbulent kinetic energy** (29 November, 23:10 to 23:19 CST; backhouse RAM disk, gcc 13, one thread, 8 minutes; measured; output in `docs/evidence/night_2026-11-29/runfail/l4c_run.out`). The run reproduces L4's and L4b's numbers to every digit printed.

| Bar | L4b | L4c | Bar |
|---|---|---|---|
| mass flow against the booked outlet | 0.025% | 0.025% | 1% |
| vacuum thrust against the booked 1,675.58 N | 0.65% | 0.65% | 1% |
| the elements' total energy flow less the booked outlet's, over the available power | not formed | 0.048% | 1% |
| residual over the available power | +1.94% | +0.073% | 1% |

- **The turbulent line is 99.83 kW, 1.868% of the available 5.343 MW.** With it the residual falls from 103.7 kW to 3.9 kW. That is candidate (1). My registered expectation, that bar 4 would more likely fail again, was wrong.
- The line implies a mass-weighted k of 1.50e5 m2/s2 at the exit (derived: 99.83 kW over 0.4 kg/s, over 5/3), the size the L4b note worked out. **Whether SST should carry that much k out of this nozzle is a model question the ledger does not answer:** it only shows the engine's own books close once the line is counted.
- The reported lines: the ledger's power in equals the booked inlet energy flow to 1.5e-16 of the available power, so the supply side is exact; the booked budget (inlet + igniter + wall heat - outlet - storage) closes to 4.8e-16; the three booked source energies (turbulence correction, clipped and prescribed rho k) are all zero over the window on C1.
- What is left of bar 3's 0.048% and the 0.073% residual is of the size of the exit's conduction and viscous work plus the extrapolation to the face (inferred, not split).
- **So C1's ledger can be quoted** with the exit-face elements and the turbulent line (fractions of 5.343 MW, L4b's lines with one more): jet 64.84% (eta 0.648), thermal 39.87%, transverse 2.09%, turbulent 1.87%, non-uniform 0.03%, wall heat 0.63%, bound 0.06%, pressure credit 9.45%, residual 0.07%.
- Not done: the turbulent line in `PulseAccumulator` (its totals name each field; a pulse's ledger has none).


**L6, the relativistic extension: (b) to (e) PASS, (a) FAILS as registered** (29 November 2026, backhouse RAM disk, gcc 13, 0 warnings; measured; output in docs/evidence/antimatter/particle_checks_2026-11-29.txt).

| Check | Measured | Bar |
|---|---|---|
| L6a low-speed limit, every line, of the scale; eta | 8.3e-7; 8.3e-7 | 1e-9 (FAIL) |
| L6e the same sets without pressure forces, every line; eta | 6.0e-11; 2.7e-11 | 1e-9 |
| L6b kinetic identity, jet identity, residual | 6.1e-16, 1.1e-19, 0 | 1e-12 |
| L6b lowest non-uniform, lowest transverse | 0, 0 | -1e-12 |
| L6c axial fraction, thrust ratio, eta at N = 400 (analytic lambda 0.982962913, eta 0.973051930) | 5.3e-8, 5.3e-8, 8.3e-8 | 1e-5 |
| L6c error ratios N = 100 over 200 | 4.000, 4.000, 4.000 | at least 3.5 |
| L6d L1 to L3 and L5 lines against those before the extension | identical (diff of the 23 lines) | identical |

L6a's failure is in its premise, not the arithmetic. In L1's random sets the thrust per mass flow F / mdot is set by the random pressure forces (up to 1e4 N on elements of 1e-3 kg/s), and the run measured (u_F / c)^2 up to 3.3e-6, so the jet line's relativistic correction is real and of that order, not (5 km/s / c)^2. L6e was registered after that failure and before it was run; it removes the pressure forces and passes with 6.0e-11.

**The split of `evaluate` into `sums` and `fromSums`** (29 November, for the pulse ledger, docs/evidence/PULSE.md; measured on backhouse at 22:58 CST): L1 to L6 print the same digits as before the split (PULSE.md check U4), and the pulse ledger's U1 to U5 pass. The pulse ledger is this ledger's time integral: the same element sums, added over the steps, and the same lines formed from them.

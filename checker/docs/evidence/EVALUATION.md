# The evaluation at the end of a run

Registered 29 November 2026 (about 22:55 CST) by the evaluate worker, before any of its code exists. Nothing below is built or run: backhouse is closed while its disk is repaired, and nothing may be compiled on the Mac.

Ben's bar for tier 1: one full engine simulation and its evaluation in well under an hour on one desktop with one GPU. The simulation exists. This file defines the evaluation: what a run reports at its end about the engine's performance, through the shared ledger (docs/LEDGER.md), with an uncertainty band by source.

## 1. When it is taken, and over what

- **The judged window.** tier1_run_definition.md, *Settled* (the Director's decision C of 24 October 2026): from t_L + 30 ms, every 1 ms, the trailing 20 ms is judged; the first window that settles ends the run at t_s, and "the reported values are that window's means with their judged SE". The evaluation is taken over exactly that window, (t_s - 20 ms, t_s], at the moment the check passes (or at the ceiling, flagged unsettled), before the parcel rate doubles for item 5's continuation. It is printed at the end of the run and written to a file then.
- **A run that never reaches a check** (a development run, P2's 1 ms run, a run that failed): the evaluation is taken at the run's last sample over the trailing min(20 ms, the run after its first sample), and is labelled "not the judged window". It is development output, never a reported value.
- **Samples.** The driver's series is sampled every 10 us. At each sample the evaluation keeps a record: the exit-face gas rings (section 2), the driver's own series values (F_vac, c*), and the running totals it needs (the composite's booked integrals and content, and the spray's ledger). A window's mean rate of any booked quantity is the change of its running total over the window divided by the window's length, so it is exact, not a sum of samples. The records of the last 20 ms are held in a ring buffer (about 2,000 records of a few hundred numbers each; derived).

## 2. The ledger over the window

The shared ledger of LEDGER.md sections 2 and 3, with no new definition. One function builds it, for a single `Flow` and for the AMR composite alike (`evaluation::exitRings` per level with an ownership test, then `evaluation::evaluate` on the window).

**Gas elements.** At each sample, each owned exit cell of each level is one ring, extrapolated to the exit face as check L4b does (1.5 times the last cell less 0.5 times the one before; mass fractions floored at 0 and renormalised; rho k floored at 0). On a level above the base the extrapolation uses the cell before only if that cell is active on the same level; otherwise the ring keeps the cell's own value (said in the output as a count). The window's elements are every ring at every sample, each mass flow and pressure force multiplied by its sample period over the window's length. So every linear line (the enthalpy lines, the kinetic sums, the transverse line) is the window's time mean, and the totals mdot, M and F are the time means of the rings' sums. The non-uniform line then also holds the unsteadiness in time of the axial speed, which is the right place: a jet whose speed swings has less jet power for its mean thrust and mass flow than a steady one (derived from the definition, Cauchy-Schwarz over rings and samples together).

**The liquid element.** The parcels leaving the exit over the window make one element, from the changes of the spray's running totals (`Spray::ledger()`: `outflowMass`, `outflowMomentum`, `outflowEnergy`; liquid energy there is enthalpy plus kinetic energy, on the gas's own enthalpy zero, `LiquidOxygen` being loaded with the medium's O2 at 298.15 K). Mass flow dm_l = dM / T; axial velocity u_l = dP / dM; transverse speed 0; pressure force 0 (particles). Its specific total energy is dE / dM.

**Where the unevaporated liquid lands: a new line, `liquid`.** The liquid element's whole energy above the supply's dead state, less its axial kinetic energy u_l^2 / 2, is the line `liquid` = dm_l (dE / dM - u_l^2 / 2 - h_dead,in). Reasons:
- It is not thermal gas energy: thermal is h(T, Y) - h(0, Y) on the gas, and a cold liquid lies below the gas at 0 K by its latent heat less its sensible heat (about -0.13 MJ/kg for LOX at 90 K; guessed from cp 0.92 kJ/kg K and a latent heat of 213 kJ/kg). Booking it there would make the thermal line take a negative share that is not heat.
- It is not bound: the liquid's composition (O2) is its own dead state.
- Its chemical part is formally unmixed (O2 that left without meeting its H2), but the protocol's reading of a miss (RL10A33A_PROTOCOL.md section 5) names "atomisation and evaporation" apart from "mixing". One line per mechanism keeps the ledger able to answer that question: unmixed stays the gas's streaks, `liquid` is what the spray did not deliver.
- So the line is printed with its two parts beside it, not judged: "as unmixed O2 gas", dm_l (h(0, O2) - h_dead,in), and "phase and the rest", the remainder (the latent heat not taken up, the liquid's sensible heat, and the kinetic energy of its transverse motion and of its spread in axial speed, which the spray's totals do not separate).
- **An approximation, stated:** the liquid's transverse kinetic energy and its axial non-uniformity fall in this line, not in the transverse and non-uniform lines, because `Spray::ledger()` books only total energy and axial momentum. Separating them needs an outflow kinetic-energy total in `core/spray.*` (the spray worker's file; not touched).
- In code: `ledger::Element` gains `liquidEnthalpy` [J/kg] and `ledger::Ledger` gains `liquid` [W], subtracted from the residual and printed only when not zero (as L4c's turbulent line), so every existing check keeps its lines bit for bit; `totalEnergyFlow` adds it.

**Power in.** The gas supplies at their opening at the window's end, each m h(T_0, Y) as `ofChamber` takes them, plus the igniter's power (level 0's; the composite's Measurements leaves it at zero), plus the liquid injected over the window, d(injectedEnergy) / T. The dead state h_dead,in is taken over the gas supplies and the injected liquid together, mass-weighted (gas supplies at their opening, the liquid at d(injectedMass) / T, its composition pure O2). P_av = P_in - (mdot_gas,in + mdot_l,in) h_dead,in. Without the liquid's terms the oxidizer's power in would be missing.

**Wall heat.** Minus the window mean of the composite's booked wall heat into the gas (its integral's change), plus the liquid's kinetic energy lost at wall impacts (`Spray::ledger().wallLoss`'s change; it leaves the liquid's budget and is not given to the gas).

**Storage.** The window's change of the composite's gas energy plus the spray's liquid energy (`Spray::liquidEnergy()`), over T.

**Reported beside the ledger, not judged:** the elements' gas mass flow against the booked outlet mass flow; the elements' thrust (gas plus liquid) against the booked F_vac; the elements' total energy flow (`totalEnergyFlow`) against the booked outlet energy flow plus the liquid's outflow energy flow; the booked inlet energy flow plus the igniter plus the liquid injected against the ledger's power in; the booked budget's closure, inlet + igniter + liquid injected + wall heat - outlet - liquid out - storage, over P_av.

## 3. The reported quantities

Five, each with a central value and a `ledger::Band`:

| Quantity | Central value | Its series for the settling SE |
|---|---|---|
| F_vac [N] | the window mean of the driver's F_vac series (the device-thrust ledger plus the spray's injection and wall thrust; protocol section 3) | that series |
| Isp_vac, chamber flow [s] | F_vac / (g0 times the chamber flow) | F_vac's series over the same constant |
| Isp_vac, engine inlet flow [s] | F_vac / (g0 times the engine's inlet flow) (both Isp definitions, protocol section 4, the fuel not burnt) | likewise |
| c* [m/s] | the window mean of the driver's c* series, p0 A_t / mdot (the settle judge's own quantity) | that series |
| eta | the window ledger's efficiency, P_jet / P_av, from the elements | per sample: the ledger of that sample's rings with the window's liquid element, power in, wall heat and storage |

The ledger's own Isp (from the elements' F and mdot) and c_max are printed with its table, not banded.

## 4. The band

Each quantity's band is a `ledger::Band` with its central value and its contributions by source class (LEDGER.md section 5):
- **settling** (filled by this run): the settle judge's batch-means standard error of the quantity's series over the window (`settle()` in tests/rl10_tier1.cpp, tier1_run_definition.md *Settled*: the batch length the shortest of 1, 2, 4 and 5 ms at least 10 tau, the larger SE of that length and the next), as a fraction of the series' mean, times the central value's magnitude: the contribution's two ends are minus and plus that. No new estimator: the judge is passed to the evaluation as a function, so there is one estimator in the code.
- **closure** (filled by this run, eta only): the efficiency formed from the booked F_vac and the booked total outflow (gas outlet plus liquid) with the ledger's P_av, less the ledger's eta from the elements; one end that deviation, the other 0. It is the elements' own error at the exit (L4b measured 0.65% on the thrust at C1). F_vac, the two Isp and c* are booked and carry no closure entry.
- **discretization** (an empty, named slot): "mesh: the finest level halved" (protocol section 4, *Grid*).
- **model** (empty, named slots): "turbulence", "wall functions", "chemistry table", "spray".
- **input** (empty, named slots, the protocol's brackets): "throat shape", "injector face station", "exit station", "hot-gas wall temperature", "LOX drop size", "injection temperatures", "supply turbulence".

An empty slot is a row with both ends 0 and marked not filled. A later run with one source changed fills it through the assemble tool (section 6); this run's file only names it.

**Two bands are printed, and why.** The protocol (section 3, the Director's rule) enters the settle SE into a quantity's range only when the run is unsettled, and its band (section 4) holds the inputs' brackets, the grid's Richardson estimate and the wall functions' errors. LEDGER.md section 5 carries every source class always. Both are printed, from the same contributions: the **ledger band** (all classes) and the **protocol band** (discretization, model and input; settling only if the window is unsettled; no closure). The protocol band is the one any RL10 comparison uses; nothing in the protocol changes.

## 5. Output

- **Printed** at the end of `runCase`: the window and its label, the ledger table (LEDGER.md's lines as fractions of P_av, with the turbulent and liquid lines), the liquid line's two parts, the reported-beside lines of section 2, and for each quantity its central value, the settling and closure contributions, and both bands (lower, upper, quadrature beside).
- **Written** as `<out>_evaluation.tsv` beside `<out>_series.csv`: tab-separated, one record per row, the first field naming the row's kind:
  - `meta <key> <value>`: format (`crucible-evaluation 1`), label, window start and end [s], samples, settled (1 or 0), judged (1 for the judged window, 0 for a development window);
  - `line <name> <watts> <fraction of P_av>`: one per ledger line, in the table's order;
  - `beside <name> <value>`: the reported-beside numbers;
  - `quantity <name> <unit> <central>`: one per reported quantity;
  - `contribution <quantity> <class> <name> <first> <second> <filled>`: one per band contribution, empty slots included.

## 6. The assemble tool

`tools/assemble_band.py`, pure standard library. It reads one central run's file and any number of other runs' files, each named with the source it changes:

    assemble_band.py CENTRAL.tsv [--var CLASS NAME FILE]... [--mesh FILE RATIO [ORDER]]

- `--var CLASS NAME FILE`: a run with that one source moved to one end of its bracket. Its deviation for each quantity is its central value less the central run's. Two `--var` with the same class and name are the bracket's two ends (one alone is one end, the other 0).
- `--mesh FILE RATIO [ORDER]`: a run at another resolution, RATIO its cell size over the central run's (2 coarser, 0.5 finer), ORDER the assumed order (1 if omitted; a guess, stated in the output). The deviation is the Richardson estimate of the central run's error: (central - other) / (RATIO^ORDER - 1) for a coarser run, and (other - central) RATIO'^ORDER / (RATIO'^ORDER - 1) with RATIO' = 1 / RATIO for a finer one; the other end is 0.
- The central file's filled contributions (settling, closure) are taken as they are. A variant that fills a slot the central file names replaces the empty row.
- **The rule** (protocol section 4, LEDGER.md section 5): lower edge = central less the sum over contributions of each one's larger fall (0 if neither end falls); upper edge = central plus the sum of the larger rises. The quadrature sums of the same shares are printed beside, not judged. Each class's subtotals are printed. Both the ledger band and the protocol band (section 4) are printed for each quantity.
- A variant whose window is unsettled is flagged in the output (its deviation carries its own settling error).

## 7. Checks, pre-registered

Written before any of the code. None is built or run tonight.

- **E1, the settling contribution** (in tier 1's selftest, beside R4, on a synthetic 10 us series over a 20 ms window): x_n = 100 + (-1)^n + 0.01 (-1)^b, with b = floor(n / 100) the 1 ms batch. The alternation makes tau about a quarter of a sample, so the judge's batch is 1 ms; the 1 ms batch means are 100 plus and minus 0.01 and the 2 ms batch means are all 100. Hand value of the judged SE: max(0.01 / sqrt(19), 0) / 100 relative; the settling contribution on a central value of 100 is minus and plus 0.01 / sqrt(19) = 2.294157338705618e-3 (derived). Pass: the evaluation's settling contribution within 1e-9 relative of that (the batch means' deviations are 1e-4 of the series' level, so the round-off of sums of 100 values near 100 is about 1e-12 of a deviation; derived), its batch 1 ms, not flagged short. And (b): a constant series gives a contribution of exactly 0.
- **E2, the ledger's identities on the evaluation's elements** (crucible_evaluation_tests, synthetic, no Flow): 200 random windows of 1 to 50 samples, each sample 1 to 20 random rings (as L1's ranges), with a random liquid element (dm_l up to 10% of the gas's, dE / dM above h_dead,in plus u_l^2 / 2), random power in, wall heat and storage. Pass, each to 1e-12 of P_av's scale in every window: the kinetic identity and the jet identity of LEDGER.md section 3; the residual equals P_av less every line (liquid included) plus the credit; `totalEnergyFlow` equals the sum over the samples' rings of their weighted total energy plus dm_l dE / dM, on the medium's zero; the window's mass flow and thrust equal the time means of the samples' sums; and a window whose samples are all the same gives the ledger of one sample.
- **E3, with no liquid the evaluation is `ofChamber`'s** (in tests/ledger_c1.cpp after L4c, the same C1 run, no extra cost): one record at the run's end, the window the last millisecond, against `ledger::ofChamber(flow, mean, storage, true)`. Pass: every line, the mass flow, the thrust and eta within 1e-12 relative (P_av's scale for the lines). **E3b**, the same on tier 1's composite when the run has no levels above the base and no liquid (P2's run to 1 ms): the evaluation over the last sample period against `ofChamber(amr.level(0), ...)` over the same period. Pass at 1e-12 likewise.
- **E4, the assemble tool reproduces L5** (`assemble_band.py --selftest`): a central file with Q = 100 and settling (-0.5, +0.5), and variant files: discretization "mesh" by `--var` at 98 and 103, model "a" at 101 and 104, model "b" at 95 and 99. Expected (L5's hand values): lower edge 92.5, upper 107.5, quadrature 5.408326913 below and 5.024937811 above, the model class's subtotals 5 below and 4 above. Pass: each within 1e-12. Also (b) a `--mesh` file at RATIO 2, ORDER 1 with Q = 98 adds a rise of 2 and no fall; at ORDER 2, a rise of 2/3.
- **E5, the run's end on P2's run** (tier 1 development, base alone, to 1 ms): the evaluation prints, labelled "not the judged window", and its file parses back in `assemble_band.py` with no variant (the band then is the settling contribution alone). Pass: it prints, and the file round-trips (the tool prints the same central values to the digits written).

What each failure would say: E1 a slip in how the judge's SE is turned into a contribution; E2 a weighting or a line missed; E3 the composite path or the window's rates differing from `ofChamber`'s; E4 the tool's arithmetic; E5 the file's format.

## 8. Status

Registered here; code to follow on the evaluate worker's branch, NOT BUILT. The build and check steps after the all-clear are in docs/evidence/night_2026-11-29/evaluate.md.

**Clarifications made while writing the code** (29 November, about 23:08 CST; nothing built or run, so before any output; no bar changes):
- The settle judge is applied only to a full 20 ms window of 2,000 samples, the length it is defined on. A shorter window (a development run, or a restart inside the window) leaves the settling slot empty, named "not judged", rather than calling the judge on fewer batches than it divides by.
- The evaluation's records are not in the checkpoint. A restart inside the judged window makes the window shorter, and the label says so; the evaluation file is written at t_s as well as at the end, so a run stopped in its continuation keeps it.
- In the implicit step's passing mode (development only) a record's rings and totals are the step end's, not the interpolated sample's.
- E3b's comparison holds when the igniter is off, or firing through the whole last period: the evaluation takes the igniter's mean power over the window from its booked energy, `ofChamber` its present power. The line prints both.

**E2b, pre-registered** (29 November, about 23:15 CST, after E2's first run failed two of its eight bars and before E2b is written or run). E2's mass-flow and thrust bars failed at 3.6e-12 and 5.0e-12 against 1e-12 (measured). The cause, derived: the test's reference sums each sample's flows with the periods it drew, but the evaluation is given only the records' times and takes each period as a difference of two times near the window's start time (up to 1 s), whose round-off is up to about 2.2e-16 s on periods of 1 to 20 us, so each weight carries a relative error up to about 2e-10 and typically about 1e-11. It is the reference's precision, not the evaluation's arithmetic. E2b: E2's windows with the reference built from the periods the records carry (the difference of successive record times, as the evaluation takes them). The two bars as before, 1e-12. E2 stays as registered, FAIL on those two bars; its six other bars passed.

## 9. Results

Built and run on 29 November 2026, 23:12 to 23:15 CST, on backhouse's RAM disk (`/dev/shm/n29_evaluate`, gcc 13.3.0, Release, one thread each; the branch rebased onto main 4808504). All values measured. The four targets built with 0 compiler warnings.

| Check | Measured | Bar | Verdict |
|---|---|---|---|
| E1 (a) settling contribution against 0.01 / sqrt(19) | relative 1.61e-11; batch 1 ms, not short | 1e-9 | PASS |
| E1 (b) a constant series | -0, +0 | 0 and 0 | PASS |
| E2 kinetic identity, worst of 200 windows | 0 | 1e-12 | PASS |
| E2 jet identity | 0 | 1e-12 | PASS |
| E2 residual is P_av less every line plus the credit | 1.6e-16 | 1e-12 | PASS |
| E2 `totalEnergyFlow` against the rings' and the liquid's total energy | 9.8e-14 | 1e-12 | PASS |
| E2 mass flow against the time mean of the samples' sums | 3.6e-12 | 1e-12 | **FAIL** |
| E2 thrust against the same | 5.0e-12 | 1e-12 | **FAIL** |
| E2 identical samples against one sample, every line | 2.3e-14 | 1e-12 | PASS |
| E2 lowest non-uniform or transverse (minus) | 0 | 1e-12 | PASS |
| E2b mass flow, the reference on the records' periods | 2.7e-15 | 1e-12 | PASS |
| E2b thrust, the same | 1.8e-15 | 1e-12 | PASS |
| E3 (C1 64 x 12 to 8 ms, inside L4c's run, 23:14 to 23:22 CST) the last millisecond against `ofChamber` | 0 (bit for bit) | 1e-12 | PASS |
| E3b (P2's run, base alone, no liquid) the last period against `ofChamber` | 0 (bit for bit; igniter 0 W) | 1e-12 | PASS |
| E4 (a) L5's hand example through files: 92.5, 107.5, 5.40832691319598, 5.02493781056044, 5, 4, no slot left | each exact to the digits printed | 1e-12 | PASS |
| E4 (b) a mesh run at ratio 2: rise 2 at order 1, 0.666666666666667 at order 2, no fall | exact | 1e-12 | PASS |
| E5 P2's run prints its evaluation, labelled not the judged window; the file (110 rows: 7 meta, 13 lines, 19 beside, 5 quantities, 66 contributions) read back by the tool | the 5 central values identical to every digit written | prints and round-trips | PASS |

- E2's two failures are in the test's reference, as E2b (registered after them, before it was written) shows: with the periods the records carry, the same windows agree to 3e-15.
- Unchanged beside the new code: tier 1's selftest 0 failed (R4's seven lines as before); `crucible_ledger_tests` prints its 61 lines identical to runfail's run of main without the liquid line (L6a's two registered FAILs among them, 8.291e-7 as recorded in LEDGER.md).
- E3's run reproduced L4, L4b and L4c's printed values (L4b's residual bar fails as recorded in LEDGER.md, 1.94%; the driver's "1 failed" is that line). Beside the ledger on C1, from the same evaluation: the power in against the booked inlet energy flow 7.3e-17 of the available power, and the booked budget's closure -4.8e-16, so the supply side and the engine's own budget close in the evaluation's arithmetic; eta from the elements 0.6484, and the closure contribution on eta +0.0059 (eta from the booked F_vac and outflow; the elements' thrust is 0.46% below the booked F_vac). One sample over a millisecond, so no settling contribution: these are C1's development numbers, not a band.
- P2's evaluation is of a chamber filling at 1 ms of the H2 lead (storage -43% of the available power, eta from the elements 26.7, the elements' thrust 24% of the booked F_vac): development output that only exercises the path. Not a performance value.
- Rebuilt on main 093f93f (23:33 CST): the same lines and verdicts for E1 to E5. A development run on the base plus one level with the LOX open from 0.2 to 0.3 ms took the composite's rings and the injected liquid's power in through the evaluation without error (no liquid reached the exit in that time). Its "booked budget's closure" line is +1.8e-6 of the available power, and P2's is -2.4e-5, against -4.8e-16 on C1: in tier 1 a booked energy source is missing from that reported line (candidates: the turbulence correction's energy and the clipped and prescribed rho k, which the composite's Measurements does not sum). It enters no quantity or band. Open.

## 10. The booked closure line in tier 1 (check E6)

**Registered 29 November, about 23:45 CST, before the change it judges.** Section 9's open item: the reported line "the booked budget's closure" (inlet + igniter + liquid in + wall heat - outlet - liquid out - wall loss - storage, over P_av) is -2.4e-5 on P2's run and +1.8e-6 on the LOX smoke run, against -4.8e-16 on C1, while tier 1's own budget (a) closes to 3e-15.

**What the reading finds** (core/flow.cpp `rhs`, core/transport.cpp, `Amr::budget`): the gas's energy changes by the integral of the booked energy rate (the inlet's and the outlet's convective and viscous flows, the wall heat, the igniter, body work and heating) plus the turbulence correction's energy (`compensatedCorrection`, booked apart) plus the spray's exchange. Tier 1 has no body force or heating. The clipped and the prescribed rho k are booked at fixed total energy and do not enter it. So the line omits two things: **the turbulence correction's energy** (Hasan-Pecnik corrections are on in tier 1; C1 runs without them, which is why C1 closes), and, on more than one level, **the igniter's energy on the levels above the base** (each level books its owned cells' share; the evaluation took level 0's alone, and the power in did too). The spray's exchange cancels between gas and liquid if both sides book the same amount.

**The change.** The running totals sum over every level: the igniter's energy, the turbulence correction's energy, the clipped and prescribed rho k, and the gas's exchanged energy (the composite's Measurements leaves them at zero). The power in takes the igniter summed over the levels. The closure line adds the turbulence correction's energy as a booked source; it stays out of P_av (it is a model's energy, not a supply), so it falls in the ledger's residual. The evaluation prints beside it each source's mean power over the window: the correction, the clipped and the prescribed rho k, the igniter (level 0 and all levels), the exchanged energy as the gas booked it and as the liquid booked it.

**E6, pass bars.** On P2's run (base alone, to 1 ms) and on the LOX smoke run (base plus one level, LOX open from 0.2 to 0.3 ms): |the closure line| at most 1e-9 of P_av. The bar is derived: the boundary integrals are plain sums over about 1e4 to 1e5 steps with terms up to about ten times P_av, about 1e-10 of P_av at round-off, and a tenfold margin. **Expected:** the correction's mean power on P2 about +158 W (from -2.4e-5 times P_av of 6.64 MW; derived), and on the LOX run about -20 W (+1.8e-6 times 10.9 MW), unless the gas's and the liquid's exchanged energies differ there; the printed sources say which.

**E6: PASS** (29 November, 23:45 to 23:46 CST, backhouse RAM disk, gcc 13.3, 0 warnings, one thread; measured).

| Run | Closure line over P_av | Bar | The turbulence correction's mean power | Expected |
|---|---|---|---|---|
| P2 (base alone, to 1 ms) | 5.6e-16 | 1e-9 | +157.6 W | about +158 W |
| LOX smoke (base plus one level, LOX from 0.2 to 0.3 ms) | -4.3e-17 | 1e-9 | -19.58 W | about -20 W |

- The omitted source was the turbulence correction's energy, as read; with it the closure falls from -2.4e-5 and +1.8e-6 to round-off.
- The spray's exchange books the same on both sides: -28,769.62 W as the gas booked it and as the liquid booked it, apart by 7e-13 W (LOX run).
- The clipped rho k is 0 in both windows. The prescribed rho k (1,892 W on P2, 749 W on the LOX run) is booked at fixed total energy and correctly stays out of the line.
- The igniter is 0 W over both windows, so the summing of the igniter over the levels is a correction made by reading and is not yet exercised by a run.
- E3b still passes bit for bit. E2's lines are unchanged.
- E4 (`assemble_band.py --selftest`, L5's hand example through files) ran on backhouse's Python 3.12.3 at 23:13, 23:34 and 23:39 CST: all eleven lines PASS each time.

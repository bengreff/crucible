# evaluate: tier 1's evaluation step (night of 29 November 2026)

Worker "evaluate", branch `worktree-agent-af27577bfc0023892`. Started 22:48 CST on runfail's then-unbuilt branch; written on the Mac by reading while backhouse was closed; rebased onto main (runfail's work built) at about 23:11 and again onto the lead's later commits; built and checked on backhouse's RAM disk (`/dev/shm/n29_evaluate`) from 23:12. State at about 23:40 CST below. The SHAs are those after the last rebase, onto main 7f883db (rebuilt and rechecked at 23:39 on 12db9f6 with the same verdicts; main's later commits to 7f883db touch docs only); they change if the branch is rebased again.

## Registered

`docs/evidence/EVALUATION.md`: registered at 22:55 before any code (on main as 8b3a6cb), clarified at 23:08 before any build (on main), E2b at 23:15 after E2's first run and before E2b existed (69f24b4), results in section 9 (f3e0826, 864baa5, cf65672). The liquid line's definition is in `docs/LEDGER.md` (4c21df2).

## Written and BUILT (0 warnings, gcc 13.3)

| Commit | What |
|---|---|
| becb66a | `core/evaluation.hpp/.cpp`: `exitRings` (one Flow's exit column at the face under an ownership test: one code path for a single Flow and each AMR level), `Totals`/`Record`, `evaluate` over a window, `settling`, `protocolBand`, `report`, `write`. `core/ledger.*`: `Element::liquidEnthalpy`, `Sums::liquid` and the line `Ledger::liquid` (in `sums`/`fromSums` as runfail's turbulent line; in the residual and the table only when not zero; in `totalEnergyFlow`). `tests/evaluation_tests.cpp` (E2), ctest `evaluation_verification` |
| 4c35cce | `tests/rl10_tier1.cpp`: a record per sample (the last 2,001 held), the evaluation at t_s before the parcel rate doubles (written then), printed and written again at the end, or over the last samples (labelled not judged) for a run that never reached a check; `judgeSeries` is `settle()` itself on a full 20 ms window; E1 in the selftest; E3b at the end |
| 8a683a9 | E3 in `tests/ledger_c1.cpp`, after L4c on the same run |
| ab135f7 | `tools/assemble_band.py` (E4 is `--selftest`) |
| cda0640, 9581ec0 | fixes found by rereading before any build: an ambiguous braced `insert`; NaN-blind `std::max` in E2, E3 and E3b |
| 52dd78b | E2b |
| 5d98498 | the evaluation never stops the run: `evaluate`, the file's write and E3b caught and printed |

## Results (measured; EVALUATION.md section 9)

- E1 PASS (1.6e-11 against 1e-9; 0 on a constant). E3 PASS (C1, bit for bit). E3b PASS (P2's run, bit for bit). E4 PASS (L5's six values exact, the mesh deviations exact). E5 PASS (P2's evaluation printed, its file of 110 rows read back with identical central values).
- **E2 FAILS two of eight bars as registered** (mass flow 3.6e-12, thrust 5.0e-12 against 1e-12): the test's reference used the periods it drew, the evaluation the differences of record times near up to 1 s. **E2b PASS** (2.7e-15, 1.8e-15), registered after E2 and before it was written. So `evaluation_verification` exits 1 by E2's registered lines, as `ledger_verification` does by L6a's.
- Unchanged: tier 1 selftest 0 failed; `crucible_ledger_tests` 61 lines identical to runfail's run on main without the liquid line; L4 to L4c's lines as recorded.
- The smoke stage (the guarded driver, P2 again, and a base-plus-one-level run with the LOX open from 0.2 to 0.6 ms): see the end of this file.

## How to rerun

`docs/evidence/night_2026-11-29/evaluate/ev.sh <root>` (build, E2, the ledger's checks, the selftest with E1, P2's run with E3b and E5, E4) and `evaluate/e2b_e3.sh <root> e2b|e3|smoke`, each piped as `ssh backhouse 'wsl -d Ubuntu -- bash -s <root> [stage]' < script` with root `/dev/shm/n29_evaluate`, the tree from `git archive HEAD | ssh backhouse "wsl -d Ubuntu -- tar -x -m -C <root>/ev"`.

## Design choices made tonight, and the open questions

1. **Where unevaporated liquid lands (the main open question for Ben).** On a new line, `liquid`: the liquid element's energy above the supply's dead state, less its axial kinetic energy. Not thermal (a cold liquid sits below the gas at 0 K by its latent heat less its sensible heat, about -0.13 MJ/kg for LOX at 90 K, guessed, so thermal would take a negative share that is not heat); not bound (O2 is its own dead state); and not unmixed, though its chemical part is formally that, because the protocol's reading of a miss names "atomisation and evaporation" apart from "mixing". It is printed with its two parts: "as unmixed O2 gas" and "the rest". The alternative, booking the chemical part in unmixed and the phase part in a "phase" line, gives the same residual; it is a choice of reading, not of arithmetic.
2. **The liquid's kinetic split is approximate.** `Spray::ledger()` books outflow energy and axial momentum only, so the liquid's transverse kinetic energy and its spread in axial speed fall in the liquid line. An outflow kinetic-energy total in `core/spray.*` (the spray worker's) would separate them.
3. **Settling in the protocol's band only if unsettled.** The protocol enters the settle SE in a range only for an unsettled run; LEDGER.md section 5 carries settling always. Both bands are printed; nothing in the protocol changes. Ben or the Director may prefer one.
4. **Closure on eta only.** eta is the ledger's (from the elements); the closure contribution is eta from the booked F_vac and outflow less it (+0.0059 on C1, measured). F_vac, Isp and c* are booked quantities and carry none.
5. **Richardson order 1 by default** in the tool (a guess, stated in its output); the protocol says "the Richardson estimate" without an order.
6. **Records are not in the checkpoint.** A restart inside the judged window gives a shorter window, flagged and not judged for settling; the evaluation file is written at t_s as well as at the end.
7. **The implicit step's passing mode:** the rings and totals are the step end's, not the interpolated sample's (development only).
8. **The power in takes the gas supplies by definition** (as `ofChamber`), and the booked inlet energy flow is printed beside it; the liquid's is booked (the spray's injected energy).
9. **The liquid's wall loss** (kinetic energy lost at inelastic wall impacts) is booked in the wall heat line.
10. For runfail, seen in passing: tier 1's checkpoint keeps `previousComposite`'s integrals but not `inletEnergy` and `outletEnergy`, so after a restart the first period mean of the energy flows would be wrong. `sample()` does not use them today.
11. Not done: the evaluation of item 5's continuation window (twice the parcel rate). No run has reached t_s, so the judged path (a full 20 ms window with liquid leaving) has run only on E1's and E2's synthetic inputs.

## The rebuild on main's head and the smoke stage (measured, 23:33 to 23:37 CST)

- Rebased onto main 093f93f and rebuilt all four targets: 0 warnings. ev.sh again: E2 and E2b, the ledger's 61 lines, the selftest with E1, P2 with E3b, E4 and E5 give the same lines and verdicts as the first build.
- The smoke stage (not a registered check): the guarded driver rebuilt, the selftest and P2 again (P2's evaluation file identical, every row but the label), then a development run on the base plus one level (149 x 16, finest 298 x 32), one thread, the LOX open from 0.2 ms, to 0.3 ms: it ran in 1.5 minutes, the composite's exit rings and the injected liquid's power in went through the evaluation without error, and `lox_DEVELOPMENT_evaluation.tsv` was written; no ring kept its cell value. No liquid reached the exit, so the liquid element has run only on E2's synthetic windows. A first try to 0.6 ms passed 0.39 ms in about 3 minutes, then ran 6 more minutes through the LOX ramp without reaching its next flush; I stopped it by its PIDs (my own run).
- **Open, found here:** the evaluation's "booked budget's closure" line (inlet + igniter + liquid in + wall heat - outlet - liquid out - wall loss - storage, over P_av) is -2.4e-5 on P2 and +1.8e-6 on the LOX run, against -4.8e-16 on C1, while tier 1's own budgets close to 3e-15. A booked energy source is missing from that line in tier 1. The candidates are L4c's booked sources (the turbulence correction's energy, the clipped and the prescribed rho k), which the composite's Measurements leaves at zero or does not sum. It is a reported line, not judged, and does not enter any quantity or band.

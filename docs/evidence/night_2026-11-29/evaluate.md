# evaluate: tier 1's evaluation step (night of 29 November 2026)

Worker "evaluate", branch `worktree-agent-af27577bfc0023892`, based on runfail's branch at 299bfc3 (its eight commits above main db76479 are NOT BUILT). Started 22:48 CST. Everything below was written on the Mac by reading; **nothing is built or run** (backhouse was closed while its disk was repaired; the Mac takes no builds or tests tonight).

## What is registered

`docs/evidence/EVALUATION.md` (605d570 here, 8b3a6cb on main), committed at about 22:55 CST before any code: what the evaluation reports, how, and checks E1 to E5 with their bars.

## What is written (NOT BUILT)

| Commit | What |
|---|---|
| edf5299 | `core/evaluation.hpp/.cpp`: `exitRings` (one Flow's exit column at the face under an ownership test: one code path for a single Flow and each AMR level), `Totals`/`Record`, `evaluate` over a window, `settling`, `protocolBand`, `report`, `write`. `core/ledger.*` additive: `Element::liquidEnthalpy`, the line `Ledger::liquid` (in the residual and the table only when not zero; in `totalEnergyFlow`). `tests/evaluation_tests.cpp` (E2) with ctest `evaluation_verification`; `core/evaluation.cpp` in `crucible_core` |
| ac65761 | `tests/rl10_tier1.cpp`: a record per sample (the last 2,001 held), the evaluation at t_s before the parcel rate doubles (written then), printed and written again at the end, or over the last samples (labelled not judged) for a run that never reached a check; `judgeSeries` is `settle()` itself on a full 20 ms window; E1 in the selftest; E3b at the end |
| cb4f979 | E3 in `tests/ledger_c1.cpp`, after L4c on the same run |
| 6101427 | `tools/assemble_band.py` (E4 is `--selftest`), not run |
| 3ce098a | a fix found by rereading: an ambiguous braced `insert` |

## How to build and check (whoever has backhouse next)

1. After runfail's pa.sh has built its branch and the lead has merged it: `git rebase main` here.
2. Send the tree: `git archive HEAD | ssh backhouse 'wsl -d Ubuntu -- bash -c "mkdir -p /dev/shm/n29_evaluate/ev && tar -x -C /dev/shm/n29_evaluate/ev"'` is the shape; through cmd.exe pipe a script instead (`bash -s < file`), and `touch` the files sent (runfail's note: archive times can be older than the objects).
3. `ssh backhouse 'wsl -d Ubuntu -- bash -s' < docs/evidence/night_2026-11-29/evaluate/ev.sh` with root `/dev/shm/n29_evaluate` (RAM disk only; keep the ssh session attached). It builds `crucible_evaluation_tests`, `crucible_ledger_tests`, `crucible_rl10_tier1`, `crucible_ledger_c1` at -j 4 and runs E2, the ledger's own checks, the tier 1 selftest (R4 and E1), P2's 1 ms run (E3b, E5: the evaluation printed and `e1s_evaluation.tsv` written), then `assemble_band.py --selftest` (E4) and the tool on P2's file (E5). Output in `<root>/log/ev.out`.
4. E3 apart: `CRUCIBLE_EQ_TABLE=/home/greff/crucible_wf/table_a.bin ./crucible_ledger_c1` (L4c's run, about 12.5 minutes on one thread, measured by the ledger worker).
5. Expect compiler corrections: none of this has seen a compiler.

## Design choices made tonight, and the open questions

1. **Where unevaporated liquid lands (the main open question for Ben).** On a new line, `liquid`: the liquid element's energy above the supply's dead state, less its axial kinetic energy. Not thermal (a cold liquid sits below the gas at 0 K by its latent heat less its sensible heat, about -0.13 MJ/kg for LOX at 90 K, guessed, so thermal would take a negative share that is not heat); not bound (O2 is its own dead state); and not unmixed, though its chemical part is formally that, because the protocol's reading of a miss names "atomisation and evaporation" apart from "mixing". It is printed with its two parts: "as unmixed O2 gas" and "the rest". The alternative, booking the chemical part in unmixed and the phase part in a "phase" line, gives the same residual; it is a choice of reading, not of arithmetic.
2. **The liquid's kinetic split is approximate.** `Spray::ledger()` books outflow energy and axial momentum only, so the liquid's transverse kinetic energy and its spread in axial speed fall in the liquid line. An outflow kinetic-energy total in `core/spray.*` (the spray worker's) would separate them.
3. **Settling in the protocol's band only if unsettled.** The protocol enters the settle SE in a range only for an unsettled run; LEDGER.md section 5 carries settling always. Both bands are printed; nothing in the protocol changes. Ben or the Director may prefer one.
4. **Closure on eta only.** eta is the ledger's (from the elements); the closure contribution is eta from the booked F_vac and outflow less it. F_vac, Isp and c* are booked quantities and carry none.
5. **Richardson order 1 by default** in the tool (a guess, stated in its output); the protocol says "the Richardson estimate" without an order.
6. **Records are not in the checkpoint.** A restart inside the judged window gives a shorter window, flagged and not judged for settling; a restart after t_s loses the judged evaluation from the end's print, but the file written at t_s stays. Adding the records to the checkpoint is a format change (the format already changed tonight).
7. **The implicit step's passing mode:** the rings and totals are the step end's, not the interpolated sample's (development only).
8. **The power in takes the gas supplies by definition** (as `ofChamber`), and the booked inlet energy flow is printed beside it; the liquid's is booked (the spray's injected energy).
9. **The liquid's wall loss** (kinetic energy lost at inelastic wall impacts) is booked in the wall heat line.
10. For runfail, seen in passing: tier 1's checkpoint keeps `previousComposite`'s integrals but not the new `inletEnergy` and `outletEnergy`, so after a restart the first period mean of the energy flows would be wrong. `sample()` does not use them today.

## Time line (the Mac's clock)

22:48 start; 22:55 EVALUATION.md committed; 23:02 core and E2; 23:04 driver; 23:05 E3; 23:06 tool; 23:08 these notes.

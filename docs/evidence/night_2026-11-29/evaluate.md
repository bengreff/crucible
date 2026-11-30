# evaluate: tier 1's evaluation step (night of 29 November 2026)

Worker "evaluate", branch `worktree-agent-af27577bfc0023892`. Started 22:48 CST on runfail's then-unbuilt branch; written on the Mac by reading while backhouse was closed; rebased onto main 4808504 (runfail's work built) at about 23:11; built and checked on backhouse's RAM disk from 23:12. State at 23:16 CST below.

## Registered

`docs/evidence/EVALUATION.md`: registered at 22:55 before any code (on main as 8b3a6cb), clarified at 23:08 before any build (on main), E2b at 23:15 after E2's first run and before E2b existed (3021bb5), results in section 9 (2b234bc). The liquid line's definition is in `docs/LEDGER.md` (25cbd60).

## Written and BUILT (0 warnings, gcc 13.3), commits above main 4808504

| Commit | What |
|---|---|
| 1d6a7b4 | `core/evaluation.hpp/.cpp`: `exitRings` (one Flow's exit column at the face under an ownership test: one code path for a single Flow and each AMR level), `Totals`/`Record`, `evaluate` over a window, `settling`, `protocolBand`, `report`, `write`. `core/ledger.*`: `Element::liquidEnthalpy`, `Sums::liquid` and the line `Ledger::liquid` (in `sums`/`fromSums` as runfail's turbulent line; in the residual and the table only when not zero; in `totalEnergyFlow`). `tests/evaluation_tests.cpp` (E2), ctest `evaluation_verification` |
| 8196538 | `tests/rl10_tier1.cpp`: a record per sample (the last 2,001 held), the evaluation at t_s before the parcel rate doubles (written then), printed and written again at the end, or over the last samples (labelled not judged) for a run that never reached a check; `judgeSeries` is `settle()` itself on a full 20 ms window; E1 in the selftest; E3b at the end |
| df765ab | E3 in `tests/ledger_c1.cpp`, after L4c on the same run |
| d0b469a | `tools/assemble_band.py` (E4 is `--selftest`) |
| 188690d, bb04d3e | fixes found by rereading before any build: an ambiguous braced `insert`; NaN-blind `std::max` in E2, E3 and E3b |
| 81f4c34 | E2b |

## Results (measured; EVALUATION.md section 9)

- E1 PASS (1.6e-11 against 1e-9; 0 on a constant). E3b PASS (bit for bit). E4 PASS (L5's six values exact, the mesh deviations exact). E5 PASS (P2's evaluation printed, its file of 110 rows read back with identical central values).
- **E2 FAILS two of eight bars as registered** (mass flow 3.6e-12, thrust 5.0e-12 against 1e-12): the test's reference used the periods it drew, the evaluation the differences of record times near up to 1 s. **E2b PASS** (2.7e-15, 1.8e-15), registered after E2 and before it was written.
- Unchanged: tier 1 selftest 0 failed; `crucible_ledger_tests` 61 lines identical to runfail's run on main without the liquid line.
- E3 (inside L4c's C1 run, about 12.5 minutes on one thread): running from 23:14, `/dev/shm/n29_evaluate/log/e3_c1.log`.

## How to rerun

`docs/evidence/night_2026-11-29/evaluate/ev.sh <root>` (build, E2, the ledger's checks, the selftest with E1, P2's run with E3b and E5, E4) and `evaluate/e2b_e3.sh <root> e2b|e3`, both piped as `ssh backhouse 'wsl -d Ubuntu -- bash -s <root> [stage]' < script` with root `/dev/shm/n29_evaluate`, the tree from `git archive HEAD` extracted in `<root>/ev` with `tar -x -m`.

## Design choices made tonight, and the open questions

1. **Where unevaporated liquid lands (the main open question for Ben).** On a new line, `liquid`: the liquid element's energy above the supply's dead state, less its axial kinetic energy. Not thermal (a cold liquid sits below the gas at 0 K by its latent heat less its sensible heat, about -0.13 MJ/kg for LOX at 90 K, guessed, so thermal would take a negative share that is not heat); not bound (O2 is its own dead state); and not unmixed, though its chemical part is formally that, because the protocol's reading of a miss names "atomisation and evaporation" apart from "mixing". It is printed with its two parts: "as unmixed O2 gas" and "the rest". The alternative, booking the chemical part in unmixed and the phase part in a "phase" line, gives the same residual; it is a choice of reading, not of arithmetic.
2. **The liquid's kinetic split is approximate.** `Spray::ledger()` books outflow energy and axial momentum only, so the liquid's transverse kinetic energy and its spread in axial speed fall in the liquid line. An outflow kinetic-energy total in `core/spray.*` (the spray worker's) would separate them.
3. **Settling in the protocol's band only if unsettled.** The protocol enters the settle SE in a range only for an unsettled run; LEDGER.md section 5 carries settling always. Both bands are printed; nothing in the protocol changes. Ben or the Director may prefer one.
4. **Closure on eta only.** eta is the ledger's (from the elements); the closure contribution is eta from the booked F_vac and outflow less it. F_vac, Isp and c* are booked quantities and carry none.
5. **Richardson order 1 by default** in the tool (a guess, stated in its output); the protocol says "the Richardson estimate" without an order.
6. **Records are not in the checkpoint.** A restart inside the judged window gives a shorter window, flagged and not judged for settling; the evaluation file is written at t_s as well as at the end.
7. **The implicit step's passing mode:** the rings and totals are the step end's, not the interpolated sample's (development only).
8. **The power in takes the gas supplies by definition** (as `ofChamber`), and the booked inlet energy flow is printed beside it; the liquid's is booked (the spray's injected energy).
9. **The liquid's wall loss** (kinetic energy lost at inelastic wall impacts) is booked in the wall heat line.
10. For runfail, seen in passing: tier 1's checkpoint keeps `previousComposite`'s integrals but not `inletEnergy` and `outletEnergy`, so after a restart the first period mean of the energy flows would be wrong. `sample()` does not use them today.
11. Not done: the evaluation of item 5's continuation window (twice the parcel rate), and no run has yet reached t_s, so the judged path (a full 20 ms window with liquid) has run only in E1's synthetic series and E2's synthetic windows.

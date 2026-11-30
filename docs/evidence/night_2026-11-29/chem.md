# Night of 29 November 2026: worker "chem" (our own stiff integrator, route R)

The design, every check and every result are in `docs/evidence/CHEM_INTEGRATOR.md`. These notes are the state and the next steps.

## Where it stands (23:50 CST)
- Route R (RODAS3, our own, per cell, fixed arrays, inline LU, element and energy projection) is built and checked on backhouse's RAM disk, OFF by default (`CRUCIBLE_CHEM_STIFF=1` or ReactingFlow::setStiffRoute).
- The default path is unchanged: chemistry_skip and chemistry_pair print the same lines as main's ade40d4 (R5, measured by diff).
- Passes: R0' (observed order), R2 (elements 4.4e-16, energy 1.0e-13 c_v T), R6 (duct), R1 on equilibrium states.
- Fails (kept on record): R0 (bad problem), R1's Y bar on ignition, mixed and rich-class states (worst 958 units against a bar of 100; CVODES's own worst 51), R3 (11.3% of H0's 4,203 dumped rows refused by the 500-attempt cap).
- Amendment A1 (weighted element projection) fixed the burnt states (1,571 to 1.03 units) and halved the dump's refusals (1,026 to 476).
- Tightening the tolerance 10 times cuts the error 9 to 17 times but refuses 28.6% of the dump: an order-3 scheme cannot meet R1 within the cap.
- H0's dump: copied read-only from `/dev/shm/n29_tables/runs/hot/refused_0.csv` (md5 ecaa1351) to `/dev/shm/n29_chem/runs/h0_refused_0.csv`.
- Outputs (per-sample refusal lines dropped) and the scripts: `night_2026-11-29/chem/`.

## What ran where
- Everything on backhouse's RAM disk, `/dev/shm/n29_chem` (src, build, runs, tmp), foreground ssh, 1 or 2 threads, nice 5. Nothing of this worker runs there now.

## Next (in order)
1. RODAS4 from the published rodas.f coefficients, R0' at order 4, then R1 to R4.
2. Scale the (T, Y) linear system; measure the element drift before the projection.
3. Our own rates, Jacobian and NASA-7 energy as a rodas3 system (the device kernel).
4. H0 with route R: `CRUCIBLE_CHEM_STIFF` is in a checkpoint's signature, so it cannot be set on i10s's restart (the lead's call).

## Update 23:56 CST: amendment A2, RODAS4 (measured)
- RODAS4 (Hairer and Wanner's coefficients via Boost 1.83's rosenbrock4.hpp; `CRUCIBLE_CHEM_STIFF=4`, `--scheme 4`) passes R1 on all 3,644 of H0's dumped rows it integrates (largest 51 units against 100; T 3.3), R2, R5, R6.
- Still failing: R3 (559 of 4,203 dumped rows, 13.3%, refused by the 500-attempt cap), R1 on one ignition sample (232 units), R0' as worded (order 5.34 at the last halving, above the 5.3 band).
- Route R stays OFF in the march: with R3 failing, 1 in 8 of the hot window's CVODES cells would still go to CVODES, so the device path keeps its CPU fallback.

## Hand-over (00:00 CST)
- Run 6 (reported only): RODAS4 at a 2,000-attempt cap takes all 3,801 rich-class dumped rows with R1 met (51 units); 70 of 212 "dY above dY_max" rows still refused (median 1,340 attempts, a third rejected).
- Route R stays OFF in the march: R3 (work bound) fails at the registered cap, so the CPU fallback would remain.
- First next step: RODAS4 with a PI step-size controller and a scaled linear system, registered before code, then R3 on H0's dump at cap 500. Details in CHEM_INTEGRATOR.md section 7.
- Nothing of this worker runs on backhouse. Its RAM-disk tree `/dev/shm/n29_chem` (src, src2, build, build2, runs, tmp) is left in place for the next owner.

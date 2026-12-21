# Lean prototypes, 21 December 2026 (throwaway, for the compute budget)

Not the engine. They answer one question: what does an evaluation cost if the tool marches straight to steady flow
with one tabulated gas, instead of simulating the startup with 10 species?

Case: C1 (checker/docs/evidence/CHAMBER_C1.md), same contour, supply and h2o2.yaml equilibrium, inviscid. MUSCL (van Albada) + HLLC,
two-stage local time step. Measured on the Mac (M2 Pro, 6 threads, FP64) unless noted. Machines were shared.

| Grid | Wall | Vacuum Isp | Repo, LocalEquilibrium to 5-8 ms |
|---|---|---|---|
| 32x6 | 0.51 s | 428.74 s | 427.99 s |
| 64x12 | 1.60 s | 428.63 s | 428.59 s (2,375 s wall on 5 threads; 168 s on 1 thread with Table A) |
| 128x24 | 6.29 s | 428.55 s | 430.01 s (11,457 s wall) |
| 256x48 | 35.3 s | 428.57 s | never run (estimated 25 h) |
| 512x96 (4070, FP32) | 4.3 s | 428.58 s (mass flow still 8e-5 high) | |

- 1-D ideal rocket with the conical factor: 429.06 s. The repo's 128x24 value is 0.34% above this series. Cause not found.
- FP32 and FP64 give the same Isp to every printed digit at 128x24 and 256x48.
- RTX 4070 Ti SUPER while other jobs held it at 100%: 5 to 6e8 cell updates/s FP32, 1.6 to 1.7e7 FP64 (large grids).
- Mac: about 1e7 updates/s on 6 threads (large grids), 2.5e6 on one.
- pions.cpp: 2.0e7 particle steps/s on one thread. Monoenergetic 0.81c pions, no decay, 12 T: 0.803 (repo's decay-off rows 0.808).
  With hydrogen in the bore (Bethe loss only, assumed pion spectrum, no nuclear interactions, uniform fill, 3.8 m nozzle):
  0.18% of the charged kinetic energy goes into 0.3 kg/m3, 5.6% into 10 kg/m3. At 12 T, beta = 1 at 1 eV is 0.30 kg/m3 (derived).
  **Open nozzle, single pass, pions only. LaPointe 1989 (NASA CR-185131) traps the products and heats mostly by muons and electrons; see docs/SESSION_HANDOFF.md.**

Build: `clang++ -O3 -fno-math-errno -ffp-contract=fast -mcpu=native -std=c++17 -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp cpu.cpp -o cpu`
(run table.py with ~/venvs/crucible first; `./cpu 64 12 6 60000 1e-6`). Do not add -ffast-math.

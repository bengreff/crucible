# Tables for every chemistry state: the cover of the CVODES fallback (29 November 2026)

Status (29 November 2026, about 21:57 CST): the fallback measured in tier 1's H2 lead, and the cover designed with its gates, stated before any of its code. SPEED_PLAN.md (section 3, *Tables for every chemistry state*; section 4, *The chemistry fallback*; section 5, item 5) asks that the march never call CVODES: on the GPU path a CPU fallback caps the gain at 1.8 to 3 times. Every number is labelled measured, derived or guessed.

## 1. The fallback as it is (measured, backhouse, 29 November)

**Instrument** (3eb1576): `ReactingFlow::Stats::fallback` counts each CVODES update by Table B's cause, with "outside the axes" split by its axis, and records the refused states' ranges and the thread time inside CVODES. `Stats::hOnly` bins the f_H = 1 updates by Y_H decade and T band. The counts are not checkpointed. Tier 1 prints `fallbackReport` per level beside the skip line.

**Run a0:** tier 1 development, base mesh alone (149 × 16, `CRUCIBLE_T1_LEVELS=0`), explicit, the 20 ms lead from 0 to 1 ms, 4 threads, `rl10_s.bin` (md5 1be4531e), nice 10. Backhouse was shared at load 35 to 49 on 28 threads (another project's jobs), and the run got 75% of one core on average (`/usr/bin/time`), so its wall times are not the machine's pace.

| Route | Updates to 1 ms | Share |
|---|---|---|
| Table B | 0 | 0 |
| Skipped (lever A; 296 of them by the cold limit) | 6,345,218 | 89.2% |
| CVODES | 771,022 | 10.8% |

The CVODES updates by reason:

| Reason | Updates | CVODES thread time | T [K] | rho [kg/m³] | Y_H |
|---|---|---|---|---|---|
| no H or O (Table B's cause) | 241,923 | 4.75 s | 300 to 308 | 0.0110 to 0.0114 | 0 |
| f_H = 1, no O (H2, H and inerts) | 529,099 | 16.69 s | 201 to 1,261 | 0.0051 to 0.172 | 0 to 5.3e-16 |
| anything else | 0 | | | | |

The f_H = 1 updates by T band: 271,985 at 200 to 500 K, 253,096 at 500 to 1,000 K, 4,018 at 1,000 to 2,000 K, none above. Every one has Y_H at most 1e-14 (the largest 5.3e-16).

**What the classes are** (inferred from the skip's rule, not traced cell by cell):
- *No H or O:* the cell's clipped composition is the N2 fill alone (T 300 to 308 K, rho 0.011, the start's 1 kPa N2), yet the skip did not take it. The skip reads the partial densities and counts a negative one as present. So these cells carry a negative trace of some reactive species, which the CVODES path clips to 0. CVODES then integrates pure N2, where every rate is zero.
- *f_H = 1 at 200 to 500 K:* the same, in H2: the skip takes H2 alone at or below 500 K, so these carry a negative trace of another reactive species.
- *f_H = 1 above 500 K:* H2 (with N2) heated above the skip's 500 K, from 500 to 1,261 K. With no O present, the only chemistry left is H2's dissociation and the H atoms' recombination.
- None is the H2 and O2 mixing layer, and none is below the 200 K cold limit: the lead has no O, and the limit froze 296 updates.

**The fallback's share of the wall, a0:** react() took 15.6 s of the run's 183 s (8.5%), and CVODES 21.4 thread-seconds over 4 threads (measured, under the load above). On the base mesh, then, the fallback is about 3 to 9% of the wall (derived: 21.4/4 to 15.6 s over 183 s), not SPEED_PLAN's 33 to 55%. That figure was derived for 3 levels from lever A's Mac timing. a1 (1 level) measures it with finer levels.

## 2. The cover

Neither Table B's f_H axis nor a new table is the right tool for these states. With no O present, f_H = 1 is the degenerate end of Table B's axis (its builder flags f_H 0 and 1 as nodes c cannot describe), and the chemistry left has one degree of freedom. Two rules cover every class measured, without CVODES and without a table.

**Route I, inert after clipping.**
- *When:* FiniteRate, the cell not skipped, and its clipped mass fractions (as the CVODES path passes them) contain no reactive species.
- *What:* the cell is set to its clipped, normalised composition, exactly what the CVODES path writes back after an integration that changes nothing.
- *Why exact* (derived): with no reactive species present every rate of progress is zero (5b's argument), so CVODES returns its start state. The CVODES path then clips and normalises the same vector the route sets. Gate I1 checks this bit for bit.

**Route P, the closed molecule-atom pair (X2 and X: H2 and H, or O2 and O).**
- *When:*
  - FiniteRate without the PaSR closure, the cell not skipped and not cold;
  - every species with a positive clipped mass fraction is X2, X or inert (no reaction changes it), and X2 or X is present;
  - T is at least 200 K and the medium's tLow of X2 and X, and at most their tHigh (200 to 6,000 K in h2o2_highT), where the medium's NASA-7 data are the mechanism's own (ReactingFlow checks the low and high ranges against Cantera's);
  - the mechanism passed the pair's check at construction (below).
- *The chemistry* (derived): every reaction direction that can start from {X2, X, inerts} has the form 2X + M_r ⇌ X2 + M_r. M_r is a three-body collider with the mechanism's efficiencies, or a named spectator such as 2H + H2 ⇌ 2H2. The other directions need a species that is absent, so their rates are zero. With x = [X] and A = 2[X2] + [X] (conserved):
  - dx/dt = −2 G (x² − [X2]/K_c), with G = Σ_r k_r(T) M_r;
  - k_r = A_r T^b_r exp(−E_r/(R T)) is the recombination's forward rate, read from Cantera at construction (Arrhenius rates only);
  - K_c = exp(−(g°_X2 − 2 g°_X)/(R T)) R T / p° comes from the medium's NASA-7 data and the mechanism's reference pressure p°. Cantera computes the reverse rates the same way.
- *The integration* (derived): over a sub-step with G, K_c and T frozen, the equation is a Riccati equation with the exact solution δ(t) = d δ0 E / (d + δ0 (1 − E)). Here δ = x − x_eq, x_eq is the positive root of x² + x/(2K_c) − A/(2K_c), d is the distance between the two roots, and E = exp(−2 G d t). It is stable at any step length and lands on x_eq in the stiff limit.
  - Each sub-step is a predictor (G, K_c at the start) and a corrector (G, K_c and T at the predicted midpoint), and T comes from the fixed internal energy by the medium's inversion after each stage.
  - A sub-step is halved until its predicted T change is at most 1e-4 T and its X change at most 1% of A. After 100,000 sub-steps the cell falls back to CVODES, counted.
- *The pair's check at construction:* every direction startable from {X2, X, inerts} must change only X2 and X (the skip's existing closure check) and be of the form above with an Arrhenius rate. Otherwise route P is off for that X, printed with the reaction. In h2o2_highT and h2o2.yaml the reactions are expected (inferred from the files) to be 2H + M ⇌ H2 + M (efficiencies H2 0, H2O 0, AR 0.63), 2H + H2 ⇌ 2H2, and 2O + M ⇌ O2 + M. The routes are off unless set (`ReactingFlow::setPairRoutes`), so every existing test keeps its path. Tier 1 sets them on (`CRUCIBLE_CHEM_ROUTES`, default 1) only after gate P3 passes.

**Order in `react()`:** Table B, the skip, the cold limit, route I, route P, CVODES. The skip's and Table B's code and stored values do not change. No table is rebuilt.

**What this cover leaves to CVODES** (not in the lead; by design, measured later):
- cells with H and O both present off Table B's f_H band (the mixing layer after t_L, before and after ignition);
- O-only gas with species other than O2, O and inerts;
- gas above 6,000 K;
- route P's sub-step cap.

The plan for the first is to widen Table B's f_H axis toward 0 and 1, with its own gates in TABLE_B.md's style. It is stated when the hot window's counts exist, not tonight.

## 3. The gates, stated before the code

**I1 (route I, exact).** A duct as in `chemistry_skip` 4 (`tests/chemistry_pair_tests.cpp`, both mechanisms), with columns of:
- N2 at 300 K with a negative trace of H2 (Y −1e-15), of O2 (−1e-15) and of H (−1e-16), and N2 alone at 1,500 K with a negative trace of H2;
- for route P (gate P2(e)): H2 with N2 (X_H2 0.5) with a negative O2 trace (−1e-15), at 300 K and at 800 K; and pure N2, which the skip takes.

One reaction substep of 1e-6 s with the routes on and one with them off, each on its own flow from the same state:
- (a) with the routes on, the negative-trace N2 columns are taken by route I, the H2 columns by route P, the pure N2 by the skip, and none is integrated; with them off, every column but the pure N2 is integrated;
- (b) route I's columns: partial densities and conserved state equal the routes-off result bit for bit.

**P1 (the pair's check).** For each mechanism, the construction finds the reactions named above for H and for O, prints them, and turns route P on for both.

**P2 (route P against CVODES on sampled states).**
- *The samples:* X = H and X = O (X2 with or without N2) at:
  - T 300, 500, 800, 1,200, 1,600, 2,000, 2,500, 3,000, 3,500 and 4,000 K;
  - rho 1e-3, 1e-2, 0.1, 1 and 10 kg/m³;
  - N2 mass fraction 0 and 0.5;
  - start atom fraction Y_X 0, 1e-15, 1e-10 and 0.01, and two placed by the pair's equilibrium at the start T and rho (Cantera's equilibrateTV): half of Y_X,eq, and Y_X,eq + (Y_X,max − Y_X,eq)/2 (above it), Y_X,max being all the X element as atoms;
  - step lengths 1e-7, 1e-5 and 1e-3 s.
- *The reference:* `ReactionStep` (CVODES, the full mechanism) at rtol 1e-10 and atol 1e-20.
- *The bars,* at every sample:
  - (a) |Y_k,route − Y_k,ref| ≤ 1e-6 max(Y_X,ref, Y_X,start) + 1e-16 for X and X2;
  - (b) |T_route − T_ref| ≤ 1e-6 T_ref;
  - (c) the inert species' Y unchanged bit for bit, and the X atoms conserved to 1e-14 relative;
  - (d) no sample hits the sub-step cap;
  - (e) on I1's duct, the H2 columns' partial densities with the routes on within 1e-14 of the cell's density of the routes-off (CVODES at tier 1's tolerances) result.
- *Reported, not gated:* tier 1's own CVODES (rtol 1e-6, atol 1e-12) against the same reference, by the same measures, and route P's sub-step counts.
- *Why these bars:* tier 1's CVODES runs at rtol 1e-6, so a route within 1e-6 of a tight reference is no worse than the integrator it replaces. The 1e-16 absolute floor is 1e-4 of tier 1's atol.

**P3 (the run level: tier 1's lead, bounded).** b0 and b1 rerun a0 and a1 (base mesh and 1 level, 0 to 1 ms, 4 threads) with the routes on.
- (a) CVODES updates in the lead: **0** at both. Any that remain are reported by reason; they are not a pass.
- (b) The series: every column of `_series.csv` (outlet flow, F_vac, both Isp_vac, p0, face pressure, c*, both wall heats) within **1e-5 relative** of the fallback run's at every 10 μs sample to 1 ms. The relative difference is |Δ| / max(|ref|, 1e-30), and a value undefined (NaN) in both counts as equal.
  - *Why 1e-5* (derived): route P agrees with tier 1's CVODES to about its rtol 1e-6 in each cell. Lever A's skip changed cells by at most 1e-14 and moved the series 3.3e-8 by 0.1 ms, so the flow amplifies a cell's change about 1e6 times over that span (derived from SPEED.md 5b). The atol-sized differences here (1e-12) would then give a few 1e-6; 1e-5 leaves a margin over that.
- (c) Budgets (a) and (c) under 1e-11, as in every tier 1 run.
- (d) The wall, reported, not gated: the shared machine makes it noisy. For a fair comparison, a fallback run (routes off) and a routes-on run start together, from the same binary and at the same nice, on the base mesh.

**Unchanged (regression):** `ctest -R "chemistry_skip|reaction"` passes as before. Table B's code, its tables and its runtime are not touched.

## 4. Results

(Filled in as measured, below this line; the sections above are not edited after this commit.)

**Direction from Ben, 22:00 (through the lead):** no benchmarking tonight, because the machines are busy. Counts are reported, not wall shares. Gate runs go one at a time at no more than 2 threads, and builds at -j 4. P3(d) is left as a script, unlaunched (`docs/evidence/night_2026-11-29/tables_p3d_wall.sh`). Section 1's wall shares stand as measured under load. They are not a pace.

**The 1-level before-run a1** (as a0, `CRUCIBLE_T1_LEVELS=1`; measured): the same two classes and no other.
- Level 0: CVODES 1,233,578 updates. 650,164 are "no H or O" (T 300 to 369 K); 583,414 are f_H 1 (200 to 1,858 K, Y_H at most 1.4e-12).
- Level 1: 3,621,561. 782,960 are "no H or O" (300 to 412 K); 2,838,601 are f_H 1 (200 to 2,345 K, Y_H at most 8.9e-12).

### Run 1 of `chemistry_pair` (22:06 CST, backhouse; `tests/chemistry_pair_tests.cpp` as first built)

h2o2.yaml only. The run stopped in the O2/O samples on "Temperature iteration did not converge", thrown by the medium's inversion inside route P.

| Gate | Result | Verdict |
|---|---|---|
| I1(a), the counts | route I 32, route P 16, skipped 16, integrated 0; off: 16 and 48 | pass |
| I1(b), columns 0-7 bit for bit | identical | pass |
| P2(e), columns 8-11 | 2.3e-30 of the density (bar 1e-14) | pass |
| P1, H2/H | 3 reactions found: the 2 expected, printed by Cantera as `2 H + M <=> H2 + M` and `2 H + H2 <=> H2 + H2`, and `2 H + H2O <=> H2 + H2O` | FAIL as worded |
| P1, O2/O | `2 O + M <=> O2 + M` | pass |
| P2(a), H2/H | 306 times the bar, at Y_H2 (1,600 K, rho 1, no N2, Y_H 1e-15, dt 1e-3 s) | FAIL |
| P2(b), H2/H | 56 times the bar | FAIL |
| P2(c), H2/H | inert species unmoved; atoms to 4.4e-16 | pass |
| P2(d), H2/H | 11 of 1,800 samples not taken (cap or range); 9.4 million sub-steps, most 87,112 in one sample | FAIL |
| Reported: tier 1's own CVODES (rtol 1e-6, atol 1e-12) on the same bars | **7,783** times (a) and **33** times (b) | |

**The causes, as far as run 1 shows them:**
- **P1.** Cantera 3.2 reads `2 H + H2O <=> H2 + H2O` as a three-body reaction whose collider is H2O alone, so H2O is not among its stoichiometric reactants. Its rate is k [H]² [H2O], zero in any cell route P takes. The extraction now drops a three-body reaction whose colliders are all species route P's cells cannot hold. The expected list in the test takes Cantera's printed form `2 H + H2 <=> H2 + H2`.
- **P2(a).** The worst sample is Y_H2, not Y_H. The bar scales X2's error by Y_X (here about 1e-6, so the bar is about 1e-12), but the reference itself carries Y_H2 ≈ 1 only to its rtol 1e-10. A bar on X2 at 1e-12 absolute is below the reference's own resolution. In route P, X2's change is exactly minus X's (P2(c)), so X carries the comparison.
- **P2(b) and (d).** The predictor-corrector is second order. At the 1e-4 T sub-step limit, its error in the largest dissociations is about 3e-5 of their change (derived: (1e-4 × d ln K_c/d ln T ≈ 52)² over the change). The sub-step's halving and doubling also wasted trials. The temperature inversion threw where a predictor at frozen T overshot into a composition the energy cannot carry.
- **The registration's premise was wrong.** It took tier 1's CVODES at rtol 1e-6 to be within about 1e-6 of a tight reference. Measured, tier 1's CVODES misses (a) by 7,783 times and (b) by 33 times on these samples. A route held to (a) and (b) as written would have to beat the integrator it replaces by those factors.

**Changes after run 1 (engineering, no bar touched):**
- PairRuntime's sub-step limit is now 2e-5 T (was 1e-4), with the step's growth and cut set from the limits' ratio, and a failed inversion rejects the sub-step instead of throwing.
- `pairReactions` drops a collider-only reaction whose rate is zero in the pair's cells.
- The test prints P2(b)'s worst sample and the samples not taken.

**P2', amended bars, stated before run 2 (22:10 CST).** P2 as registered stays on record, judged as written in every run. P2' is judged beside it.
- **(a')** For X: |Y_X,route − Y_X,ref| ≤ max(1e-6 max(Y_X,ref, Y_X,start) + 1e-16, |Y_X,tier1 − Y_X,ref|) at every sample. That is P2(a)'s bar or tier 1's own error at that sample, whichever is larger. X2 then follows from (c).
- **(b')** |T_route − T_ref| ≤ max(1e-6 T_ref, |T_tier1 − T_ref|) at every sample.
- (c), (d) and (e) unchanged.
- *Why:* route P replaces tier 1's CVODES. Its bar is "no worse than that integrator, or within P2's bar", sample by sample.

### Run 2 of `chemistry_pair` (22:09 CST, backhouse, both mechanisms; output kept in `night_2026-11-29/tables.md`)

| Gate | h2o2.yaml | h2o2_highT | Verdict |
|---|---|---|---|
| I1(a), (b) | as run 1 | as run 1 | pass |
| P2(e) | 2.3e-30 | 1.7e-29 | pass |
| P1 | H: `2 H + M <=> H2 + M`, `2 H + H2 <=> H2 + H2`; O: `2 O + M <=> O2 + M` | the same | pass |
| P2(a), H2/H and O2/O | 153 and 20 times the bar | 152 and 18 | FAIL |
| P2(b) | 18 and 19 | 21 and 18 | FAIL |
| P2(c) | atoms to 4.4e-16, no inert species moved | 4.4e-16 | pass |
| P2(d), samples not taken | 63 and 23 of 1,800 | 104 and 23 | FAIL |
| P2'(a) | 153 and 20 | 152 and 18 | FAIL |
| P2'(b) | 18 and 19 | 21 and 18 | FAIL |
| Reported: tier 1's CVODES on P2(a) and (b) | 7,783 and 33 (H); 195 and 15 (O) | 7,633 and 17; 195 and 15 | |

- **P2(d)'s samples not taken:** every one printed is at 300 K with the X element half or more in atoms (Y_X 0.25 to 0.5). Recombining that heats the gas by thousands of K, which at 2e-5 T per sub-step needs more than the 100,000-sub-step cap. Such cells go to CVODES, counted. Nothing like them is in the lead.
- **P2'(a)'s worst sample:** H2 at 1,600 K, rho 1 kg/m³, with no N2, Y_H 1.67e-6 (half its equilibrium value), and dt 1e-3 s, which is about 4 relaxation times (derived). Route P's Y_H is about 1.5e-4 off in relative terms. That is the size of a 3e-4 error in K_c or a 0.4% error in the rate (derived). A check of route P's rate and equilibrium against Cantera's at three states is added to the test, reported and not gated. It is not yet run: the disk failed first (below).

### P3 on the base mesh: b0 against a0 (measured)

**Caveat: backhouse's disk.** WSL's root filesystem went read-only at about 22:10 CST, on an ext4 error: "bad block bitmap checksum", the journal aborted. The lead reports that the first ext4 error was at 19:31, before any of tonight's work. a0 and a1 (section 1, and above) and pair-test runs 1 and 2 ran on the old disk before 22:10. b0 reached 1 ms on the old disk, then failed on writing its end dump ("Cannot write b0_DEVELOPMENT_end_amr.bin"). Its log and its 100-row series had been written by then and read back whole. Everything after 22:12 runs in the RAM disk `/dev/shm`.

b0: as a0 (base mesh, lead 0 to 1 ms), with `CRUCIBLE_CHEM_ROUTES=1`, at 2 threads (a0 had 4), binary md5 6bbea506.

| | a0 (routes off) | b0 (routes on) |
|---|---|---|
| Skipped (lever A; cold) | 6,345,218 (296) | 6,345,961 (443) |
| Route I | | 242,305 |
| Route P, H2/H (sub-steps) | | 527,974 (527,974) |
| Route P sent on to CVODES | | 0 |
| **CVODES** | **771,022** | **0** |
| All updates | 7,116,240 | 7,116,240 |

- **P3(a): pass.** 0 CVODES updates in the lead to 1 ms. The skip took 743 more updates (147 more cold) than in a0. That is consistent with route P's states differing from CVODES's by rounding (inferred).
- **P3(b): pass.** Across all 100 samples, the largest relative difference from a0 is 6.6e-12 (q_wall, at 0.34 ms) against the bar's 1e-5. The others are 1.5e-13 to 1.2e-12 (`tools/compare_series_p3.py`, run on backhouse). a0 ran at 4 threads and b0 at 2, so the agreement also covers the thread count.
- **P3(c): pass.** Budgets (a) and (c) are 1.55e-14 at 1 ms (a0's worst was 8.3e-15), under 1e-11.
- P3(d): not run (Ben's direction above).

### P2 runs 3 to 5, and route P's domain, stated before run 6 (22:22 CST; RAM disk)

**The lead's direction (22:16):** keep the FAIL on record as registered. Either restrict route P by a stated gate to the states where its registered accuracy holds, or amend the bar to the reference's own tolerance before the rerun it judges, and never move a bar after seeing the number it must pass.

**Run 3** (the same code as run 2, with the check against Cantera added): route P's net rate and its equilibrium at fixed T agree with Cantera's to 9 digits (ratio 1.000000000) at 800, 1,600 and 3,000 K for both pairs and both mechanisms. **So the model is exact and the error is in the integration.** Every gate verdict is as in run 2.

**Run 4** (P2'(a)'s worst sample again at smaller sub-step limits, reported): at 1,600 K the whole 1 ms was one sub-step, and the error fell with the limit: 1.5e-4 at 2e-5, 1.2e-6 at 2e-6, 1.3e-7 at 2e-7, 8.7e-9 at 2e-8.
- *The cause* (derived): in the stiff limit a sub-step lands on the equilibrium at the corrector's T, which was the midpoint's, while the true end state is the equilibrium at the end T.
- That shift is d ln Y_X,eq/dT × ΔT/2 ≈ 0.0102 /K × 0.019 K ≈ 1.9e-4, which matches the 1.5e-4 measured.

**The fix after run 4 (engineering):** the corrector's coefficients sit at θ of the way from the start to the prediction, θ = 1/(1 − e^−s) − 1/s. For a relaxation toward a linearly moving target this weighting is exact. It is 1/2 when s → 0 (the midpoint, as before) and tends to 1 when stiff.

**Run 5** (the θ corrector; every verdict as registered):

| | h2o2.yaml H2/H, O2/O | h2o2_highT H2/H, O2/O | Verdict |
|---|---|---|---|
| I1, P1, P2(c), P2(e) | as before | as before | pass |
| P2(a) | 80, 73 | 78, 46 | FAIL |
| P2(b) | 22, 21 | 25, 19 | FAIL |
| P2(d) | 68, 24 | 106, 23 | FAIL |
| P2'(a) | 63, 73 | 78, 46 | FAIL |
| P2'(b) | 22, 21 | 23, 19 | FAIL |
| Reported: P2(a) on the lead-like samples (start Y_X at most 1e-10, T at most 2,500 K) | 7.5, 1.5 | 7.4, 1.5 | |

- Every worst sample is now hot and strongly coupled: 3,500 to 4,000 K, with dt 1e-3 s and T changing by hundreds to thousands of K.
- Their error falls only about 25 times for a 10 times smaller sub-step limit (7.8e-5 to 2.8e-6 at 3,500 K), and the 100,000-sub-step cap stops smaller limits.

**Route P's domain (option (a)), stated before run 6.**
- *The rule:* route P keeps its result only if its own end temperature is within **1e-3 K** of the start (`PairRuntime::kDomainDeltaT`). Otherwise the cell's composition is restored, and it goes to CVODES, counted with the cap's cells as "pair sent to CVODES".
- *Why on the temperature change* (derived): the integration's error comes from the T coupling. A pair cell's chemistry is exact at fixed T (run 3), and a sub-step's error grows with the change in ln K_c across it, which is ΔH/(R T²) × ΔT.
  - Within 1e-3 K, that change is at most 5e-5 at 1,000 K over the whole step, so the error from the coupling is of order its square, 3e-9 (derived), under the bar's 1e-6.
  - The lead's cells change far less: Y_H at most 9e-12, so ΔT at most about 2e-7 K (derived: 21,000 K per unit Y_H).
  - The hot dissociation and recombination the samples show is burning-gas chemistry, which is Table B's and CVODES's.
- *Gate P2'', judged in run 6:* P2(a) to (d), as registered, over the samples route P keeps, with the samples it sends on counted and reported. Plus:
  - (f) the samples sent on: in each, the reference's own |T_end − T_start| must exceed 1e-4 K, so the rule refuses only states whose chemistry moves the gas.
  - (g) P3 rerun on the final binary: CVODES updates in the lead 0 on the base mesh and at 1 level, and the series within 1e-5 of a0 and a1.
- P2 and P2' stay on record as FAIL over all samples.

### Run 6: P2'' (route P's domain; 22:22 CST, RAM disk)

| Gate | h2o2.yaml H2/H, O2/O | h2o2_highT H2/H, O2/O | Verdict |
|---|---|---|---|
| I1, P1, P2(e) | as before | as before | pass |
| Samples kept / sent on by the domain / by the cap or range | 597 / 1,135 / 68; 825 / 951 / 24 | 597 / 1,097 / 106; 829 / 948 / 23 | |
| P2''(a), X | 0.056 and 0.089 of the bar | 0.056 and 0.084 | |
| P2''(a), X2 | **4.4** and **3.3** times the bar | **5.3** and **3.3** | **FAIL as worded** |
| P2''(b) | 2.5e-6 and 1.9e-6 of the bar | 2.5e-6 and 1.9e-6 | pass |
| P2''(c) | atoms to 4.4e-16; no inert species moved | the same | pass |
| P2''(d), in the domain past the cap or range | 0 | 0 | pass |
| P2''(f), sent on where the reference moves T 1e-4 K or less | 0 | 0 | pass |
| Reported: P2' on the kept samples, (a) and (b) | 1.5e-3 and 2.5e-6; 0.089 and 1.9e-6 | 1.5e-3 and 2.5e-6; 0.084 and 1.9e-6 | |
| Reported: the lead-like kept samples, Y_X and T | 0.056 and 2.8e-9 of the bars; 0.089 and 3.3e-8 | 0.056 and 1.5e-9; 0.084 and 3.2e-8 | |

**P2''(a) fails on X2 alone, at double precision's resolution.**
- The worst X2 samples (Y_H2 at 1,200 K, start Y_H 0; Y_O2 at 1,200 K, start Y_O 1e-15) have Y_X near 1e-12 or below, so the bar there is its floor, about 1e-16.
- Their errors are 3.3 to 5.3e-16 absolute in a Y_X2 near 1, which is 1.5 to 2.4 units in the last place of 1.0 (2.2e-16). Route P conserves the X atoms exactly (P2''(c)), and X itself is within 0.09 of its bar.
- So the bar's 1e-16 floor sits below what a double resolves in Y_X2 ≈ 1. That is the same miss of wording as run 1's (the X2 bar below the reference's resolution), and the fail stays on record.

**What route P is, then (measured):**
- Inside its domain (T moved by at most 1e-3 K), it matches CVODES at rtol 1e-10 in X to within 0.09 of P2's bar and in T to within 2.5e-6 of it. X2 matches to the last two or three bits.
- Outside its domain, the cells go to CVODES. Every sample it sent on had chemistry that moves T by more than 1e-4 K (P2''(f)).

### P3(g): the lead rerun on the final binary (md5 a43d7817; RAM disk)

**b0f** (base mesh, 0 to 1 ms, 2 threads):
- **0 CVODES updates.** Route I took 242,305 and route P 527,973. No cell was sent on, by the cap, the range or the domain.
- The series is within 6.6e-12 of a0 (bar 1e-5), and budgets (a) and (c) are 1.55e-14. **Pass.**

**b1f** (1 level, 0 to 1 ms, 2 threads):
- **0 CVODES updates at both levels.** Level 0: route I 649,161, route P 595,439. Level 1: route I 764,164, route P 2,843,444. None was sent on.
- Against a1, the series' largest difference is 7.7e-13 (outlet flow) and the rest are 2.3e-15 to 1.4e-13 (bar 1e-5). Budgets are 4.1e-15. **Pass.**
- The update totals equal a1's exactly at both levels: 8,313,008 and 32,821,424.

**P3, the verdict:** (a), (b) and (c) pass on both meshes on the final binary, and on the first binary before it (b0, b1). (d) is a script, unlaunched. Tier 1 now has the routes on by default (`CRUCIBLE_CHEM_ROUTES`, default 1; 0 turns them off), as section 2 stated it would once P3 passed.

**b2** (2 levels, routes on, final binary, 2 threads; RAM disk): stopped by its PID at 22:37:53 at 0.71 ms simulated, for the disk repair's 22:45 cutoff. Its last full report is at 0.5 ms. There is no 2-level fallback run on tonight's binary, so the reference is lead2 (October's 2-level lead, `/home/greff/crucible_b4s/runs/lead2/lead2.log`, an older binary).

| 0 to 0.5 ms | lead2 CVODES | b2 skipped | b2 route I | b2 route P | b2 CVODES | Totals equal |
|---|---|---|---|---|---|---|
| Level 0 | 464,042 | 3,706,276 | 269,796 | 193,544 | **0** | 4,169,616, yes |
| Level 1 | 1,595,540 | 9,297,509 | 537,848 | 1,024,771 | **0** | 10,860,128, yes |
| Level 2 | 9,330,758 | 66,046,469 | 1,235,202 | 7,767,281 | **0** | 75,048,952, yes |

- 11,390,340 CVODES updates in lead2's first 0.5 ms are now 0, and none was sent on.
- b2's p0 (120,357 Pa) and face pressure (35,753.3 Pa) at 0.5 ms equal lead2's to the printed digits, and budget (a) is 1.6e-15.
- This is a count, not a gate: P3 named the base mesh and 1 level only.

## 5. The hot window: its count and its cover, stated before any of it is run or built (29 November 2026, about 22:45 CST)

Nothing in this section is measured yet. Backhouse is closed from 22:45 for the disk repair. The script for H0 is `night_2026-11-29/tables_hot_window.sh` (prepared, not launched), and no code here is built.

**H0, the count.**
- *The run:* tier 1 restarted from i10s's checkpoint (implicit, base mesh; 21.18 ms per the spray worker's probe), routes on, to 21.20 ms, 2 threads. The `fallback level 0` lines give the CVODES updates past t_L by reason, with the refused states' ranges, and route I's and P's counts.
- No bar: it is a count. It is reported with every reason that holds at least 0.1% of the CVODES updates.
- *Expected* (inferred from section 2, not measured):
  - "f_H below the axis" and "f_H above the axis (O present)": the H2 and O2 mixing layer, before and after ignition;
  - "the lower branch's induction part": cold premixed gas inside the band, which the induction cut sends to CVODES by design (TABLE_B.md);
  - route P's hot pairs sent on by its domain;
  - and below 200 K, the cold limit (skipped, not CVODES).

**The decision rule, stated now.** The class that holds the most CVODES updates in H0 is covered first, by the first cover below that fits it. Each cover comes back here with its gates before its code.
1. **f_H off the band, with O present:** Table B rebuilt with the f_H axis widened.
   - *The nodes:* rl10_s's five f_H nodes unchanged (0.1333 to 0.1818), with nodes added out to the measured class's f_H range. That range is H0's min and max, rounded outward to the next of 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95 and 0.99. The other axes are as rl10_s's (Z_N 0 and 0.3, 11 η, 9 ln rho over 1e-3 to 80 kg/m³), and the build command is the registered one of 23 October with `CRUCIBLE_TABLE_B_FH_NODES` extended.
   - *Its gates,* as rl10_s's in TABLE_B.md:
     - E2 at the eighth points (3 K, dY 0.01);
     - 2(a), the turn-back above fix 2's floor (1e-9 of the span), and the N gate by decision (i);
     - 2(b), 3 K;
     - 2(c), 0 integrator failures;
     - criterion 1;
     - and **B1:** every node at rl10_s's five f_H values has the node report's row identical to rl10_s's (23 October's decision-(i) build), so no stored value of the existing table moves.
   - *Live:* H0 rerun on the widened table. B2: the class's CVODES count falls by at least 90%. B3: every series column within 1e-3 relative of H0's over the window. That is a stated bar for a short window, not Table B's 0.2% on settled performance, which needs the long run.
2. **The induction part inside the band:** no table. A bounded skip of cold premixed gas, H2, O2 and inert species with no radical above a trace, below a stated temperature. Its bound comes from the initiation rate H2 + O2 → HO2 + H over the step, as lever A bounded the dissociation. The bound's derivation and its check against CVODES are stated here before code.
3. **Route P's hot pairs sent on by the domain:** their share decides. If above 1% of the window's CVODES updates, route P gets a higher-order integration for the coupled T. That would be Richardson extrapolation over each sub-step, measured against P2 as registered, and the domain is widened only if P2 then passes there.
4. **Anything else:** reported by reason, and the design comes back here.

**After the cover, the run-level target** (Ben's bar, through the lead): zero CVODES calls in the march. The count in the window after each cover is reported against H0's.

### Section 5 amended before any of it runs (22:55 CST): the restart's signature, and B2 and B3 judged offline

- **Found reading the checkpoint code** (`tests/checkpoint_file.hpp`): a restart's signature holds every CRUCIBLE_* variable but the checkpoint's own, the thread count and the end time.
  - So H0 cannot set `CRUCIBLE_CHEM_ROUTES`. The routes come from tier 1's default (on since 16ef4c3), and `tables_hot_window.sh` no longer sets it.
  - Nor can a restart from i10s's checkpoint name a different table, since `CRUCIBLE_MANIFOLD_TABLE` is in the signature. B2 and B3, which needed the hot window rerun on the widened table, cannot be run that way.
- **The dump.** H0 also dumps a sample of its CVODES updates' start states: reason, time, dt, rho, e, T and every Y. Per ReactingFlow, worker and reason, it keeps the first 100 and every 1000th after. The switch is `FALLBACKDUMP=<stem>`, outside the signature as the spray probe's SPRAYPROBE is, and it is print-only.
- **B2 and B3 are replaced, before either is run, by offline gates on those states** (`tests/table_dump_replay.cpp`). The widened table's runtime advances each dumped state of the class over its dumped dt, and a placed state is also integrated by CVODES at tier 1's tolerances:
  - **B2'**: the table places at least 90% of the class's dumped states;
  - **B3'**: every placed state is within 3 K and max |dY| 0.01 of CVODES (Table B's E2 bars), with the median and 99th percentile reported.
- **B1** is unchanged: `tools/table_b_compare_nodes.py` against `table_b/rl10_s_ngate_i_nodes_2026-10-23.csv`. Every reference row must be identical as printed. The build is `night_2026-11-29/tables_build_widened.sh`, the registered command with `CRUCIBLE_TABLE_B_FH_NODES` extended, at 8 threads.
- **A note on what the widened table replaces:** it is built by today's builder, so it carries the 23 October fixes, and its five shared f_H nodes match the decision-(i) build (md5 6614a0ea), not the 21 October `rl10_s.bin` tier 1 runs on (md5 1be4531e). Moving tier 1 to it is also TABLE_B.md's deferred step, the 11 dense nodes at rho 80 finished. B1 checks the shared nodes against the decision-(i) build; the move itself is judged by B2' and B3' and, later, by a long run.

### Cover 2 stated before its code: route C, cold premixed gas (23:00 CST; not built, not run)

**The class.** H2 and O2 mixed with inert species and at most traces of anything else, between the cold limit (200 K) and a few hundred K. Section 5 expects it in the mixing layer past t_L, before ignition: either inside Table B's band, where the induction cut refuses it by design, or off the band. CVODES spends its call there confirming that almost nothing happens.

**The chemistry such a cell can start** (read from h2o2_highT.yaml, the directions whose reactants all lie within {H2, O2, inert}):
- O2 + H2 → H + HO2, the reverse of H + HO2 = O2 + H2;
- O2's dissociation, the reverse of 2 O + M = O2 + M;
- H2's dissociation, the reverse of 2 H + M = H2 + M and of 2 H + H2 = 2 H2.

Each is endothermic by 230 to 500 kJ/mol (derived from the heats of formation), so at a few hundred K their rates are smaller than at any higher T by many orders. Radicals at a trace can also react: H + O2 + M → HO2 + M is barrierless. But a trace converts only its own amount.

**The bound, by a check at construction (lever A's pattern, with one inferred step).**
- At T_C = 500 K, CVODES at rtol 1e-10 and atol 1e-20 integrates the worst cases over dt_C = 1e-5 s, which is longer than any tier 1 step (the implicit cap is 1e-5 s).
- *The worst cases:* rho 1e-3, 1 and 80 kg/m³ (Table B's range); f_H 0.02, 0.05, 0.1, 0.1119 (stoichiometric), 0.2, 0.5, 0.8 and 0.95, as H2 and O2; and every other reactive species at 1e-14.
- *The check passes* if every Y moves by at most **1e-13** and T by at most **1e-8 K**. Otherwise route C is off, and the build says so with the worst case.
- *The inferred step:* every rate these cells can start rises with T and with density (the initiation directions' activation energies, and their order of 2 or 3 in concentration), so the change at T ≤ 500 K, at any rho up to 80 and any step up to 1e-5 s, is at most the check's. It is inferred, not proven: at a few hundred K, and with the radicals at most at their trace, no branching outruns that ordering.

**The route.**
- *When:* the routes are on; the cell is not skipped, cold, or taken by route I or P; T ≤ 500 K; dt ≤ 1e-5 s; every species with a clipped Y above 1e-14 is H2, O2 or inert; both H2 and O2 are present; and the check passed.
- *What:* the cell is set to its clipped, normalised composition, as the CVODES path writes back, without integrating.
- It is counted (`Stats::routeColdMix`, not checkpointed) and reported beside routes I and P.

**Gates, stated now.**
- **C1:** the construction check itself, its largest |ΔY| and |ΔT| printed against the bounds above, in both mechanisms.
- **C2:** a duct as I1's (`chemistry_pair`), with columns of H2 and O2 with N2 (X_H2 0.2, X_O2 0.1) at 300 K and at 450 K, each with Y_H 1e-15 and Y_OH 1e-15, and the same at 600 K. One substep of 1e-6 s with the routes on and one with them off:
  - (a) routes on: the 300 and 450 K columns go by route C, and the 600 K column to CVODES;
  - (b) the route C columns' partial densities within 1e-13 of the density of the routes-off (CVODES) result;
  - (c) the 600 K columns bit for bit on against off.
- **C3**, if H0 shows the class: the replay (`table_dump_replay`'s CVODES side) on H0's dumped states of the class. Every state route C would take moves under CVODES by at most 1e-13 in every Y over its dt.

**Route C's bound amended before any build or run (22:55 CST).**
- *Found reading the code against the chemistry:* the check puts every other reactive species at its trace of 1e-14, and the traces convert into heavier species.
  - H + O2 + M → HO2 makes 33 kg of HO2 for each kg of H.
  - O and OH reach HO2 through H (O + H2 → OH + H, then OH + H2 → H2O + H).
- *So the worst case moves Y_HO2 by about* 3.3e-13 (from H) + 0.4e-13 (from O) + 0.2e-13 (from OH) ≈ 4e-13, and Y_O2 by about as much (derived). That is over the stated 1e-13, so the check would turn route C off because of the traces it admits, not because of the cold gas's chemistry.
- *The bound is now 1e-12* in every Y (`kColdMixY`): tier 1's own CVODES atol, below which the integrator it replaces does not resolve a change. That leaves 2.5 times over the derived worst case.
- *The T bound stays at 1e-8 K:* the heat of converting the H trace (205 kJ/mol) is at most about 2e-9 K (derived).
- C2(b)'s duct bar (1e-13 of the density, with traces of 1e-15) and the rest stand. C3's bar becomes 1e-12 with the check's.

### Built and checked after the all-clear (22:58 to 23:02 CST, backhouse's RAM disk)

**Run 7 of `chemistry_pair`** (b95d795 built, md5 of tier 1 4d615aa2; both mechanisms):
- **C1 passes:** the check's largest |dY| is 3.88e-13 against the 1e-12 bound, and its |dT| 2.73e-9 K against 1e-8 K (worst at rho 80, f_H 0.5).
  - The 3.88e-13 is the trace conversion derived before the amendment (about 4e-13). It would have failed the first bound of 1e-13, as the amendment said.
- **C2 passes:** (a) the counts, route C 32 and integrated 16, and off 16 and 48; (b) 2.8e-14 of the density against 1e-13; (c) bit for bit.
- I1, P1, P2''(b) to (f): pass, as in run 6. P2''(a): FAIL as worded, on X2, as in run 6.
- `chemistry_skip`: 0 failures.

**H0 needed a format-1 binary.** f21dbb6 (the implicit worker's, tonight) moved the checkpoint format to version 2, so i10s's checkpoint is "not a checkpoint of this version" to a binary built from today's main.
- H0 therefore ran on main just before f21dbb6 (ed529a0, which already holds routes I and P on by default), with this worker's `adapters/reacting_flow.*` laid over it: the dump, and route C held off by `TABLES_NO_ROUTE_C=1`, outside the signature, so that H0 counts the classes before cover 2.
- Binary md5 3d50438e. The restart read the checkpoint at 21.18 ms (2,118 samples, 4,750 base steps, 45,210 parcels).

### H0, measured: the hot window's CVODES fallback (base mesh, implicit, 21.18 to 21.20 ms, 19 steps, 2 threads)

| Reason | CVODES updates | Share | T [K] | rho [kg/m³] | f_H | eta |
|---|---|---|---|---|---|---|
| f_H above the axis (O present) | **33,312** | **98.8%** | 200 to 3,413 | 1.5e-4 to 2.96 | 0.18184 to 0.9998 | 0.001 to 0.74 |
| dY above dY_max (in the band) | 212 | 0.6% | 594 to 3,290 | 0.31 to 1.42 | 0.147 to 0.172 | 0.52 to 0.76 |
| off the curve in s, below the blended start (in the band) | 190 | 0.6% | 244 to 459 | 1.74 to 3.43 | 0.137 to 0.177 | 0.63 to 0.80 |
| everything else | 0 | | | | | |
| **All** | **33,714** | | | | | |

- Routes I and P took **0**: past t_L every cell on the base mesh holds O. Nothing was refused below f_H's band, nothing came from the induction cut, and no hot pair was sent on.
- Budgets (a) 5.2e-15 and (c) 1.4e-14 at 21.20 ms.
- The dump holds 4,203 states: 3,801 of the rich class, 212 and 190 of the others.
- *The rich class by f_H,* over its 3,801 dumped states (the dump favours each worker's first 100):

| 0.18 to 0.2 | 0.2 to 0.3 | 0.3 to 0.5 | 0.5 to 0.7 | 0.7 to 0.9 | 0.9 to 0.95 | 0.95 to 0.99 | above 0.99 |
|---|---|---|---|---|---|---|---|
| 17.7% | 41.3% | 12.7% | 8.6% | 11.6% | 2.7% | 4.0% | 1.4% |

**The decision rule applied, as written:**
- The largest class is "f_H off the band, with O present", so cover 1, Table B with the f_H axis widened.
- The class's range is 0.18184 to 0.9998. Rounding outward on the list, the nodes added are the list's values above the band, **0.2, 0.3, 0.5, 0.7, 0.9, 0.95 and 0.99**.
- 0.9998 lies past the list's last value. So states above 0.99 (1.4% of the dumped class) stay refused and are counted, and the rule's list is not extended after seeing them.
- The build was started at 23:03 (`tables_build_widened.sh`, 8 threads, RAM disk).
- *Route C* (cover 2) has no class here: H0 counted no cold premixed refusal. It stays built, off for H0, and on by default with the routes.

### Cover 1's first build: the gates FAIL as registered (23:03 CST; RAM disk, `runs/widened/`)

The registered command, with f_H nodes 0.133333, 0.142857, 0.153846, 0.166667, 0.181818, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95 and 0.99, ran in 26 s on 8 threads: 2,376 nodes and 4,052 branches.

| Gate | Result | Verdict |
|---|---|---|
| E2, eighth points (3 K, dY 0.01) | 2.21 K (f_H 0.7, Z_N 0.3, η 0.4, rho 4.1e-3), 7.1e-3 | pass |
| 2(b) (3 K) | 0.037 K | pass |
| criterion 1 | 3.9e-16 after projection | pass |
| 2(a), the progress variable | "no candidate passed on every node" | **FAIL** |
| 2(c), integrator failures (0) | 41 | **FAIL** |
| B1, the shared nodes unchanged | **all 990 rows differ** from 23 October's report, by about 1e-5 relative or less (for example span_lower 9.882169e-7 to 9.882006e-7 at f_H 0.1333, η 0) | **FAIL** |

- The builder did not write the table, so H0's rich class stays on CVODES. B2' and B3' are not run.
- "No fall in N" covers many of the new rich nodes (for example every η 0.8 to 1 node at f_H 0.99, Z_N 0.3). Which nodes fail 2(a) and 2(c) is in the node report, `runs/widened/nodes.csv`, not yet read.
- **B1's result says more than the widening does.** Every node shared with rl10_s moved, and nodes are built independently, so today's builder gives different numbers from 23 October's at the same node and command. The gpu worker's report tonight fits that pattern: a rebuild of Table A with its builder found 297 failed nodes where 5 October's had 0. The cause is traced next, before any widened table is judged.

### Why today's builders do not reproduce October's tables: the platform, not the code (23:05 to 23:15 CST; RAM disk; measured)

**The question** (B1's failure, and the gpu worker's report tonight of 297 failed nodes in a rebuild of Table A, against 0 on 5 October). Every test below is the registered 5-node Table B command, or TABLE_A.md's command (`20 64 1e-4 129 97 1e-8 30 4`, h2o2.yaml). Each is compared with October's node report or failure count.

| Test | Table B against October's report | Table A failed nodes |
|---|---|---|
| Today's builder (8 threads) | all 990 rows differ; 2(c) 2 integrator failures | 297 |
| 23 October's source (3888dc4), built today | all 990 differ, and **identical to today's builder at every row** | |
| An October-built binary (`crucible_sd3p`, 23 October 01:09; `crucible_s7`, 13 October), run today | at the columns the builder fixes do not touch: **979 of 990 rows identical to today's build, 0 of 990 to October's** | 297 |
| Today's builder under glibc 2.39-0ubuntu8.8 (July; extracted from apt's cache, its own loader) | all 990 differ, as today; 2 integrator failures | 297 |
| Today's builder at the registered 3 threads | all 990 differ, as at 8 | |

- **Ruled out:** the code (old source = new source), the build (an October binary gives today's numbers), the glibc step from 8.8 to 8.12 (8.12 is installed now, October ran on 8.9), and the thread count. backhouse's CPU shows FMA and AVX2 as expected. Cantera is linked statically, from its 5 October build.
- **The cause: the October tables were built on the Mac.**
  - TABLE_A.md's results say "Runs on this Mac (M2 Pro), 5 October 2026".
  - `rl10_s.bin`'s provenance, and that of the decision-(i) build B1 compares with, name the mechanism as `/Users/ben/inquiry-project/tools/mechanisms/h2o2_highT.yaml`.
  - Every build tonight ran on backhouse: Linux on x86-64, gcc 13, glibc's libm. The two platforms' math libraries and compilers round differently, and the builders' integrations carry that to the printed digits: up to about 1.6e-5 relative in round-off-dominated quantities (the spans at η 0), about 2e-3 in the 2(b) residual's last digits (0.007096 against 0.007113 K), and 1e-6 in E2 (derived from the rows shown).
- **Which nodes are right:** neither platform's. Both run the same algorithm within the same tolerances, and the differences are rounding carried through. AGENTS.md asks for no bitwise agreement across hardware.
- **What differs in kind is robustness.** On Linux, a few extreme nodes fail where the Mac's passed:
  - Table B: 2 upper branches at rho 80 kg/m³, η 0.9, f_H 0.1333 and 0.1667, starting at about 5,512 K with dT/dt −2.5e13 K/s;
  - Table A: 297 equilibria at f_st, 325 to 375 K, rho_r 1e-8 to about 1.3e-8 kg/m³.
- **What this means:**
  - The tables in use (built on the Mac) are unaffected.
  - Any table built on backhouse from now on differs from them by rounding, and fails 2(c) or Table A's criterion 1 at those corners until the builders are made robust there. That is a builder fix, stated before its code as TABLE_B.md's fixes 1 and 2 were, with the gates unchanged.
  - B1 as registered cannot pass on backhouse, since its reference is the Mac's.

**Cover 1's build, read again on the same platform** (reported; the registered verdicts above stand):
- The widened build's 990 shared rows are identical, every column, to today's Linux build of rl10_s's five f_H nodes. So widening the axis moves no existing node on one platform, which is what B1 meant to check.
- Its 41 integrator failures (2(c)) are all at the dense end: 36 at rho 80 and 5 at rho 19.5 kg/m³, spread over f_H 0.1333 to 0.99 (the most at 0.9, 12).
- Its 2(a) failure is the N gate at 2 nodes, both at f_H 0.7.
- H0's rich class reaches rho 2.96 kg/m³ at most, so its cells would use only corners at rho 4.76 or below (inferred from the axis), none of the failing ones. The gates as registered still fail, and the table is not written.

### The builders' corners on Linux, and the platform in the provenance, stated before their code (23:20 CST)

The lead (23:16): the engine's workstation is backhouse, so its tables must build there. The causes below are read from the node reports and builder logs of tonight's runs (measured). The fixes are stated before their code, as TABLE_B.md's fixes 1 and 2 were, with every gate unchanged.

**Table B's integrator failures: CVODES gives up on its very first step.** All 2 on rl10_s's nodes and all 41 on the widened ones end with "CVODES failed with flag -3" after "1 steps recorded, last t 0". Flag −3 is CV_ERR_FAILURE: the error test failed repeatedly, or with |h| = h_min.
- The starts are extreme, all at rho 19.5 or 80 kg/m³ (pressures up to hundreds of MPa):
  - cold reactants at rho 80 (for example 466 K, dT/dt −8.7e-12 K/s, T_eq 2,902 K), whose rates are nil at the start and branch within a step CVODES's first estimate takes;
  - hot upper branches at rho 80 (about 5,512 K, dT/dt −2.5e13 K/s);
  - reactants at rho 19.5 already at about 5,640 K (f_H 0.7, η 1).
- *Inferred:* CVODES's own first-step estimate lands where its error test fails 7 times running. On the Mac the rounding happened to let the first step through at rl10_s's 2 nodes.
- **Fix 3 (`ReactionStep::follow`, which only the builders call):**
  - If the first internal step fails with CV_ERR_FAILURE, the integration restarts from the same state with an initial step of 1e-12 s, then 1e-15 s, then 1e-18 s.
  - After the last, it throws as now. The tolerances, the stop rule and every later step are unchanged.
  - The retries are counted in the build report.
  - A branch that succeeded before takes no retry and is unchanged bit for bit.

**Table A's 297 failed nodes: the equilibrium solver returns NaN.** Every one is at f_st (0.1119), 325 to 375 K and rho_r about 1e-8 to 2e-8 kg/m³, and each throws "Phase::setDensity: density must be positive. density = -nan" from inside Cantera's TV equilibrate.
- There the equilibrium is water to 1e-100 or so, and the element-potential iteration overflows (inferred from the message and the state).
- **Fix A1 (`crucible_build_equilibrium_table`):**
  - A node whose equilibrateTV throws is retried with Cantera's `gibbs` solver, then `vcs`, from the same start. SPEED_PLAN 7.5 measured gibbs against ChemEquil on hot states: 2e-7, at 2 to 100 times the cost.
  - Retries are counted in the provenance. A node that converged before is unchanged bit for bit.
  - `ReactionSource::equilibrateTV` takes an optional solver name for this, with the default as now.

**The platform in the provenance:** both builders append "on <OS> <machine>, <compiler>" (uname at run time, the compiler's version string at build time) to the provenance line, so a table says where it was built.

**Gates, stated now, judged on backhouse's RAM disk:**
- **F3a:** rl10_s's registered 5-node build on Linux: 2(c) 0 integrator failures, with the retries counted. Every other node's row is identical, every column, to tonight's Linux build (`rl10s_new.csv`). The 2 nodes are reported in full.
- **F3b:** the widened build (cover 1's command) reports its gates again. No verdict is expected to change but 2(c); the N gate's 2 nodes at f_H 0.7, η 0.1, rho 80 are a gate question left to the lead (see below).
- **A1a:** Table A's command on Linux: 0 failed nodes, criterion 1 pass, the retries counted.
- **A1b:** the builder's `check` (TABLE_A.md: 1e5 random states against Cantera) on the new table is reported against its 5 October numbers (99th percentile |ΔT| 1.06 K).
- **P1t:** both provenance lines name the platform.

**The hot window's next cover, from H0 and the replay** (measured, reported):
- The widened table, written anyway for inspection (`CRUCIBLE_TABLE_B_WRITE_ANYWAY=1`, md5 2ff053ef), placed **60.4%** of H0's 3,801 dumped rich-class states.
  - The refusals: off the curve 818, dY above dY_max 590, induction 45, f_H above 0.99 53.
  - The placed states were off CVODES by a median **2.0 K** and at most 6.9 K, and 775 exceed 3 K.
  - So B2' and B3' would fail even with every build gate passed.
- The rich mixing layer is mostly partly burnt gas mixed with fresh H2, which lies on no single reactor trajectory. TABLE_B.md's probe (4) found that in October, below about 70% burnt.
- **Recommendation** (for the lead, not decided here): the hot window's 98.8% is not a table's job. The cover that also serves the GPU is a per-cell stiff integrator of our own: Rosenbrock or BDF on the 10-species mechanism, with our own rate and Jacobian code checked against Cantera's as route P's rates were. It would replace CVODES there, on the device as on the CPU.
- The N gate's 2 dense nodes, and whether 2(c) should cover nodes no RL10 state can reach, are gate questions for the lead.

### Fixes 3 and A1 measured (23:19 to 23:23 CST; RAM disk; Linux x86_64, gcc 13.3.0)

**First runs (as stated at 23:20), both FAIL:**
- F3a: the 2 nodes still failed, "after 3 first-step retries". F3b: 40 integrator failures, against 41 before.
  - *Derived afterwards:* with atol 1e-30 and stiffness near 1e13 /s, a radical growing from zero passes CVODES's first error test only near h = 1e-24 s. CVODES gives up after its 7 error-test failures, before reaching that from 1e-18 s.
- A1a: 297 failures, none solved by gibbs or vcs from the same start, which was the previous T node's equilibrium (essentially pure water, its radicals clipped).
- A1b, reported on that table: 10,000 random states, |ΔT| median 0.116 K, 99th percentile 1.068 K, max 4.96 K. Criterion 2(a) passes (5 October: 99th percentile 1.06 K on 1e5 states).

**The changes after the first runs (implementation; gates unchanged):**
- **fix 3':** the first-step retries go on to 1e-21, 1e-24 and 1e-27 s, with 20 error-test failures allowed per step while retrying (CVODES's default is 7), both set back after.
- **fix A1':** each of auto, gibbs and vcs is tried from the previous node's equilibrium, then from the complete-combustion products.

**Second runs:**

| Gate | Result | Verdict |
|---|---|---|
| **F3a**, rl10_s's 5-node build on Linux | 2(c) 0 integrator failures (2 first-step retries). Every gate passes, and the table is written (md5 a7260407). 988 rows identical, every column, to tonight's Linux build; the 2 others are the formerly failing nodes, now integrated (2(b) 0.0032 and 0.0035 K). | **pass** |
| **F3b**, cover 1's widened build | 2(c) 0 integrator failures (53 retries). E2, 2(b) and criterion 1 pass. 2(a) still FAILs, on the N gate alone, at 2 nodes: f_H 0.7, η 0.1, rho 80, Z_N 0 and 0.3 (T_eq 986 and 984 K); no turn-back over 1e-9. | FAIL (the N gate) |
| **A1a**, Table A on Linux | 0 failed nodes; 541 nodes needed a retry; criterion 1 passes. Table md5 c016b72e. | **pass** |
| A1b, reported | the check on 10,000 states, as for the first run's table: 99th percentile 1.068 K, max 4.96 K | |
| **P1t** | both provenance lines end "built on Linux x86_64, gcc 13.3.0" | **pass** |

- **A1's "a node that converged before is unchanged" holds only for nodes whose start did not change.** In the first run, the node after a failed one started from the products. Now its predecessor converges, so it starts from that equilibrium, fails under auto, and is retried. That is why 541 nodes retry where 297 failed. Their values come by a different path, within the solvers' tolerance, and A1b measures the whole.
- **What this gives the project (measured):**
  - Table A and rl10_s now both build on backhouse with every gate passing.
  - The Mac's tables stay the ones in use. Whether tier 1 moves to the Linux-built rl10_s (it carries TABLE_B.md's deferred 23 October fixes, and its 11 dense nodes finished) is the lead's call.
- **Cover 1 is down to one gate question:** the N gate at 2 nodes at rho 80 kg/m³, about 985 K (hundreds of MPa), which no RL10 state reaches. Even with them settled, the replay above says cover 1 would place only 60% of the hot window's rich gas and miss 3 K on a third of what it places. The next cover is the per-cell stiff integrator recommended above.

**F3b's 2 N-gate nodes are not decision (i)'s kind** (the lead asked, 23:25). TABLE_B.md's decision (i) of 23 October covers nodes without a fall in N: the equilibrium carries as many moles as the reactants or more, the node is counted and named, and the runtime sends its cells to CVODES.
- These 2 nodes (f_H 0.7, η 0.1, rho 80, Z_N 0 and 0.3) do have a fall. Their rows read `n_no_fall` 0, with c0 3.0086e4 and 2.3967e4 below c_eq 3.7108e4 and 2.8743e4, and their upper branches have zero span (c_eq = c_cp, T_eq 986 and 984 K).
- So the strict fall from c_a to c_cp fails somewhere along the lower branch itself. The node report does not record where.
- Inferred, not checked: at rho 80 kg/m³ and about 985 K (hundreds of MPa), the path through HO2 and H2O2 is not monotone in N.
- 2(a) stays failed, no new rule is made, and the widened table stays out of tier 1 until the hot window's count with it is measured.

**b3, the 3-level lead (B4's configuration), 0 to 0.1 ms** (routes on, 2 threads, binary md5 4d615aa2, RAM disk; measured): **0 CVODES updates at all four levels.**

| Level | Skipped | Route I | Route P | CVODES | Total | Lever A's October count (SPEED.md 5b): CVODES of the same total |
|---|---|---|---|---|---|---|
| 0 | 488,618 | 16,998 | 9,328 | 0 | 514,944 | 20,006 of 514,944 |
| 1 | 656,536 | 39,980 | 49,848 | 0 | 746,364 | 71,674 of 746,364 |
| 2 | 3,683,552 | 121,973 | 303,011 | 0 | 4,108,536 | 343,767 of 4,108,536 |
| 3 | 12,216,247 | 261,308 | 1,194,477 | 0 | 13,672,032 | 1,288,078 of 13,672,032 |

- The totals equal lever A's at every level: its 1,723,525 CVODES updates in this segment are now 0.
- Budget (a) is 1.6e-15, and no pair cell was sent on.
- (Lever A's run was on the Mac, so the skip's share differs slightly, by rounding: 1,996,923 routed here against its 1,723,525 integrated.)

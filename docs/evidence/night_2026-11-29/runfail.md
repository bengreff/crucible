# runfail: the two run-level failures blocking window H (night of 29 November 2026)

Worker "runfail". Tree on backhouse: `/home/greff/crucible_n29_runfail` (`src` a `git archive` of f381625, `bin` copies of
`t1_f`, `t1_g`, `t1_h0`, `runs`, `log`). Scripts used are in `night_2026-11-29/runfail/`. All numbers measured on
backhouse (gcc 13, one thread) unless labelled.

## Task 2: the i10s stall. Diagnosed; test F4 pre-registered (this commit); fix not yet built

**Where it spins (measured).** A copy of i10s's 14 November checkpoint (md5 995c70e3, 21.18 ms) resumed in
`runs/i10s` on a copy of `t1_f` (md5 1ef89249, argv[0] set to the held run's path, the same environment) stalls at
once: no new sample after 5 minutes at 97% of a core. The held directory was only read.
- Three gdb stack samples: all in `Spray::rates` under `Spray::moveParcel` under `Spray::afterStep` under
  `Amr::implicitStep`.
- A breakpoint count over 8 s: 20,136 calls of `Spray::rates` and 0 of `Spray::moveParcel`. So it is inside one
  `moveParcel` call, one parcel, in the `while (remaining > 0)` loop.
- The calls cycle with period 3 and every argument is identical to 17 digits from cycle to cycle:
  1. stage 1, the drop itself: d 1.5093421620034806 um, T 96.281096999481491 K, cell 50, gas 172.35818 K,
     735,936.28 Pa, Y_O2 0.87302 (the rest H2 0.12676 and traces). Result: mass 0, clamped (condensing), heat 6.351e-5 W,
     stiffness 8.349e-7 W/K (the conductance alone), Re 11.07, Nu 3.15.
  2. stage 2 at the first predictor: T 114.58364099927915 K, which is 7.8e-12 K under saturation
     (`saturationTemperature` returns 114.58364099928696 K, read at its return). Result: not boiling, B_M 4.07e12,
     Sh 179, stiffness 1.0136e9 W/K.
  3. stage 2 again after the retake, at a predictor equal to the drop itself to 17 digits.

**The mechanism** (the states measured; the reading from `Spray::moveParcel`, 80e4b18).
- The drop is condensing, so stage 1's limit counts the conductance alone and the sub-step is its thermal quarter,
  0.25 m c_p / conductance, about 1.0 us (derived from d, the conductance and c_p about 1,700 J/(kg K), guessed).
  With that step the predictor's enthalpy is h + 0.25 c_p (T_gas - T): it depends on the drop's temperature alone.
- The predictor lands short of saturation. Stage 2's thermal limit there is 0.25 m c_p / stiffness, and the stiffness
  goes as 1 / (1 - Y_s), without bound as the predictor nears saturation. 80e4b18 retakes the sub-step **at that
  limit**.
- The retaken sub-step warms the drop a little. The next predictor (the thermal quarter again) is therefore nearer
  saturation, its limit smaller, and so on: the sub-step runs to zero geometrically while the time left stays above
  the thermal quarter. Zeno's drop.
- It ends at rounding. Here the limit is 1.0e-6 x 8.349e-7 / 1.0136e9 = 8e-22 s (derived). The enthalpy step, 8e-22 s
  x 3.2e10 W/kg = 2.6e-11 J/kg (derived), is under half an ulp of h, so the drop no longer changes at all and only
  the time left falls, by 8e-22 s a sub-step: of order 1e15 sub-steps for one parcel in one base step (derived).
- Why it shows now and not in F3 or before 21.18 ms: it needs a condensing drop small enough that the thermal quarter
  is under the time left (1.5 um against base steps of 0.3 to 10 us), with its quarter-step predictor a few K short
  of saturation. F3's drop sits in hotter gas, where the quarter-step predictor overshoots saturation and is clamped
  onto it (boiling, a finite limit). Inferred from the code, not run.
- i10k (the unfixed spray) died at 21.19 ms on the NaN; i10s (80e4b18) reached the same drop and spun instead.

**Check F4, pre-registered** (written 29 November at about 21:55 CST, committed before the fix was built or the check
run; `tests/spray_tests.cpp`, `stall`).
- The stalled cell's gas at rest (mass fractions, p, T as read), 4 x 2 cells, 4 mm by 2 mm. The drop: the stalled
  one's diameter, with its slip against the seen gas as its velocity, so Re is the run's. One-way coupling; breakup
  and dispersion off.
- A sweep: 41 start temperatures, 96.281097 K (the stalled drop's) down by 0.25 K to 86.281 K, each advanced once over
  2, 4 and 10 us: 123 runs, each a fresh spray.
- Pass, on every run:
  - the advance returns within 30 s of wall (the check runs the advance in a thread; a stalled one cannot be stopped,
    so the program prints the failure and exits);
  - nothing throws; the drop vaporised, or its T is finite, at least its start and above the table's floor;
  - the liquid energy budget is at most 1e-12;
  - the run takes at most 1,000 sub-steps (a correct sub-step here is of order 0.1 us, so under 100 is expected, guessed).
- Expected: FAIL on 80e4b18's `spray.cpp` (a run in the band stalls), PASS with the fix. F3 and the other spray
  checks keep their verdicts; their printed values may change, since the retake's path changes.

**The fix planned** (one line in `core/spray.cpp`, the spray worker's file; they rebase onto it): a retaken sub-step
is the larger of stage 2's limit and half the step, not the limit itself. The acceptance rule is unchanged (a
sub-step is kept once it is at most twice stage 2's limits at its own predictor), so 7.6's bound on the mass stands.
At most 30 retakes still, so the step can fall 2^30 times.

## Task 1: the explicit lead failure. The switch found; the mechanism being traced

- **The cold limit is the switch (measured).** `runs/c0`: e1s's settings on `t1_f` with `CRUCIBLE_CHEM_COLD=0`, from 0
  to 3.3 ms: exit 0, 311 s, 0 cold updates. e1s itself (cold limit on) stopped at about 3.0 ms.
- Prior, 24 October (`docs/evidence/admdiag_2026-10-24/README.md`): the same error at 1.78 ms on a 1-level lead was
  rho omega driven below zero at a stage in an interior cell of the cold H2 expansion, at every step size. `main`
  then passed "by a perturbation" (inferred there). First hypothesis here: the same fault, and the cold limit only
  moves the trajectory onto it. Being tested by `d1` below.

## On backhouse now

| What | PID | Log | Done-file |
|---|---|---|---|
| `chain_d1.sh`: build of the print-only diagnostic tree (`diag`, `runfail/adm2.py`), then run `d1` (e1s's settings, RF_ADMDIAG=1, to 3.2 ms, about 5 min) | 23091 | `log/diag.out`, `runs/d1/run.log` | `log/diag.done`, `runs/d1/done` |

Stopped by PID: the stalled copy `runs/i10s` (wrapper 3826, binary 3833) after the gdb reads. `CrucibleWSLKeepalive`
was found `Ready` (not running) at about 21:41 and the distro had just restarted; started with
`schtasks /run /tn CrucibleWSLKeepalive` (tools/resume/README.md's own step).

## Next
1. Build F4 on the unfixed source, show FAIL; apply the fix, show PASS and the spray checks; land on `main`.
2. Resume the i10s copy on the fixed build (a new binary cannot read `t1_f`'s checkpoint, so from 0 or from a
   checkpoint the new binary writes; over 20 minutes, so prepared and left unlaunched if so).
3. Read `d1`'s ADMDIAG lines; probe the failing cell; test; fix.

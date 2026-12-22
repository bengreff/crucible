# Plug nozzles ("aerospikes"): blind results, 22 December 2026

Rules were committed first (`RULES.md`), then predictions (case A in 80c3aef, case B in 2cb0d7e), then the measurements were opened. Rescore with `score_a.py` and `score_b.py`.

| Quantity | Limit set beforehand | Blind result | |
|---|---|---|---|
| Case B thrust over ideal thrust, four plugs, 37 points, pressure ratio 40 to 880 | RMS 1.5% | **1.34%** (full plug 0.62%, cut plugs 0.72 to 2.9%) | passed |
| Case A plug wall pressure, first 40% of the plug, 64 points | 0.04 of chamber pressure | **0.040**, mean +0.003 | passed, barely |
| Case A plug wall pressure further down, 48 points | expected worse | 0.071 | pressure waves in the right places but too strong |
| Case A static thrust | RMS 3% | **11.4%** | failed |
| Case A base pressure coefficient, 5 points | within 0.1 | 3 of 5 | failed |
| Case B base pressure inside its range, 17 points | 80% | **0%** | failed |

**Case A's thrust.** The measured full plug gives 2 to 7% more than the ideal thrust of the flow that fits through the drawn throat, and the cut plug up to 26% less at the lowest pressure ratios although its
wall and base pressures look like the full one's. The report itself warns of errors in throat area and catalyst bed. So this comparison says little about the solver, but it was a rule and it failed.

**Base pressure.** The formula used was fitted to plugs ending at Mach 1.4 to 2.0 and does not carry over to Mach 3. Replaced, with case B now open, by the plain average of all 13 closed-wake plugs from both
laboratories: 0.49 of the wall pressure where the plug ends, scatter 15%, no trend with Mach number; and 1.05 of the outside pressure while the wake is open. With it, case B gives 1.18% RMS and 16 of 17 base
pressures in range. That is a fit, not a prediction. All of it is cold air: hot exhaust is untested.

**Limits to remember**
- At very low pressure ratios (22 on a plug designed for 290) the jet collapses onto the spike and there is no steady answer; the solver says so.
- The jet's edge has no mixing, so its pressure waves do not die out along the plug as real ones do.
- Rows of separate small nozzles around a spike (as in most real designs) are drawn here as one continuous ring.

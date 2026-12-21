# Batch b3_rust: result (21 December 2026)

Prediction 325344e, sealed outcomes ece7119, scored by `score_batch.py`; full print in `../../sealed/score_2026-12-21.txt`.

**Vacuum Isp: 24 of 24 published values lie inside their bands (the bar for 24 is 19). Mean error -0.27%, RMS 2.84%, worst +6.9%.** Three of the 27 engines had no published value for
the configuration predicted (le8, lm10mira, viking_4b). NASA CEA's ideal rocket (b1) on the same engines: 15 of 24, mean +5.8%, RMS 6.9%.

**What this does and does not show**
- **22 of the 24 values are makers' ratings or design figures, not measurements.** The two measured ones: LM descent engine in flight -0.4%, Aerojet LOX/methane thruster test +6.9%.
- **The bands are wide:** typically plus or minus 6.2%, against the 2% aimed for. Passing with wide bands is a weaker result than passing with narrow ones.
- The famous engines' ratings are in the predictor's training data. No rule used one (`RULES.md`, *Exposures*), but an outsider cannot verify that.

**By propellant (after the fact)**

| | Engines | Mean error | RMS |
|---|---|---|---|
| Hydrogen | 8 | -0.6% | 1.0% |
| Kerosene | 6 | +2.1% | 2.8% |
| Storable | 9 | -2.4% | 3.2% |
| Methane | 1 | +6.9% | 6.9% |

The errors follow the propellant, not the cycle or size, so the likely cause is rule 10's burning efficiency by class (research injectors). It was not changed. The root-sum-square bands hold only 16 of 24,
because the errors within a class are shared; so the summed band stays the one to quote.

**Misses in other quantities**
- **c\*:** 0 of 2. F-1 +5.8%, Aerojet +9.4%. Both real chambers burn less completely than the class range allows (guessed: fuel-rich wall cooling).
- **J-2 at sea level:** predicted 321 s, published 200 s. The flow separates in that nozzle, and the simple cut-off rule is not a model of separated flow. Sea-level numbers for separated nozzles should be refused.
- **Vacuum thrust, 9 of 12.** Misses: lm_descent_engine +12.9%, r4d_apollo_rcs -3.3%, viking_4b -16.8%. LM descent and Viking take their throat from an outer diameter; R-4D's band is narrow because its throat is printed.

**Scorer change after the first scoring:** b1 stores thrust in kN and the scorer read N. Fixed; b3's numbers did not move.

**Next:** these outcomes are now open, so they can calibrate the burning efficiency by class. That version must be judged on engines not in this set.

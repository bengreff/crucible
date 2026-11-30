# Worker lowt, night of 29 November 2026

Job: `low_temperature_verification` aborts on backhouse (test 4, `Medium::temperature`). Hard stop 00:35 CST. Tree on backhouse: /dev/shm/n29_lowt (RAM disk only).

- 23:40 CST: rebased onto main 7f883db. Unfixed tree at /dev/shm/n29_lowt/unfixed (git archive of 7f883db plus the probe target, not committed).
- 23:43: reproduced (measured): 14 of test 4's 76,992 inversions throw. First state: composition 30, T0 21.349925 K, e 41,515,131.63 J/kg; one ulp of e over cv is 2.391e-12 K against the stop's 2.135e-12 K, and the computed residual steps from -1 to +1 ulp between two adjacent doubles, so the bracket closes on them and bisection repeats the same iterate to iteration 100. Mechanism and fix registered in LOW_T_THERMO.md (f), committed before the code.

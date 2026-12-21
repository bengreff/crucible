# Worker lowt, night of 29 November 2026

Job: `low_temperature_verification` aborts on backhouse (test 4, `Medium::temperature`). Hard stop 00:35 CST. Tree on backhouse: /dev/shm/n29_lowt (RAM disk only).

- 23:40 CST: rebased onto main 7f883db. Unfixed tree at /dev/shm/n29_lowt/unfixed (git archive of 7f883db plus the probe target, not committed).
- 23:43: reproduced (measured): 14 of test 4's 76,992 inversions throw. First state: composition 30, T0 21.349925 K, e 41,515,131.63 J/kg; one ulp of e over cv is 2.391e-12 K against the stop's 2.135e-12 K, and the computed residual steps from -1 to +1 ulp between two adjacent doubles, so the bracket closes on them and bisection repeats the same iterate to iteration 100. Mechanism and fix registered in LOW_T_THERMO.md (f), committed before the code.
- 23:47: the fix built in /dev/shm/n29_lowt/fixed (one line in `Medium::temperature`: return when bisection returns the current iterate). F1 PASS (low_temperature_verification 0 failures on backhouse; test 4 worst 3.76e-13, the named state 2.01e-13). F2 PASS (717,824 inversions; 717,776 converge in the unfixed code and give the same T and iteration count in the fixed; the libraries' outputs bit for bit; the 48 that throw unfixed all return fixed). F3 PASS (worst 2.62e-13 of T0, every bracket adjacent doubles). Some of the 48 are on the medium without the lowest ranges: the stop test, not the lowest ranges, is the cause.
- 23:50: F4 PASS (core and thermo outputs identical between the trees; reaction's differ only in 6 wall-time and path lines; tier 1 selftest 0 failed on the fixed tree).
- 23:51: the Mac's passes emulated: the unfixed code built with `-mfma -ffp-contract=fast` throws 0 of test 4's 76,992 and passes, largest round trip 4.03e-13 (the Mac's 24 October 4.0e-13). Recorded in (f).
- 23:52: rebased onto main dc1cf60 (no commit there touches core/medium.*, the test or LOW_T_THERMO.md); the rebased tree builds with 0 warnings and low_temperature_verification gives 0 failures (3.76e-13, 2.01e-13), on backhouse.
- Backhouse: my build trees removed; /dev/shm/n29_lowt keeps only the sources, results/ and the two sweep outputs (148 MB). Nothing of mine runs there.
- The lead relayed integrate's diagnostic (5540081): the same 14 throws, 5 states in 4 mixtures at 21 to 31 K, e about 4e7 J/kg. It agrees with (f).

# Night of 29 November 2026: worker "antimatter" (milestone A, first piece)

Running notes, newest last. Design and checks: docs/evidence/ANTIMATTER.md; the ledger's extension: docs/LEDGER.md (L6).

- 22:11 CST: backhouse's WSL root is mounted read-only (ext4 errors=remount-ro; the lead says the first error was at 19:31). Not repaired (Ben's call). Builds go to the RAM disk /dev/shm/n29_antimatter (TMPDIR there); it vanishes if WSL restarts, so every result comes back through ssh output and is committed here at once.
- 22:18: configured there (Cantera on, app off); crucible_ledger_tests built and run before any ledger edit: all pass, output kept in docs/evidence/antimatter/ledger_before_2026-11-29.txt (measured) for L6 (d).
- 22:18 (commit time): checks C0 to C5, P1 to P7 (ANTIMATTER.md section 4) and L6 (LEDGER.md section 6) pre-registered and committed before the code.
- The lead does not hold the annihilation point's position or the back end's treatment: the prediction is a table over both, with a named central entry (ANTIMATTER.md section 5).

Next: core/coil.* with C0 to C5; then core/energetic.* with P1 to P7; then the ledger extension with L6; then the nozzle driver and the prediction.
- 22:21: core/coil built; C0 to C5 all PASS (ANTIMATTER.md section 6). Merged by the lead (36cc313).
- 22:29 and 22:33: core/energetic, the ledger's relativistic extension, the tests and the beamed-core driver built (0 warnings) and run. P4 and P7a FAIL as registered, and L6a fails on its premise; P4b and L6e were registered after those failures and both pass. Everything else passes.
- 22:33: the blind prediction run (ANTIMATTER.md section 7) and committed in f73f007: central eta_n 0.197, band [0.189, 0.247], and the whole table over z_a and the back face.
- 22:36: the tree rebased on main 6a4075a, built and run on backhouse: same results. Nothing of mine is left running there. From 22:45 backhouse is off limits (disk repair) until the lead's all-clear.

State: milestone A's first piece is in: the field, the population, the ledger extension, the case, and the prediction. Next, in order: (1) P7a's diagnosis by a compensated sum (registered as P7e in ANTIMATTER.md, not yet built); (2) the beamed-core field built from fitted coils, so it has fringes, as a sensitivity entry; (3) deposition into a medium through Flow::exchange, the spray's path, once a stopping model is chosen; (4) annihilation yields from a published source (charged and neutral pions, gammas), pi- included; (5) the lead's comparison against the paper's row.
- 22:40 to 22:47 (backhouse off limits from 22:45): ANTIMATTER.md sections 8 and 9 registered (deposition D1 to D3, P7e, the one-container plan; the fitted-coil sensitivity C6 and B1), then their code written on the branch, NOT BUILT: ced1680, 64bcae8 (deposition through Flow::exchange), 8963577 (Coils::fitAxial, C6, B1). They wait for the lead's all-clear; building and running them takes about 5 minutes (guessed).
- 22:58 to 23:00 (after the all-clear, RAM disk, ssh attached throughout): everything built (0 warnings) and run. D1 to D3, P7e, C6 and U1 to U5 all pass. B1 shows the fitted coils change eta_n by -0.00008. L1 to L6, C0 to C5, P1 to P7 and the beamed-core prediction printed identically. The registered failures (L6a, P4, P7a) are unchanged and now explained. One build fix: the driver's struct renamed NozzleCase, since ledger.hpp now includes flow.hpp and its crucible::Case. Nothing of mine is left running on backhouse.

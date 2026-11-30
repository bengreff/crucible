# Night of 29 November 2026: worker "antimatter" (milestone A, first piece)

Running notes, newest last. Design and checks: docs/evidence/ANTIMATTER.md; the ledger's extension: docs/LEDGER.md (L6).

- 22:11 CST: backhouse's WSL root is mounted read-only (ext4 errors=remount-ro; the lead says the first error was at 19:31). Not repaired (Ben's call). Builds go to the RAM disk /dev/shm/n29_antimatter (TMPDIR there); it vanishes if WSL restarts, so every result comes back through ssh output and is committed here at once.
- 22:18: configured there (Cantera on, app off); crucible_ledger_tests built and run before any ledger edit: all pass, output kept in docs/evidence/antimatter/ledger_before_2026-11-29.txt (measured) for L6 (d).
- 22:18 (commit time): checks C0 to C5, P1 to P7 (ANTIMATTER.md section 4) and L6 (LEDGER.md section 6) pre-registered and committed before the code.
- The lead does not hold the annihilation point's position or the back end's treatment: the prediction is a table over both, with a named central entry (ANTIMATTER.md section 5).

Next: core/coil.* with C0 to C5; then core/energetic.* with P1 to P7; then the ledger extension with L6; then the nozzle driver and the prediction.

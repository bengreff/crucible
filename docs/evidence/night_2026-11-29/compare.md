# Night of 29 November 2026: worker "compare" (the antimatter regime's mirror rows, then the comparison with Keane and Zhang)

Running notes, newest last. Design and checks: docs/evidence/ANTIMATTER.md section 11; the comparison: docs/evidence/ANTIMATTER_COMPARISON.md (written only after section 11's rows are committed).

- 23:06 CST: took over from worker "antimatter" (hand-over in antimatter.md). Worktree rebased on main 547aaa7.
- 23:10 (the commit time, 64a9fa1): ANTIMATTER.md section 11 registered: case M (the fitted coils' field with fringes, the control volume from z = -5.0 m to the exit, all faces open, z_a = 0, L/4, L/2, 3L/4), the tabulated field with checks T1 and T2, the band per row with two new entries (the back face's position; the coils' start behind the peak), the loss-cone consistency M1, and a rough expectation. Not built, not run. The paper not opened.
- 23:12: field::Tabulated and the driver's mirror mode committed NOT BUILT (3b85628); built on backhouse's RAM disk /dev/shm/n29_compare at 23:13 (gcc 13 Release, 0 warnings; crucible_beamed_core and crucible_energetic_tests only).
- 23:13: the mirror run started (one thread, ssh attached). First lines (measured): the fitted field's on-axis maximum is 13.216 T at z = -0.634 m; 0.645 T at z = -5.0 m, 0.152 T at -8.0 m. T1 PASS (4.4e-4 of B0, bar 1e-3); T2 PASS (tabulated and direct give the same eta_n to 5 digits on 4,000 draws at z_a = L/2).

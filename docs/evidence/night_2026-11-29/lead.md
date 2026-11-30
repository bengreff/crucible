# Lead's notes, night of 29 November 2026 (state on disk, in case the lead's context is lost)

Written 22:45 CST. Ben's instructions tonight, in order: burn the week's usage on CRUCIBLE until a park at 01:00; code first, heavy runs later; minimal load on the Mac (another project runs about 20 agents there; it froze once at 21:48) and on backhouse; no benchmarking tonight (timings are unreliable); the bar is one full engine simulation and its evaluation in WELL under an hour on one desktop with one consumer GPU; when the hour and resolution conflict, resolution gives and its error goes in the band; new regimes share assumptions and methods, starting with the shared ledger.

## Workers (each in an isolated git worktree; branch `worktree-agent-<id>`)
| Name | Model | Agent id | Job |
|---|---|---|---|
| runfail | Fable | acde165d63993f6b9 | explicit lead failure (fixed), period-mean port, energy flows, then ledger L4c and tier 1's evaluation step |
| gpu | Opus | a034d2e4fb782b228 | device gas step (gpu/): inviscid, transport, SST on main; wall functions and Table A lookup unbuilt |
| spray | Opus | acbb733defc84b2fb | Zeno stall fixed on main; exponential heating failed its check; implicit end state as a patch |
| implicit | Opus | aac5b042470782ec2 | interpolant sampling and checkpointed BDF2 history on main; inner-solver work unbuilt |
| tables | Opus | aefb8b5bf6b0c86bf | routes I and P on main, 0 CVODES in the lead; hot-window plan registered |
| antimatter | Opus | af812706d40d51136 | core/coil, core/energetic, ledger's relativistic extension, blind prediction on main |
| mhd | Opus | ad947e93e441d219c | core/mhd on main (checks B and D fail a bar); corrections unbuilt |

## Rules in force
- Workers cannot fast-forward main. They rebase and message "ready"; the lead runs `git merge --ff-only <branch>` in /Users/ben/inquiry-project, or cherry-picks docs-only commits.
- Until backhouse is back: main takes only BUILT code in core/, adapters/, tests/, gpu/. Docs and pre-registrations may merge.
- No builds or runs on the Mac. No timing runs anywhere.

## Backhouse
- Its WSL ext4 root went read-only at 22:10 CST (bad block bitmap; first error 19:31, before our work). Workers built in /dev/shm (RAM disk) from 22:12.
- Ben's other project (session reign-of-terror-a1) repairs it on his instruction: `wsl --shutdown` not before 22:50, e2fsck in preen mode, WSL restarted. It disables the scheduled tasks CrucibleResume and CrucibleResumeWatch for the repair and re-enables them. It will message this session with the result.
- From 22:45 until that all-clear NOTHING may be sent to backhouse (any `wsl` command would mount the disk under the fsck). All seven workers are told. At the all-clear the lead tells each worker which tree to use (/home/greff/crucible_n29_<name> if writable, else /dev/shm/n29_<name>).
- agree_i10s stays held (.resume_hold). e1, e1h and i10k are no longer references (the transport floor changes trajectories under 60 K).

## Unbuilt work waiting on branches at 22:45
runfail: period-mean port (Amr::measurements, tier 1 series; pm, P2), inlet and outlet energy flows; script docs/evidence/night_2026-11-29/runfail/pa.sh. gpu: wall functions, Table A lookup (G4, G5; gpu/checks.sh). spray: filmTransport floor (7bfbafe), implicit end state (patch). implicit: K2' fix, pseudo-CFL schedule, second-order first iterate, red-black and Jacobi smoothers; integrals-based sampling to follow runfail's port. tables: widened-f_H Table B. antimatter: deposition (D1 to D3), P7e. mhd: B2, D2, hoop terms (H, I), Field::coilForce.

## Open items for Ben
- The transport-floor rule (runfail's decision, in its notes): the hold applies only to fits made from a stated minimum (tier 1, spray, mascotte at 60 K); default fits are evaluated as before.
- The shared ledger's residual on C1 (1.9% of the supply's total enthalpy not in the exit elements; docs/LEDGER.md section 7); L4c assigned to runfail.
- The antimatter comparison with Keane and Zhang: prediction committed (ANTIMATTER.md 7; central entry eta_n 0.197, band 0.189 to 0.247); the lead knows the paper's headline from the lit review, so the comparison is blind for the worker only. Not compared yet.
- No heavy runs launched. Prepared and unlaunched: the explicit reference rerun (about 26 min), the spray timing and parcel-count study, the implicit timing run, the tables' hot-window count H0, gpu/bench.sh.

## Park (by 01:00)
Workers stop at 00:35. The lead then: merges what is built, writes the 29 November section at the top of docs/SESSION_HANDOFF.md, commits, pushes main to origin, stops its own background watchers, and reports to Ben.

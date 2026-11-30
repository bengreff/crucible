# Worker "gpu", night of 29 November 2026: running notes

Goal: the first step of the GPU port of the gas step (gpu/), checks against the CPU `Flow` (G1, G2, pre-registered in docs/evidence/GPU_PORT.md), and a measured FP64 updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Hard stop 00:35 CST.

## State

- 21:39 start. 21:41 backhouse: GPU shared (another job, 47% use, 2,219 MiB of 16,376); CPU load average 17 on 28 threads. CUDA 13.3 (V13.3.73), gcc 13.3, cmake 3.28.3; ncu and nsys present.
- G1 pre-registered (0b84c00 on main), then the inviscid device step (ec563d3), G1 PASS (3d04c27), the benchmark outputs (8c0e0b3), GPU_PORT.md's results and design (c978a03): all merged to main by the lead.
- About 22:05, Ben via the lead: no more timing runs tonight; keep the one figure as provisional; do not rewrite SPEED_PLAN.md's verdict from it; put the missing terms on the device with short pre-registered checks; builds at -j 4.
- 22:03: the FP64 peak test's first set of 5 reps ran before that instruction arrived (kept, labelled measured once); its second set never ran (script 41331 stopped by PID).
- 22:08 G2 (transport) pre-registered (73447c6). The transport code was committed unbuilt and unchecked.
- **22:10 backhouse's WSL ext4 root went read-only** (bad block bitmap, journal aborted; the lead found its first error at 19:31, before our work). Not repaired by us (Ben's call). From then on my tree is on the RAM disk /dev/shm/n29_gpu (lost if WSL restarts; every result comes back through ssh and is committed here at once).

## Built and checked where

- **Before 22:10, old disk (/home/greff/crucible_n29_gpu, read-only now):** the inviscid build, G1 (both builds, 128x32 and 256x64), the benchmark, the profile, ncu's permission refusal, the FP64 peak.
- **After 22:10, RAM disk (/dev/shm/n29_gpu):** a fresh configure and build of the same tree plus transport; G1 rerun at 128x32 (FMA off) and G2.

## Running on backhouse (PIDs)

- tmux server under TMUX_TMPDIR=/dev/shm/n29_gpu/tmux (/tmp is read-only), session `n29gpu_g2`, pid 53166 (g2.sh): build, then G1 128x32 and G2 128x32; output /dev/shm/n29_gpu/runs/g2.out, done-file runs/g2_done.

## Backhouse notes

- A job started with `&` or `nohup setsid` from `wsl -- bash -s` dies when the ssh session closes; tmux sessions survive.
- Nsight Compute is refused the counters (ERR_NVGPUCTRPERM); enabling them is an NVIDIA Control Panel setting on Windows (Ben's call).

## Next

1. G2's result; fix until it passes or record the failure.
2. SST on the device (eddy viscosity, k and omega transport, the Strang halves) with a pre-registered G3; then wall functions (G4); then Table A's lookup.

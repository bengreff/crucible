# Worker "gpu", night of 29 November 2026: running notes

Goal: the first step of the GPU port of the gas step (gpu/), a check against the CPU `Flow` (G1, pre-registered in docs/evidence/GPU_PORT.md), and a measured FP64 updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Hard stop 00:35 CST.

## State

- 21:39 start. 21:41 backhouse: GPU shared (another job, 47% use, 2,219 MiB of 16,376); CPU load average 17 on 28 threads (other jobs). CUDA 13.3 (V13.3.73), gcc 13.3, cmake 3.28.3; ncu and nsys present.
- 21:55 G1 pre-registered (GPU_PORT.md, 61a5cd4), committed before any device code.
- 21:53 first device code committed (b7fa04c), not yet built: gpu/device_solver.cu (kernels), gpu/device_flow.cpp (Flow to plain arrays), gpu/gpu_bench.cpp (G1 and the benchmark), CMake option CRUCIBLE_GPU.
- Backhouse note: a job started with `&` or `nohup setsid` from `wsl -- bash -s` dies when the ssh session closes; tmux sessions survive. Use `tmux new-session -d -s n29gpu_<name> ...`.

## Running on backhouse (PIDs)

- Build: tmux session `n29gpu_build`, pid 25746 (build_inner.sh), logs /home/greff/crucible_n29_gpu/runs/{configure,build}.log, done-file runs/build_done.

## Next

1. Fix compile errors; run G1 (`crucible_gpu_bench_nofma check 128 32 100`, then 256x64, then the fma build).
2. Benchmark sizes 128x32 to about 2048x1024 (under 4 GB), 3 reps each, nvidia-smi before and after; CPU at 1 and 4 threads on 3 sizes.
3. ncu FP64 instruction counts (with --clock-control none, so the shared card's clocks are not touched).

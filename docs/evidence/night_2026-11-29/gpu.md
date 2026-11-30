# Worker "gpu", night of 29 November 2026: running notes

Goal: the first step of the GPU port of the gas step (gpu/), a check against the CPU `Flow` (G1, pre-registered in docs/evidence/GPU_PORT.md), and a measured FP64 updates-per-second figure on backhouse's RTX 4070 Ti SUPER. Hard stop 00:35 CST.

## State

- 21:39 start. 21:41 backhouse: GPU shared (another job, 47% use, 2,219 MiB of 16,376); CPU load average 17 on 28 threads (other jobs). CUDA 13.3 (V13.3.73), gcc 13.3, cmake 3.28.3.
- 21:55 G1 pre-registered (GPU_PORT.md), committed before any device code.

## Running on backhouse (PIDs)

None yet. Tree: /home/greff/crucible_n29_gpu.

## Next

1. Device code: gpu/device_solver.cu (kernels), gpu/device_flow.cpp (Flow to plain arrays), gpu/gpu_bench.cpp (check and benchmark driver). CMake option CRUCIBLE_GPU (default OFF).
2. Build on backhouse; run G1; then the benchmark sizes.

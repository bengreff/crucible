#!/bin/bash
# The device step's benchmark (docs/evidence/GPU_PORT.md, "To rerun on a quiet machine"). Not for a shared card or a
# loaded CPU: run it with nvidia-smi listing no other process and the load average under 4.
#   gpu/bench.sh <build dir with -DCRUCIBLE_GPU=ON> <output file>
# Both kernel builds at six sizes (5 untimed steps, 3 timed repetitions), then Flow::step on 1 and 4 threads at three,
# then the full step (wallfn) on the GPU and the CPU, the end-to-end C1 run on the device alone, and the FP64 peak; nvidia-smi
# and uptime before each run. About 15 minutes, at most 2.4 GB of device memory.
set -u
B=${1:?build dir}
OUT=${2:?output file}
q() { echo "nvidia-smi $(date +%H:%M:%S): $(nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader) | uptime: $(uptime)"; }
{
  nvidia-smi --query-compute-apps=pid,used_memory --format=csv
  for v in fma nofma; do
    for m in "128 32 1000" "256 64 1000" "512 128 500" "1024 256 200" "2048 512 100" "2880 720 50"; do
      set -- $m
      q
      timeout 300 "$B/crucible_gpu_bench_$v" gpu "$1" "$2" 5 "$3" 3
      echo "exit $?"
    done
  done
  q
  timeout 300 "$B/crucible_gpu_bench_fma" gpu 2048 512 5 20 1 profile
  for m in "256 64 50" "512 128 20" "1024 256 6"; do
    set -- $m
    for t in 1 4; do
      q
      timeout 600 "$B/crucible_gpu_bench_fma" cpu "$1" "$2" 2 "$3" "$t"
      echo "exit $?"
    done
  done
  # The full step (transport, SST, wall functions; G4's case): about 2.3 kB per cell, so at most 1M cells under 4 GB.
  for m in "128 32 500" "256 64 500" "512 128 200" "1024 256 100" "2048 512 50"; do
    set -- $m
    q
    timeout 300 "$B/crucible_gpu_bench_fma" gpu "$1" "$2" 5 "$3" 3 wallfn
    echo "exit $?"
  done
  for m in "256 64 20" "512 128 6"; do
    set -- $m
    for t in 1 4; do
      q
      timeout 600 "$B/crucible_gpu_bench_fma" cpu "$1" "$2" 2 "$3" "$t" wallfn
      echo "exit $?"
    done
  done
  # The end-to-end engine run on the device alone (G6's C1, 64x12, 0 to 6 ms, Table A every step, measurements every
  # 2 us): its wall is the first measured figure of the bar's kind (about 4 to 6 minutes, guessed from the step floor).
  q
  CRUCIBLE_EQ_TABLE=${CRUCIBLE_EQ_TABLE:-/home/greff/crucible_wf/table_a.bin} timeout 1200 "$B/crucible_gpu_bench_fma" c1 64 12 6e-3 deviceonly
  echo "exit $?"
  q
  "$B/crucible_gpu_fp64_peak" 5
  q
} > "$OUT" 2>&1

#!/bin/bash
# The device step's correctness checks (docs/evidence/GPU_PORT.md, G1 to G5), each a short run at 128x32 against the CPU
# Flow, and Table A for G5 built first (h2o2.yaml, TABLE_A.md's grid, about 11 s on 4 threads).
#   gpu/checks.sh <tree with this source in src/> [build dir name]
# Configures and builds (if needed, -j 4) in <tree>/<build>, writes <tree>/runs/checks.out and the done-file
# <tree>/runs/checks_done. TMPDIR and the CUDA cache go under <tree>/tmp (backhouse's /tmp may be read-only).
set -u
R=${1:?tree}
B=$R/${2:-build}
O=$R/runs
export TMPDIR=$R/tmp CUDA_CACHE_PATH=$R/tmp/cuda_cache XDG_CACHE_HOME=$R/tmp/cache
mkdir -p "$B" "$O" "$TMPDIR" "$CUDA_CACHE_PATH" "$XDG_CACHE_HOME"
rm -f "$O/checks_done"
q() { echo "nvidia-smi $(date +%H:%M:%S): $(nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader)"; }
cd "$B"
if [ ! -f CMakeCache.txt ]; then
  cmake "$R/src" -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
    -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON -DBUILD_TESTING=OFF \
    -DCRUCIBLE_GPU=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc > "$O/configure.log" 2>&1
fi
nice -n 10 cmake --build . -j 4 --target crucible_gpu_bench_nofma crucible_gpu_bench_fma crucible_build_equilibrium_table > "$O/build.log" 2>&1
rc=$?
echo "build exit $rc" > "$O/checks.out"
if [ $rc -ne 0 ]; then grep -E "error" -A3 "$O/build.log" | head -60 >> "$O/checks.out"; echo done > "$O/checks_done"; exit 1; fi
T=$O/table_h2o2.bin
[ -f "$T" ] || nice -n 10 ./crucible_build_equilibrium_table "$T" 20 64 0.0001 129 97 1e-8 30 4 > "$O/table.log" 2>&1
tail -2 "$O/table.log" >> "$O/checks.out"
{
  for v in nofma fma; do
    for c in "" viscous cold sst wallfn; do
      q; timeout 300 ./crucible_gpu_bench_$v check 128 32 100 $c; echo "exit $? ($v $c)"
    done
    q; CRUCIBLE_EQ_TABLE=$T timeout 300 ./crucible_gpu_bench_$v check 128 32 100 table; echo "exit $? ($v table)"
  done
  q
} >> "$O/checks.out" 2>&1
echo done > "$O/checks_done"

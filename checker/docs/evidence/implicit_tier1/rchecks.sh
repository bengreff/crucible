#!/bin/bash
# R1, R2, R3 and K1 again on this branch rebased onto main 4808504 (runfail's period means and energy flows; the
# checkpoint at version 3), as the lead asked at 23:10 on 29 November. Run in an attached session on backhouse:
#   ROOT=/dev/shm/n29_implicit bash rchecks.sh      (the tree in $ROOT/r/src)
# Builds at -j 4, then one run at a time; prints the verdicts.
set -u
ROOT=${ROOT:-/dev/shm/n29_implicit}
P=$ROOT/r
export TMPDIR=$P/tmp
mkdir -p $P/runs $P/tmp
cd $P/src && mkdir -p build && cd build || exit 1
cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
  -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $P/configure.log 2>&1 &&
  nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 crucible_implicit_prototype > $P/build.log 2>&1 ||
  { echo "build failed"; tail -20 $P/build.log; exit 1; }
B=$P/src/build/crucible_rl10_tier1
echo "build: $(md5sum $B | cut -c1-8), warnings $(grep -ci warning $P/build.log)"
run() {  # name cap end [VAR=value ...]
  local n=$1 cap=$2 end=$3; shift 3
  mkdir -p $P/runs/$n; cd $P/runs/$n || return
  ( export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 \
      CRUCIBLE_T1_END=$end CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=$n OMP_NUM_THREADS=1 CRUCIBLE_T1_TIME_TURBULENCE=0 \
      CRUCIBLE_T1_IMPLICIT="$cap,8.975e-5,400,3,1,3e-3"
    for kv in "$@"; do export "$kv"; done
    timeout 900 nice -n 10 $B run development >> $n.log 2>&1
    echo "exit $?" > done )
}
ser() { echo $P/runs/$1/$1_DEVELOPMENT_series.csv; }
verdict() {  # name of A, name of B
  echo "== $1 against $2: B's legs $(grep -c '^restart: from' $P/runs/$2/$2.log) restart(s), $(grep '^restart: t' $P/runs/$2/$2.log)"
  cmp -s $P/runs/$1/state.bin $P/runs/$2/state.bin && echo "  state identical ($(stat -c %s $P/runs/$1/state.bin) bytes)" || echo "  state DIFFERS"
  cmp -s $(ser $1) $(ser $2) && echo "  series identical ($(wc -l < $(ser $1)) lines)" || echo "  series DIFFER"
  diff <(grep '^end \[' $P/runs/$1/$1.log) <(grep '^end \[' $P/runs/$2/$2.log) > /dev/null && echo "  end lines identical" || echo "  end lines DIFFER"
}
kill_restart() {  # name cap end K [VAR=value ...]
  local n=$1 cap=$2 end=$3 K=$4; shift 4
  local C="CRUCIBLE_STATE_OUT=$P/runs/$n/state.bin CRUCIBLE_CHECKPOINT=$P/runs/$n/ck CRUCIBLE_CHECKPOINT_STEPS=50"
  run $n $cap $end $C CRUCIBLE_KILL_AT_STEP=$K "$@"
  run $n $cap $end $C CRUCIBLE_RESTART=auto CRUCIBLE_T1_THREADS=2 "$@"
}
first() { grep -o "after sample [0-9]*" $P/runs/$1/$1.log | head -1 | grep -o "[0-9]*$"; }
# R1: landed, to 2 ms, killed at sample 130.
run r1a 10e-6 2e-3 CRUCIBLE_STATE_OUT=$P/runs/r1a/state.bin
kill_restart r1b 10e-6 2e-3 130
verdict r1a r1b
# R2: passing, to 10 ms, killed at K = 50 ceil(k / 50) + 30.
run r2a 40e-6 10e-3 CRUCIBLE_STATE_OUT=$P/runs/r2a/state.bin
k=$(first r2a); K=$(( (k + 49) / 50 * 50 + 30 )); echo "R2: k $k, K $K"
kill_restart r2b 40e-6 10e-3 $K
verdict r2a r2b
# R3: R2 with the second-order first iterate.
run r3a 40e-6 10e-3 CRUCIBLE_T1_PREDICTOR=2 CRUCIBLE_STATE_OUT=$P/runs/r3a/state.bin
k=$(first r3a); K=$(( (k + 49) / 50 * 50 + 30 )); echo "R3: k $k, K $K"
kill_restart r3b 40e-6 10e-3 $K CRUCIBLE_T1_PREDICTOR=2
verdict r3a r3b
# K1.
mkdir -p $P/runs/k1 && cd $P/runs/k1 && nice -n 10 $P/src/build/crucible_implicit_prototype 192 1e-11 1e6 1e-6 > k1a.txt 2>&1
grep "^K1:" $P/runs/k1/k1a.txt
echo "rchecks done $(date '+%T')"

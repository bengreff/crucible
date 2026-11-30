#!/bin/bash
# IMPLICIT_TIER1.md part 3 (S2'(a), S2'(b), S1', P2') and R4, by worker implicit2 on 29 November 2026 (registered
# 7f86dca before this ran). rf = main ade40d4, pm = this branch (part 3, checkpoint version 4). Trees by git archive to
# $ROOT/p3/rf/src and $ROOT/p3/pm/src. Run in an ATTACHED session on backhouse (the WSL keepalive is off):
#   ssh backhouse 'wsl -d Ubuntu -- bash -s' < part3b.sh       (ROOT defaults to the RAM disk)
# Builds both at -j 4 (tier 1 only), then one run at a time, one thread; prints and writes $ROOT/p3/judge.txt.
set -u
ROOT=${ROOT:-/dev/shm/n29_implicit2}
P=$ROOT/p3
export TMPDIR=$ROOT/tmp
mkdir -p $P/runs $TMPDIR
echo "part3b started $(date '+%F %T %Z'), pid $$" | tee $P/started
for t in rf pm; do
  mkdir -p $P/$t/src/build && cd $P/$t/src/build || exit 1
  rm -f CMakeCache.txt
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
    -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $P/configure_$t.log 2>&1 &&
    nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 > $P/build_$t.log 2>&1 ||
    { echo "build $t failed"; tail -30 $P/build_$t.log; exit 1; }
  echo "built $t $(date '+%T'): $(md5sum crucible_rl10_tier1 | cut -c1-8), warnings $(grep -ci warning $P/build_$t.log)"
done
md5sum $P/rf/src/build/crucible_rl10_tier1 $P/pm/src/build/crucible_rl10_tier1 > $P/md5.txt
run() {  # name tree cap end [VAR=value ...]; cap "x" runs the explicit path
  local n=$1 t=$2 cap=$3 end=$4; shift 4
  mkdir -p $P/runs/$n; cd $P/runs/$n || return
  ( export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 \
      CRUCIBLE_T1_END=$end CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=$n OMP_NUM_THREADS=1 CRUCIBLE_T1_TIME_TURBULENCE=0
    [ "$cap" != x ] && export CRUCIBLE_T1_IMPLICIT="$cap,8.975e-5,400,3,1,3e-3"
    for kv in "$@"; do export "$kv"; done
    echo "launch $(date '+%F %T %Z'), $t, cap $cap, end $end, $*" >> $n.log
    timeout 900 nice -n 10 $P/$t/src/build/crucible_rl10_tier1 run development >> $n.log 2>&1
    echo "exit $?" > done )
  echo "ran $n ($t, cap $cap): $(cat $P/runs/$n/done) at $(date '+%T')"
}
ser() { echo $P/runs/$1/$1_DEVELOPMENT_series.csv; }
first() { grep -o "after sample [0-9]*" $P/runs/$1/$1.log | head -1 | grep -o "[0-9]*$"; }
verdict() {  # A B
  echo "== $1 against $2: B's legs $(grep -c '^restart: t' $P/runs/$2/$2.log) restart(s): $(grep '^restart: t' $P/runs/$2/$2.log)"
  cmp -s $P/runs/$1/state.bin $P/runs/$2/state.bin && echo "  state identical ($(stat -c %s $P/runs/$1/state.bin) bytes)" || echo "  state DIFFERS"
  cmp -s $(ser $1) $(ser $2) && echo "  series identical ($(wc -l < $(ser $1)) lines)" || echo "  series DIFFER"
  diff <(grep '^end \[' $P/runs/$1/$1.log) <(grep '^end \[' $P/runs/$2/$2.log) > /dev/null && echo "  end lines identical" || echo "  end lines DIFFER"
}
# Part 3.
run pm40 pm 40e-6 10e-3
run pm10 pm 10e-6 10e-3
run rf10 rf 10e-6 10e-3
# R4: Anderson on, passing, killed at K = 50 ceil(k / 50) + 30 and resumed at 2 threads.
A="CRUCIBLE_T1_ANDERSON=4"
run a40 pm 40e-6 10e-3 $A CRUCIBLE_STATE_OUT=$P/runs/a40/state.bin
k=$(first a40); K=$(( (k + 49) / 50 * 50 + 30 )); echo "R4: k $k, K $K"
C="CRUCIBLE_STATE_OUT=$P/runs/a40b/state.bin CRUCIBLE_CHECKPOINT=$P/runs/a40b/ck CRUCIBLE_CHECKPOINT_STEPS=50"
run a40b pm 40e-6 10e-3 $A $C CRUCIBLE_KILL_AT_STEP=$K
run a40b pm 40e-6 10e-3 $A $C CRUCIBLE_RESTART=auto CRUCIBLE_T1_THREADS=2
# P2' reported on rf; A(a)'s pm leg (the explicit path to 0.5 ms).
run rf40 rf 40e-6 10e-3
run pmx pm x 0.5e-3
CMP=$P/pm/src/docs/evidence/implicit_tier1/compare.py
{
  echo "part 3 and R4 judged $(date '+%F %T %Z')"; cat $P/md5.txt
  for r in pm40 pm10 rf10 a40 a40b rf40 pmx; do echo "$r: $(cat $P/runs/$r/done)"; done
  echo "### S2'(a)"; cmp $(ser rf10) $(ser pm10) && echo "identical ($(wc -l < $(ser pm10)) lines)"
  echo "### S2'(b)"; grep "the first step over the sample spacing" $P/runs/pm40/pm40.log
  cmp $(ser pm40) $(ser pm10); python3 -B $CMP $(ser pm40) $(ser pm10) | head -3
  echo "### S1'"; python3 -B $CMP $(ser pm40) $(ser pm10) 0.5 10
  echo "### P2'"; for r in pm40 rf40 pm10 rf10; do echo "-- $r"; grep -A3 "the series against the booked integrals" $P/runs/$r/$r.log; done
  echo "### end lines and budgets"; for r in pm40 pm10 a40 a40b; do echo "-- $r"; grep '^end \[' $P/runs/$r/$r.log; done
  echo "### R4"; verdict a40 a40b
  echo "### implicit lines at 10 ms"; for r in pm40 a40 a40b; do echo "-- $r"; grep -i "inner iterations" $P/runs/$r/$r.log | tail -2; done
} > $P/judge.txt 2>&1
cat $P/judge.txt
echo "part3b done $(date '+%T')" | tee $P/done

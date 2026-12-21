#!/bin/bash
# IMPLICIT_TIER1.md check A (Anderson on by default; registered 7f86dca), by worker implicit2 on 29 November 2026, after
# R4 passed in part3b.sh. ad = this branch with the default (tree by git archive to $ROOT/p3/ad/src); its references are
# part3b.sh's pm runs in $ROOT/p3/runs (pmx, pm40, a40). Run in an ATTACHED session on backhouse:
#   ssh backhouse 'wsl -d Ubuntu -- bash -s' < anderson_default.sh
set -u
ROOT=${ROOT:-/dev/shm/n29_implicit2}
P=$ROOT/p3
export TMPDIR=$ROOT/tmp
mkdir -p $P/runs $TMPDIR
echo "anderson_default started $(date '+%F %T %Z'), pid $$"
mkdir -p $P/ad/src/build && cd $P/ad/src/build || exit 1
rm -f CMakeCache.txt
cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
  -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $P/configure_ad.log 2>&1 &&
  nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 crucible_implicit_prototype > $P/build_ad.log 2>&1 ||
  { echo "build ad failed"; tail -30 $P/build_ad.log; exit 1; }
echo "built ad $(date '+%T'): $(md5sum crucible_rl10_tier1 | cut -c1-8), warnings $(grep -ci warning $P/build_ad.log)"
run() {  # name cap end [VAR=value ...]; cap "x" runs the explicit path
  local n=$1 cap=$2 end=$3; shift 3
  mkdir -p $P/runs/$n; cd $P/runs/$n || return
  ( export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 \
      CRUCIBLE_T1_END=$end CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=$n OMP_NUM_THREADS=1 CRUCIBLE_T1_TIME_TURBULENCE=0
    [ "$cap" != x ] && export CRUCIBLE_T1_IMPLICIT="$cap,8.975e-5,400,3,1,3e-3"
    for kv in "$@"; do export "$kv"; done
    echo "launch $(date '+%F %T %Z'), ad, cap $cap, end $end, $*" >> $n.log
    timeout 900 nice -n 10 $P/ad/src/build/crucible_rl10_tier1 run development >> $n.log 2>&1
    echo "exit $?" > done )
  echo "ran $n (ad, cap $cap): $(cat $P/runs/$n/done) at $(date '+%T')"
}
ser() { echo $P/runs/$1/$1_DEVELOPMENT_series.csv; }
same() {  # A B
  echo "== $1 against $2"
  cmp -s $(ser $1) $(ser $2) && echo "  series identical ($(wc -l < $(ser $1)) lines)" || echo "  series DIFFER"
  diff <(grep '^end \[' $P/runs/$1/$1.log) <(grep '^end \[' $P/runs/$2/$2.log) > /dev/null && echo "  end lines identical" || echo "  end lines DIFFER"
}
run adx x 0.5e-3
run ad40off 40e-6 10e-3 CRUCIBLE_T1_ANDERSON=0
run ad40 40e-6 10e-3
mkdir -p $P/runs/adk1 && cd $P/runs/adk1 && nice -n 10 $P/ad/src/build/crucible_implicit_prototype 192 1e-11 1e6 1e-6 > k1a.txt 2>&1
{
  echo "check A judged $(date '+%F %T %Z'), ad $(md5sum $P/ad/src/build/crucible_rl10_tier1 | cut -c1-8)"
  for r in adx ad40off ad40; do echo "$r: $(cat $P/runs/$r/done)"; grep "Anderson depth" $P/runs/$r/$r.log | head -1; done
  echo "### A(a), the explicit path"; same adx pmx
  echo "### A(b), Anderson off"; same ad40off pm40
  echo "### A(c), the default against I3's setting"; same ad40 a40
  echo "### K1(a) on ad (reported)"; grep "^K1:" $P/runs/adk1/k1a.txt
  echo "### implicit lines at 10 ms"; for r in ad40off ad40; do echo "-- $r"; grep -i "inner iterations" $P/runs/$r/$r.log | tail -2; done
} > $P/judge_a.txt 2>&1
cat $P/judge_a.txt
echo "anderson_default done $(date '+%T')"

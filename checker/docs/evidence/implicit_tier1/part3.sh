#!/bin/bash
# IMPLICIT_TIER1.md part 3's runs (prepared 29 November 2026 at about 22:55 CST, NOT launched). After runfail's
# period-mean port is on main: rf = main, pm = main with branch implicit-period-mean (eba334c) rebased on it. Copy each
# tree (git archive) to $ROOT/p3/rf/src and $ROOT/p3/pm/src, then on backhouse, detached:
#   ROOT=... setsid -f nohup bash part3.sh > $ROOT/p3/part3.out 2>&1 < /dev/null
# Builds both at -j 4 (tier 1 only), then one run at a time (each at most 15 min), then $ROOT/p3/judge.txt.
# About 10 min (guessed from tonight's 90 s per passing run to 10 ms on a quiet disk, 3 to 4 min per landed run).
set -u
ROOT=${ROOT:-/home/greff/crucible_n29_implicit}
P=$ROOT/p3
export TMPDIR=$P/tmp
mkdir -p $P/runs $P/tmp
for t in rf pm; do
  mkdir -p $P/$t/src/build && cd $P/$t/src/build || exit 1
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
    -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $P/configure_$t.log 2>&1 &&
    nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 > $P/build_$t.log 2>&1 ||
    { echo "build $t failed" > $P/done; exit 1; }
done
md5sum $P/rf/src/build/crucible_rl10_tier1 $P/pm/src/build/crucible_rl10_tier1 > $P/md5.txt
run() {  # name tree cap [VAR=value ...]
  local n=$1 t=$2 cap=$3; shift 3
  mkdir -p $P/runs/$n; cd $P/runs/$n || return
  ( export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 \
      CRUCIBLE_T1_END=10e-3 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=$n OMP_NUM_THREADS=1 CRUCIBLE_T1_TIME_TURBULENCE=0 \
      CRUCIBLE_T1_IMPLICIT="$cap,8.975e-5,400,3,1,3e-3"
    for kv in "$@"; do export "$kv"; done
    echo "launch $(date '+%F %T %Z'), load $(cut -d' ' -f1 /proc/loadavg), $t, cap $cap, $*" >> $n.log
    timeout 900 nice -n 10 /usr/bin/time -p $P/$t/src/build/crucible_rl10_tier1 run development >> $n.log 2>&1
    echo "exit $?" > done )
}
run rf10 rf 10e-6     # S2'(a)
run pm10 pm 10e-6     # S2'(a), S2'(b) and S1''s landed reference
run pm40 pm 40e-6     # S2'(b), S1', P2'
run rf40 rf 40e-6     # P2' reported on rf
C=$P/pm/src/docs/evidence/implicit_tier1/compare.py
ser() { echo $P/runs/$1/$1_DEVELOPMENT_series.csv; }
{
  echo "part 3 judged $(date '+%F %T %Z')"; cat $P/md5.txt
  for r in rf10 pm10 pm40 rf40; do echo "$r: $(cat $P/runs/$r/done)"; done
  echo "### S2'(a)"; cmp $(ser rf10) $(ser pm10) && echo "identical ($(wc -l < $(ser pm10)) lines)"
  echo "### S2'(b)"; grep "the first step over the sample spacing" $P/runs/pm40/pm40.log; python3 -B $C $(ser pm40) $(ser pm10) | head -2
  echo "### S1'"; python3 -B $C $(ser pm40) $(ser pm10) 0.5 10
  echo "### P2'"; for r in pm40 rf40 pm10; do echo "-- $r"; grep "the series against the booked integrals" $P/runs/$r/$r.log; done
} > $P/judge.txt 2>&1
echo "exit 0 $(date '+%T')" > $P/done

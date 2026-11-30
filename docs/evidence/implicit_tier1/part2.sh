#!/bin/bash
# IMPLICIT_TIER1.md part 2's runs (prepared 29 November 2026 at about 22:50 CST, NOT launched: backhouse was off limits
# for the disk repair). Run on backhouse after the all-clear, detached:
#   ROOT=/home/greff/crucible_n29_implicit (or /dev/shm/n29_implicit if /home is still read-only)
#   copy this work's tree (git archive HEAD) to $ROOT/p2/src first, then:
#   ROOT=... setsid -f nohup bash part2.sh > $ROOT/p2/part2.out 2>&1 < /dev/null
# Builds the part-2 tree at -j 4, then one run at a time (each at most 15 min), then writes $ROOT/p2/judge.txt.
# About 30 min in all (guessed); MODE=short runs only I0's x40 and p40, P and K2' (about 10 min, guessed). References: b10 on the old disk; n40x is rerun here (x40) on the second build
# (f2780444), since its RAM-disk copy is gone; since the amendment of about 23:00 the references are main's build (m40, m10). If runfail's period-mean port is on main by then, the rate columns of
# I0's comparisons take the 1e-12 bar of its amendment (the state columns stay bit for bit).
set -u
ROOT=${ROOT:-/home/greff/crucible_n29_implicit}
P=$ROOT/p2
OLD=/home/greff/crucible_n29_implicit/new/build/crucible_rl10_tier1   # f2780444, tonight's second build
B10=/home/greff/crucible_n29_implicit/runs/b10/b10_DEVELOPMENT_series.csv
B40=/home/greff/crucible_n29_implicit/runs/b40/b40_DEVELOPMENT_series.csv
export TMPDIR=$P/tmp
mkdir -p $P/runs $P/tmp
# The amendment of about 23:00: the references are main's own build (msrc, main at the part-2 tree's base), m40 and m10.
for t in src msrc; do
  cd $P/$t || exit 1
  mkdir -p build && cd build
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include \
    -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $P/configure_$t.log 2>&1 &&
    nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 crucible_implicit_prototype > $P/build_$t.log 2>&1 ||
    { echo "build $t failed" > $P/done; exit 1; }
done
NEW=$P/src/build/crucible_rl10_tier1
MAIN=$P/msrc/build/crucible_rl10_tier1
md5sum $OLD $MAIN $NEW > $P/md5.txt
run() {  # name binary cap end [VAR=value ...]
  local n=$1 bin=$2 cap=$3 end=$4; shift 4
  mkdir -p $P/runs/$n; cd $P/runs/$n || return
  ( export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 \
      CRUCIBLE_T1_END=$end CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=$n OMP_NUM_THREADS=1 \
      CRUCIBLE_T1_IMPLICIT="$cap,8.975e-5,400,3,1,3e-3"
    for kv in "$@"; do export "$kv"; done
    echo "launch $(date '+%F %T %Z'), load $(cut -d' ' -f1 /proc/loadavg), $bin, cap $cap, end $end, $*" >> $n.log
    timeout 900 nice -n 10 /usr/bin/time -p $bin run development >> $n.log 2>&1
    echo "exit $?" > done )
}
X=CRUCIBLE_T1_TIME_TURBULENCE=0
run m40 $MAIN 40e-6 10e-3 $X                                  # the reference (amendment): n40x's settings on main
run m10 $MAIN 10e-6 10e-3 $X                                  # the landed reference on main
run x40 $OLD 40e-6 10e-3 $X                                   # reported: n40x again on f2780444
run p40 $NEW 40e-6 10e-3 $X                                   # I0: every switch off
if [ "${MODE:-full}" = full ]; then run p10 $NEW 10e-6 10e-3 $X; fi   # I0: against m10
run pP $NEW 40e-6 8.5e-3 CRUCIBLE_T1_TIME_TURBULENCE=1        # check P: the probe on n40's settings
run pK $NEW 40e-6 10e-3 CRUCIBLE_T1_TIME_TURBULENCE=2         # K2': F2
if [ "${MODE:-full}" = full ]; then
run pI1 $NEW 40e-6 10e-3 $X CRUCIBLE_T1_PSEUDO_MAX=1e3        # I1
run pI3 $NEW 40e-6 10e-3 $X CRUCIBLE_T1_ANDERSON=4            # I3
run pI4 $NEW 40e-6 10e-3 $X CRUCIBLE_T1_TURBULENCE_RELAX=1    # I4, judged
run pI4b $NEW 40e-6 10e-3 $X CRUCIBLE_T1_TURBULENCE_RELAX=1.5 # I4 over-relaxed, reported
run pI2 $NEW 40e-6 10e-3 $X CRUCIBLE_T1_PREDICTOR=2 CRUCIBLE_STATE_OUT=$P/runs/pI2/state.bin   # I2, and R3's A
k=$(grep -o "after sample [0-9]*" $P/runs/pI2/pI2.log | head -1 | grep -o "[0-9]*$")
if [ -n "$k" ]; then                                          # R3, as R2 with I2 on
  K=$(( (k + 49) / 50 * 50 + 30 )); echo "R3: k $k, K $K" > $P/runs/r3_K.txt
  R3="$X CRUCIBLE_T1_PREDICTOR=2 CRUCIBLE_STATE_OUT=$P/runs/r3b/state.bin CRUCIBLE_CHECKPOINT=$P/runs/r3b/ck CRUCIBLE_CHECKPOINT_STEPS=50"
  run r3b $NEW 40e-6 10e-3 $R3 CRUCIBLE_KILL_AT_STEP=$K
  run r3b $NEW 40e-6 10e-3 $R3 CRUCIBLE_RESTART=auto CRUCIBLE_T1_THREADS=2
fi
mkdir -p $P/runs/sp && cd $P/runs/sp                          # S-P: case P's ladder, three smoothers
for s in lusgs rb:2 jacobi:4; do
  timeout 900 nice -n 10 $P/src/build/crucible_implicit_prototype 192 1e-11 1e6 0 $s > sp_${s%%:*}.txt 2>&1
  echo "exit $?" >> sp_${s%%:*}.txt
done
run pS $NEW 40e-6 10e-3 $X CRUCIBLE_T1_SMOOTHER=rb:2          # S-T
fi
# The figures every check needs (compare.py from the tree).
C=$P/src/docs/evidence/implicit_tier1/compare.py
ser() { echo $P/runs/$1/$1_DEVELOPMENT_series.csv; }
work() { grep "inner iterations: " $P/runs/$1/$1.log | tail -1; grep -A14 "^--- t 0.500 ms" $P/runs/$1/$1.log | grep "inner iterations: "; }
{
  echo "part 2 judged $(date '+%F %T %Z')"; cat $P/md5.txt
  echo "### I0"; cmp $(ser m40) $(ser p40) && echo "p40 = m40"; cmp $(ser m10) $(ser p10) && echo "p10 = m10"
  echo "### x40 against m40 (reported: main's changes since tonight's checks)"; python3 -B $C $(ser x40) $(ser m40) 0.5 10
  echo "### P"; grep -E "^--- t (5\.0|5\.5|6\.0|6\.5|7\.0|7\.5|8\.0|8\.5)00 ms" -A14 $P/runs/pP/pP.log | grep -E "^--- t|probe:"
  echo "### K2'"; cat $P/runs/pK/done; grep "^end \[" $P/runs/pK/pK.log; python3 -B $C $(ser pK) $(ser m10) 0.5 10
  grep -A12 "^--- t 10.000 ms" $P/runs/pK/pK.log | grep -E "implicit:|parts"
  # The work baseline is p40 (equal to m40 by I0, with the inner-iteration line); the series against m40.
  for r in p40 pI1 pI2 pI3 pI4 pI4b pS; do echo "### $r"; cat $P/runs/$r/done; work $r; [ $r != p40 ] && python3 -B $C $(ser $r) $(ser m40) 0.5 10; done
  echo "### R3"; cat $P/runs/r3_K.txt 2>/dev/null
  cmp $P/runs/pI2/state.bin $P/runs/r3b/state.bin && echo "state identical"
  cmp $(ser pI2) $(ser r3b) && echo "series identical"
  echo "### S-P"; for s in lusgs rb jacobi; do echo "-- $s"; grep -E "implicit acoustic|criterion|exit" $P/runs/sp/sp_$s.txt; done
} > $P/judge.txt 2>&1
echo "exit 0 $(date '+%T')" > $P/done

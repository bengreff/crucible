#!/bin/bash
# fx (29 November, runfail): check 5 and run R1 for the transport floor. On the RAM disk (/dev/shm/n29_runfail), since
# backhouse's Linux disk went read-only at 22:10 CST; the table and Cantera are read from /home/greff.
#   fx.sh unfixed            build crucible_transport_tests in $R/fx (2e49f4e's tree) and run check 5 alone (A)
#   fx.sh fixed              rebuild it and crucible_rl10_tier1 after the fix's files are laid over $R/fx; check 5 (B)
#   fx.sh run <name> <end>   e1s's settings (runh.sh e1s 1 '' '' t1_f) on $R/bin/t1_fx from 0, one thread, a checkpoint every 5 min
R=/dev/shm/n29_runfail; P=/home/greff/crucible_p0; D=$R/fx
mkdir -p $R/tmp $R/log $R/bin $R/runs
export TMPDIR=$R/tmp
case "$1" in
unfixed|fixed)
  T=$1
  {
    date
    mkdir -p $D/build && cd $D/build || exit 1
    md5sum $D/core/medium.cpp $D/core/medium.hpp $D/adapters/reaction.cpp $D/tests/transport_tests.cpp
    [ -f CMakeCache.txt ] || cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $R/log/fx_configure.log 2>&1 || { echo configure failed; tail -5 $R/log/fx_configure.log; exit 1; }
    targets="crucible_transport_tests"; [ $T = fixed ] && targets="crucible_transport_tests crucible_rl10_tier1"
    nice -n 10 cmake --build . -j 4 --target $targets > $R/log/fx_build_$T.log 2>&1 || { echo build failed; grep -E "error" $R/log/fx_build_$T.log | head; exit 1; }
    echo "built $T $(date '+%T')"
    nice -n 10 ./crucible_transport_tests floor > $R/log/transport_floor_$T.log 2>&1
    echo "check 5 $T exit $?"
    cat $R/log/transport_floor_$T.log
    [ $T = fixed ] && { cp crucible_rl10_tier1 $R/bin/t1_fx; md5sum $R/bin/t1_fx; }
    date
  } > $R/log/fx_$T.out 2>&1
  echo "exit $?" > $R/log/fx_$T.done
  ;;
run)
  N=$2; E=$3; shift 3
  mkdir -p $R/runs/$N && cd $R/runs/$N || exit 1
  export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=$E
  export CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s CRUCIBLE_CHECKPOINT=$R/runs/$N/ck CRUCIBLE_CHECKPOINT_EVERY=300
  export CRUCIBLE_RESTART=auto OMP_NUM_THREADS=1
  for a in "$@"; do export "$a"; done
  echo "launch $(date '+%F %T %Z'), load $(cut -d' ' -f1 /proc/loadavg), binary $(md5sum < $R/bin/t1_fx | cut -c1-8), extra: $*" >> run.log
  echo $$ > pid
  nice -n 10 /usr/bin/time -p $R/bin/t1_fx run development >> run.log 2>&1
  echo "exit $?" > done
  ;;
esac

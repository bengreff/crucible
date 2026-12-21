#!/bin/bash
# d1 (29 November, runfail): the explicit lead failure with print-only diagnostics. A copy of my tree with adm2.py
# applied (nothing but printing changes), built, then e1s's settings (runh.sh e1s 1 '' '' t1_f) from 0 to 3.2 ms with
# RF_ADMDIAG=1 and a checkpoint every 45 s of wall, so the last stretch can be rerun with a cell probe.
# Usage: d1.sh build | run <dir> <end s> [VAR=value ...]
R=/home/greff/crucible_n29_runfail; P=/home/greff/crucible_p0; D=$R/diag
if [ "$1" = build ]; then
  {
    date
    mkdir -p $D && rsync -a --delete --exclude build $R/src/ $D/ || exit 1
    python3 $R/adm2.py $D || { echo patch failed; exit 1; }
    mkdir -p $D/build && cd $D/build || exit 1
    cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $R/log/diag_configure.log 2>&1 || { echo configure failed; exit 1; }
    nice -n 10 cmake --build . -j 6 --target crucible_rl10_tier1 > $R/log/diag_build.log 2>&1 || { echo build failed; grep -E "error" $R/log/diag_build.log | head; exit 1; }
    cp crucible_rl10_tier1 $R/bin/t1_diag; md5sum $R/bin/t1_diag; date
  } > $R/log/diag.out 2>&1
  echo "exit $?" > $R/log/diag.done
  exit 0
fi
shift; N=$1; E=$2; shift 2
mkdir -p $R/runs/$N && cd $R/runs/$N || exit 1
export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=$E
export CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s CRUCIBLE_CHECKPOINT=$R/runs/$N/ck CRUCIBLE_CHECKPOINT_EVERY=45
export CRUCIBLE_RESTART=auto OMP_NUM_THREADS=1
for a in "$@"; do export "$a"; done
echo "launch $(date '+%F %T %Z'), load $(cut -d' ' -f1 /proc/loadavg), extra: $*" >> run.log
echo $$ > pid
nice -n 10 /usr/bin/time -p $R/bin/t1_diag run development >> run.log 2>&1
echo "exit $?" > done

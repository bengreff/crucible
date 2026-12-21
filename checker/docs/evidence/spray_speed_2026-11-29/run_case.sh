#!/bin/bash
# One run from i10s's 20.82 ms checkpoint (a pristine copy in case/), under t1_f's argv[0] and i10s's environment
# (resume job agree_i10s: runh.sh i10s 1 10e-6 3e-3 t1_f), so the checkpoint's signature holds.
# Args: name, binary, threads, end [s], probe (1: SPRAYPROBE set). Output in runs/<name>/, done-file runs/<name>.done.
D=/home/greff/crucible_n29_spray; P=/home/greff/crucible_p0
NAME=$1; BIN=$2; THREADS=$3; END=$4; PROBE=$5
R=$D/runs/$NAME
rm -rf $R; mkdir -p $R; cd $R || exit 1
rm -f $R.done
cp $D/case/i10s_DEVELOPMENT_series.csv .
export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=$THREADS CRUCIBLE_T1_END=$END
export CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=i10s CRUCIBLE_CHECKPOINT=$R/ck CRUCIBLE_CHECKPOINT_EVERY=1000000
export CRUCIBLE_RESTART=$D/case/ck.ckpt OMP_NUM_THREADS=$THREADS CRUCIBLE_T1_IMPLICIT="10e-6,8.975e-5,400,3,1,3e-3"
unset SPRAYPROBE
[ "$PROBE" = 1 ] && export SPRAYPROBE=1
echo "start $(date '+%F %T'), load $(cut -d' ' -f1 /proc/loadavg), $(md5sum $BIN)" > run.log
/usr/bin/time -p timeout ${TMO:-1200} bash -c "exec -a $P/t1_f $BIN run development" >> run.log 2>&1
echo "exit $?" >> run.log
echo "end $(date '+%F %T'), load $(cut -d' ' -f1 /proc/loadavg)" >> run.log
echo done > $R.done

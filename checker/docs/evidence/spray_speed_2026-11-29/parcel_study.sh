#!/bin/bash
# The parcel-count study (SPRAY_SPEED.md section 5; criteria pre-registered there). PREPARED, NOT LAUNCHED (29 November).
# Seven tier 1 runs from t = 0 to 25 ms on the base mesh with the implicit step (i10s's settings), on one binary:
#   rate factor 1 (kParcelRate 5e5 per s per injector) with seeds 1, 2, 3; factor 0.5 with seeds 1, 2; 0.25 with seeds 1, 2.
# CRUCIBLE_T1_RATE_FACTOR and CRUCIBLE_T1_SEED are in the signature, so every run starts at 0 (the lead has no parcels).
# Each run: 2 threads, a checkpoint every 10 minutes of wall, resumable (rerun this script: CRUCIBLE_RESTART=auto).
# Cost (guessed): the lead about 5 min, then 5 ms of hot flow; at i10s's pre-fix pace (1,000 s per ms on one thread)
# about 1.5 h a run, less with the exponential heating. Launch at most MAX at a time (default 3), on a quiet machine.
# Usage: parcel_study.sh <binary> [MAX]. Judge with parcel_study_judge.py once all seven have their done-file.
BIN=${1:?binary}; MAX=${2:-3}
P=/home/greff/crucible_p0; D=/home/greff/crucible_n29_spray/study
mkdir -p $D
running=0
for spec in r1s1:1:1 r1s2:1:2 r1s3:1:3 r2s1:0.5:1 r2s2:0.5:2 r4s1:0.25:1 r4s2:0.25:2; do
  IFS=: read NAME FACTOR SEED <<< "$spec"
  R=$D/$NAME; mkdir -p $R
  [ -f $R/done ] && continue
  [ $running -ge $MAX ] && break
  cat > $R/job.sh <<EOF
#!/bin/bash
cd $R
export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=2 OMP_NUM_THREADS=2 CRUCIBLE_T1_END=25e-3
export CRUCIBLE_T1_SEED=$SEED CRUCIBLE_T1_RATE_FACTOR=$FACTOR CRUCIBLE_T1_OUT=$NAME CRUCIBLE_CHECKPOINT=$R/ck CRUCIBLE_CHECKPOINT_EVERY=600
export CRUCIBLE_RESTART=auto CRUCIBLE_T1_IMPLICIT="10e-6,8.975e-5,400,3,1,3e-3"
echo "launch \$(date '+%F %T %Z'), load \$(cut -d' ' -f1 /proc/loadavg)" >> $NAME.log
nice -n 10 /usr/bin/time -p $BIN run development >> $NAME.log 2>&1
echo "exit \$?" > done
EOF
  chmod +x $R/job.sh
  setsid nohup $R/job.sh > $R/nohup.out 2>&1 < /dev/null &
  echo $! > $R/pid
  echo "launched $NAME (factor $FACTOR, seed $SEED) pid $(cat $R/pid)"
  running=$((running + 1))
done

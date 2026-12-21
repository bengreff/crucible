#!/bin/bash
# TABLE_ALL.md gate P3(d), the wall-time comparison: PREPARED, NOT LAUNCHED (29 November 2026; Ben: no benchmarking
# while the machines are busy). Run it on a quiet backhouse (check `uptime` first: load under 4).
#
# It starts two tier 1 lead runs together from the same binary, at the same nice and thread count: w_off (routes off,
# the CVODES fallback) and w_on (CRUCIBLE_CHEM_ROUTES=1). Base mesh, 0 to 1 ms, 4 threads each. Each writes
# runs/<name>/job_done when it exits; the driver writes <name>_DEVELOPMENT_done. Then read the lines
#   grep -E "^--- t 1.000|wall|fallback level|routes" runs/w_*/w_*.log
# and the `Elapsed` of /usr/bin/time at the end of each log. Expected wall: a few minutes each (guessed).
#
# usage: ssh backhouse 'wsl -d Ubuntu -- bash -s' < tables_p3d_wall.sh
R=/home/greff/crucible_n29_tables
BIN=$R/build/crucible_rl10_tier1
for NAME in w_off w_on; do
  D=$R/runs/$NAME
  mkdir -p $D
  cp $BIN $D/binary
  md5sum $R/runs/rl10_s.bin $D/binary > $D/inputs.md5
  [ $NAME = w_on ] && ROUTES=1 || ROUTES=0
  cat > $D/job.sh <<EOF
#!/bin/bash
cd $D
echo "launch \$(date '+%F %T %Z'), load \$(cut -d' ' -f1 /proc/loadavg)" > $NAME.log
export CRUCIBLE_MANIFOLD_TABLE=$R/runs/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_LEAD=20e-3 CRUCIBLE_T1_END=1e-3 \
  CRUCIBLE_T1_OUT=$NAME CRUCIBLE_T1_THREADS=4 CRUCIBLE_CHEM_ROUTES=$ROUTES
/usr/bin/time -v $D/binary run development >> $NAME.log 2>&1 &
echo \$! > pid
wait \$!
echo "exit \$? at \$(date '+%F %T %Z')" > job_done
EOF
  chmod +x $D/job.sh
  tmux new-session -d -s n29tables_$NAME "$D/job.sh"
done
tmux list-sessions | grep n29tables_w

#!/bin/bash
# The hot window's CVODES fallback counted by reason (TABLE_ALL.md section 4, next step 2): PREPARED, NOT LAUNCHED
# (29 November 2026; backhouse was closed for the disk repair from 22:45).
#
# It restarts tier 1 from i10s's checkpoint (the implicit base-mesh run; its ck.ckpt was at 21.18 ms per the spray
# worker's probe) with the routes on, and runs to 21.20 ms. The fallback lines (`fallback level 0`, by reason with
# the refused states' ranges, and `routes`) give the hot window's classes: the H2/O2 mixing layer off Table B's f_H
# band, route P's refused hot pairs, and anything else. As the spray worker's run_case.sh, it runs under t1_f's argv[0]
# and i10s's environment, so that the checkpoint's signature holds: every CRUCIBLE_* variable is in it, so the
# routes come from tier 1's default (CRUCIBLE_CHEM_ROUTES unset, on), and no other CRUCIBLE_* may be added; the
# dump of refused cells is FALLBACKDUMP (outside the signature, as the spray probe's SPRAYPROBE). 2 threads; 20 min.
# Output: $T/runs/hot/run.log, done-file $T/runs/hot.done.
#
# usage: ssh backhouse 'wsl -d Ubuntu -- bash -s' < tables_hot_window.sh   (set T to the tree: /home/greff/crucible_n29_tables
#        if /home/greff is writable again after the repair, else /dev/shm/n29_tables)
T=${T:-/home/greff/crucible_n29_tables}
P=/home/greff/crucible_p0
BIN=${BIN:-$T/build/crucible_rl10_tier1}
R=$T/runs/hot
mkdir -p $R $T/tmp
rm -f $T/runs/hot.done
cp $P/agree/i10s/ck.ckpt $R/case.ckpt
cp $P/agree/i10s/i10s_DEVELOPMENT_series.csv $R/
cd $R || exit 1
cat > job.sh <<EOF
#!/bin/bash
cd $R
export TMPDIR=$T/tmp
export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=2 CRUCIBLE_T1_END=21.20e-3
export CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=i10s CRUCIBLE_CHECKPOINT=$R/ck CRUCIBLE_CHECKPOINT_EVERY=1000000
export CRUCIBLE_RESTART=$R/case.ckpt OMP_NUM_THREADS=2 CRUCIBLE_T1_IMPLICIT="10e-6,8.975e-5,400,3,1,3e-3" FALLBACKDUMP=$R/refused TABLES_NO_ROUTE_C=1
echo "start \$(date '+%F %T'), load \$(cut -d' ' -f1 /proc/loadavg), \$(md5sum $BIN)" > run.log
timeout 1200 bash -c "exec -a $P/t1_f $BIN run development" >> run.log 2>&1
echo "exit \$? at \$(date '+%F %T')" >> run.log
echo done > $T/runs/hot.done
EOF
chmod +x job.sh
tmux -S $T/tmux.sock new-session -d -s n29tables_hot "$R/job.sh"
tmux -S $T/tmux.sock list-sessions | grep hot
# Then: grep -E "^--- t|fallback level|routes|    [a-z]" $R/run.log | tail -20

#!/bin/bash
# TABLE_ALL.md section 5, cover 1: Table B rebuilt with the f_H axis widened. PREPARED, NOT LAUNCHED (29 November 2026;
# it runs only if H0 picks cover 1, with FH_EXTRA from H0's range by section 5's rounding rule).
#
# The command is the registered one of 23 October (TABLE_B.md, "Gates 2(a) and 2(c) on rl10_s", the decision-(i)
# build), with CRUCIBLE_TABLE_B_FH_NODES extended by FH_EXTRA and 8 threads (a table build may use up to 8). rl10_s's
# five f_H nodes are passed as the same text, so they are the same doubles and their integrations the same.
# Then gate B1: tools/table_b_compare_nodes.py against the decision-(i) build's node report.
# Output in $T/runs/widened/: build.txt (the builder's report with every gate), nodes.csv, b1.txt, the table
# rl10_w.bin if every gate passes; done-file $T/runs/widened.done.
#
# usage: FH_EXTRA=0.05,0.1,0.25,0.4 T=<tree> ssh backhouse 'wsl -d Ubuntu -- bash -s' < tables_build_widened.sh
#        (T: /home/greff/crucible_n29_tables if /home/greff is writable after the repair, else /dev/shm/n29_tables;
#        the tree's build must hold crucible_build_manifold_table)
T=${T:-/home/greff/crucible_n29_tables}
[ -n "$FH_EXTRA" ] || { echo "FH_EXTRA is needed"; exit 2; }
R=$T/runs/widened
mkdir -p $R $T/tmp
rm -f $T/runs/widened.done
FH="0.133333,0.142857,0.153846,0.166667,0.181818,$FH_EXTRA"
cat > $R/job.sh <<EOF
#!/bin/bash
export TMPDIR=$T/tmp
cd $T/build
echo "FH nodes: $FH; start \$(date '+%F %T'), load \$(cut -d' ' -f1 /proc/loadavg)" > $R/build.txt
CRUCIBLE_TABLE_B_CANDIDATES=3 CRUCIBLE_TABLE_B_FH_NODES=$FH CRUCIBLE_TABLE_B_NODE_REPORT=$R/nodes.csv \
  nice -n 10 ./crucible_build_manifold_table $R/rl10_w.bin 0 0 0 0,0.3 11 9 1e-3 80 8 $T/src/tools/mechanisms/h2o2_highT.yaml \
  >> $R/build.txt 2>&1
echo "builder exit \$?" >> $R/build.txt
python3 $T/src/tools/table_b_compare_nodes.py $T/src/docs/evidence/table_b/rl10_s_ngate_i_nodes_2026-10-23.csv $R/nodes.csv > $R/b1.txt 2>&1
md5sum $R/rl10_w.bin >> $R/build.txt 2>&1
echo done > $T/runs/widened.done
EOF
chmod +x $R/job.sh
tmux -S $T/tmux.sock new-session -d -s n29tables_widened "$R/job.sh"
tmux -S $T/tmux.sock list-sessions | grep widened

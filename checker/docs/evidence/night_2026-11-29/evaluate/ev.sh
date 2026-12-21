#!/bin/bash
# ev (29 November, evaluate): after the all-clear and after runfail's pa.sh has built its branch, the first build and
# run of the evaluation step (docs/evidence/EVALUATION.md), checks E1 to E5. One thread each, builds at -j 4, one after
# another. Usage: ev.sh <root>, with the tree (a git archive of the evaluate branch rebased onto main) in <root>/ev.
# <root> is /dev/shm/n29_evaluate (the RAM disk; the lead, 29 November: do not write to the Linux disk). Keep an ssh
# session attached for the whole run (the WSL keepalive is not running). Inputs are read from /home/greff only.
R=${1:-/dev/shm/n29_evaluate}; P=/home/greff/crucible_p0; D=$R/ev
mkdir -p $R/tmp $R/log $R/runs/p2
export TMPDIR=$R/tmp OMP_NUM_THREADS=1
{
  date; mkdir -p $D/build && cd $D/build || exit 1
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $R/log/ev_configure.log 2>&1 || { echo configure failed; tail -5 $R/log/ev_configure.log; exit 1; }
  for t in crucible_evaluation_tests crucible_ledger_tests crucible_rl10_tier1 crucible_ledger_c1; do
    nice -n 10 cmake --build . -j 4 --target $t > $R/log/ev_build_$t.log 2>&1 && echo "built $t $(date '+%T')" || { echo "BUILD FAILED $t"; grep -E "error" $R/log/ev_build_$t.log | head -12; }
  done
  grep -h -E "warning" $R/log/ev_build_*.log | grep -E "evaluation|ledger|rl10_tier1" | sort -u | head -10
  run() { n=$1; shift; s=$(date +%s); nice -n 10 timeout 900 "$@" > $R/log/ev_$n.log 2>&1; echo "$n: exit $? in $(( $(date +%s) - s )) s; $(grep -a -c -E 'FAIL' $R/log/ev_$n.log) FAIL lines; last: $(grep -a -v CanteraWarning $R/log/ev_$n.log | tail -n 1 | cut -c1-140)"; }
  # E2: the ledger's identities on the evaluation's elements.
  [ -x crucible_evaluation_tests ] && { run e2 ./crucible_evaluation_tests; grep -a -E "E2" $R/log/ev_e2.log | cut -c1-200; }
  # The ledger's own checks keep their lines with the liquid line added (L1 to L3, L5, L6; none has a liquid element).
  [ -x crucible_ledger_tests ] && { run ledger ./crucible_ledger_tests; grep -a -E "FAIL|failed" $R/log/ev_ledger.log | tail -n 6 | cut -c1-200; }
  [ -x crucible_rl10_tier1 ] && {
    export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin
    # E1 beside R4 in the selftest.
    run tier1_selftest ./crucible_rl10_tier1 selftest
    grep -a -E "E1|R4|failed" $R/log/ev_tier1_selftest.log | cut -c1-240
    # E3b and E5: P2's run (e1s's settings on the base alone, explicit, to 1 ms; about 45 s, runfail's estimate).
    ( cd $R/runs/p2 && export CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=1e-3 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s &&
      nice -n 10 timeout 900 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "P2 run: exit $?" )
    grep -a -A 30 "^The evaluation" $R/runs/p2/run.log | cut -c1-300
    grep -a -E "E3b|^end " $R/runs/p2/run.log | cut -c1-300
    ls -l $R/runs/p2/*_evaluation.tsv
  }
  # E4 and E5 on backhouse's python (pure standard library).
  python3 $D/tools/assemble_band.py --selftest
  for f in $R/runs/p2/*_evaluation.tsv; do [ -f "$f" ] && python3 $D/tools/assemble_band.py "$f"; done
  # E3 runs inside L4c's run (crucible_ledger_c1: C1 64 x 12 to 8 ms, about 12.5 minutes on one thread), with Table A:
  # CRUCIBLE_EQ_TABLE=/home/greff/crucible_wf/table_a.bin ./crucible_ledger_c1   (run it apart, after this script)
  date
} > $R/log/ev.out 2>&1
echo "exit $?" > $R/log/ev.done

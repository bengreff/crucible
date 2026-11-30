#!/bin/bash
# e2b_e3 (29 November, evaluate): after ev.sh, with the tree in <root>/ev updated to the commit with E2b. Stage e2b
# rebuilds and runs crucible_evaluation_tests (E2 as registered and E2b); stage e3 runs L4c's C1 run with E3 at its end
# (C1 64 x 12 to 8 ms, one thread, about 12.5 minutes; Table A read from the Linux disk). Usage: e2b_e3.sh <root> e2b|e3
R=${1:-/dev/shm/n29_evaluate}; STAGE=${2:-e2b}; D=$R/ev
export TMPDIR=$R/tmp OMP_NUM_THREADS=1
cd $D/build || exit 1
case $STAGE in
e2b)
  nice -n 10 cmake --build . -j 4 --target crucible_evaluation_tests > $R/log/e2b_build.log 2>&1 || { echo BUILD FAILED; grep error $R/log/e2b_build.log | head; exit 1; }
  echo "warnings: $(grep -c 'warning:' $R/log/e2b_build.log)"
  ./crucible_evaluation_tests 2>&1 | tee $R/log/e2b.log
  ;;
e3)
  export CRUCIBLE_EQ_TABLE=/home/greff/crucible_wf/table_a.bin
  date
  nice -n 10 timeout 1500 ./crucible_ledger_c1 > $R/log/e3_c1.log 2>&1; echo "C1 run: exit $?"
  grep -a -v CanteraWarning $R/log/e3_c1.log | grep -a -E "^PASS|^FAIL|failed|^evaluation|^ledger:|^  beside|^  F_vac|^  Isp|^  c\*|^  eta" | cut -c1-420
  date
  ;;
e6)
  # Check E6 (EVALUATION.md section 10): the closure line with the turbulence correction and the igniter on every level,
  # on P2's run and on the LOX smoke run (base plus one level, LOX open from 0.2 to 0.3 ms), with each source printed.
  export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin
  for t in crucible_rl10_tier1 crucible_evaluation_tests crucible_ledger_c1; do
    nice -n 10 cmake --build . -j 4 --target $t > $R/log/e6_build_$t.log 2>&1 || { echo "BUILD FAILED $t"; grep error $R/log/e6_build_$t.log | head; exit 1; }
    echo "built $t, warnings: $(grep -c 'warning:' $R/log/e6_build_$t.log)"
  done
  ./crucible_evaluation_tests | tail -n 1
  mkdir -p $R/runs/e6p2 $R/runs/e6lox
  ( cd $R/runs/e6p2 && export CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=1e-3 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s &&
    nice -n 10 timeout 900 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "P2: exit $?" )
  grep -a -E "booked budget's closure|booked sources|E3b" $R/runs/e6p2/run.log | sed 's/.*the booked budget/the booked budget/' | cut -c1-420
  ( cd $R/runs/e6lox && export CRUCIBLE_T1_LEVELS=1 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_LEAD=2e-4 CRUCIBLE_T1_END=3e-4 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=lox &&
    nice -n 10 timeout 900 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "LOX smoke: exit $?" )
  grep -a -E "booked budget's closure|booked sources|FAILED" $R/runs/e6lox/run.log | sed 's/.*the booked budget/the booked budget/' | cut -c1-420
  grep -h -E "^beside.(booked closure|correction power|gas exchanged|liquid exchanged|igniter power|level 0 igniter)" $R/runs/e6p2/*_evaluation.tsv $R/runs/e6lox/*_evaluation.tsv
  ;;
smoke)
  # After the guard commit: rebuild the driver, rerun the selftest and P2 (E1, E3b, E5 on the new binary), then a
  # development run on the base plus one level with the LOX open from 0.2 ms to 0.3 ms (before the igniter at 0.4 ms; a run to 0.6 ms took over 9 minutes on one thread and was stopped): the composite's rings and the
  # injected liquid's power in, which no registered check reaches before a real t_s. Not a check: it must run and print.
  export CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin
  nice -n 10 cmake --build . -j 4 --target crucible_rl10_tier1 > $R/log/smoke_build.log 2>&1 || { echo BUILD FAILED; grep error $R/log/smoke_build.log | head; exit 1; }
  echo "warnings: $(grep -c 'warning:' $R/log/smoke_build.log)"
  ./crucible_rl10_tier1 selftest > $R/log/smoke_selftest.log 2>&1; echo "selftest: exit $?"; grep -E "E1|failed" $R/log/smoke_selftest.log | cut -c1-200
  mkdir -p $R/runs/p2b $R/runs/lox
  ( cd $R/runs/p2b && export CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=1e-3 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s &&
    nice -n 10 timeout 900 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "P2 again: exit $?" )
  grep -a -E "E3b|written|FAILED" $R/runs/p2b/run.log | cut -c1-200
  cmp <(grep -v -E '^meta.label' $R/runs/p2/e1s_DEVELOPMENT_evaluation.tsv) <(grep -v -E '^meta.label' $R/runs/p2b/e1s_DEVELOPMENT_evaluation.tsv) && echo "P2's evaluation file identical to the first run's"
  ( cd $R/runs/lox && export CRUCIBLE_T1_LEVELS=1 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_LEAD=2e-4 CRUCIBLE_T1_END=3e-4 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=lox &&
    date && nice -n 10 timeout 1500 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "LOX smoke run: exit $?"; date )
  grep -a -A 24 "^The evaluation" $R/runs/lox/run.log | cut -c1-400
  grep -a -E "FAILED|NOT written|^end |error" $R/runs/lox/run.log | cut -c1-300
  ;;
esac

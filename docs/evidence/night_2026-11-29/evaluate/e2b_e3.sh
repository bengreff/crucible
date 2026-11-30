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
esac

#!/bin/bash
# pa (29 November, runfail): after the all-clear, the first build and run of the code written while backhouse was
# closed: the period-mean port (Amr::measurements, tier 1's series; checks pm and P2), the inlet and outlet energy
# flows (core_tests, transport_tests 3b) and the ledger's turbulent line, then the checks that must keep their
# verdicts. One thread each, builds at -j 4, one after another, in the foreground of the ssh session (the WSL
# keepalive is not running). Usage: pa.sh <root> build|fast|slow|l4c, with the tree (a git archive of the branch)
# in <root>/pa. <root> is /dev/shm/n29_runfail.
R=${1:-/dev/shm/n29_runfail}; STAGE=${2:-build}; P=/home/greff/crucible_p0; D=$R/pa
mkdir -p $R/tmp $R/log $R/runs/p2
export TMPDIR=$R/tmp OMP_NUM_THREADS=1
run() { n=$1; shift; s=$(date +%s); nice -n 10 timeout 900 "$@" > $R/log/pa_$n.log 2>&1; echo "$n: exit $? in $(( $(date +%s) - s )) s; $(grep -a -c -E 'FAIL' $R/log/pa_$n.log) FAIL lines; last: $(grep -a -v CanteraWarning $R/log/pa_$n.log | tail -n 1 | cut -c1-140)"; }
date
mkdir -p $D/build && cd $D/build || exit 1
case $STAGE in
build)
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $R/log/pa_configure.log 2>&1 || { echo configure failed; tail -5 $R/log/pa_configure.log; exit 1; }
  for t in crucible_amr_subcycling_tests crucible_tests crucible_ledger_tests crucible_transport_tests crucible_rl10_tier1 crucible_reaction_tests crucible_turbulence_tests crucible_chemistry_skip_tests crucible_ledger_c1; do
    nice -n 10 cmake --build . -j 4 --target $t > $R/log/pa_build_$t.log 2>&1 && echo "built $t $(date '+%T')" || { echo "BUILD FAILED $t"; grep -E "error|Error" $R/log/pa_build_$t.log | head -12 | cut -c1-260; }
  done
  grep -h -c "warning:" $R/log/pa_build_*.log | paste -sd+ | bc | sed 's/^/compiler warnings: /'
  ;;
fast)
  run pm ./crucible_amr_subcycling_tests pm 1; grep -a -E "\(pm|periods of|net rate" $R/log/pa_pm.log | cut -c1-220
  run core ./crucible_tests; grep -a -E "Period means|Energy flows" $R/log/pa_core.log | cut -c1-330
  run ledger ./crucible_ledger_tests; grep -a -E "FAIL|failed" $R/log/pa_ledger.log | tail -n 4 | cut -c1-200
  export CRUCIBLE_MANIFOLD_TABLE=$P/rl10_s.bin
  run tier1_selftest ./crucible_rl10_tier1 selftest
  # P2: e1s's settings on the base alone, explicit, to 1 ms
  ( cd $R/runs/p2 && export CRUCIBLE_T1_LEVELS=0 CRUCIBLE_T1_THREADS=1 CRUCIBLE_T1_END=1e-3 CRUCIBLE_T1_SEED=1 CRUCIBLE_T1_OUT=e1s &&
    nice -n 10 timeout 900 $D/build/crucible_rl10_tier1 run development > run.log 2>&1; echo "P2 run: exit $?" )
  grep -a -E "the series against the booked integrals|^end |^error" $R/runs/p2/run.log | cut -c1-420
  grep -a -E "budgets" $R/runs/p2/run.log | tail -n 2 | cut -c1-160
  run chemistry_skip ./crucible_chemistry_skip_tests
  ;;
slow)
  run transport ./crucible_transport_tests; grep -a -E "3b|energy over the run|FAIL|5[a-f]\." $R/log/pa_transport.log | cut -c1-220
  run reaction ./crucible_reaction_tests; grep -a -v CanteraWarning $R/log/pa_reaction.log | grep -a -E "FAIL|failure" | cut -c1-200
  run turbulence ./crucible_turbulence_tests
  ;;
l4c)
  # L4c (LEDGER.md): C1 64 x 12 to 8 ms on one thread, about 12.5 minutes; Table A is read from the Linux disk.
  export CRUCIBLE_EQ_TABLE=/home/greff/crucible_wf/table_a.bin
  nice -n 10 timeout 1500 ./crucible_ledger_c1 > $R/log/pa_l4c.log 2>&1; echo "L4c run: exit $?"
  grep -a -v CanteraWarning $R/log/pa_l4c.log | grep -a -E "^---|^  |^eta|^energy|^reported|^booked|^PASS|^FAIL|failed|period mean" | cut -c1-420
  ;;
esac
date

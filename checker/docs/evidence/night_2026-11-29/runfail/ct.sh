#!/bin/bash
# ct (29 November, runfail): the checks that use a medium, on the fixed tree in /dev/shm/n29_runfail/fx, one after
# another on one thread each (builds at -j 4): tier 1's selftest, transport (all five), chemistry_skip, turbulence, core.
R=/dev/shm/n29_runfail; D=$R/fx
export TMPDIR=$R/tmp CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin OMP_NUM_THREADS=1
{
  date; cd $D/build || exit 1
  nice -n 10 cmake --build . -j 4 --target crucible_chemistry_skip_tests crucible_turbulence_tests crucible_tests > $R/log/ct_build.log 2>&1 || { echo build failed; grep error $R/log/ct_build.log | head; exit 1; }
  echo "built $(date '+%T')"
  run() { n=$1; shift; s=$(date +%s); nice -n 10 timeout 900 "$@" > $R/log/ct_$n.log 2>&1; echo "$n: exit $? in $(( $(date +%s) - s )) s; $(grep -a -c -E 'FAIL' $R/log/ct_$n.log) FAIL lines; last: $(grep -a -v CanteraWarning $R/log/ct_$n.log | tail -n 1 | cut -c1-120)"; }
  run tier1_selftest ./crucible_rl10_tier1 selftest
  run transport ./crucible_transport_tests
  run chemistry_skip ./crucible_chemistry_skip_tests
  run turbulence ./crucible_turbulence_tests
  run core ./crucible_tests
  date
} > $R/log/ct.out 2>&1
echo "exit $?" > $R/log/ct.done

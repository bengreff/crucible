#!/bin/bash
# After the all-clear (29 November): the builds and checks that waited for backhouse, one at a time, -j 4, at most 2
# threads (Ben's rules for tonight). Arg: the base directory (/home/greff/crucible_n29_spray if writable again, else
# /dev/shm/n29_spray). Expects there: srcE/ (git archive of the branch tip: the Zeno fix, the film floor, F4, S1(c) from
# 50 K), files/ (spray_D0.cpp: the Zeno fix without the floor; v2_spray.cpp, v2_spray.hpp, v2_spray_tests.cpp: the
# implicit heating; probe_v2.cpp: v2 with the print-only probe), run_case.sh, probe_sum.py, compare_series.py.
#  1. E0 = srcE: the spray tests (the floor's S1(c) PASS expected), then D0 = E0 without the floor (S1(c) FAIL expected).
#  2. E1 = E0 + v2: the spray tests (F3, F4, F5, F6 and the rest against E0), spray_amr and spray_transfer, selftest.
#  3. Tier 1 from i10s's 21.18 ms checkpoint to 21.50 ms: t1_B (2.2's run, old disk) then t1_E1; the series compared.
#  4. The probe on E1 over 12 base steps from 21.18 ms.
D=${1:?base}; S=$D/srcE; F=$D/files; O=/home/greff/crucible_n29_spray
mkdir -p $D/tmp $D/case $D/runs $D/bin $D/ac; export TMPDIR=$D/tmp
[ -f $D/case/ck.ckpt ] || cp $O/case/ck.ckpt $O/case/i10s_DEVELOPMENT_series.csv $D/case/
sed -i "s|^D=/dev/shm/n29_spray; P=|D=$D; P=|" $D/run_case.sh
CFG="-DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_WITH_CANTERA=ON -DCRUCIBLE_BUILD_APP=OFF"
T="crucible_rl10_tier1 crucible_spray_tests crucible_spray_amr_tests crucible_spray_transfer_tests"
lines() { grep -E "PASS|FAIL" $1; }
{
  date; uptime
  cd $S || exit 1
  md5sum core/spray.cpp core/spray.hpp tests/spray_tests.cpp $F/*
  nice -n 10 cmake -S . -B build $CFG > $D/ac/configure.log 2>&1 || { echo configure failed; tail $D/ac/configure.log; exit 1; }
  nice -n 10 cmake --build build -j 4 --target crucible_spray_tests > $D/ac/build_E0.log 2>&1 || { echo build E0 failed; grep error $D/ac/build_E0.log | head; exit 1; }
  echo "E0 built $(date '+%T'), warnings $(grep -c warning $D/ac/build_E0.log)"
  nice -n 10 build/crucible_spray_tests > $D/ac/E0.log 2>&1; echo "spray tests E0 exit $? $(date '+%T')"
  grep -E "FAIL|\(c\) the film|^  \(F[345]\)" $D/ac/E0.log
  cp core/spray.cpp $D/ac/spray_E0.cpp; cp $F/spray_D0.cpp core/spray.cpp
  nice -n 10 cmake --build build -j 4 --target crucible_spray_tests > $D/ac/build_D0.log 2>&1 || { echo build D0 failed; exit 1; }
  nice -n 10 build/crucible_spray_tests > $D/ac/D0.log 2>&1; echo "spray tests D0 (no floor) exit $? $(date '+%T')"
  grep -E "FAIL|\(c\) the film" $D/ac/D0.log
  diff <(lines $D/ac/D0.log) <(lines $D/ac/E0.log) > $D/ac/D0_E0.diff; echo "D0 against E0, check lines differing: $(grep -c '^<' $D/ac/D0_E0.diff)"; cat $D/ac/D0_E0.diff
  cp $F/v2_spray.cpp core/spray.cpp; cp $F/v2_spray.hpp core/spray.hpp; cp $F/v2_spray_tests.cpp tests/spray_tests.cpp
  nice -n 10 cmake --build build -j 4 --target $T > $D/ac/build_E1.log 2>&1 || { echo build E1 failed; grep error $D/ac/build_E1.log | head; exit 1; }
  echo "E1 built $(date '+%T'), warnings $(grep -c warning $D/ac/build_E1.log)"
  cp build/crucible_rl10_tier1 $D/bin/t1_E1
  nice -n 10 build/crucible_spray_tests > $D/ac/E1.log 2>&1; echo "spray tests E1 exit $? $(date '+%T')"
  grep -A8 "^F6" $D/ac/E1.log; grep -E "FAIL|^  \(F[345]\)" $D/ac/E1.log
  diff <(lines $D/ac/E0.log) <(lines $D/ac/E1.log) > $D/ac/E0_E1.diff; echo "E0 against E1, check lines differing: $(grep -c '^<' $D/ac/E0_E1.diff)"; cat $D/ac/E0_E1.diff
  grep -E "wet bulb|sub-steps; drop" $D/ac/E0.log $D/ac/E1.log
  for t in crucible_spray_transfer_tests crucible_spray_amr_tests; do
    nice -n 10 build/$t > $D/ac/E1_$t.log 2>&1; echo "$t (E1) exit $? $(date '+%T')"; grep FAIL $D/ac/E1_$t.log | head -4
  done
  CRUCIBLE_MANIFOLD_TABLE=/home/greff/crucible_p0/rl10_s.bin CRUCIBLE_T1_THREADS=1 OMP_NUM_THREADS=1 nice -n 10 $D/bin/t1_E1 selftest > $D/ac/selftest_E1.log 2>&1
  echo "selftest E1 exit $? $(date '+%T'): $(grep -E 'check\(s\) failed' $D/ac/selftest_E1.log)"
  TMO=1200 $D/run_case.sh zB $O/bin/t1_B 1 21.50e-3 0
  grep -v CanteraWarning $D/runs/zB/run.log | grep -E "^restart|^--- t|budgets|real|^exit|error" | head -8
  TMO=1200 $D/run_case.sh zE1 $D/bin/t1_E1 1 21.50e-3 0
  grep -v CanteraWarning $D/runs/zE1/run.log | grep -E "^restart|^--- t|budgets|liquid|real|^exit|error" | head -10
  python3 $D/compare_series.py $D/runs/zB/i10s_DEVELOPMENT_series.csv $D/runs/zE1/i10s_DEVELOPMENT_series.csv 0.02119 0.0215
  cp $F/probe_v2.cpp core/spray.cpp
  nice -n 10 cmake --build build -j 4 --target crucible_rl10_tier1 > $D/ac/build_probe.log 2>&1 || { echo probe build failed; grep error $D/ac/build_probe.log | head; }
  cp build/crucible_rl10_tier1 $D/bin/t1_probeE1; cp $F/v2_spray.cpp core/spray.cpp
  TMO=600 $D/run_case.sh probeE1 $D/bin/t1_probeE1 1 21.192e-3 1
  python3 $D/probe_sum.py $D/runs/probeE1/run.log 0 12
  date
} > $D/allclear.out 2>&1
echo done > $D/allclear.done

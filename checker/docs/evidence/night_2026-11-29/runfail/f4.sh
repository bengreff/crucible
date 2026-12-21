#!/bin/bash
# F4 (29 November, runfail): the spray checks on the unfixed spray.cpp (A, 84a69e9's tree) and on the fix (B, the same
# tree with core/spray.cpp replaced by spB_spray.cpp). Each tree is built and crucible_spray_tests run under a
# 15 minute timeout. Usage: f4.sh (after the two trees' sources are in $R/spA and $R/spB).
R=/home/greff/crucible_n29_runfail
{
  date
  for t in A B; do
    D=$R/sp$t
    mkdir -p $D/build && cd $D/build || exit 1
    md5sum $D/core/spray.cpp $D/tests/spray_tests.cpp
    cmake .. -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > $R/log/sp${t}_configure.log 2>&1 || { echo configure $t failed; exit 1; }
    nice -n 10 cmake --build . -j 6 --target crucible_spray_tests > $R/log/sp${t}_build.log 2>&1 || { echo build $t failed; grep -E "error" $R/log/sp${t}_build.log | head; exit 1; }
    echo "built $t $(date '+%T')"
    nice -n 10 timeout 900 ./crucible_spray_tests > $R/log/spray_tests_$t.log 2>&1
    echo "spray_tests $t exit $? $(date '+%T')"
    grep -E "F3|F4|FAIL|failure" $R/log/spray_tests_$t.log | cut -c1-260
  done
  diff <(grep -v -E "^F4|\(F4\)" $R/log/spray_tests_A.log) <(grep -v -E "^F4|\(F4\)" $R/log/spray_tests_B.log) > $R/log/spray_tests_A_against_B.diff
  echo "lines differing outside F4: $(grep -c '^[<>]' $R/log/spray_tests_A_against_B.diff)"
  date
} > $R/log/f4.out 2>&1
echo "exit $?" > $R/log/f4.done

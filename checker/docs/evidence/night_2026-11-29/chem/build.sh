export TMPDIR=/dev/shm/n29_chem/tmp
cd /dev/shm/n29_chem/build
if [ ! -f Makefile ]; then
  rm -f CMakeCache.txt
  cmake ../src -DCMAKE_BUILD_TYPE=Release -DCANTERA_ROOT=/home/greff/src/cantera -DBOOST_INCLUDE=/usr/include -DCRUCIBLE_BUILD_APP=OFF -DCRUCIBLE_WITH_CANTERA=ON > configure.log 2>&1 || { tail -20 configure.log; exit 1; }
fi
nice -n 5 make -j 4 crucible_chem_integrator_tests crucible_chemistry_skip_tests crucible_chemistry_pair_tests > build.log 2>&1; rc=$?
grep -E 'error|warning: unused|Error' build.log | head -30
tail -3 build.log
echo "build rc $rc"

export TMPDIR=/dev/shm/n29_chem/tmp OMP_NUM_THREADS=1
cd /dev/shm/n29_chem/runs
B=/dev/shm/n29_chem/build
timeout 300 $B/crucible_chemistry_skip_tests > skip_new.txt 2>&1; echo "skip new rc $?"
timeout 300 $B/crucible_chemistry_pair_tests > pair_new.txt 2>&1; echo "pair new rc $?"
mkdir -p /dev/shm/n29_chem/mine_files/adapters
cp /dev/shm/n29_chem/src/adapters/reacting_flow.cpp /dev/shm/n29_chem/src/adapters/reacting_flow.hpp /dev/shm/n29_chem/mine_files/adapters/
cp /dev/shm/n29_chem/main_files/adapters/reacting_flow.cpp /dev/shm/n29_chem/main_files/adapters/reacting_flow.hpp /dev/shm/n29_chem/src/adapters/
cd $B && nice -n 5 make -j 4 crucible_chemistry_skip_tests crucible_chemistry_pair_tests > build_main.log 2>&1; echo "main build rc $?"
cd /dev/shm/n29_chem/runs
timeout 300 $B/crucible_chemistry_skip_tests > skip_main.txt 2>&1; echo "skip main rc $?"
timeout 300 $B/crucible_chemistry_pair_tests > pair_main.txt 2>&1; echo "pair main rc $?"
cp /dev/shm/n29_chem/mine_files/adapters/reacting_flow.cpp /dev/shm/n29_chem/mine_files/adapters/reacting_flow.hpp /dev/shm/n29_chem/src/adapters/
cd $B && nice -n 5 make -j 4 crucible_chem_integrator_tests crucible_chemistry_skip_tests crucible_chemistry_pair_tests > build_restore.log 2>&1; echo "restore build rc $?"
cd /dev/shm/n29_chem/runs
wc -l skip_new.txt skip_main.txt pair_new.txt pair_main.txt
diff skip_new.txt skip_main.txt > skip.diff; echo "skip diff rc $? ($(wc -l < skip.diff) lines)"
diff pair_new.txt pair_main.txt > pair.diff; echo "pair diff rc $? ($(wc -l < pair.diff) lines)"
head -5 skip.diff pair.diff
tail -1 skip_new.txt pair_new.txt

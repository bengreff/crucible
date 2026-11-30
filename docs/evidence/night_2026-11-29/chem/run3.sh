export TMPDIR=/dev/shm/n29_chem/tmp OMP_NUM_THREADS=1
cd /dev/shm/n29_chem/build && nice -n 5 make -j 4 crucible_chem_integrator_tests crucible_chemistry_skip_tests crucible_chemistry_pair_tests > build4.log 2>&1; echo "build rc $?"; grep -E 'error' build4.log | head
cd /dev/shm/n29_chem/runs
md5sum ../build/crucible_chem_integrator_tests | cut -c1-8
timeout 120 ../build/crucible_chem_integrator_tests --diagnose > diag3.txt 2>&1; grep -E 'burnt|fresh|as built|no element' diag3.txt
timeout 540 nice -n 5 ../build/crucible_chem_integrator_tests h0_refused_0.csv > r3.txt 2>&1; echo "rc $?"
grep -E "R0'|steps per update|worst at|samples,|R1 |R2 |R3 |R6 " r3.txt | grep -v '^  refused'
tail -n 1 r3.txt
timeout 300 ../build/crucible_chemistry_skip_tests > skip_a1.txt 2>&1; echo "skip rc $?"; timeout 300 ../build/crucible_chemistry_pair_tests > pair_a1.txt 2>&1; echo "pair rc $?"
diff skip_a1.txt skip_main.txt > /dev/null && echo "skip same as main"; diff pair_a1.txt pair_main.txt > /dev/null && echo "pair same as main"

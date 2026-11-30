export TMPDIR=/dev/shm/n29_chem/tmp OMP_NUM_THREADS=1
cd /dev/shm/n29_chem/build2 && nice -n 5 make -j 4 crucible_chem_integrator_tests > build_cap.log 2>&1; echo "build rc $?"; grep -E 'error' build_cap.log | head
cd /dev/shm/n29_chem/runs
md5sum ../build2/crucible_chem_integrator_tests | cut -c1-8
timeout 500 ../build2/crucible_chem_integrator_tests --scheme 4 --cap 2000 h0_refused_0.csv > r8_cap.txt 2>&1; echo "rc $?"
grep -v -e '^  refused (' -e '^  reference failed' r8_cap.txt | grep -E "cap|samples,|steps per update|worst at|R1 |R3 "
tail -n 1 r8_cap.txt

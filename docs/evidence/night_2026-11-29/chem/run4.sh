export TMPDIR=/dev/shm/n29_chem/tmp OMP_NUM_THREADS=1
cd /dev/shm/n29_chem/build && nice -n 5 make -j 4 crucible_chem_integrator_tests > build5.log 2>&1; echo "build rc $?"; grep -E 'error' build5.log | head
cd /dev/shm/n29_chem/runs
md5sum ../build/crucible_chem_integrator_tests | cut -c1-8
timeout 540 nice -n 5 ../build/crucible_chem_integrator_tests --tighten 10 h0_refused_0.csv > r4.txt 2>&1; echo "rc $?"
head -1 r4.txt
grep -E "samples,|R1 .*Y_k|R1 .*dT|R3 |worst at" r4.txt | grep -v '^  refused'
tail -n 1 r4.txt

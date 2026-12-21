export TMPDIR=/dev/shm/n29_chem/tmp OMP_NUM_THREADS=1
cd /dev/shm/n29_chem/build2 && nice -n 5 make -j 4 crucible_chem_integrator_tests crucible_chemistry_skip_tests crucible_chemistry_pair_tests > build_a2.log 2>&1; echo "build rc $?"; grep -E 'error' build_a2.log | head
cd /dev/shm/n29_chem/runs
md5sum ../build2/crucible_chem_integrator_tests | cut -c1-8
timeout 300 ../build2/crucible_chem_integrator_tests h0_refused_0.csv > r6_s3.txt 2>&1; echo "scheme 3 rc $?"; tail -n 1 r6_s3.txt
sed 's#/dev/shm/n29_chem/src2*/#SRC/#g' r3.txt | grep -v -e 'react() wall' -e "R0'" -e 'h 0\.' > /dev/shm/n29_chem/tmp/a.txt
sed 's#/dev/shm/n29_chem/src2*/#SRC/#g' r6_s3.txt | grep -v -e 'react() wall' -e "R0'" -e 'h 0\.' > /dev/shm/n29_chem/tmp/b.txt
diff /dev/shm/n29_chem/tmp/a.txt /dev/shm/n29_chem/tmp/b.txt > /dev/null && echo "scheme 3: R1 to R6 lines same as run 3" || diff /dev/shm/n29_chem/tmp/a.txt /dev/shm/n29_chem/tmp/b.txt | head -6
timeout 400 ../build2/crucible_chem_integrator_tests --scheme 4 h0_refused_0.csv > r7_s4.txt 2>&1; echo "scheme 4 rc $?"
grep -v -e '^  refused (' -e '^  reference failed' r7_s4.txt | grep -E "RODAS|R0'|samples,|steps per update|worst at|R1 |R2 |R3 |R6 "
tail -n 1 r7_s4.txt
timeout 300 ../build2/crucible_chemistry_skip_tests > skip_a2.txt 2>&1; timeout 300 ../build2/crucible_chemistry_pair_tests > pair_a2.txt 2>&1
for p in skip pair; do sed 's#/dev/shm/n29_chem/src2*/#SRC/#g' ${p}_main.txt > /dev/shm/n29_chem/tmp/a.txt; sed 's#/dev/shm/n29_chem/src2*/#SRC/#g' ${p}_a2.txt > /dev/shm/n29_chem/tmp/b.txt; diff /dev/shm/n29_chem/tmp/a.txt /dev/shm/n29_chem/tmp/b.txt > /dev/null && echo "$p same as main's but the source path" || echo "$p DIFFERS"; done

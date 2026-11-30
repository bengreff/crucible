#!/bin/bash
# Probe step 3: the probe with the stall print (a parcel past 1,000 / 10,000 / every 100,000 sub-steps in one move),
# rebuilt, then run from the 21.18 ms checkpoint at one thread for at most 6 minutes (the stall past 21.1913 ms).
D=/home/greff/crucible_n29_spray
{
  date; uptime
  cd $D/src || exit 1
  cp $D/spray_probe.cpp core/spray.cpp
  nice -n 10 cmake --build build -j 6 --target crucible_rl10_tier1 > $D/build_probe.log 2>&1 || { echo probe build failed; grep -E "error" $D/build_probe.log | head -20; cp $D/spray_head.cpp core/spray.cpp; exit 1; }
  cp build/crucible_rl10_tier1 $D/bin/t1_probe
  cp $D/spray_head.cpp core/spray.cpp
  md5sum $D/bin/t1_probe core/spray.cpp
  TMO=360 $D/run_case.sh probe1 $D/bin/t1_probe 1 21.20e-3 1
  tail -4 $D/runs/probe1/run.log; grep -c "^SPRAYPROBE" $D/runs/probe1/run.log; grep -c "^SPRAYSTALL" $D/runs/probe1/run.log
  date
} > $D/probe3.out 2>&1
echo done > $D/probe3.done

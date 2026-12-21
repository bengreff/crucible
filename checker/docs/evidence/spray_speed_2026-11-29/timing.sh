#!/bin/bash
# The spray's before-and-after walls (SPRAY_SPEED.md 4), PREPARED, NOT LAUNCHED (29 November: the machines were busy, so
# walls wait for a quiet backhouse; check `uptime` first, load under 2). Each probe binary from i10s's 21.18 ms checkpoint
# over the same 12 base steps (to 21.192 ms, before the old code's stall), at 1, 2 and 4 threads, one run at a time. The
# probe line's `cycle` field is the wall of each whole base step; probe_sum.py gives the spray's wall and share.
# t1_probe is the code before tonight (A), t1_probeC the exponential heating; the probe's own overhead is checked by A
# against t1_base (no probe) over the same window, from the walls of runs to 21.18 ms (start-up alone) and 21.192 ms.
D=/home/greff/crucible_n29_spray
{
  date; uptime
  for th in 1 2 4; do
    for b in probe probeC; do
      TMO=900 $D/run_case.sh time_${b}_$th $D/bin/t1_$b $th 21.192e-3 1
      echo "== t1_$b, $th threads"; python3 $D/probe_sum.py $D/runs/time_${b}_$th/run.log 0 12 | grep -E "^base|^wall|^cycles|^rates"
    done
  done
  for e in 21.18e-3 21.192e-3; do
    TMO=900 $D/run_case.sh time_base_$e $D/bin/t1_base 1 $e 0
    echo "t1_base to $e: $(grep '^real' $D/runs/time_base_$e/run.log)"
  done
  date
} > $D/timing.out 2>&1
echo done > $D/timing.done

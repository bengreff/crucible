#!/bin/bash
# The timing run of IMPLICIT_TIER1.md (prepared 29 November 2026, NOT launched: tonight's machine was loaded).
# For a quiet backhouse: b10 (base, cap 10 us) and n40 (new, cap 40 us), each alone, one thread, to 10 ms, in the order
# b10, n40, then n40, b10. Each waits for a 1-minute load under 2 before it starts. Uses the trees and run_t1.sh of
# /home/greff/crucible_n29_implicit (nice 10, which on an idle machine costs nothing). Output: runs/timing_<order>_<name>/;
# the summary in runs/timing.txt.
# Run: setsid -f nohup bash timing.sh > timing.out 2>&1 < /dev/null   (about 10 to 15 min, guessed from tonight's pace)
I=/home/greff/crucible_n29_implicit
cd $I || exit 1
quiet() { while awk '{exit !($1 >= 2)}' /proc/loadavg; do sleep 30; done; }
one() {  # order name tree cap [VAR=value ...]
  local o=$1 n=$2 t=$3 c=$4; shift 4
  quiet
  ./run_t1.sh timing_${o}_$n $t $c 10e-3 "$@"
}
one 1 b10 base 10e-6
one 1 n40 new 40e-6
one 2 n40 new 40e-6
one 2 b10 base 10e-6
{
  echo "timing $(date '+%F %T %Z')"
  for d in runs/timing_*; do
    n=$(basename $d)
    w() { grep -A1 "^--- t $1 ms" $d/$n.log | grep -o "wall [0-9]* s" | grep -o "[0-9]*"; }
    s() { grep -A1 "^--- t $1 ms" $d/$n.log | grep -o "^ *[0-9]* base steps" | grep -o "[0-9]*"; }
    echo "$n: launch $(head -1 $d/$n.log | grep -o 'load [0-9.]*'); wall [0.5, 5] $(( $(w 5.000) - $(w 0.500) )) s, [0.5, 10] $(( $(w 10.000) - $(w 0.500) )) s; steps [0.5, 5] $(( $(s 5.000) - $(s 0.500) )), [0.5, 10] $(( $(s 10.000) - $(s 0.500) ))"
  done
} > runs/timing.txt

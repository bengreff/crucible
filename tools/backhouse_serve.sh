#!/bin/bash
# Answers one question from the window: "what is the result for this engine and this budget?" The request comes on standard input.
# Prints the finished result, or "running", or "error: ...". Asking again is free, so the asking computer may sleep in between.
cd ~/crucible-core || { echo "error: the core is not installed here; run tools/backhouse_install.sh"; exit; }
mkdir -p app_runs; req=$(cat)
h=$(printf '%s' "$req$(cat BUILD)" | sha256sum | cut -c1-16); f=app_runs/$h; job=crucible-app-$h
if [ -s $f.out ]; then cat $f.out; exit; fi
if [ -s $f.err ]; then echo "error: $(head -c 400 $f.err)"; exit; fi
if [ ! -e $f.in ]; then
  # One engine at a time: a new request replaces the one before.
  old=$(cat app_runs/current 2>/dev/null)
  if [ -n "$old" ] && [ "$old" != "$job" ]; then
    ~/bin/bh-job stop "$old" < /dev/null > /dev/null 2>&1; ~/bin/bh-job rm "$old" < /dev/null > /dev/null 2>&1
    o=app_runs/${old#crucible-app-}; [ -s $o.out ] || rm -f $o.in
  fi
  printf '%s' "$req" > $f.in; echo "$job" > app_runs/current
  cores=$(printf '%s' "$req" | grep -o '"cores":[0-9]*' | head -1 | cut -d: -f2)
  ~/bin/bh-job run "$job" --dir ~/crucible-core --mem 12G --cpu $(( ${cores:-8} * 100 ))% -- target/release/crucible solve $f.in $f.out $f.err < /dev/null > /dev/null 2>&1
  sleep 1
fi
echo running

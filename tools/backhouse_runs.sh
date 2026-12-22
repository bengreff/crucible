#!/bin/bash
# The list of runs, on this machine: called over ssh by crates/crucible/src/away.rs.
#   backhouse_runs.sh work NAME CORES   start or go on with the run on standard input, and print it as it stands (finished parts and all)
#   backhouse_runs.sh stop NAME         stop it; its finished parts stay for the next time
# Asking again is free, so the asking computer may sleep in between. The job is a bh-job: it survives restarts of this machine.
cd "$(dirname "$0")/.." || exit
verb=$1; name=${2//[^A-Za-z0-9-]/}; cores=${3//[^0-9]/}
mkdir -p app_runs/list; f=app_runs/list/$name.json; job=crucible-run-$name
case $verb in
work)
  if [ ! -s "$f" ]; then
    cat > "$f.new"; [ -s "$f.new" ] || { rm -f "$f.new"; echo "error: this run is no longer on backhouse; start it again"; exit; }
    mv "$f.new" "$f"
  fi
  if [ ! -e "$f.job" ] && ! grep -q '^  "state": "done"' "$f"; then
    touch "$f.job"
    ~/bin/bh-job run "$job" --dir "$PWD" --mem 12G --cpu $(( ${cores:-8} * 100 ))% -- nice -n 10 target/release/crucible work "$f" < /dev/null > /dev/null 2>&1
    sleep 1
  fi
  # A finished run no longer needs its place in the job list.
  if [ -e "$f.job" ] && grep -q '^  "state": "done"' "$f"; then ~/bin/bh-job rm "$job" < /dev/null > /dev/null 2>&1; rm -f "$f.job"; fi
  cat "$f" ;;
stop)
  ~/bin/bh-job stop "$job" < /dev/null > /dev/null 2>&1; ~/bin/bh-job rm "$job" < /dev/null > /dev/null 2>&1
  rm -f "$f.job"; echo stopped ;;
esac

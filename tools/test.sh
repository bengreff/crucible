#!/bin/bash
# Every test, built once and then run side by side: tools/test.sh [programs at once, default 4]
# The resolved flow needs the graphics chip to itself, so its tests come last and alone; CRUCIBLE_NO_CHIP=1 leaves them out.
cd "$(dirname "$0")/.." || exit 1
out=$(mktemp -d)
live="-p crucible-live"; [ -n "$CRUCIBLE_NO_CHIP" ] && live=
cargo test --release -p crucible $live --no-run --message-format=json 2>"$out/build" > "$out/json" || { cat "$out/build"; echo "it does not all compile, so nothing was tested"; exit 1; }
python3 -c '
import sys, json
for l in sys.stdin:
    try: m = json.loads(l)
    except ValueError: continue
    if m.get("executable") and m.get("profile", {}).get("test"): print(m["target"]["name"], m["executable"], m["manifest_path"].rsplit("/", 1)[0])
' < "$out/json" > "$out/list"
[ -s "$out/list" ] || { echo "no test programs found"; exit 1; }
one='cd "$2" && s=$(date +%s) && "$1" > "$3/$0.log" 2>&1; r=$?; echo "$([ $r = 0 ] && echo ok || echo FAILED) $0 $(grep -o "[0-9]* passed; [0-9]* failed" "$3/$0.log") $(( $(date +%s) - s )) s"; exit $r'
grep -v '^settle ' "$out/list" | sed "s|\$| $out|" | xargs -P "${1:-4}" -L 1 bash -c "$one"; r=$?
[ -n "$live" ] && { grep '^settle ' "$out/list" | sed "s|\$| $out|" | RUST_TEST_THREADS=1 xargs -L 1 bash -c "$one" || r=1; }
for f in "$out"/*.log; do grep -q "test result: ok" "$f" || { echo "== $f"; grep -A3 "panicked" "$f" | head -20; }; done
echo "$(grep -l "test result: ok" "$out"/*.log | wc -l | tr -d " ") of $([ -n "$live" ] && cat "$out/list" | wc -l | tr -d " " || grep -vc "^settle " "$out/list") test programs passed"
exit $r

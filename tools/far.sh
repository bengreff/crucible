#!/bin/bash
# Run a command on backhouse in a copy of the present working files, uncommitted changes included: tools/far.sh COMMAND...
# For example: tools/far.sh tools/test.sh 8    or    tools/far.sh cargo run --release --example grid
# The copy is ~/crucible-test there; the program the window uses (~/crucible-app) is left alone.
set -e
cd "$(dirname "$0")/.."
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
COPYFILE_DISABLE=1 tar czf "$tmp/t.tgz" --no-xattrs --exclude target --exclude runs Cargo.toml Cargo.lock rust-toolchain.toml crates data engines tools docs/validation
{ echo 'export PATH="$HOME/.cargo/bin:$PATH" CARGO_TERM_COLOR=never CRUCIBLE_NO_CHIP=1; mkdir -p ~/crucible-test && cd ~/crucible-test && rm -rf crates tools engines docs && tar xzf - && touch crates/*/src/*.rs crates/*/tests/*.rs && { nice '"$(printf '%q ' "$@")"' < /dev/null; r=$?; sleep 2; echo "exit $r"; sleep 1; }'; } > "$tmp/run.sh"
scp -q "$tmp/run.sh" backhouse:crucible-far.sh
ssh backhouse 'wsl -d Ubuntu -- bash /mnt/c/Users/ben/crucible-far.sh' < "$tmp/t.tgz" 2> >(sed 's/your [0-9x]* screen size is bogus\. expect trouble//' | grep -v '^[[:space:]]*$' >&2)

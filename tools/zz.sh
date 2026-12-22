cargo build --release -q -p crucible-cli && rm -rf /tmp/zz && target/release/crucible queue engines/zz-try.json --folder /tmp/zz 2>&1 | grep -v "^ *$" | tail -150

cargo build --release -q -p crucible-cli; rm -rf /tmp/zzadv; timeout 300 target/release/crucible queue engines/zz-adv.json --folder /tmp/zzadv 2>&1 | grep -E "search,|tries|from|NOTE|Specific impulse, v|Efficiency|Characteristic"
cargo test --release -q -p crucible --test families a_search -- --nocapture 2>&1 | grep -E "cone|found|Rao|result|panicked"

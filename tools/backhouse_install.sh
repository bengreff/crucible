#!/bin/bash
# Copy the committed core to backhouse and build it there. Run from the repository on the Mac: tools/backhouse_install.sh [FOLDER]
# FOLDER (default crucible-app, the one in use) lets a new version be tried beside the old: then run with CRUCIBLE_FAR=FOLDER.
set -e
far=${1:-crucible-app}
cd "$(dirname "$0")/.."
build=$(git rev-parse --short HEAD); git diff --quiet HEAD -- crates/crucible crates/cli data || build="$build+changes"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
COPYFILE_DISABLE=1 tar czf "$tmp/crucible-core.tgz" --no-xattrs Cargo.toml Cargo.lock crates data engines tools
cat > "$tmp/crucible-install.sh" <<S
export PATH="\$HOME/.cargo/bin:\$PATH"
mkdir -p ~/$far && cd ~/$far && tar xzf /mnt/c/Users/ben/crucible-core.tgz && rm -f /mnt/c/Users/ben/crucible-core.tgz
rustup toolchain list | grep -q 1.98.1 || rustup toolchain install 1.98.1 --profile minimal --no-self-update
CRUCIBLE_BUILD=$build nice cargo +1.98.1 build --release -q -p crucible-cli && echo $build > BUILD && chmod +x tools/*.sh && echo "backhouse has build $build"
sleep 1
S
scp -q "$tmp/crucible-core.tgz" backhouse:crucible-core.tgz
ssh backhouse 'wsl -d Ubuntu -- bash -s' < "$tmp/crucible-install.sh" 2>&1 | grep -v bogus

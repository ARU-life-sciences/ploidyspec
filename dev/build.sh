#!/usr/bin/env bash
# Build and test ploidyspec on a compute node (bq job): node-local cargo home and
# target dir (compute nodes cannot write the shared cargo cache, and the team's Lustre
# file quota is nearly full), then copy the release binary out.
# usage: dev/build.sh OUT_BINARY        e.g. dev/build.sh $GOLDEN/bin/ploidyspec-rs
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
out=$1
export CARGO_HOME=/tmp/ps_rs_cargo_$$ CARGO_TARGET_DIR=/tmp/ps_rs_target_$$
trap 'rm -rf "$CARGO_HOME" "$CARGO_TARGET_DIR"' EXIT
cd "$here"
# tests in debug (overflow checks on), then the release build; a failing test
# prints its messages and stops before the binary is copied
if ! cargo test --locked > "$CARGO_TARGET_DIR.test.log" 2>&1; then
    rg -A14 -e '^failures:' -e 'panicked' -e '^error' "$CARGO_TARGET_DIR.test.log" | head -80
    rm -f "$CARGO_TARGET_DIR.test.log"
    exit 1
fi
rg -e '^test result' "$CARGO_TARGET_DIR.test.log"
rm -f "$CARGO_TARGET_DIR.test.log"
cargo build --release --locked 2>&1 | tail -3
cp "$CARGO_TARGET_DIR/release/ploidyspec" "$out"
"$out" --version

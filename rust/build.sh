#!/usr/bin/env bash
# Build and test the Rust port on a compute node (bq job): node-local cargo home and
# target dir (compute nodes cannot write the shared cargo cache, and the team's Lustre
# file quota is nearly full), then copy the release binary out.
# usage: rust/build.sh OUT_BINARY        e.g. rust/build.sh $GOLDEN/bin/ploidyspec-rs
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=$1
export CARGO_HOME=/tmp/ps_rs_cargo_$$ CARGO_TARGET_DIR=/tmp/ps_rs_target_$$
trap 'rm -rf "$CARGO_HOME" "$CARGO_TARGET_DIR"' EXIT
cd "$here"
cargo build --release 2>&1 | tail -3
cargo test --release 2>&1 | rg -e '^test result' -e 'FAILED' -e 'panicked' -e '^error' || true
cp "$CARGO_TARGET_DIR/release/ploidyspec" "$out"
"$out" --version

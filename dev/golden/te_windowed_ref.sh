#!/bin/bash
# te-markers-windowed, Python vs Rust, from the oracle's te-markers outputs:
# runs/pyte/CASE is a hard-linked copy of runs/oracle/CASE (the painting only adds
# files), then stage_shared.sh runs the Python stage there and the Rust stage in a
# plain copy (runs/rust_tw/CASE), both timed, and compares.
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
mkdir -p $G/runs/pyte
for c in "$@"; do rm -rf $G/runs/pyte/$c; cp -al $G/runs/oracle/$c $G/runs/pyte/$c; done
export PY_ARM=pyte RUST_ARM=rust_tw LINK_TABLES=1 STAGE=te-markers-windowed
bash $G/harness/stage_shared.sh "$@"

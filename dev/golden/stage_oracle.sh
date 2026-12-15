#!/bin/bash
# One Rust stage against the oracle's full pipeline: STAGE=te-markers stage_oracle.sh CASE ...
# runs/$RUST_ARM/CASE (default rust_o) becomes a plain copy of runs/oracle/CASE
# (k-mer tables and chromosome FASTAs hard-linked: stages only read them), the
# stage's own outputs (run_rust.py WRITES) and caches (CLEAN, space-separated
# paths) are deleted from the copy, the Rust stage runs there on the oracle's
# earlier outputs, and compare.py checks the stage's files against the oracle's.
# For stages after ones not yet ported (the TE stages need the windowed and
# homeolog outputs, rediploidization the TE outputs).
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
export RUST_ARM=${RUST_ARM:-rust_o}
files=$(python3 -c "import sys; sys.path.insert(0,'$H'); import run_rust as r; print(','.join(r.WRITES['$STAGE']))")
for c in "$@"; do
    o=$G/runs/oracle/$c rs=$G/runs/$RUST_ARM/$c
    rm -rf "$rs"; mkdir -p "$G/runs/$RUST_ARM"
    rsync -a --exclude 'ktabs_k*' --exclude chroms "$o/" "$rs/"
    for d in "$o"/ktabs_k* "$o/chroms"; do [ -e "$d" ] && cp -al "$d" "$rs/"; done
    (cd "$rs" && for p in ${files//,/ } ${CLEAN:-}; do rm -f $p; done)
done
/usr/bin/time -f "rust $STAGE %e s %M KB" python3 $H/run_rust.py --keep "$STAGE" "$@"
python3 $H/compare.py oracle "$RUST_ARM" --files "$files" "$@"

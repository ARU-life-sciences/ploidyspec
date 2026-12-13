#!/bin/bash
# One stage, Rust vs Python, on the same inputs: STAGE=structure stage_shared.sh CASE ...
# Python runs the stage in runs/pystage/CASE (on what earlier Python stages left
# there); runs/rust_s/CASE becomes a plain copy of that dir taken before (k-mer
# tables and chromosome FASTAs left out) and the Rust stage runs there. Then
# compare.py checks the stage's files. A plain copy, not hard links: a stage
# that rewrites a file in place would otherwise write into the Python arm too.
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
for c in "$@"; do
    rm -rf "$G/runs/rust_s/$c"; mkdir -p "$G/runs/rust_s"
    rsync -a --exclude 'ktabs_k*' --exclude chroms "$G/runs/pystage/$c/" "$G/runs/rust_s/$c/"
done
python3 $H/run_rust.py --keep --python "$STAGE" "$@"
RUST_ARM=rust_s python3 $H/run_rust.py --keep "$STAGE" "$@"
files=$(python3 -c "import sys; sys.path.insert(0,'$H'); import run_rust as r; print(','.join(r.WRITES['$STAGE']))")
python3 $H/compare.py pystage rust_s --files "$files" "$@"

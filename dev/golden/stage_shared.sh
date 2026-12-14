#!/bin/bash
# One stage, Rust vs Python, on the same inputs: STAGE=structure stage_shared.sh CASE ...
# Python runs the stage in runs/$PY_ARM/CASE (default pystage; on what earlier
# Python stages left there); runs/$RUST_ARM/CASE (default rust_s) becomes a plain
# copy of that dir taken before (k-mer tables and chromosome FASTAs left out) and
# the Rust stage runs there. Then compare.py checks the stage's files. A plain
# copy, not hard links: a stage that rewrites a file in place would otherwise
# write into the Python arm too. LINK_TABLES=1 hard-links the k-mer tables and
# chromosome FASTAs into the copy, for stages that only read them (windowed).
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
export PY_ARM=${PY_ARM:-pystage} RUST_ARM=${RUST_ARM:-rust_s}
for c in "$@"; do
    py=$G/runs/$PY_ARM/$c rs=$G/runs/$RUST_ARM/$c
    rm -rf "$rs"; mkdir -p "$G/runs/$RUST_ARM"
    rsync -a --exclude 'ktabs_k*' --exclude chroms "$py/" "$rs/"
    if [ "${LINK_TABLES:-0}" = 1 ]; then
        for d in "$py"/ktabs_k* "$py/chroms"; do cp -al "$d" "$rs/"; done
    fi
done
/usr/bin/time -f "python $STAGE %e s %M KB" python3 $H/run_rust.py --keep --python "$STAGE" "$@"
/usr/bin/time -f "rust $STAGE %e s %M KB" python3 $H/run_rust.py --keep "$STAGE" "$@"
files=$(python3 -c "import sys; sys.path.insert(0,'$H'); import run_rust as r; print(','.join(r.WRITES['$STAGE']))")
python3 $H/compare.py "$PY_ARM" "$RUST_ARM" --files "$files" "$@"

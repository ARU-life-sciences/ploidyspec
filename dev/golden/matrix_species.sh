#!/bin/bash
# The matrix stage on one golden species, Rust vs Python, on shared inputs:
#   matrix_species.sh CASE     (as an LSF job: THREADS = the job's slots)
# Rust builds prepare + kmers once (runs/rust/CASE); runs/pystage/CASE becomes a
# hard-linked copy (no new files on the quota; the matrix stage only renames
# and replaces files, so the copies stay independent); then each arm's matrix
# runs on its copy and compare.py checks the matrix stage's files.
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
case=$1
export THREADS=${THREADS:-${LSB_DJOB_NUMPROC:-2}}
H=$G/harness
# the Python CLI resolves samtools for every stage
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
# SKIP_KMERS=1: rerun only the matrix steps on the tables already built
if [ "${SKIP_KMERS:-0}" != 1 ]; then
    /usr/bin/time -f "rust prepare+kmers %e s %M KB" python3 $H/run_rust.py prepare,kmers "$case"
    rm -rf "$G/runs/pystage/$case"
    cp -al "$G/runs/rust/$case" "$G/runs/pystage/$case"
fi
/usr/bin/time -f "python matrix %e s %M KB" python3 $H/run_rust.py --keep --python matrix "$case"
/usr/bin/time -f "rust matrix %e s %M KB" python3 $H/run_rust.py --keep matrix "$case"
files=$(python3 -c "import sys; sys.path.insert(0,'$H'); import run_rust as r; print(','.join(r.WRITES['matrix']))")
python3 $H/compare.py pystage rust --files "$files" "$case"

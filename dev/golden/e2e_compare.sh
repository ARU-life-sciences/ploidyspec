#!/bin/bash
# End-to-end check of the Rust slice (prepare, kmers, matrix, homeologs, structure),
# after `run_rust.py` with RUST_ARM=rust_e2e (Rust) and PY_ARM=pyslice --python
# (the oracle's Python, same stages, from scratch) on every case:
#   1. sims: Rust vs the oracle's full pipeline (`all`)
#   2. sims: the Python slice vs the full pipeline, i.e. whether the slice's files
#      are what `all` leaves (the species reference relies on it: the oracle's
#      species runs need 24-48 h slots)
#   3. species: Rust vs the Python slice
#   4. k-mer tables of every case, Rust vs Python, byte for byte (--bytes)
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
cd "$H"
SLICE=$(python3 -c "import run_rust as r; print(','.join(dict.fromkeys(f for s in ('prepare','kmers','matrix','homeologs','structure') for f in r.WRITES[s])))")
sims=$(python3 cases.py | cut -f1 | rg '^sim_' | tr '\n' ' ')
species=$(python3 cases.py | cut -f1 | rg -v '^sim_' | tr '\n' ' ')
echo "== 1. sims: Rust end-to-end vs the oracle (full pipeline)"
python3 compare.py oracle rust_e2e --files "$SLICE" $sims | rg -v '^\s+(LASTDIGIT|DIFF|ONLY)' ; python3 compare.py oracle rust_e2e --files "$SLICE" $sims | rg -e LASTDIGIT -e DIFF -e ONLY
echo "== 2. sims: Python slice vs the oracle (full pipeline)"
python3 compare.py oracle pyslice --files "$SLICE" $sims | rg -e TOTAL -e DIFF -e ONLY
echo "== 3. species: Rust end-to-end vs the Python slice"
python3 compare.py pyslice rust_e2e --files "$SLICE" $species
echo "== 4. k-mer tables, Rust vs Python"
python3 compare_tables.py --bytes pyslice rust_e2e $sims $species | rg -e TOTAL -e DIFF -e 'checks'

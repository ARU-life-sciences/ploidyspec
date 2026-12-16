#!/bin/bash
# summary, report and panel, Rust against Python, on stage outputs that already exist
# (the three only read tables and plots):
# 1. oracle cases: runs/rust_sum/CASE is a copy of runs/oracle/CASE's tables and plots
#    (TSV, CSV, PNG; no k-mer tables or FASTA) without summary.tsv/.md and
#    report.html; the Rust stages write them again and compare.py checks them
#    against the oracle's.
# 2. RESULTS (default: the ploidyspec-results repo, read only): each species' tables
#    and plots are copied twice to node-local scratch, Python (the oracle's code) and
#    Rust run summary then report on their own copy, and the three files are compared.
# 3. panel: Python and Rust each build the panel over the oracle copies and over
#    RESULTS, into runs/panel/{py,rs}_{oracle,results}; every table both write is
#    compared byte for byte. The Rust panel leaves poly_space_loadings.tsv and the PCA
#    figure to the Python version.
# usage (a job): PLOIDYSPEC_RS=$G/bin/ploidyspec-rs.next late_stages.sh [CASE ...]
set -euo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
BIN=${PLOIDYSPEC_RS:-$G/bin/ploidyspec-rs}
RESULTS=${RESULTS:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results}
PY=(python3 -m ploidyspec.cli)
cases=("$@")
[ ${#cases[@]} -gt 0 ] || mapfile -t cases < <(cd "$G/runs/oracle" && ls -d */ | tr -d /)
copy() {  # tables and plots of a species directory
    mkdir -p "$2"
    rsync -a --prune-empty-dirs --exclude 'ktabs_k*/' --exclude 'chroms/' --include '*/' \
        --include '*.tsv' --include '*.csv' --include '*.png' --exclude '*' "$1/" "$2/"
    rm -f "$2/summary.tsv" "$2/summary.md" "$2/report.html"
}
status=0

echo "== oracle cases: summary, report"
for c in "${cases[@]}"; do
    rs=$G/runs/rust_sum/$c
    rm -rf "$rs"; mkdir -p "$rs"
    copy "$G/runs/oracle/$c" "$rs"
    "$BIN" summary --outdir "$rs" 2>> "$G/runs/rust_sum/rust.log"
    "$BIN" report --outdir "$rs" 2>> "$G/runs/rust_sum/rust.log"
done
python3 "$H/compare.py" oracle rust_sum --files summary.tsv,summary.md,report.html "${cases[@]}" || status=1

echo "== $RESULTS: summary, report (node-local copies)"
w=$(mktemp -d "${TMPDIR:-/tmp}/late_stages.XXXXXX")
trap 'rm -rf "$w"' EXIT
n=0 bad=0 pyfail=0 tpy=0 trs=0
for d in "$RESULTS"/*/; do
    sp=$(basename "$d")
    [ -e "$d/matrix/whole_chrom_distance_matrix.csv" ] || continue
    n=$((n + 1))
    copy "$d" "$w/py/$sp"; copy "$d" "$w/rs/$sp"
    s=$(date +%s.%N)
    if ! (cd "$G/code/oracle" && "${PY[@]}" summary --outdir "$w/py/$sp" && "${PY[@]}" report --outdir "$w/py/$sp") 2> "$w/py.err"; then
        pyfail=$((pyfail + 1)); echo "  $sp: Python failed: $(tail -1 "$w/py.err")"; rm -rf "$w/py/$sp" "$w/rs/$sp"; continue
    fi
    m=$(date +%s.%N)
    "$BIN" summary --outdir "$w/rs/$sp" 2> "$w/rs.err" && "$BIN" report --outdir "$w/rs/$sp" 2>> "$w/rs.err" \
        || { bad=$((bad + 1)); echo "  $sp: Rust failed: $(tail -1 "$w/rs.err")"; continue; }
    e=$(date +%s.%N)
    tpy=$(echo "$tpy + $m - $s" | bc); trs=$(echo "$trs + $e - $m" | bc)
    for f in summary.tsv summary.md report.html; do
        cmp -s "$w/py/$sp/$f" "$w/rs/$sp/$f" || { bad=$((bad + 1)); echo "  $sp: $f DIFFERS"; }
    done
    rm -rf "$w/py/$sp" "$w/rs/$sp"
done
printf 'results: %d species, %d Python failures, %d files differ or Rust failed (of %d); Python %.1f s, Rust %.1f s\n' \
    "$n" "$pyfail" "$bad" "$(( (n - pyfail) * 3 ))" "$tpy" "$trs"
[ $bad -eq 0 ] || status=1

echo "== panel"
P=$G/runs/panel
for src in oracle results; do
    in=$G/runs/rust_sum; [ $src = results ] && in=$RESULTS
    rm -rf "$P/py_$src" "$P/rs_$src"; mkdir -p "$P"
    s=$(date +%s.%N)
    (cd "$G/code/oracle" && "${PY[@]}" panel --results "$in" --outdir "$P/py_$src") 2> "$P/py_$src.log"
    m=$(date +%s.%N)
    "$BIN" panel --results "$in" --outdir "$P/rs_$src" 2> "$P/rs_$src.log"
    e=$(date +%s.%N)
    n=0 bad=0
    while read -r f; do
        n=$((n + 1))
        if [ ! -e "$P/rs_$src/$f" ]; then echo "  $src: $f only in Python"; continue; fi
        cmp -s "$P/py_$src/$f" "$P/rs_$src/$f" || { bad=$((bad + 1)); echo "  $src: $f DIFFERS"; }
    done < <(cd "$P/py_$src" && find . -type f -name '*.tsv' | sed 's|^\./||' | sort)
    extra=$(cd "$P/rs_$src" && find . -type f | sed 's|^\./||' | while read -r f; do [ -e "$P/py_$src/$f" ] || echo "$f"; done)
    [ -z "$extra" ] || echo "  $src: only in Rust: $extra"
    printf 'panel %s: %d Python tables, %d differ; Python %.1f s, Rust %.1f s\n' "$src" "$n" "$bad" \
        "$(echo "$m - $s" | bc)" "$(echo "$e - $m" | bc)"
    [ $bad -eq 0 ] || status=1
done
exit $status

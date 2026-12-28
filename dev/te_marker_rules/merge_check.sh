#!/bin/bash
# The merged `te` stage (0.5.0: in-memory marker counts instead of k-mer tables and
# mmkt enrich) against the panel's enrich run of 2026-12-18 ($EXP/panel/enrich_shrunk/):
# for one species (line LSB_JOBINDEX of $SPECIES), `te` on a node-local copy of its
# small files (chromosome FASTAs and inputs as per-file symlinks), then its TE-marker
# summary, auto/allo index and by-lineage fractions compared byte for byte with that
# run's. The subgenome-repeat calls (k, chosen, consistent_frac, call: the columns the
# shuffle null does not touch; the panel's tables predate the 1000-shuffle null) are
# compared with the panel's own te_subgenomes/summary.tsv. Nothing is written into
# ploidyspec-results.
# usage: bq -a 1-N -n 2 -m 16G -t 12h -- "PLOIDYSPEC_RS=... SPECIES=list.txt dev/te_marker_rules/merge_check.sh"
#   one line per species on stdout: <species> <file> same|DIFFERENT, then the te stage's minutes
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results
EXP=${EXP:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-exp/te_marker_rules}
BIN=${PLOIDYSPEC_RS:?the ploidyspec binary}
sp=$(sed -n "${LSB_JOBINDEX}p" "${SPECIES:?species list}")
src=$R/$sp
t=${LSB_DJOB_NUMPROC:-2}
export TMPDIR=/tmp
w=$(mktemp -d /tmp/ps_temerge.XXXXXX)
trap 'rm -rf "$w"' EXIT
marker=$w/start
touch "$marker"
d=$w/$sp
mkdir -p "$d"
rsync -a --exclude 'ktabs_k*/' --exclude 'chroms/' --exclude 'inputs/' --exclude 'tmp_*/' \
    --exclude 'old_run*/' --exclude 'lsf.*' --exclude 'report.html' --exclude 'summary.tsv' \
    --exclude 'summary.md' --exclude 'subgenomes/' --exclude 'te_subgenomes*/' --exclude 'rediploidization/' \
    --exclude '*.npz' "$src/" "$d/"
for b in "$src/chroms" "$src/inputs"; do
    [ -d "$b" ] || continue
    mkdir -p "$d/$(basename "$b")"
    find "$b" -mindepth 1 -maxdepth 1 -exec ln -s {} "$d/$(basename "$b")/" \;
done
mkdir -p "$EXP/merge/logs"
log=$EXP/merge/logs/$sp.log
s0=$(date +%s)
"$BIN" te --outdir "$d" --threads "$t" 2> "$log"
s1=$(date +%s)
for f in te_markers_summary auto_allo_index te_marker_fraction_by_lineage; do
    want=$EXP/panel/enrich_shrunk/$sp/subgenomes/$f.tsv
    got=$d/subgenomes/$f.tsv
    if [ ! -e "$want" ] && [ ! -e "$got" ]; then continue; fi
    if cmp -s "$want" "$got"; then echo "$sp $f same"; else echo "$sp $f DIFFERENT"; fi
done
calls() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i} {print $c["k"], $c["chosen"], $c["consistent_frac"], $c["call"]}' "$1"; }
if [ "$(calls "$src/te_subgenomes/summary.tsv")" = "$(calls "$d/te_subgenomes/summary.tsv")" ]; then
    echo "$sp te_subgenomes/summary same"
else
    echo "$sp te_subgenomes/summary DIFFERENT"
fi
mkdir -p "$EXP/merge/$sp"
cp "$d"/subgenomes/{te_markers_summary,auto_allo_index,te_marker_fraction_by_lineage}.tsv "$EXP/merge/$sp/" 2>/dev/null || true
cp "$d/te_subgenomes/summary.tsv" "$EXP/merge/$sp/te_subgenomes_summary.tsv" 2>/dev/null || true
echo "$sp te_minutes $(( (s1 - s0) / 60 ))"
changed=$(find "$src" -newer "$marker" 2>/dev/null | head -20)
if [ -n "$changed" ]; then
    echo "RESULTS CHANGED in $src:"; echo "$changed"; exit 1
fi

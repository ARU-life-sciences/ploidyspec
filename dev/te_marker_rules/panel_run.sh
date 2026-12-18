#!/bin/bash
# The TE-marker rule on the panel: for one species (line LSB_JOBINDEX of $EXP/panel/species.txt),
# te-markers -> subgenome-report -> rediploidization -> summary, once with --marker-rule floor
# and once with the default (enrich), on node-local copies of the species' small files; the
# k-mer tables, chromosome FASTAs and inputs are real directories of per-file symlinks, so a
# stage that deletes or renames one touches only the symlink. The outputs go to
# $EXP/panel/<rule>/<species>/. Nothing is written into ploidyspec-results: the job lists
# any file there that changed while it ran (none expected).
# Stage logs go to $EXP/panel/logs/. RULES (default "floor enrich") picks the rules and TAG
# names the output dir ($EXP/panel/<rule><TAG>/), so a new build can run beside an old one.
# usage: bq -a 1-N -n 2 -m 16G -t 12h -- "PLOIDYSPEC_RS=... dev/te_marker_rules/panel_run.sh"
#   then python3 dev/te_marker_rules/panel_compare.py EXP floor enrich
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results
EXP=${EXP:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-exp/te_marker_rules}
BIN=${PLOIDYSPEC_RS:?the ploidyspec binary}
sp=$(sed -n "${LSB_JOBINDEX}p" "$EXP/panel/species.txt")
src=$R/$sp
t=${LSB_DJOB_NUMPROC:-2}
w=$(mktemp -d /tmp/ps_te05.XXXXXX)
trap 'rm -rf "$w"' EXIT
marker=$w/start
touch "$marker"
L=$EXP/panel/logs
mkdir -p "$L"
# RULES: which rules (default both); TAG: appended to the output dir name, e.g.
# TAG=_shrunk -> $EXP/panel/enrich_shrunk/<species>
for rule in ${RULES:-floor enrich}; do
    d=$w/$rule/$sp
    mkdir -p "$d"
    rsync -a --exclude 'ktabs_k*/' --exclude 'chroms/' --exclude 'inputs/' --exclude 'tmp_*/' \
        --exclude 'old_run*/' --exclude 'lsf.*' --exclude 'report.html' --exclude 'summary.tsv' \
        --exclude 'summary.md' --exclude 'subgenomes/' --exclude 'rediploidization/' --exclude '*.npz' "$src/" "$d/"
    for b in "$src"/ktabs_k* "$src/chroms" "$src/inputs"; do
        [ -d "$b" ] || continue
        mkdir -p "$d/$(basename "$b")"
        find "$b" -mindepth 1 -maxdepth 1 -exec ln -s {} "$d/$(basename "$b")/" \;
    done
    log=$L/$sp.$rule${TAG:-}.log
    "$BIN" te-markers --outdir "$d" --marker-rule "$rule" --threads "$t" 2> "$log"
    "$BIN" subgenome-report --outdir "$d" 2>> "$log"
    RUST_BACKTRACE=1 "$BIN" rediploidization --outdir "$d" --threads "$t" 2>> "$log"
    "$BIN" summary --outdir "$d" 2>> "$log"
    o=$EXP/panel/$rule${TAG:-}/$sp
    rm -rf "$o"
    mkdir -p "$o/subgenomes" "$o/rediploidization"
    cp "$d"/subgenomes/{te_markers_summary,auto_allo_index}.tsv "$o/subgenomes/" 2>/dev/null || true
    cp "$d"/subgenomes/te_marker_fraction_by_lineage.tsv "$o/subgenomes/" 2>/dev/null || true
    cp "$d"/rediploidization/*.tsv "$o/rediploidization/"
    cp "$d"/summary.tsv "$d"/summary.md "$o/"
    cp "$log" "$o/run.log"
done
changed=$(find "$src" -newer "$marker" 2>/dev/null | head -20)
if [ -n "$changed" ]; then
    echo "RESULTS CHANGED in $src:"; echo "$changed"; exit 1
fi
echo "$sp: done; nothing in $src changed"

#!/bin/bash
# One species of dev/te_marker_rules/species.tsv (line LSB_JOBINDEX among the data rows):
# an experiment dir symlinking the species' sequences.tsv and marker-k=13 tables, then
# `ploidyspec te-marker-rules` into $EXP/<species>.rules.tsv. Nothing is written into
# the results repository or the golden runs.
# usage: bq -a 1-N -n 4 -- "PLOIDYSPEC_RS=... dev/te_marker_rules/run.sh"
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
EXP=${EXP:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-exp/te_marker_rules}
BIN=${PLOIDYSPEC_RS:?the ploidyspec binary with te-marker-rules}
line=$(rg -v '^#' "$here/species.tsv" | sed -n "${LSB_JOBINDEX}p")
sp=$(cut -f1 <<< "$line"); src=$(cut -f2 <<< "$line")
case $src in
    results) d=/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results/$sp ;;
    golden) d=/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden/runs/oracle/$sp ;;
esac
w=$EXP/runs/$sp
mkdir -p "$w"
ln -sfn "$d/sequences.tsv" "$w/sequences.tsv"
ln -sfn "$d/ktabs_k13" "$w/ktabs_k13"
"$BIN" te-marker-rules --outdir "$w" --out "$EXP/$sp.rules.tsv.tmp" --threads "${LSB_DJOB_NUMPROC:-4}"
mv "$EXP/$sp.rules.tsv.tmp" "$EXP/$sp.rules.tsv"

#!/usr/bin/env bash
# Freeze what the golden jobs run: the harness scripts and the code snapshots.
# usage: dev/golden/freeze.sh [ref|engine]...
#   (always)  dev/golden/*.py, submit.sh -> $GOLDEN/harness/
#   ref       the v0.2.0 reference checkout (.worktrees/ref020) -> $GOLDEN/code/ref020
#   engine    this branch's working tree -> $GOLDEN/code/engine (phase 1b)
#   release   this branch's working tree -> $GOLDEN/code/release (a release candidate)
#   oracle    this branch's Python package -> $GOLDEN/code/oracle (what the Rust port reproduces)
# Only run when no job of the affected arm is queued or running.
set -euo pipefail
GOLDEN=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
mkdir -p "$GOLDEN/harness" "$GOLDEN/code"
cp "$here"/*.py "$here"/submit.sh "$GOLDEN/harness/"
for what in "$@"; do
    case $what in
        ref)    src=$(cd "$repo/../ref020" && pwd); dst=$GOLDEN/code/ref020 ;;
        engine) src=$repo; dst=$GOLDEN/code/engine ;;
        release) src=$repo; dst=$GOLDEN/code/release ;;
        oracle) src=$repo; dst=$GOLDEN/code/oracle ;;
        *) echo "unknown: $what" >&2; exit 2 ;;
    esac
    rm -rf "$dst"; mkdir -p "$dst"
    cp -r "$src/ploidyspec" "$dst/"; rm -rf "$dst/ploidyspec/__pycache__"
    (cd "$src" && git rev-parse HEAD; git status --porcelain ploidyspec | head) > "$dst/FROZEN_FROM.txt"
    echo "froze $what from $src at $(head -1 "$dst/FROZEN_FROM.txt")"
done

#!/bin/bash
# The Rust `all` (run_case.py rust_all CASE: bin/ploidyspec-rs, figures by
# bin/ploidyspec-plots) against the oracle's Python `all`, every output file:
#   1. tables byte for byte, leaving out what has its own contract below
#   2. te-subgenomes under its contract (te_compare.py: the null's columns differ)
#   3. summary.tsv / summary.md: the lines that differ; expected only where the
#      te-subgenomes evidence quotes the null (shuffled max, p)
#   4. figures: the same set, and how far each is from the Python stage's
#      (plots_compare.py: drawn from the rounded tables)
# report.html embeds the figures and the summary, so it follows 3 and 4.
# te_subgenomes*/counts_*.npz is the Python version's k-mer count cache (an
# intermediate the Rust version does not keep), left out.
# usage: [RUST_ARM=rust_all_TAG] all_compare.sh [CASE ...]   (default arm rust_all)
set -uo pipefail
G=${GOLDEN:-/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden}
H=$G/harness
cd "$H"
A=${RUST_ARM:-rust_all}
cases=("$@")
[ ${#cases[@]} -gt 0 ] || mapfile -t cases < <(python3 cases.py | cut -f1 | rg '^sim_')
excl='*.png,report.html,summary.tsv,summary.md,te_subgenomes/summary.tsv,te_subgenomes_blocks/summary.tsv,*.npz'
echo "== 1. tables, byte for byte (left out: $excl)"
python3 compare.py oracle $A --exclude "$excl" "${cases[@]}"
echo "== 2. te-subgenomes under its contract"
python3 te_compare.py oracle $A "${cases[@]}" | tail -n 40
echo "== 3. summary: differing lines (oracle < > Rust)"
for c in "${cases[@]}"; do
    for f in summary.tsv summary.md; do
        d=$(diff "$G/runs/oracle/$c/$f" "$G/runs/$A/$c/$f" | rg '^[<>]' | cut -c1-220)
        [ -z "$d" ] || printf '%s %s:\n%s\n' "$c" "$f" "$d"
    done
done
echo "== 4. figures"
python3 - "$A" "${cases[@]}" <<'EOF'
import os, sys
sys.path.insert(0, ".")
from plots_compare import G, compare_png, pngs
n = same = 0
worst = (0.0, "")
arm = sys.argv[1]
for c in sys.argv[2:]:
    a, b = f"{G}/runs/oracle/{c}", f"{G}/runs/{arm}/{c}"
    pa, pb = pngs(a), pngs(b)
    for p in sorted(pa ^ pb):
        print(f"  {c}: {p} only in {'the oracle' if p in pa else arm}")
    for p in sorted(pa & pb):
        s, share, _ = compare_png(os.path.join(a, p), os.path.join(b, p))
        n += 1
        same += s
        worst = max(worst, (share, f"{c}/{p}"))
print(f"figures: {n} in both, {same} byte-identical, worst {100 * worst[0]:.2f}% of pixels ({worst[1]})")
EOF

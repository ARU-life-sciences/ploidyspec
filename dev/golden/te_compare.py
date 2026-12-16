"""te-subgenomes under its contract: python3 te_compare.py ARM_A ARM_B CASE ...

Every file of te_subgenomes/ and te_subgenomes_blocks/ byte for byte, except
summary.tsv, where every column but the shuffle null's (null_mean, null_max, p)
must match and those are shown side by side: the Rust port draws the null (and
the subsample above --max-kmers) from its own generator, not numpy's PCG64, and
by default takes 1000 shuffles to the Python version's 200 (pass --null 200 in
RUST_EXTRA for a like-for-like check).
windows.tsv's llr may differ in its last digit (numpy's SIMD log vs libm's):
such rows are counted and listed separately."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN  # noqa: E402

NULL_COLS = {"null_mean", "null_max", "p"}


def rows(path):
    with open(path) as f:
        return [line.rstrip("\n").split("\t") for line in f]


def main(arm_a, arm_b, names):
    bad = 0
    for case in names:
        for d in ("te_subgenomes", "te_subgenomes_blocks"):
            pa, pb = (os.path.join(GOLDEN, "runs", arm, case, d) for arm in (arm_a, arm_b))
            if not os.path.isdir(pa) and not os.path.isdir(pb):
                continue
            fa = {f for f in os.listdir(pa) if f.endswith(".tsv")} if os.path.isdir(pa) else set()
            fb = {f for f in os.listdir(pb) if f.endswith(".tsv")} if os.path.isdir(pb) else set()
            same, notes = 0, []
            for f in sorted(fa | fb):
                if f not in fa or f not in fb:
                    notes.append(f"ONLY {arm_a if f in fa else arm_b}: {f}")
                    continue
                a, b = rows(os.path.join(pa, f)), rows(os.path.join(pb, f))
                if a == b:
                    same += 1
                    continue
                if f == "summary.tsv" and len(a) == len(b) and a[0] == b[0]:
                    keep = [i for i, c in enumerate(a[0]) if c not in NULL_COLS]
                    if all([x[i] for i in keep] == [y[i] for i in keep] for x, y in zip(a, b)):
                        same += 1
                        k, nm, nx, p, call = (a[0].index(c) for c in ("k", "null_mean", "null_max", "p", "call"))
                        notes.append("summary.tsv: same calls; null (mean, max, p) " + "; ".join(
                            f"k={x[k]} {x[nm]}/{y[nm]} {x[nx]}/{y[nx]} {x[p]}/{y[p]} [{x[call]}]"
                            for x, y in zip(a[1:], b[1:])))
                        continue
                if f == "windows.tsv" and len(a) == len(b):
                    diff = [(x, y) for x, y in zip(a, b) if x != y]
                    if all(x[:-1] == y[:-1] and abs(float(x[-1]) - float(y[-1])) <= 0.1 + 1e-9 for x, y in diff):
                        same += 1
                        notes.append(f"windows.tsv: {len(diff)} row(s) with llr one digit apart")
                        continue
                first = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                notes.append(f"DIFF {f}: line {first + 1}: {a[first] if first < len(a) else None} | "
                             f"{b[first] if first < len(b) else None}"[:300])
            n = len(fa | fb)
            bad += same != n
            print(f"{case}/{d}\t{n} files\t{same} match")
            for x in notes:
                print(f"  {x}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

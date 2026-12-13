"""Compare two arms' outputs case by case: python3 compare.py ARM_A ARM_B [--files F1,F2] [CASE ...]

--files limits the comparison to those paths (relative to the case dir), for an arm
that runs only some stages (the Rust port, run_rust.py); each must exist in both.

Every regular file under $GOLDEN/runs/ARM/CASE/ is compared byte for byte, except
what is named here and why. Prints one line per case (files compared, identical,
differing, only in one arm) and, for each differing text file, its first differing
line. Exit 0 only when every compared case has 0 differences and 0 missing files.

Not compared (named, with reasons):
  ktabs_k*/   k-mer tables: intermediate, and FastK and mmkt split multi-part (-T>1)
              tables differently while holding the same k-mers (mmkt README);
              everything computed from them is compared
  chroms/     per-chromosome FASTAs extracted by samtools, identical by construction
  tmp_*/      temporary working dirs
  *.time, *.log, golden_cmd.txt   run bookkeeping (golden_cmd holds the arm's paths)
Normalised (named):
  the arm's own output directory ($GOLDEN/runs/ARM/CASE) is replaced by <OUT> in
  text files, since some outputs record their own path.
  Unordered outputs, compared as header + sorted rows (run-to-run order differs even
  between two FastK runs of v0.2.0, ref vs ref2, 2026-12-09):
    subgenomes/te_markers_<a>x<b>.tsv  markers come from a Python set and are sorted by
        count only, so ties keep set order, which varies with string-hash randomisation
        (te_markers.py write_markers_tsv); same rows every run (236/236 files)
    rediploidization/orphan_containment.tsv  rows written in thread completion order
        (fusions.py orphan_containments)"""
import re
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, cases  # noqa: E402

SKIP_DIRS = ("ktabs_k", "chroms", "tmp_")
SKIP_FILES = ("golden_cmd.txt",)
UNORDERED = re.compile(r"^(subgenomes/te_markers_.+x.+\.tsv|rediploidization/orphan_containment\.tsv)$")


def files(root):
    out = set()
    for dp, dn, fn in os.walk(root):
        dn[:] = [d for d in dn if not d.startswith(SKIP_DIRS)]
        for f in fn:
            if f in SKIP_FILES or f.startswith("lsf."):
                continue
            out.add(os.path.relpath(os.path.join(dp, f), root))
    return out


def read_norm(path, root):
    with open(path, "rb") as f:
        data = f.read()
    return data.replace(root.encode(), b"<OUT>")


def first_diff(a, b):
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1}: {x[:120]!r} | {y[:120]!r}"
    return f"line count {len(la)} vs {len(lb)}"


def compare(arm_a, arm_b, case, only=None):
    ra, rb = (os.path.join(GOLDEN, "runs", arm, case) for arm in (arm_a, arm_b))
    if not (os.path.isdir(ra) and os.path.isdir(rb)):
        return None
    fa, fb = files(ra), files(rb)
    if only:
        fa, fb = fa & set(only), fb & set(only)
    same, diff = 0, []
    for rel in sorted(fa & fb):
        a, b = read_norm(os.path.join(ra, rel), ra), read_norm(os.path.join(rb, rel), rb)
        if UNORDERED.match(rel):
            a, b = (x.split(b"\n", 1)[0] + b"\n" + b"\n".join(sorted(x.split(b"\n")[1:])) for x in (a, b))
        if a == b:
            same += 1
        else:
            text = not (b"\0" in a[:4096] or b"\0" in b[:4096])
            diff.append((rel, first_diff(a, b) if text else f"binary, {len(a)} vs {len(b)} bytes"))
    return len(fa & fb), same, diff, sorted(fa - fb), sorted(fb - fa)


def main(arm_a, arm_b, names):
    only = None
    if "--files" in names:
        i = names.index("--files")
        only = names[i + 1].split(",")
        names = names[:i] + names[i + 2:]
    names = names or list(cases())
    bad = 0
    tot = totsame = 0
    for case in names:
        r = compare(arm_a, arm_b, case, only)
        if r is None:
            print(f"{case}\tmissing run")
            bad += 1
            continue
        n, same, diff, only_a, only_b = r
        tot += n
        totsame += same
        print(f"{case}\t{n} files\t{same} identical\t{len(diff)} differ\t{len(only_a)} only in {arm_a}\t"
              f"{len(only_b)} only in {arm_b}")
        for rel, why in diff:
            print(f"  DIFF {rel}: {why}")
        for rel in only_a:
            print(f"  ONLY {arm_a}: {rel}")
        for rel in only_b:
            print(f"  ONLY {arm_b}: {rel}")
        bad += bool(diff or only_a or only_b)
    print(f"TOTAL {tot} files compared, {totsame} identical, {tot - totsame} differ; "
          f"{bad} of {len(names)} cases with differences or missing runs")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

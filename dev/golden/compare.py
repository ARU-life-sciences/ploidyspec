"""Compare two arms' outputs case by case:
python3 compare.py ARM_A ARM_B [--files F1,F2] [--exclude F1,F2] [CASE ...]

--files limits the comparison to those paths (relative to the case dir; shell-style
patterns such as windowed/*.tsv allowed), for an arm that runs only some stages (the
Rust port, run_rust.py); --exclude leaves paths out (all_compare.sh: the figures and
what holds the te-subgenomes null, compared under their own contracts).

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
        (fusions.py orphan_containments)
Last-digit cells (named; counted and listed separately, never as identical):
  values fed by the homeologs stage's size model, a least-squares fit that numpy
  does with LAPACK gelsd and BLAS and the Rust port with a Jacobi SVD: the two
  agree to rounding, so a value sitting on a rounding boundary can print one unit
  apart in its last digit (sim_autotetraploid, all chromosomes the same length:
  the exact adjusted distance is 0.1750475, Python's 0.17504749999999994 prints
  0.175047, Rust's 0.175048). Only the cells in LAST_DIGIT; a difference of more
  than one unit, or in any other cell, is a difference."""
import fnmatch
import re
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, cases  # noqa: E402

SKIP_DIRS = ("ktabs_k", "chroms", "tmp_")
SKIP_FILES = ("golden_cmd.txt",)
UNORDERED = re.compile(r"^(subgenomes/te_markers_.+x.+\.tsv|rediploidization/orphan_containment\.tsv)$")
# file -> columns (or, for metric/value files, metrics) fed by the size model's lstsq
LAST_DIGIT = {
    "homeologs/homeolog_candidates_ranked.tsv": {"adjusted_distance", "z_score", "p_value", "q_value"},
    "homeologs/homeolog_pairs.tsv": {"z_score", "p_value", "q_value"},
    "homeologs/ploidy_ancestry_summary.tsv": {"homeolog_z", "homeolog_q"},
    "homeologs/subgenome_partition.tsv": {"z_score", "same_set_effect_sd"},
    "homeologs/subgenome_sets.tsv": {"z_score", "within_set_mean", "cross_set_mean"},
}


def _one_unit_apart(x, y):
    """Two printed numbers one unit apart in the last printed digit (or closer)."""
    try:
        a, b = float(x), float(y)
    except ValueError:
        return False

    def last_place(t):
        mant, _, exp = t.lower().partition("e")
        dec = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (-dec + (int(exp) if exp else 0))
    return abs(a - b) <= max(last_place(x), last_place(y)) * (1 + 1e-9)


def last_digit_only(rel, a, b):
    """[(line, field, a, b)] when every difference between a and b is a LAST_DIGIT
    cell one unit apart; None otherwise."""
    if rel not in LAST_DIGIT:
        return None
    ra = [ln.rstrip(b"\r").decode().split("\t") for ln in a.split(b"\n")]
    rb = [ln.rstrip(b"\r").decode().split("\t") for ln in b.split(b"\n")]
    if len(ra) != len(rb) or ra[0] != rb[0]:
        return None
    header, metric_file = ra[0], ra[0] == ["metric", "value"]
    cells = []
    for i, (x, y) in enumerate(zip(ra, rb)):
        if x == y:
            continue
        if len(x) != len(y):
            return None
        for j, (u, v) in enumerate(zip(x, y)):
            if u == v:
                continue
            field = x[0] if metric_file and j == 1 else header[j]
            if field not in LAST_DIGIT[rel] or not _one_unit_apart(u, v):
                return None
            cells.append((i + 1, field, u, v))
    return cells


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


def compare(arm_a, arm_b, case, only=None, exclude=None):
    ra, rb = (os.path.join(GOLDEN, "runs", arm, case) for arm in (arm_a, arm_b))
    if not (os.path.isdir(ra) and os.path.isdir(rb)):
        return None
    fa, fb = files(ra), files(rb)
    if only:
        keep = lambda f: any(fnmatch.fnmatchcase(f, p) for p in only)  # noqa: E731
        fa, fb = {f for f in fa if keep(f)}, {f for f in fb if keep(f)}
    if exclude:
        drop = lambda f: any(fnmatch.fnmatchcase(f, p) for p in exclude)  # noqa: E731
        fa, fb = {f for f in fa if not drop(f)}, {f for f in fb if not drop(f)}
    same, diff, last = 0, [], []
    for rel in sorted(fa & fb):
        a, b = read_norm(os.path.join(ra, rel), ra), read_norm(os.path.join(rb, rel), rb)
        if UNORDERED.match(rel):
            a, b = (x.split(b"\n", 1)[0] + b"\n" + b"\n".join(sorted(x.split(b"\n")[1:])) for x in (a, b))
        if a == b:
            same += 1
        elif (cells := last_digit_only(rel, a, b)) is not None:
            last += [(rel, c) for c in cells]
        else:
            text = not (b"\0" in a[:4096] or b"\0" in b[:4096])
            diff.append((rel, first_diff(a, b) if text else f"binary, {len(a)} vs {len(b)} bytes"))
    return len(fa & fb), same, diff, sorted(fa - fb), sorted(fb - fa), last


def main(arm_a, arm_b, names):
    only = exclude = None
    if "--files" in names:
        i = names.index("--files")
        only = names[i + 1].split(",")
        names = names[:i] + names[i + 2:]
    if "--exclude" in names:
        i = names.index("--exclude")
        exclude = names[i + 1].split(",")
        names = names[:i] + names[i + 2:]
    names = names or list(cases())
    bad = 0
    tot = totsame = totlast = 0
    for case in names:
        r = compare(arm_a, arm_b, case, only, exclude)
        if r is None:
            print(f"{case}\tmissing run")
            bad += 1
            continue
        n, same, diff, only_a, only_b, last = r
        tot += n
        totsame += same
        nlast = len({rel for rel, _ in last})
        totlast += nlast
        print(f"{case}\t{n} files\t{same} identical\t{len(diff)} differ\t{len(only_a)} only in {arm_a}\t"
              f"{len(only_b)} only in {arm_b}" + (f"\t{nlast} last-digit only" if nlast else ""))
        for rel, (line, field, u, v) in last:
            print(f"  LASTDIGIT {rel} line {line} {field}: {u} | {v}")
        for rel, why in diff:
            print(f"  DIFF {rel}: {why}")
        for rel in only_a:
            print(f"  ONLY {arm_a}: {rel}")
        for rel in only_b:
            print(f"  ONLY {arm_b}: {rel}")
        bad += bool(diff or only_a or only_b)
    print(f"TOTAL {tot} files compared, {totsame} identical, "
          + (f"{totlast} last-digit only (size-model lstsq, LAST_DIGIT), " if totlast else "")
          + f"{tot - totsame - totlast} differ; {bad} of {len(names)} cases with differences or missing runs")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

"""Compare the kmers stage of two arms: python3 compare_tables.py [--bytes] ARM_A ARM_B [CASE ...]

For every unit (ARM_A's sequences.tsv) and every ktabs_k* dir: the extracted
chroms/<unit>.fa and the <unit>.hist byte for byte, and the table's content (every
k-mer and count, as `mmkt table --ascii PREFIX` prints it) by SHA-256, since FastK's
and mmkt's tables may be split into different numbers of part files. --bytes compares the table
files (.ktab and its hidden parts) byte for byte first, and dumps only a pair
that differs: exact, and fast when both arms write the same layout (single-part
tables, as kmer_tables.py asks FastK for with -t1)."""
import csv
import glob
import hashlib
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN  # noqa: E402

MMKT = os.path.join(GOLDEN, "bin", "mmkt020")


def table_hash(prefix):
    h = hashlib.sha256()
    p = subprocess.Popen([MMKT, "table", "--ascii", prefix], stdout=subprocess.PIPE)
    for chunk in iter(lambda: p.stdout.read(1 << 20), b""):
        h.update(chunk)
    if p.wait():
        return f"error {p.returncode}"
    return h.hexdigest()


def table_files(prefix):
    d, name = os.path.split(prefix)
    parts = sorted(glob.glob(os.path.join(d, f".{name}.ktab.*")))
    return [prefix + ".ktab"] + parts


def same_table(pa, pb, by_bytes):
    if by_bytes:
        fa, fb = table_files(pa), table_files(pb)
        if [os.path.basename(x) for x in fa] == [os.path.basename(x) for x in fb] and all(
                same_bytes(x, y) for x, y in zip(fa, fb)):
            return True
    return table_hash(pa) == table_hash(pb)


def same_bytes(a, b):
    """Byte-identical, streamed in 4 MB chunks (tables run to GBs)."""
    if not (os.path.exists(a) and os.path.exists(b)) or os.path.getsize(a) != os.path.getsize(b):
        return False
    with open(a, "rb") as fa, open(b, "rb") as fb:
        while True:
            x, y = fa.read(1 << 22), fb.read(1 << 22)
            if x != y:
                return False
            if not x:
                return True


def main(arm_a, arm_b, names, by_bytes=False):
    tot = bad = 0
    for case in names:
        ra, rb = (os.path.join(GOLDEN, "runs", arm, case) for arm in (arm_a, arm_b))
        with open(os.path.join(ra, "sequences.tsv")) as f:
            units = [r["unit_id"] for r in csv.DictReader(f, delimiter="\t")]
        checks = diffs = 0
        for u in units:
            checks += 1
            if not same_bytes(f"{ra}/chroms/{u}.fa", f"{rb}/chroms/{u}.fa"):
                diffs += 1
                print(f"  DIFF {case} chroms/{u}.fa")
        for kdir in sorted(glob.glob(f"{ra}/ktabs_k*")):
            kd = os.path.basename(kdir)
            for u in units:
                checks += 2
                if not same_bytes(f"{kdir}/{u}.hist", f"{rb}/{kd}/{u}.hist"):
                    diffs += 1
                    print(f"  DIFF {case} {kd}/{u}.hist")
                if not same_table(f"{kdir}/{u}", f"{rb}/{kd}/{u}", by_bytes):
                    diffs += 1
                    print(f"  DIFF {case} {kd}/{u} table content")
        print(f"{case}\t{checks} checks\t{diffs} differ")
        tot += checks
        bad += diffs
    print(f"TOTAL {tot} checks (FASTA, histogram, table content), {bad} differ")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    a = sys.argv[1:]
    by_bytes = "--bytes" in a
    a = [x for x in a if x != "--bytes"]
    main(a[0], a[1], a[2:], by_bytes)

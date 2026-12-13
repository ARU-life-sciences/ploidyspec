"""Compare the kmers stage of two arms: python3 compare_tables.py ARM_A ARM_B [CASE ...]

For every unit (ARM_A's sequences.tsv) and every ktabs_k* dir: the extracted
chroms/<unit>.fa and the <unit>.hist byte for byte, and the table's content (every
k-mer and count, as `mmkt table --ascii PREFIX` prints it) by SHA-256, since FastK's
and mmkt's tables may be split into different numbers of part files."""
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


def same_bytes(a, b):
    if not (os.path.exists(a) and os.path.exists(b)):
        return False
    with open(a, "rb") as fa, open(b, "rb") as fb:
        return fa.read() == fb.read()


def main(arm_a, arm_b, names):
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
                ha, hb = table_hash(f"{kdir}/{u}"), table_hash(f"{rb}/{kd}/{u}")
                if ha != hb:
                    diffs += 1
                    print(f"  DIFF {case} {kd}/{u} table content")
        print(f"{case}\t{checks} checks\t{diffs} differ")
        tot += checks
        bad += diffs
    print(f"TOTAL {tot} checks (FASTA, histogram, table content), {bad} differ")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

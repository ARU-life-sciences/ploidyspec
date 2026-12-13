"""Differential fuzzing of chrom-label reconciliation, Python oracle vs Rust port:

    python3 fuzz_reconcile.py [--seed S] [--iters N] [--bin PLOIDYSPEC_RS] [--oracle CODE_DIR]

Each iteration makes a random panel (haplotypes in one or several source files;
labels permuted by swaps and cycles; chromosomes missing or without an allele;
automatic numbering; a haplotype holding a second set; distances sometimes
rounded so ties are common), writes sequences.tsv, the distance matrix at full
precision and stand-in unit files (chroms/, ktabs_k15/, hidden part files), then
runs the oracle's reconcile_chrom_labels on one copy and `ploidyspec-rs
reconcile` on another. sequences.tsv, matrix/chrom_label_corrections.tsv and every
file's name and content must match. Exit 1 on any difference; KEEP=1 keeps the
failing cases in ./fuzz_fail/. The per-status counts at the end show which rules
the run exercised."""
import argparse
import collections
import contextlib
import csv
import io
import os
import random
import shutil
import subprocess
import sys
import tempfile

GOLDEN = os.environ.get("GOLDEN", "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden")
FIELDS = ["unit_id", "hap", "chrom", "seq_id", "length", "source", "desc", "numbering"]


def scenario(rng):
    """(units, distance as list of lists)."""
    mode = rng.choice(["files", "files", "files", "auto", "extra"])
    n_haps = rng.randint(2, 5)
    m = rng.randint(2, 12)
    shared_file = rng.random() < 0.2
    entries = []  # (hap, label, true chrom, source, no_allele)
    for h in range(1, n_haps + 1):
        hap = f"HAP{h}"
        source = "/in/asm.fa" if shared_file else f"/in/hap{h}.fa"
        trues = list(range(1, m + 1))
        if h > 1 and rng.random() < 0.3:  # a chromosome missing from this haplotype
            trues.remove(rng.choice(trues))
        labels = {t: t for t in trues}
        if h > 1 and mode != "auto" and rng.random() < 0.6:  # renumbered: swaps or cycles
            k = rng.randint(2, min(len(trues), 6)) if len(trues) >= 2 else 0
            sub = rng.sample(trues, k)
            perm = sub[:]
            if rng.random() < 0.5:
                perm = sub[1:] + sub[:1]  # one cycle
            else:
                rng.shuffle(perm)
            for t, p in zip(sub, perm):
                labels[t] = p
        for t in trues:
            entries.append([hap, labels[t], t, source, h > 1 and rng.random() < 0.06])
        if mode == "extra" and h == n_haps:  # this haplotype holds a second set
            for t in range(1, m + 1):
                if rng.random() < 0.9:
                    entries.append([hap, m + t, t, source, False])
        if rng.random() < 0.1:  # a private extra sequence
            entries.append([hap, m + 20 + h, 1000 + h, source, True])
    if mode == "auto":  # the first haplotype numbered 1..n, the rest provisional
        by_hap = collections.defaultdict(list)
        for e in entries:
            by_hap[e[0]].append(e)
        for h, es in by_hap.items():
            rng.shuffle(es)
            for r, e in enumerate(es):
                e[1] = r + 1 if h == "HAP1" else 1001 + r
    if rng.random() < 0.3:
        rng.shuffle(entries)
    else:
        entries.sort(key=lambda e: (e[0], e[1]))
    units, seen = [], set()
    for hap, label, t, source, _ in entries:
        uid = f"{hap}_chr{label:02d}"
        if uid in seen:
            return None
        seen.add(uid)
        units.append(dict(unit_id=uid, hap=hap, chrom=str(label), seq_id=f"s_{uid}", length="1000000",
                          source=source, desc="", numbering="auto" if mode == "auto" else "names"))
    n = len(units)
    homeo = {(a, b) for a in range(1, m + 1) for b in range(1, m + 1) if a != b and rng.random() < 0.1}
    dec = rng.choice([None, None, 2, 3])
    d = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            ti, tj = entries[i][2], entries[j][2]
            if entries[i][4] or entries[j][4]:
                x = rng.uniform(0.11, 0.14)
            elif ti == tj:
                x = rng.uniform(0.002, 0.04)
            elif (ti, tj) in homeo or (tj, ti) in homeo:
                x = rng.uniform(0.04, 0.08)
            else:
                x = rng.uniform(0.09, 0.14)
            if dec:
                x = round(x, dec)
            d[i][j] = d[j][i] = x
    return units, d


def write_case(root, units, d):
    os.makedirs(os.path.join(root, "chroms"))
    os.makedirs(os.path.join(root, "ktabs_k15"))
    with open(os.path.join(root, "sequences.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(units)
    with open(os.path.join(root, "distance.tsv"), "w") as f:
        for row in d:
            f.write("\t".join(repr(x) for x in row) + "\n")
    for u in units:
        uid = u["unit_id"]
        for rel in (f"chroms/{uid}.fa", f"chroms/{uid}.fa.src", f"ktabs_k15/{uid}.ktab",
                    f"ktabs_k15/.{uid}.ktab.1", f"ktabs_k15/{uid}.hist"):
            with open(os.path.join(root, rel), "w") as f:
                f.write(uid + "\n")


def snapshot(root):
    out = {}
    for dp, _, fns in os.walk(root):
        for fn in fns:
            p = os.path.join(dp, fn)
            with open(p, "rb") as f:
                out[os.path.relpath(p, root)] = f.read()
    return out


def run_python(reconcile_mod, np, root):
    with open(os.path.join(root, "sequences.tsv")) as f:
        units = list(csv.DictReader(f, delimiter="\t"))
    with open(os.path.join(root, "distance.tsv")) as f:
        dist = np.array([[float(x) for x in line.split("\t")] for line in f])
    try:
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            reconcile_mod.reconcile_chrom_labels(root, os.path.join(root, "sequences.tsv"), units, dist)
        return 0
    except Exception as e:  # noqa: BLE001 -- an oracle failure must match a Rust failure
        return f"error {type(e).__name__}"


def run_rust(binary, root):
    p = subprocess.run([binary, "reconcile", "--outdir", root, "--distance", os.path.join(root, "distance.tsv")],
                       capture_output=True, text=True)
    return 0 if p.returncode == 0 else "error"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=500)
    ap.add_argument("--bin", default=os.path.join(GOLDEN, "bin", "ploidyspec-rs"))
    ap.add_argument("--oracle", default=os.path.join(GOLDEN, "code", "oracle"))
    a = ap.parse_args()
    sys.path.insert(0, a.oracle)
    import numpy as np
    from ploidyspec import chrom_reconcile

    rng = random.Random(a.seed)
    status = collections.Counter()
    ran = bad = 0
    keep = os.environ.get("KEEP") == "1"
    for it in range(a.iters):
        sc = scenario(rng)
        if sc is None:
            continue
        units, d = sc
        with tempfile.TemporaryDirectory() as tmp:
            pa, ra = os.path.join(tmp, "python"), os.path.join(tmp, "rust")
            write_case(pa, units, d)
            shutil.copytree(pa, ra)
            ep, er = run_python(chrom_reconcile, np, pa), run_rust(a.bin, ra)
            sp, sr = snapshot(pa), snapshot(ra)
            ran += 1
            log = sp.get(os.path.join("matrix", "chrom_label_corrections.tsv"), b"").decode()
            for line in log.splitlines()[1:]:
                status[line.split("\t")[0]] += 1
            status["cases with a change"] += any(not line.startswith("ambiguous") for line in log.splitlines()[1:])
            if (ep == 0) != (er == 0) or sp != sr:
                bad += 1
                diff = sorted(k for k in set(sp) | set(sr) if sp.get(k) != sr.get(k))
                print(f"DIFF seed {a.seed} iter {it}: python {ep}, rust {er}; {len(diff)} files differ: {diff[:6]}")
                if keep:
                    dst = os.path.join(os.getcwd(), "fuzz_fail", f"s{a.seed}_i{it}")
                    shutil.copytree(tmp, dst, dirs_exist_ok=True)
    print(f"seed {a.seed}: {ran} cases, {bad} differ; " + ", ".join(f"{k} {v}" for k, v in sorted(status.items())))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()

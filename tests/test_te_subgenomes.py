import csv
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ploidyspec.te_subgenomes import (
    DIRS,
    POSITIVE,
    call_rule,
    consistent_mask,
    differential,
    haplotype_coherence,
    haplotype_pairs,
    membership,
    options,
    panel_row,
    run_one,
)

CHROM_BP = 120_000


def random_seq(rng, n):
    return rng.choice(list("ACGT"), n)


def insert(seq, element, copies, rng):
    """Paste `copies` copies of element at random, non-overlapping-ish places."""
    s = seq.copy()
    starts = rng.choice(np.arange(0, len(s) - len(element), len(element)), copies, replace=False)
    for a in starts:
        s[a:a + len(element)] = element
    return s


def write_genome(outdir, copies):
    """copies: {(hap, chrom_number): sequence array}; writes sequences.tsv and chroms/."""
    os.makedirs(os.path.join(outdir, "chroms"), exist_ok=True)
    with open(os.path.join(outdir, "sequences.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["unit_id", "hap", "chrom", "seq_id", "length", "source"])
        for (hap, num), seq in sorted(copies.items()):
            uid = f"{hap}_chr{num:02d}"
            with open(os.path.join(outdir, "chroms", uid + ".fa"), "w") as fa:
                fa.write(f">{uid}\n")
                text = "".join(seq)
                for i in range(0, len(text), 80):
                    fa.write(text[i:i + 80] + "\n")
            w.writerow([uid, hap, num, uid, len(seq), "synthetic"])


def genome(kind, seed=1, n_numbers=3):
    """Four copies (HAP1-4) of each number. allo: family A in HAP1/HAP2 and family B in
    HAP3/HAP4 of every number (two subgenomes with their own repeats). auto: each number has
    its own family, in two copies drawn at random (repeats differ copy by copy, not by
    subgenome)."""
    rng = np.random.default_rng(seed)
    fam_a, fam_b = random_seq(rng, 400), random_seq(rng, 400)
    copies = {}
    for num in range(1, n_numbers + 1):
        base = random_seq(rng, CHROM_BP)
        own = random_seq(rng, 400)
        carriers = set(rng.choice(["HAP1", "HAP2", "HAP3", "HAP4"], 2, replace=False))
        for hap in ("HAP1", "HAP2", "HAP3", "HAP4"):
            s = base.copy()
            mut = rng.random(CHROM_BP) < 0.01
            s[mut] = random_seq(rng, int(mut.sum()))
            if kind == "allo":
                s = insert(s, fam_a if hap in ("HAP1", "HAP2") else fam_b, 40, rng)
            elif hap in carriers:
                s = insert(s, own, 40, rng)
            copies[(hap, num)] = s
    return copies


class TestPieces(unittest.TestCase):
    def test_differential_splits_at_the_largest_gap(self):
        counts = np.array([[50, 30], [60, 30], [0, 30], [1, 31]], np.uint32)
        X, nsets = differential(counts, np.ones(4), [[0, 1, 2, 3]], min_high=20, ratio=10)
        self.assertEqual(X[:, 0].tolist(), [1, 1, -1, -1])
        self.assertEqual(X[:, 1].tolist(), [0, 0, 0, 0])  # even across copies: not differential
        self.assertEqual(nsets.tolist(), [1, 0])

    def test_consistent_needs_all_high_copies_in_one_cluster(self):
        X = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]], np.int8)
        cons, owner = consistent_mask(X, np.array([0, 0, 1, 1]))
        self.assertEqual(cons.tolist(), [True, False])
        self.assertEqual(owner[0], 0)

    def test_call_rule_order(self):
        a = options()
        self.assertEqual(call_rule(0.1, 0.0, (9, 9), False, False, a), "none")
        self.assertEqual(call_rule(0.5, 0.6, (9, 9), False, False, a), "none_within_null")
        self.assertEqual(call_rule(0.5, 0.1, (3, 3), False, False, a), "none_too_few_sets")
        self.assertEqual(call_rule(0.5, 0.1, (3, 9), False, False, a), "none_disagrees_with_distance")
        self.assertEqual(call_rule(0.5, 0.1, (9, 9), True, False, a), "none_length_confounded")
        self.assertEqual(call_rule(0.5, 0.1, (9, 9), True, True, a), POSITIVE)

    def test_haplotype_pairs_are_mutual_and_between_files(self):
        # A1/A2 haplotypes of chr1, B the third (AAB) copy, H a homeolog of A1 in A1's file
        d = {("A1", "A2"): 0.01, ("A1", "B"): 0.05, ("A2", "B"): 0.05, ("A1", "H"): 0.03,
             ("A2", "H"): 0.04, ("B", "H"): 0.06}
        d.update({(b, a): v for (a, b), v in list(d.items())})
        hap = {"A1": "HAP1", "A2": "HAP2", "B": "HAP3", "H": "HAP1"}
        self.assertEqual(haplotype_pairs(["A1", "A2", "B", "H"], hap, d), [("A1", "A2")])
        # one-haplotype assembly: the nearest copy is a homeolog in the same file -- no pair
        self.assertEqual(haplotype_pairs(["A1", "H"], {"A1": "HAP1", "H": "HAP1"}, d), [])

    def test_haplotype_coherence_counts_only_homeolog_sets(self):
        # chr1 and chr2 are homeologs (one set); chr3 has no homeolog (a bare pair)
        units = [f"HAP{h}_chr{c}" for c in (1, 2, 3) for h in (1, 2)]
        hap_of = {u: u.split("_")[0] for u in units}
        chrom_of = {u: u.split("_")[1] for u in units}
        d = {(a, b): (0.01 if chrom_of[a] == chrom_of[b] else 0.1) for a in units for b in units if a != b}
        sets = [[u for u in units if chrom_of[u] in ("chr1", "chr2")], [u for u in units if chrom_of[u] == "chr3"]]
        split_in_bare_pair = {u: ("S1" if chrom_of[u] == "chr1" or u == "HAP1_chr3" else "S2") for u in units}
        self.assertEqual(haplotype_coherence(split_in_bare_pair, hap_of, chrom_of, sets, d), (0, 2))
        split_in_set = dict(split_in_bare_pair, HAP2_chr1="S2")
        self.assertEqual(haplotype_coherence(split_in_set, hap_of, chrom_of, sets, d), (1, 2))

    def test_haplotype_guard_in_call_rule(self):
        a = options()
        ok = (0.5, 0.05, (8, 10), False, True, a)
        self.assertEqual(call_rule(*ok, hap=(1, 20)), POSITIVE)
        self.assertEqual(call_rule(*ok, hap=(8, 20)), "none_haplotype_incoherent")
        self.assertEqual(call_rule(*ok, hap=(2, 4)), POSITIVE)  # too few pairs to judge
        self.assertEqual(call_rule(*ok, hap=None), POSITIVE)

    def test_membership_lists_bare_haplotype_pairs_apart(self):
        od = tempfile.mkdtemp()
        try:
            with open(os.path.join(od, "clusters.tsv"), "w") as f:
                f.write("unit\thap\tchrom\tset\tcluster\n")
                for u, c in (("HAP1_chr01", "S1"), ("HAP2_chr01", "S1"), ("HAP1_chr02", "S2"),
                             ("HAP2_chr02", "S2"), ("HAP1_chr03", "S1"), ("HAP2_chr03", "S2")):
                    f.write(f"{u}\t{u[:4]}\t{u[5:]}\t0\t{c}\n")
            with open(os.path.join(od, "sets.tsv"), "w") as f:
                f.write("set\tunits\n0\tHAP1_chr01,HAP1_chr02,HAP2_chr01,HAP2_chr02\n1\tHAP1_chr03,HAP2_chr03\n")
            n, nnum, split, text = membership(od)
            self.assertEqual(split, [])
            self.assertEqual(text, "S1: chr01 | S2: chr02 | no homeolog in set: chr03")
        finally:
            shutil.rmtree(od)

    def test_options_map_cli_names(self):
        class Args:
            te_k = 13
            te_window = 100_000
            null = 7
            k = [15, 23]  # the global --k list must not leak in
        o = options(Args(), procs=2)
        self.assertEqual((o.k, o.window, o.null, o.procs), (13, 100_000, 7, 2))


class TestSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="te_subgenomes_")
        # no distance matrix in these runs, so no set can be checked against distance
        cls.a = options(null=20, procs=2, min_agree_sets=0)
        for kind in ("allo", "auto"):
            out = os.path.join(cls.tmp, kind)
            write_genome(out, genome(kind))
            run_one(out, cls.a)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def summary(self, kind):
        with open(os.path.join(self.tmp, kind, DIRS[0], "summary.tsv")) as f:
            return next(r for r in csv.DictReader(f, delimiter="\t") if r["chosen"] == "yes")

    def test_allo_subgenomes_are_found(self):
        r = self.summary("allo")
        self.assertEqual(r["call"], POSITIVE)
        self.assertGreater(float(r["consistent_frac"]), 0.9)
        row = panel_row(os.path.join(self.tmp, "allo"))
        groups = sorted(sorted(g.split(": ")[1].split(",")) for g in row["clusters"].split(" | "))
        self.assertEqual(len(groups), 2)
        with open(os.path.join(self.tmp, "allo", DIRS[0], "clusters.tsv")) as f:
            by_cluster = {}
            for c in csv.DictReader(f, delimiter="\t"):
                by_cluster.setdefault(c["cluster"], set()).add(c["hap"])
        self.assertEqual(sorted(map(sorted, by_cluster.values())), [["HAP1", "HAP2"], ["HAP3", "HAP4"]])

    def test_allo_painting_stays_home(self):
        with open(os.path.join(self.tmp, "allo", DIRS[0], "copies.tsv")) as f:
            fracs = [float(r["foreign_frac"]) for r in csv.DictReader(f, delimiter="\t")]
        self.assertEqual(max(fracs), 0.0)

    def test_auto_has_no_subgenomes(self):
        r = self.summary("auto")
        self.assertNotEqual(r["call"], POSITIVE)
        self.assertLess(float(r["consistent_frac"]), 0.15)


if __name__ == "__main__":
    unittest.main()

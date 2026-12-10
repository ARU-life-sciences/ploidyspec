"""mmkt engine helpers (common.mmkt_shared, common.mmkt_windows) against an
independent pure-Python count of canonical k-mers. Needs mmkt (PLOIDYSPEC_MMKT or
on PATH); skipped otherwise. The FastK route they replace is compared on real
data by the golden harness (dev/golden/)."""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ploidyspec.common import mmkt_bin, mmkt_shared, mmkt_windows  # noqa: E402

K = 15
COMP = str.maketrans("ACGT", "TGCA")


def canonical(kmer):
    rc = kmer.translate(COMP)[::-1]
    return min(kmer, rc)


def kmer_set(seq):
    return {canonical(seq[i:i + K]) for i in range(len(seq) - K + 1) if set(seq[i:i + K]) <= set("ACGT")}


def mutate(rng, seq, rate):
    return "".join(rng.choice("ACGT") if rng.random() < rate else c for c in seq)


@unittest.skipUnless(mmkt_bin(), "needs mmkt (PLOIDYSPEC_MMKT or on PATH)")
class TestMmktEngine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = random.Random(11)
        base = "".join(rng.choice("ACGT") for _ in range(6000))
        cls.seqs = {"a": base, "b": mutate(rng, base, 0.02), "c": "".join(rng.choice("ACGT") for _ in range(5000))}
        # an N run and a repeat inside a: positions touching N are not k-mers; the
        # repeated block makes some k-mers occur more than once (for the cap)
        a = cls.seqs["a"]
        cls.seqs["a"] = a[:1000] + "N" * 30 + a[1030:3000] + a[3000:3400] * 3 + a[4200:]
        cls.tmp = tempfile.mkdtemp(prefix="ps_mmkt_")
        cls.mmkt = mmkt_bin()
        cls.prefix = {}
        for name, seq in cls.seqs.items():
            fa = os.path.join(cls.tmp, f"{name}.fa")
            with open(fa, "w") as f:
                f.write(f">{name}\n{seq}\n")
            cls.prefix[name] = os.path.join(cls.tmp, name)
            subprocess.run([cls.mmkt, "compat", "count", f"-k{K}", "-t1", "-T1", f"-N{cls.prefix[name]}",
                            f"-P{cls.tmp}", fa], check=True, capture_output=True)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_shared_matches_kmer_sets(self):
        names = ["a", "b", "c"]
        totals, shared = mmkt_shared(self.mmkt, [self.prefix[n] for n in names])
        sets = [kmer_set(self.seqs[n]) for n in names]
        self.assertEqual(totals, [len(s) for s in sets])
        for i in range(3):
            for j in range(i + 1, 3):
                self.assertEqual(shared[(i, j)], len(sets[i] & sets[j]), (names[i], names[j]))

    def test_single_table_total(self):
        totals, shared = mmkt_shared(self.mmkt, [self.prefix["c"]])
        self.assertEqual((totals, shared), ([len(kmer_set(self.seqs["c"]))], {}))

    def naive_windows(self, seq, other, window, step, max_count=0):
        counts = {}
        for i in range(len(other) - K + 1):
            km = other[i:i + K]
            if set(km) <= set("ACGT"):
                counts[canonical(km)] = counts.get(canonical(km), 0) + 1
        npos = len(seq) - K + 1
        out = {}
        for s in range(0, npos, step):
            e = min(s + window, npos)
            n = 0
            for i in range(s, e):
                km = seq[i:i + K]
                c = counts.get(canonical(km), 0) if set(km) <= set("ACGT") else 0
                n += c > 0 and (not max_count or c <= max_count)
            out[(s + 1, e)] = n
        return out

    def test_windows_match_naive_presence(self):
        fa = os.path.join(self.tmp, "a.fa")
        for window, step, cap in ((1000, 500, 0), (700, 700, 0), (1000, 250, 1)):
            res = mmkt_windows(self.mmkt, fa, [self.prefix["a"], self.prefix["b"]], window, step, cap)
            for ti, other in enumerate(("a", "b")):
                want = self.naive_windows(self.seqs["a"], self.seqs[other], window, step, cap)
                self.assertEqual({w: v[ti] for w, v in res.items()}, want, (other, window, step, cap))

    def test_disabled_by_env(self):
        old = os.environ.get("PLOIDYSPEC_MMKT")
        os.environ["PLOIDYSPEC_MMKT"] = "0"
        try:
            self.assertIsNone(mmkt_bin())
        finally:
            if old is None:
                del os.environ["PLOIDYSPEC_MMKT"]
            else:
                os.environ["PLOIDYSPEC_MMKT"] = old


if __name__ == "__main__":
    unittest.main()

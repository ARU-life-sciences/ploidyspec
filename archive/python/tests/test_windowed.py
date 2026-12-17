import csv
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ploidyspec import windowed
from ploidyspec.windowed import _BIN_AWK, _pair_matrix, containment_distance, window_informative


def _row(chrom_a, chrom_b, hap_a, hap_b, win_start, win_end, dist):
    return dict(
        chrom_a=chrom_a,
        chrom_b=chrom_b,
        hap_a=hap_a,
        hap_b=hap_b,
        unit_a=f"{hap_a}_chr{chrom_a:02d}",
        unit_b=f"{hap_b}_chr{chrom_b:02d}",
        win_start=win_start,
        win_end=win_end,
        distance=dist,
    )


class TestPairMatrix(unittest.TestCase):
    def test_shape_and_row_order(self):
        rows = [
            _row(1, 1, "HAP1", "HAP2", 1, 100, 0.1),
            _row(1, 1, "HAP1", "HAP3", 1, 100, 0.2),
            _row(1, 1, "HAP1", "HAP2", 101, 200, 0.3),
            _row(1, 1, "HAP1", "HAP3", 101, 200, 0.4),
        ]
        row_labels, windows, mat = _pair_matrix(rows)
        self.assertEqual(row_labels, ["HAP1 vs HAP2", "HAP1 vs HAP3"])
        self.assertEqual(windows, [(1, 100), (101, 200)])
        self.assertEqual(mat.shape, (2, 2))
        self.assertEqual(list(mat[0]), [0.1, 0.3])
        self.assertEqual(list(mat[1]), [0.2, 0.4])

    def test_missing_window_for_a_pair_is_nan(self):
        import math

        rows = [
            _row(1, 1, "HAP1", "HAP2", 1, 100, 0.1),
            _row(1, 1, "HAP1", "HAP2", 101, 200, 0.2),
            _row(1, 1, "HAP1", "HAP3", 1, 100, 0.5),
            # HAP1 vs HAP3 has no row for window (101, 200)
        ]
        row_labels, windows, mat = _pair_matrix(rows)
        hap3_row = row_labels.index("HAP1 vs HAP3")
        self.assertTrue(math.isnan(mat[hap3_row][1]))

    def test_cross_chromosome_rows_key_on_unit_not_haplotype(self):
        # windowed-homeologs mode: same (hap_a, hap_b) label can recur across
        # genuinely different unit pairs, so grouping must use the unit ids.
        rows = [
            _row(1, 5, "HAP1", "HAP2", 1, 100, 0.1),
            _row(2, 5, "HAP1", "HAP2", 1, 100, 0.2),
        ]
        row_labels, windows, mat = _pair_matrix(rows)
        self.assertEqual(len(row_labels), 2)
        self.assertNotEqual(row_labels[0], row_labels[1])



def bin_profile(text, g, m):
    out = subprocess.run(["awk", "-v", f"g={g}", "-v", f"m={m}", _BIN_AWK], input=text,
                         capture_output=True, text=True, check=True).stdout
    return {int(b): int(n) for b, n in (line.split("\t") for line in out.splitlines())}


class TestRepeatCap(unittest.TestCase):
    # Profex -z runs: positions 0-9 single-copy, 10-19 at 5 copies, 20-24 at 2 copies
    PROFILE = "      0 -      9 (1)\n     10 -     19 (5)\n     20 -     24 (2)\n"

    def test_no_cap_counts_every_position(self):
        self.assertEqual(bin_profile(self.PROFILE, 10, 0), {0: 10, 1: 10, 2: 5})

    def test_cap_leaves_out_repeat_runs(self):
        self.assertEqual(bin_profile(self.PROFILE, 10, 3), {0: 10, 2: 5})
        self.assertEqual(bin_profile(self.PROFILE, 10, 1), {0: 10})

    def test_containment_is_clipped_at_one(self):
        c, d = containment_distance(12, 10, 21)
        self.assertEqual((c, d), (1.0, 0.0))


if __name__ == "__main__":
    unittest.main()


class TestWindowInformative(unittest.TestCase):
    def test_uncapped_keeps_every_window_with_positions(self):
        self.assertTrue(window_informative(1, 1, 20000, 0))
        self.assertFalse(window_informative(0, 1, 20000, 0))

    def test_capped_drops_windows_left_mostly_uncountable(self):
        self.assertFalse(window_informative(1999, 1, 20000, 3))
        self.assertTrue(window_informative(2000, 1, 20000, 3))


FASTK_TOOLS = ("FastK", "Profex", "samtools")


@unittest.skipUnless(all(shutil.which(t) for t in FASTK_TOOLS), "needs FastK, Profex and samtools on PATH")
class TestSatelliteArrayUnderCap(unittest.TestCase):
    """Simulation: chrA and chrB are homeologs (5% diverged), chrC is unrelated.
    chrA carries a 60 kb satellite (a 5 kb unit x12, 0.1% mutated per copy) and
    chrC carries two copies of the same unit. Under a repeat cap of 3 the array's
    k-mers are uncountable in chrA (12 copies) but countable in chrC (2 copies),
    so without the uninformative-window rule chrA's array windows read
    containment 1.0 against chrC: a fake near-identical (LORe-like) partner."""

    K, WIN, CAP = 23, 20000, 3
    ARRAY = (120000, 180000)  # 1-based window starts 120001..160001 lie inside

    @classmethod
    def setUpClass(cls):
        rng = random.Random(7)
        def rand(n):
            return "".join(rng.choice("ACGT") for _ in range(n))

        def mutate(seq, rate):
            s = list(seq)
            for i in range(len(s)):
                if rng.random() < rate:
                    s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
            return "".join(s)

        unit = rand(5000)
        a = rand(300000)
        b = mutate(a, 0.05)
        c = rand(300000)
        sat = "".join(mutate(unit, 0.001) for _ in range(12))
        a = a[:cls.ARRAY[0]] + sat + a[cls.ARRAY[1]:]
        c = c[:60000] + mutate(unit, 0.001) + mutate(unit, 0.001) + c[70000:]
        cls.tmp = tempfile.mkdtemp(prefix="satcap_", dir=os.environ.get("TMPDIR"))
        fa = os.path.join(cls.tmp, "genome.fa")
        with open(fa, "w") as f:
            for name, seq in (("c1", a), ("c2", b), ("c3", c)):
                f.write(f">{name}\n{seq}\n")
        cls.group = [dict(unit_id=f"HAP1_chr0{i}", hap="HAP1", chrom=str(i), length=str(len(seq)),
                          seq_id=f"c{i}", source=fa)
                     for i, seq in ((1, a), (2, b), (3, c))]

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def run_map(self, name):
        out = os.path.join(self.tmp, name)
        os.makedirs(out)
        windowed.compute_windowed_groups(
            {"map": self.group}, out, shutil.which("samtools"), shutil.which("FastK"), None, None,
            self.K, self.WIN, self.WIN, 2, overview_title="", all_tsv_name="w.tsv",
            overview_png_name="", only_cross_chrom=True, species_outdir=self.tmp, plots=False,
            max_count=self.CAP)
        with open(os.path.join(out, "w.tsv")) as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def in_array(self, r):
        return r["unit_a"] == "HAP1_chr01" and self.ARRAY[0] < int(r["win_start"]) <= self.ARRAY[1] - self.WIN

    def test_without_the_rule_the_array_fakes_a_partner(self):
        with mock.patch.object(windowed, "MIN_CAPPED_KMER_FRAC", 0.0):
            rows = self.run_map("unmasked")
        arr = [r for r in rows if self.in_array(r) and r["unit_b"] == "HAP1_chr03"]
        self.assertTrue(arr)
        self.assertTrue(all(float(r["containment"]) >= 0.99 for r in arr), arr)

    def test_array_windows_are_left_out(self):
        rows = self.run_map("masked")
        self.assertFalse([r for r in rows if self.in_array(r)])
        # unique sequence on chrA still finds its homeolog
        flank = [r for r in rows if r["unit_a"] == "HAP1_chr01" and int(r["win_start"]) <= 100001]
        best = {}
        for r in flank:
            w = r["win_start"]
            if w not in best or float(r["containment"]) > float(best[w]["containment"]):
                best[w] = r
        self.assertTrue(best)
        self.assertTrue(all(r["unit_b"] == "HAP1_chr02" for r in best.values()))
        self.assertTrue(all(float(r["containment"]) <= 1.0 for r in rows))

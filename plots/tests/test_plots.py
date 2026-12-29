"""ploidyspec-plots: figures drawn from the tables alone (ploidyspec writes no
figures). dev/golden/plots_compare.py compared them with the Python version's
stages' own on the golden cases; here, small hand-made tables."""
import csv
import os
import shutil
import sys
import tempfile
import unittest

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl_"))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ploidyspec_plots import main, species_plots  # noqa: E402

UNITS = ["HAP1_chr01", "HAP2_chr01", "HAP1_chr02", "HAP2_chr02", "HAP1_chr03", "HAP2_chr03"]


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def make_species(d):
    n = len(UNITS)
    dist = [[0.0 if i == j else (0.01 if UNITS[i][-2:] == UNITS[j][-2:] else 0.1 + 0.01 * (i + j))
             for j in range(n)] for i in range(n)]
    os.makedirs(os.path.join(d, "matrix"))
    with open(os.path.join(d, "matrix", "whole_chrom_distance_matrix.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([""] + UNITS)
        for u, r in zip(UNITS, dist):
            w.writerow([u] + [f"{x:.6f}" for x in r])
    write_tsv(os.path.join(d, "matrix", "whole_chrom_multi_k.tsv"),
              ["unit_a", "unit_b", "k", "shared", "kmers_a", "kmers_b", "jaccard", "containment", "distance",
               "resolution_limited", "z"],
              [[UNITS[i], UNITS[j], k, 1, 1, 1, "0.5", "0.5", f"{dist[i][j] * k / 23:.6f}", k == 15, ""]
               for i in range(n) for j in range(i + 1, n) for k in (15, 23)])
    write_tsv(os.path.join(d, "homeologs", "homeolog_candidates_ranked.tsv"),
              ["chrom_a", "chrom_b", "distance", "adjusted_distance", "z_score", "p_value", "q_value", "accepted"],
              [["chr01", "chr02", "0.110000", "0.110000", "-3.0", "0.001", "0.003", True],
               ["chr01", "chr03", "0.140000", "0.140000", "1.0", "0.5", "0.5", False],
               ["chr02", "chr03", "0.150000", "0.150000", "2.0", "0.9", "0.9", False]])
    rows = []
    for c in ("chr01", "chr02"):
        for s in range(0, 1_000_000, 250_000):
            rows.append([c, s, s + 250_000, f"HAP1_{c}", f"HAP2_{c}", "HAP1", "HAP2", c[3:], c[3:], 1000, 900,
                         "0.900000", f"{0.004 + s / 1e9:.6f}"])
    write_tsv(os.path.join(d, "windowed", "windowed_all.tsv"),
              ["group", "win_start", "win_end", "unit_a", "unit_b", "hap_a", "hap_b", "chrom_a", "chrom_b",
               "kmers_a", "shared", "containment", "distance"], rows)


class TestPlots(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="ploidyspec_plots_")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_figures_from_tables(self):
        d = os.path.join(self.tmp, "sp")
        make_species(d)
        drawn = species_plots(d)
        want = {"matrix/whole_chrom_distance_heatmap.png", "matrix/whole_chrom_distance_heatmap_contrast.png",
                "matrix/k_resolution_diagnostic.png", "homeologs/homeolog_pairs.png",
                "homeologs/homeolog_pairs_reordered_heatmap.png", "windowed/windowed_chr01.png",
                "windowed/windowed_chr01_heatmap.png", "windowed/windowed_chr02.png",
                "windowed/windowed_chr02_heatmap.png", "windowed/windowed_genome_overview.png",
                "windowed/windowed_genome_overview_heatmap.png"}
        self.assertEqual(set(drawn), want)
        for p in want:
            self.assertGreater(os.path.getsize(os.path.join(d, p)), 1000, p)

    def test_same_tables_same_files(self):
        # the same name: one figure's title carries the species directory's name
        a, b = os.path.join(self.tmp, "a", "sp"), os.path.join(self.tmp, "b", "sp")
        make_species(a)
        make_species(b)
        drawn = species_plots(a)
        self.assertEqual(drawn, species_plots(b))
        for p in drawn:
            with open(os.path.join(a, p), "rb") as f, open(os.path.join(b, p), "rb") as g:
                self.assertEqual(f.read(), g.read(), p)

    def test_old_format_windowed_table_skipped(self):
        # ddHypPerf1, drIngLaur1, drUrtDioi1, lpTriTurg1_B: homeolog tracks from before
        # 2026-10-07 (jaccard_distance) stopped every figure after them; now they are
        # skipped and the rest is drawn
        d = os.path.join(self.tmp, "sp")
        make_species(d)
        write_tsv(os.path.join(d, "homeologs", "windowed_homeologs_all.tsv"),
                  ["group", "win_start", "win_end", "unit_a", "unit_b", "hap_a", "hap_b", "chrom_a", "chrom_b",
                   "kmers_a", "kmers_b", "shared", "union", "jaccard_distance"],
                  [["chr01xchr02", 1, 250_000, "HAP1_chr01", "HAP1_chr02", "HAP1", "HAP1", 1, 2,
                    1000, 1000, 500, 1500, "0.666667"]])
        drawn = species_plots(d)
        self.assertIn("windowed/windowed_genome_overview.png", drawn)
        self.assertFalse(any(p.startswith("homeologs/windowed_") for p in drawn))

    def test_nothing_to_draw(self):
        os.makedirs(os.path.join(self.tmp, "empty"))
        self.assertEqual(species_plots(os.path.join(self.tmp, "empty")), [])

    def test_command_line(self):
        d = os.path.join(self.tmp, "sp")
        make_species(d)
        main(["--outdir", d])
        self.assertTrue(os.path.exists(os.path.join(d, "windowed", "windowed_genome_overview.png")))
        with self.assertRaises(SystemExit):
            main([])


if __name__ == "__main__":
    unittest.main()

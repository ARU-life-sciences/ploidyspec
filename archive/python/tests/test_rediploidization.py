import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ploidyspec.fusions import (
    containment_components,
    fusion_row,
    lineage_divergence,
    long_copy_outliers,
    robust_background,
    sibling_excess,
)
from ploidyspec.ibd import ibd_corrected_split, ibd_corrected_te_split, ibd_cut_for, ibd_tracts
from ploidyspec.lineages import (
    chromosome_lineages,
    copy_state,
    crossing_groupings,
    lineage_switches,
    pooled_state,
    split_segments,
    window_split_track,
)
from ploidyspec.rediploidization import load_partition_pairs, reciprocal_matches, summarize

THRESHOLDS = dict(dist_split=1.25, te_split=2.0, window_split=1.25, min_segment_bp=2_000_000)


def unit(uid, hap, chrom, length):
    return dict(unit_id=uid, hap=hap, chrom=chrom, length=str(int(length)))


class TestFusionDetection(unittest.TestCase):
    def test_long_copy_outlier_needs_clear_length_excess(self):
        units = [
            unit("HAP1_chr19", "HAP1", 19, 38e6),
            unit("HAP2_chr19", "HAP2", 19, 40e6),
            unit("HAP3_chr19", "HAP3", 19, 69e6),
            unit("HAP1_chr05", "HAP1", 5, 50e6),
            unit("HAP2_chr05", "HAP2", 5, 52e6),
        ]
        out = [u["unit_id"] for u in long_copy_outliers(units, 1.4)]
        self.assertEqual(out, ["HAP3_chr19"])

    def test_containment_components_picks_only_far_outliers(self):
        background = robust_background([0.06, 0.063, 0.065, 0.07, 0.058, 0.062])
        hits = containment_components({22: 0.45, 5: 0.08, 17: 0.07}, background, 10)
        self.assertEqual([h[0] for h in hits], [22])

    def test_near_zero_background_does_not_promote_shared_repeats(self):
        # random-sequence background: MAD at its floor, shared-TE containment ~0.02
        background = robust_background([0.0, 0.001, 0.0005, 0.0, 0.001])
        hits = containment_components({4: 0.58, 1: 0.029, 7: 0.021}, background, 10)
        self.assertEqual([h[0] for h in hits], [4])

    def test_fusion_requires_partner_missing_from_haplotype(self):
        hits = [(22, 0.45, 40.0)]
        absorbed = fusion_row("HAP3_chr19", "HAP3", 69e6, "placed_long_copy", 19, hits,
                              {19: {"HAP1", "HAP3"}, 22: {"HAP1"}}, 23)
        self.assertEqual(absorbed["status"], "fusion")
        self.assertEqual(absorbed["components"], "chr19+chr22")
        duplicated = fusion_row("HAP3_chr19", "HAP3", 69e6, "placed_long_copy", 19, hits,
                                {19: {"HAP1", "HAP3"}, 22: {"HAP1", "HAP3"}}, 23)
        self.assertEqual(duplicated["status"], "candidate_partner_present")

    def test_orphan_with_two_components_is_a_fusion(self):
        hits = [(4, 0.5, 30.0), (15, 0.48, 29.0)]
        row = fusion_row("Sy_Chr04_15_M2", "HAP2", 59e6, "unplaced_scaffold", None, hits,
                         {4: {"HAP1"}, 15: {"HAP1"}}, 23)
        self.assertEqual((row["components"], row["status"]), ("chr04+chr15", "fusion"))

    def test_lineage_divergence_orders_by_containment(self):
        self.assertAlmostEqual(lineage_divergence(1.0, 23), 0.0)
        self.assertGreater(lineage_divergence(0.29, 23), lineage_divergence(0.71, 23))

    def test_orphan_with_one_component_is_not_a_fusion(self):
        row = fusion_row("scaffold_7", "HAP1", 5e6, "unplaced_scaffold", None,
                         [(4, 0.3, 15.0)], {4: {"HAP2"}}, 23)
        self.assertEqual(row["status"], "no_fusion_signal")


class TestSiblingExcess(unittest.TestCase):
    """drMyrSpic1-like: HAP1_chr13 is a full copy, HAP2_chr13 a fragment, and
    both share ancient-homeolog k-mers with chr03 at the same per-k-mer rate.
    SchCurv1-like: HAP3_chr19 carries chr22, its sibling HAP1_chr19 does not."""

    @staticmethod
    def counts(kmers, shared):
        out = {}
        for (a, b), s in shared.items():
            out[(a, b)] = (s, kmers[a], kmers[b], 23)
            out[(b, a)] = (s, kmers[b], kmers[a], 23)
        return out

    def setUp(self):
        self.units = [unit("HAP1_chr13", "HAP1", 13, 36e6), unit("HAP2_chr13", "HAP2", 13, 15e6),
                      unit("HAP1_chr03", "HAP1", 3, 48e6), unit("HAP2_chr03", "HAP2", 3, 43e6),
                      unit("HAP1_chr19", "HAP1", 19, 40e6), unit("HAP3_chr19", "HAP3", 19, 69e6),
                      unit("HAP1_chr22", "HAP1", 22, 30e6)]
        kmers = {"HAP1_chr13": 24_000_000, "HAP2_chr13": 14_000_000, "HAP1_chr03": 26_000_000,
                 "HAP2_chr03": 25_000_000, "HAP1_chr19": 25_000_000, "HAP3_chr19": 45_000_000,
                 "HAP1_chr22": 20_000_000}
        self.c = self.counts(kmers, {
            ("HAP1_chr13", "HAP1_chr03"): 5_300_000, ("HAP1_chr13", "HAP2_chr03"): 5_200_000,
            ("HAP2_chr13", "HAP1_chr03"): 3_500_000, ("HAP2_chr13", "HAP2_chr03"): 3_400_000,
            ("HAP3_chr19", "HAP1_chr22"): 10_000_000, ("HAP1_chr19", "HAP1_chr22"): 1_700_000,
        })

    def test_homeolog_shared_with_fragment_sibling_is_not_enriched(self):
        u = self.units[0]
        self.assertLess(sibling_excess(self.units, self.c, u, 3), 1.5)

    def test_fused_partner_is_enriched_over_unfused_sibling(self):
        u = self.units[5]
        self.assertGreater(sibling_excess(self.units, self.c, u, 22), 2.5)

    def test_no_sibling_gives_none(self):
        u = self.units[6]
        self.assertIsNone(sibling_excess(self.units, self.c, u, 19))


class TestPartitionPairs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        os.makedirs(os.path.join(self.tmp, "structure"))
        os.makedirs(os.path.join(self.tmp, "homeologs"))
        # two groups {1,2,3} / {4,5,6}; 1<->4, 2<->5, 3<->6 closest across groups
        close = {(1, 4), (2, 5), (3, 6)}
        with open(os.path.join(self.tmp, "homeologs", "homeolog_candidates_ranked.tsv"), "w") as f:
            f.write("chrom_a\tchrom_b\tdistance\tz_score\tp_value\tq_value\taccepted\n")
            for a in range(1, 7):
                for b in range(a + 1, 7):
                    d = 0.05 if (a, b) in close else 0.07
                    f.write(f"chr{a:02d}\tchr{b:02d}\t{d}\t0\t1\t1\tFalse\n")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write_partition(self, sizes, z, groups):
        with open(os.path.join(self.tmp, "structure", "genome_partition.tsv"), "w") as f:
            f.write("species\tk\tgroup_sizes\tseparation_ratio\tnull_mean_ratio\tz_score\tgroups\n")
            f.write(f"sp\t2\t{sizes}\t1.2\t1.0\t{z}\t{groups}\n")

    def test_balanced_significant_partition_pairs_reciprocal_matches(self):
        self.write_partition("3,3", 12.0, "chr01,chr02,chr03 | chr04,chr05,chr06")
        pairs, z = load_partition_pairs(self.tmp, 10.0)
        self.assertEqual(z, 12.0)
        self.assertEqual(pairs, {1: 4, 4: 1, 2: 5, 5: 2, 3: 6, 6: 3})

    def test_weak_partition_is_ignored(self):
        self.write_partition("3,3", 5.0, "chr01,chr02,chr03 | chr04,chr05,chr06")
        self.assertEqual(load_partition_pairs(self.tmp, 10.0), ({}, None))

    def test_one_pair_versus_rest_is_not_two_subgenomes(self):
        self.write_partition("1,5", 12.0, "chr01 | chr02,chr03,chr04,chr05,chr06")
        self.assertEqual(load_partition_pairs(self.tmp, 10.0), ({}, None))

    def test_non_reciprocal_matches_are_left_unpaired(self):
        d = {(1, 3): 0.05, (2, 3): 0.04, (1, 4): 0.06, (2, 4): 0.07}
        d.update({(b, a): v for (a, b), v in d.items()})
        self.assertEqual(reciprocal_matches([1, 2], [3, 4], d), {2: 3, 3: 2})


class TestSplitSegments(unittest.TestCase):
    def track(self, pattern, win=250_000):
        return [(i * win + 1, (i + 1) * win, 2.0 if c == "#" else 1.0)
                for i, c in enumerate(pattern)]

    def test_bridges_single_window_gap_and_drops_short_runs(self):
        segs = split_segments(self.track("####.#####......##"), 1.25, 2_000_000)
        self.assertEqual(segs, [(1, 2_500_000)])

    def test_no_split_windows_gives_no_segments(self):
        self.assertEqual(split_segments(self.track("........"), 1.25, 1), [])

    def test_window_track_uses_bipartition(self):
        # windows along copy A: distance to B (same lineage) 0.1, to C and D 0.5
        windows = {1: (250_000, {"B": 0.1, "C": 0.5, "D": 0.5})}
        (_, _, ratio), = window_split_track(windows, "A", ["A", "B"])
        self.assertAlmostEqual(ratio, 5.0)
        # the same split read from C, a member of the other group
        windows = {1: (250_000, {"D": 0.1, "A": 0.5, "B": 0.5})}
        (_, _, ratio), = window_split_track(windows, "C", ["A", "B"])
        self.assertAlmostEqual(ratio, 5.0)

    def test_lone_copy_has_no_track(self):
        windows = {1: (250_000, {"B": 0.5, "C": 0.5, "D": 0.5})}
        self.assertEqual(window_split_track(windows, "A", ["A"]), [])


class TestWindowedNull(unittest.TestCase):
    """A windowed split counts only when it beats groupings that cut across it."""

    COPIES = ["A", "B", "C", "D"]

    @staticmethod
    def windows(close_pairs_by_window, n=40, win=250_000):
        """{anchor: {start: (end, {other: d})}}: pairs listed for a window are
        0.01 apart there, every other pair 0.05."""
        out = {a: {} for a in TestWindowedNull.COPIES}
        for i in range(n):
            close = close_pairs_by_window(i)
            for a in TestWindowedNull.COPIES:
                d = {b: (0.01 if {a, b} in close else 0.05) for b in TestWindowedNull.COPIES if b != a}
                out[a][i * win + 1] = ((i + 1) * win, d)
        return out

    def test_crossing_groupings(self):
        self.assertEqual(sorted(map(sorted, crossing_groupings(["A", "B", "C", "D"], ["A", "B"]))),
                         [["A", "C"], ["A", "D"]])
        self.assertEqual(sorted(map(sorted, crossing_groupings(["A", "B", "C", "D"], ["C"]))),
                         [["A"], ["B"], ["D"]])

    def test_regional_split_beats_crossing_groupings(self):
        lineage = [{"A", "B"}, {"C", "D"}]
        real = self.windows(lambda i: lineage if i < 12 else [])
        row = chromosome_lineages(
            [dict(unit_id=u, chrom=1) for u in self.COPIES],
            {(a, b): (0.02 if {a, b} in lineage else 0.022) for a in self.COPIES for b in self.COPIES if a != b},
            {"chr01": real}, {}, THRESHOLDS)[1]
        self.assertEqual(row["extent_raw"], "regional")
        self.assertEqual(row["extent"], "regional")

    def test_segment_matched_by_a_crossing_grouping_is_noise(self):
        lineage = [{"A", "B"}, {"C", "D"}]
        crossing = [{"A", "C"}, {"B", "D"}]
        noisy = self.windows(lambda i: lineage if i < 10 else (crossing if 20 <= i < 30 else []))
        row = chromosome_lineages(
            [dict(unit_id=u, chrom=1) for u in self.COPIES],
            {(a, b): (0.02 if {a, b} in lineage else 0.022) for a in self.COPIES for b in self.COPIES if a != b},
            {"chr01": noisy}, {}, THRESHOLDS)[1]
        self.assertEqual(row["extent_raw"], "regional")
        self.assertEqual(row["extent"], "none")


class TestCopyState(unittest.TestCase):
    def test_fusion_like_whole_chromosome_split_is_resolved(self):
        self.assertEqual(copy_state(4, True, 8.1, 5.6, "whole", THRESHOLDS), "resolved_lineages")

    def test_regional_split_with_te_support_is_partial(self):
        self.assertEqual(copy_state(4, True, 1.21, 3.2, "regional", THRESHOLDS), "partially_resolved")

    def test_single_line_of_evidence_is_candidate(self):
        self.assertEqual(copy_state(4, True, 1.08, 1.17, "regional", THRESHOLDS), "candidate")

    def test_no_evidence_is_tetrasomic_like(self):
        self.assertEqual(copy_state(4, True, 1.05, 0.9, "none", THRESHOLDS), "tetrasomic_like")

    def test_unbalanced_split_is_one_divergent_copy(self):
        self.assertEqual(copy_state(4, False, 3.45, 1.7, "none", THRESHOLDS), "one_divergent_copy")

    def test_one_copy_apart_only_in_a_region_is_tetrasomic_like(self):
        self.assertEqual(copy_state(4, False, 1.1, 1.0, "regional", THRESHOLDS), "tetrasomic_like")

    def test_two_copies_not_assessable(self):
        self.assertEqual(copy_state(2, False, None, None, "", THRESHOLDS), "not_assessable")


class TestPooledState(unittest.TestCase):
    def test_separate_lineages_across_homeologs(self):
        self.assertEqual(pooled_state(True, 3.5, THRESHOLDS), "resolved_lineages")

    def test_interchangeable_copies_across_homeologs(self):
        self.assertEqual(pooled_state(True, 1.05, THRESHOLDS), "tetrasomic_like")

    def test_intermediate_is_candidate(self):
        self.assertEqual(pooled_state(True, 1.6, THRESHOLDS), "candidate")

    def test_one_copy_apart(self):
        self.assertEqual(pooled_state(False, 1.45, THRESHOLDS), "one_divergent_copy")


class TestChromosomeLineages(unittest.TestCase):
    def test_two_lineages_recovered_from_distances(self):
        units = [unit(u, u[:4], 19, 40e6) for u in ("HAP1_chr19", "HAP2_chr19", "HAP3_chr19", "HAP4_chr19")]
        close = {("HAP1_chr19", "HAP2_chr19"), ("HAP3_chr19", "HAP4_chr19")}
        dist = {}
        ids = [u["unit_id"] for u in units]
        for a in ids:
            for b in ids:
                if a != b:
                    dist[(a, b)] = 0.006 if (a, b) in close or (b, a) in close else 0.054
        row = chromosome_lineages(units, dist, {}, {}, THRESHOLDS)[19]
        self.assertTrue(row["balanced"])
        self.assertAlmostEqual(row["dist_split"], 9.0)
        self.assertEqual({row["group_a"], row["group_b"]},
                         {"HAP1_chr19,HAP2_chr19", "HAP3_chr19,HAP4_chr19"})


class TestSummary(unittest.TestCase):
    def test_counts_states_and_fusions(self):
        rows = [
            dict(copy_state="tetrasomic_like", ancient_state="paired", distance_ratio="7.59"),
            dict(copy_state="fusion_lineages", ancient_state="fusion_partner", distance_ratio="3.27"),
        ]
        summary = {r["metric"]: r["value"] for r in summarize(rows, [dict(status="fusion", components="chr19+chr22"),
                                                         dict(status="fusion", components="chr19+chr22")])}
        self.assertEqual(summary["copy_state:fusion_lineages"], 1)
        self.assertEqual(summary["n_distinct_fusions"], 1)
        self.assertEqual(summary["n_fused_scaffolds"], 2)
        self.assertEqual(summary["ancient_paired_chromosomes"], 1)


class TestLineageSwitches(unittest.TestCase):
    """AAB: HAP1 chr01 is A to the middle, B after it."""

    def build(self, switch=True):
        from collections import defaultdict
        units = [dict(unit_id=u, chrom=1) for u in ("HAP1_chr01", "HAP2_chr01", "HAP1B_chr01")]
        units += [dict(unit_id=u, chrom=2) for u in ("HAP1_chr02", "HAP2_chr02", "HAP1B_chr02")]
        W = 250_000
        windowed = defaultdict(dict)
        for c in (1, 2):
            for anchor in (f"HAP1_chr{c:02d}", f"HAP2_chr{c:02d}", f"HAP1B_chr{c:02d}"):
                wins = {}
                for i in range(40):
                    a1, a2, b = f"HAP1_chr{c:02d}", f"HAP2_chr{c:02d}", f"HAP1B_chr{c:02d}"
                    hap1_is_b = switch and c == 1 and i >= 20
                    d = {}
                    for other in (a1, a2, b):
                        if other == anchor:
                            continue
                        lineage = lambda u: "B" if u == b or (u == a1 and hap1_is_b) else "A"  # noqa: E731
                        d[other] = 0.003 if lineage(anchor) == lineage(other) else 0.016
                    wins[i * W + 1] = ((i + 1) * W, d)
                windowed[f"chr{c:02d}"][anchor] = wins
        return units, windowed

    def test_a_copy_switching_lineage_is_reported(self):
        units, windowed = self.build()
        sw = lineage_switches(units, {}, windowed, 2_000_000)
        self.assertEqual(set(sw), {1})
        self.assertIn("HAP1:0.0-5.0Mb~HAP2;5.0-10.0Mb~HAP1B", sw[1])

    def test_no_switch_no_report(self):
        units, windowed = self.build(switch=False)
        self.assertEqual(lineage_switches(units, {}, windowed, 2_000_000), {})


if __name__ == "__main__":
    unittest.main()


IBD_COPIES = ["A", "B", "C", "D"]


class TestIBDMask(unittest.TestCase):
    """Recent identity by descent (two copies near-identical over a stretch, e.g.
    after selfing) zeroes the within-group distance, so cross/within soars with no
    divergence between the groups: the ddLepDrab1 chr09 regional split."""

    COPIES = IBD_COPIES
    UNITS = [dict(unit_id=u, chrom=1) for u in IBD_COPIES]
    # whole-chromosome: the IBD pairs come out a little closer, so the
    # bipartition is A,B | C,D
    DIST = {(a, b): (0.008 if {a, b} in ({"A", "B"}, {"C", "D"}) else 0.01)
            for a in IBD_COPIES for b in IBD_COPIES if a != b}

    IBD = (0.0025, 0.01)  # (cut, allelic level)

    def windows(self, d_close, n=40, close=(0, 12), d_cross=0.01):
        """A-B and C-D at d_close over windows close[0]..close[1]-1 (as in
        ddLepDrab1 chr09, where HAP1-HAP2 and HAP3-HAP4 IBD tracts overlap),
        every other pair d_cross (default 0.01, the ordinary allelic level)."""
        out = {a: {} for a in self.COPIES}
        for i in range(n):
            for a in self.COPIES:
                d = {}
                for b in self.COPIES:
                    if b == a:
                        continue
                    pair_close = {a, b} in ({"A", "B"}, {"C", "D"}) and close[0] <= i < close[1]
                    within = {a, b} in ({"A", "B"}, {"C", "D"})
                    d[b] = d_close if pair_close else (0.01 if within else d_cross)
                out[a][i * 250_000 + 1] = ((i + 1) * 250_000, d)
        return {"chr01": out}

    def lineages(self, windowed, ibd, dist=None):
        return chromosome_lineages(self.UNITS, dist or self.DIST, windowed, {}, THRESHOLDS, ibd)[1]

    def test_track_floors_near_identical_own_group_window(self):
        masked = set()
        windows = {1: (250_000, {"B": 0.0001, "C": 0.01, "D": 0.01})}
        (_, _, ratio), = window_split_track(windows, "A", ["A", "B"], self.IBD, masked)
        self.assertAlmostEqual(ratio, 1.0)  # the other group is at the allelic level
        self.assertEqual(masked, {1})
        (_, _, ratio), = window_split_track(windows, "A", ["A", "B"])
        self.assertGreater(ratio, 50)

    def test_ibd_tract_fakes_a_regional_split_without_the_mask(self):
        row = self.lineages(self.windows(0.0001), None)
        self.assertEqual(row["extent_raw"], "regional")
        self.assertEqual(row["ibd_segments"], "")

    def test_mask_removes_the_ibd_split_and_reports_it(self):
        row = self.lineages(self.windows(0.0001), self.IBD)
        self.assertEqual(row["extent_raw"], "none")
        self.assertEqual(row["segments"], "")
        self.assertTrue(row["ibd_segments"])
        self.assertGreater(row["ibd_window_frac"], 0.2)

    def test_mask_keeps_a_divergence_split(self):
        # A-B and C-D at 0.002: lineages closer than background but well above
        # the IBD cut -- a real 2:2 split must survive the mask
        row = self.lineages(self.windows(0.002), (0.0005, 0.01))
        self.assertEqual(row["extent_raw"], "regional")
        self.assertEqual(row["ibd_segments"], "")

    def test_internally_identical_lineages_stay_split(self):
        # each lineage near-identical within (0.0001) along the whole chromosome,
        # the two lineages 0.05 apart -- 5x the allelic level (SchCurv1 chr19)
        w = self.windows(0.0001, close=(0, 40), d_cross=0.05)
        dist = {(a, b): (0.001 if {a, b} in ({"A", "B"}, {"C", "D"}) else 0.05)
                for a in IBD_COPIES for b in IBD_COPIES if a != b}
        row = self.lineages(w, self.IBD, dist)
        self.assertEqual(row["extent_raw"], "whole")
        self.assertEqual(row["ibd_segments"], "")
        self.assertGreater(row["dist_split"], 2.5)  # the resolved bar reads the k-mer ratio
        self.assertEqual(copy_state(4, True, row["dist_split"], None, row["extent_raw"], THRESHOLDS,
                                    row["dist_split_ibd"]), "resolved_lineages")

    def test_ibd_inflated_whole_chromosome_split_is_scaled_down(self):
        # the IBD pairs read 0.008 vs 0.01 whole-chromosome (dist_split 1.25);
        # floored, the windows show no excess, so the k-mer ratio is scaled down
        row = self.lineages(self.windows(0.0001), self.IBD)
        self.assertAlmostEqual(row["dist_split"], 1.25)
        self.assertLess(row["dist_split_ibd"], 1.25)
        # no line of evidence left: tetrasomic_like, not candidate
        self.assertEqual(copy_state(4, True, row["dist_split"], None, row["extent"] or "none", THRESHOLDS,
                                    row["dist_split_ibd"]), "tetrasomic_like")

    def test_ibd_between_two_of_four_copies_is_still_corrected(self):
        # only A-B near-identical (over half the chromosome): C and D, half the
        # copies, have no floored window, so the median copy reads no IBD; the
        # fraction is the mean over copies and the split is still corrected
        out = self.windows(0.01)["chr01"]
        for i in range(20):
            out["A"][i * 250_000 + 1][1]["B"] = out["B"][i * 250_000 + 1][1]["A"] = 0.0001
        dist = dict(self.DIST)
        dist[("A", "B")] = dist[("B", "A")] = 0.005
        dist[("C", "D")] = dist[("D", "C")] = 0.01
        row = self.lineages({"chr01": out}, self.IBD, dist)
        self.assertAlmostEqual(row["ibd_window_frac"], 0.25)
        self.assertGreater(row["dist_split"], 1.25)
        self.assertLess(row["dist_split_ibd"], 1.25)

    def test_correction_capped_by_the_floored_windowed_ratio(self):
        # tract edges: windows half inside a tract (0.005) sit between the cut and
        # the allelic level and are not floored. Per copy over 10 windows: cross
        # 10 x 0.01 = 0.1, raw within 2 x 0.01 + 2 x 0.005 + 6 x 0.0001 = 0.0306,
        # floored within 0.09. A k-mer ratio overstating the windows (5.0 against
        # cross/raw 3.27) scales to 5.0 x 0.0306 / 0.09 = 1.70, a fake split; the
        # floored windowed ratio 0.1 / 0.09 = 1.11 caps it
        w = {a: {} for a in self.COPIES}
        for i in range(10):
            for a in self.COPIES:
                w[a][i * 250_000 + 1] = ((i + 1) * 250_000, {
                    b: ((0.0001 if 2 <= i < 8 else 0.005 if i in (1, 8) else 0.01)
                        if {a, b} in ({"A", "B"}, {"C", "D"}) else 0.01)
                    for b in self.COPIES if b != a})
        self.assertAlmostEqual(ibd_corrected_split(5.0, w, ["A", "B"], self.IBD), 0.1 / 0.09)
        self.assertAlmostEqual(ibd_corrected_split(3.0, w, ["A", "B"], self.IBD), 3.0 * 0.0306 / 0.09)
        # no window floored: the k-mer ratio is returned as it is
        self.assertEqual(ibd_corrected_split(1.4, self.windows(0.01)["chr01"], ["A", "B"], self.IBD), 1.4)

    def test_ibd_inflated_te_split_is_scaled_down(self):
        # IBD copies share their TE insertions: a TE split_ratio of 2.2 with A-B and
        # C-D near-identical over 12 of 40 windows is scaled by unfloored / floored
        # within distance, (28 x 0.01 + 12 x 0.0001) / 0.4 per copy
        w = self.windows(0.0001)["chr01"]
        got = ibd_corrected_te_split(2.2, w, ["A", "B"], self.IBD)
        self.assertAlmostEqual(got, 2.2 * (28 * 0.01 + 12 * 0.0001) / 0.4)
        self.assertLess(got, THRESHOLDS["te_split"])
        self.assertEqual(ibd_corrected_te_split(2.2, self.windows(0.01)["chr01"], ["A", "B"], self.IBD), 2.2)
        row = chromosome_lineages(self.UNITS, self.DIST, {"chr01": w}, {"chr01": 2.2}, THRESHOLDS, self.IBD,
                                  {"chr01": ["A", "B"]})[1]
        self.assertAlmostEqual(row["te_split_ibd"], got)
        # the TE line no longer counts: tetrasomic_like, not candidate
        self.assertEqual(copy_state(4, True, 1.0, 2.2, "none", THRESHOLDS), "candidate")
        self.assertEqual(copy_state(4, True, 1.0, 2.2, "none", THRESHOLDS, None, got), "tetrasomic_like")

    def test_cut_is_relative_to_the_allelic_level(self):
        w = self.windows(0.0001)
        cut, level = ibd_cut_for(w, 0.25)
        self.assertAlmostEqual(cut, 0.0025)
        self.assertAlmostEqual(level, 0.01)
        self.assertIsNone(ibd_cut_for(w, 0))
        flat = {"chr01": {"A": {1: (250_000, {"B": 0.0})}, "B": {1: (250_000, {"A": 0.0})}}}
        self.assertIsNone(ibd_cut_for(flat, 0.25))  # copies identical genome-wide: no mask

    def test_tracts_bridge_one_window_and_drop_short_runs(self):
        wins = {}
        pattern = "....IIIIIIII.IIII......II...."  # I = near-identical A-B window
        for i, c in enumerate(pattern):
            wins[i * 250_000 + 1] = ((i + 1) * 250_000, {"B": 0.0001 if c == "I" else 0.01})
        tracts = ibd_tracts({"chr01": {"A": wins}}, 0.0025, 1_000_000)
        self.assertEqual([(t["start"], t["end"]) for t in tracts], [(1_000_001, 4_250_000)])
        self.assertEqual(tracts[0]["n_windows"], 12)

    def test_summary_reports_masked_chromosomes(self):
        rows = [dict(chrom="chr01", copy_state="tetrasomic_like", ancient_state="unpaired",
                     outlier_hap="", split_segments_ibd="HAP3:1.0-6.0Mb", distance_ratio="")]
        out = {r["metric"]: r["value"] for r in summarize(
            rows, [], ibd=dict(cut=0.0025, copy_frac=0.08, n_tracts=3))}
        self.assertEqual(out["ibd_masked_split_list"], "chr01")
        self.assertEqual(out["ibd_tracts"], 3)

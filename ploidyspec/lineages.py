"""
Lineage structure within each chromosome number (rediploidization, line 2;
>= 3 copies): copies split into two groups by whole-chromosome distance (same
bipartition as te_marker_fraction_by_lineage.tsv), read three ways --
whole-chromosome distance split, TE-marker split (if te-markers has run), and
*where* along the chromosome the split holds, from the windowed track (whole
chromosome vs one region, e.g. SchCurv1 chr19 vs chr17) -- and combined into a
copy_state per chromosome. Also lineage switches along a chromosome.
Recent identity by descent is masked out of all three (ibd.py).
"""

import csv
import itertools
import os
import statistics
from collections import defaultdict

from .common import subgenomes_dir, window_rows, windowed_dir
from .ibd import ibd_corrected_te_split, ibd_corrected_split
from .subgenome_report import bipartition_by_distance

DEFAULT_DIST_SPLIT = 1.25
DEFAULT_TE_SPLIT = 2.0
DEFAULT_WINDOW_SPLIT = 1.25
DEFAULT_MIN_SEGMENT_BP = 2_000_000


# --- lineage structure along each chromosome ---------------------------------


def load_windowed(outdir):
    """{chrom_label: {anchor_unit: {win_start: (win_end, {other_unit: distance})}}}
    -- each copy's windows along its own coordinates, with the distance of each
    window to every other copy (see windowed.py)."""
    path = os.path.join(windowed_dir(outdir), "windowed_all.tsv")
    out = defaultdict(lambda: defaultdict(dict))
    if not os.path.exists(path):
        return out
    for r, d in window_rows(path):
        # older runs wrote a bare `chrom` number instead of the `group` label
        label = r["group"] if "group" in r else f"chr{int(r['chrom']):02d}"
        entry = out[label][r["unit_a"]].setdefault(int(r["win_start"]), (int(r["win_end"]), {}))
        entry[1][r["unit_b"]] = d
    return out


def window_split_track(windows, anchor, group_a, ibd=None, masked=None):
    """[(start, end, cross/within ratio)] along one anchor copy, for a fixed
    bipartition: mean distance from the anchor's window to the other group's
    copies over mean distance to its own group's other copies. Empty when the
    anchor has no other copy in its own group (the lone copy of a 1-vs-rest
    split).

    ibd = (cut, level): in a window where the anchor is near-identical (< cut) to a
    copy of its own group, the within-group distance is floored at the genome's
    allelic level. Recent identity by descent drives the within distance towards
    zero, so cross/within soars with no divergence between the groups
    (ddLepDrab1 chr09: HAP3-HAP4 ~0.0001 over 5 Mb read as a regional split);
    floored, the ratio asks whether the other group is further than ordinary
    alleles, which real lineages are even when each is internally near-identical
    (SchCurv1 chr19). Floored window starts are added to `masked`."""
    own = set(group_a) if anchor in group_a else None
    track = []
    for start in sorted(windows):
        end, dists = windows[start]
        if own is None:
            own_group = {u for u in dists} - set(group_a)
        else:
            own_group = own
        within = [d for u, d in dists.items() if u in own_group and u != anchor]
        cross = [d for u, d in dists.items() if u not in own_group]
        if within and cross:
            w = statistics.mean(within)
            if ibd and min(within) < ibd[0]:
                if masked is not None:
                    masked.add(start)
                w = max(w, ibd[1])
            track.append((start, end, statistics.mean(cross) / w if w > 0 else float("inf")))
    return track


def split_segments(track, threshold, min_segment_bp, max_gap=1):
    """Contiguous runs of split windows (ratio >= threshold), bridging gaps of up
    to max_gap windows, kept if >= min_segment_bp long. Returns [(start, end)]."""
    segments = []
    run_start = run_end = None
    gap = 0
    for start, end, ratio in track:
        if ratio >= threshold:
            if run_start is None:
                run_start = start
            run_end = end
            gap = 0
        elif run_start is not None:
            gap += 1
            if gap > max_gap:
                segments.append((run_start, run_end))
                run_start = None
                gap = 0
    if run_start is not None:
        segments.append((run_start, run_end))
    return [(s, e) for s, e in segments if e - s + 1 >= min_segment_bp]


def load_te_split(outdir):
    path = os.path.join(subgenomes_dir(outdir), "te_marker_fraction_by_lineage.tsv")
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        return {
            r["chrom"]: float(r["split_ratio"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["split_ratio"]
        }


def load_te_groups(outdir):
    """{chrom label: group_a units} of the TE-marker split (its own bipartition)."""
    path = os.path.join(subgenomes_dir(outdir), "te_marker_fraction_by_lineage.tsv")
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        return {r["chrom"]: r["group_a"].split(",") for r in csv.DictReader(f, delimiter="\t")
                if r.get("split_ratio") and r.get("group_a")}


def copy_state(n_copies, balanced, dist_split, te_split, extent, thresholds, dist_split_ibd=None,
               te_split_ibd=None):
    """
    Within-chromosome-number state, from the three lineage readings.
    resolved_lineages: balanced split, strong whole-chromosome distance split, and
      the split holds along most of the chromosome (e.g. SchCurv1 chr19).
    partially_resolved: >=2 of {distance split, TE split, windowed segment}
      (e.g. SchCurv1 chr17 -- regional split, strong TE signal).
    candidate: exactly one line of evidence.
    one_divergent_copy: the split isolates one copy from the rest. Either one
      odd haplotype (assembly quality -- check whether the same haplotype recurs,
      see most_frequent_outlier_hap) or a genuinely divergent genome copy (AAAB-
      like; every split of a triploid looks like this). Not two lineages.
      Needs chromosome-wide evidence (distance or TE split): a windowed segment
      alone isolating one copy is ordinary haplotype structure in a polysomic
      genome -- one of four copies carrying a divergent block somewhere
      (drLytSali1, tetrasomic by classical genetics, had 12/15 chromosomes
      called one_divergent_copy on regional segments alone).
    dist_split_ibd: dist_split with recent identity by descent taken out
    (ibd_corrected_split); when given, it decides the distance-split evidence.
    te_split_ibd: likewise for the TE split (ibd_corrected_te_split).
    """
    if n_copies < 3:
        return "not_assessable"
    evidence = dist_split if dist_split_ibd is None else dist_split_ibd
    support = [
        evidence is not None and evidence >= thresholds["dist_split"],
        (te_split if te_split_ibd is None else te_split_ibd) is not None
        and (te_split if te_split_ibd is None else te_split_ibd) >= thresholds["te_split"],
        extent in ("whole", "regional"),
    ]
    if not balanced:
        return "one_divergent_copy" if support[0] or support[1] else "tetrasomic_like"
    if dist_split is not None and dist_split >= 2 * thresholds["dist_split"] and extent == "whole":
        return "resolved_lineages"
    n = sum(support)
    return {0: "tetrasomic_like", 1: "candidate"}.get(n, "partially_resolved")


def split_lineages(ids, dist):
    """2-way split of copies by whole-chromosome distance. Returns
    (group_a, group_b, balanced, dist_split) or None when < 3 copies. dist_split
    is mean cross-group / mean within-group distance; balanced = both groups
    have >= 2 copies (a 1-vs-rest split isolates one odd copy, not a lineage)."""
    split = bipartition_by_distance(sorted(ids), dist)
    if not split:
        return None
    ga, gb = split
    within = [dist[(x, y)] for g in (ga, gb) for i, x in enumerate(g) for y in g[i + 1 :]]
    cross = [dist[(x, y)] for x in ga for y in gb]
    ratio = None
    if within and statistics.mean(within) > 0:
        ratio = statistics.mean(cross) / statistics.mean(within)
    return ga, gb, min(len(ga), len(gb)) >= 2, ratio


def pooled_state(balanced, dist_split, thresholds):
    """
    State for a homeolog-pooled group: the copies of two chromosome numbers that
    the homeologs stage paired, read as one group. This is how a two-haplotype
    assembly of a tetraploid is assessed -- each number has only 2 copies, but a
    number plus its homeolog has 4. Only whole-chromosome distance is available
    across different numbers (windowed and TE-marker tracks compare same-number
    copies), so one line of evidence decides:
    resolved_lineages: the two numbers' copies form separate lineages,
      dist_split >= 2x threshold (allopolyploid subgenomes, or a long-diploidized
      autopolyploid).
    candidate: dist_split between 1x and 2x threshold.
    tetrasomic_like: the homeolog is as close as the same-number copy --
      the copies are interchangeable across the two numbers.
    """
    if dist_split is None:
        return "not_assessable"
    t = thresholds["dist_split"]
    if not balanced:
        return "one_divergent_copy" if dist_split >= t else "tetrasomic_like"
    if dist_split >= 2 * t:
        return "resolved_lineages"
    return "candidate" if dist_split >= t else "tetrasomic_like"


WINDOW_NULL_QUANTILE = 0.95


def windowed_reading(windows_by_anchor, group_a, thresholds, ibd=None):
    """The windowed split for one grouping of a chromosome's copies, read along
    every copy that has another copy in its own group. Returns the median copy's
    (covered fraction, split-window fraction, anchor, segments, IBD segments,
    IBD window fraction), with the split-window fraction as the median over
    copies, or None if no copy has a track. IBD segments are the split segments
    the unfloored track would have called that lie mostly (>= half their
    windows) in IBD-floored windows and are mostly not split once floored --
    reported, not counted. The IBD window fraction is the mean over copies:
    IBD between two of four copies leaves the median copy unfloored."""
    reads = []
    t, min_bp = thresholds["window_split"], thresholds["min_segment_bp"]
    for anchor, windows in sorted(windows_by_anchor.items()):
        masked = set()
        track = window_split_track(windows, anchor, group_a, ibd, masked)
        if not track:
            continue
        n_split = sum(1 for _, _, r in track if r >= t)
        segs = split_segments(track, t, min_bp)
        span = track[-1][1] - track[0][0] + 1
        covered = sum(e - s + 1 for s, e in segs) / span
        ibd_segs = []
        if masked:
            # split without the floor, mostly in floored windows, and mostly not
            # split with it: the segments IBD made
            split_now = {w for w, _, r in track if r >= t}
            starts = [w for w, _, _ in track]
            for s, e in split_segments(window_split_track(windows, anchor, group_a), t, min_bp):
                inside = [w for w in starts if s <= w <= e]
                if (inside and sum(w in masked for w in inside) >= len(inside) / 2
                        and sum(w in split_now for w in inside) < len(inside) / 2):
                    ibd_segs.append((s, e))
        reads.append((covered, n_split / len(track), anchor, segs, ibd_segs, len(masked) / len(track)))
    if not reads:
        return None
    # the median anchor: a real lineage split is seen from every copy
    covered, _, anchor, segs, ibd_segs, _ = sorted(reads, key=lambda r: r[:3])[(len(reads) - 1) // 2]
    return (covered, statistics.median(r[1] for r in reads), anchor, segs, ibd_segs,
            statistics.mean(r[5] for r in reads))


def crossing_groupings(ids, group_a):
    """Alternative groupings of the same copies that cut across group_a, for the
    windowed null. A balanced split is compared with the other balanced splits;
    a split isolating one copy, with the splits isolating each other copy.
    Groupings that keep the observed groups together would inherit a real
    split's signal (any grouping that keeps a tight pair together looks split)."""
    ids = sorted(ids)
    small = group_a if len(group_a) <= len(ids) - len(group_a) else [x for x in ids if x not in group_a]
    if len(small) == 1:
        return [[x] for x in ids if x != small[0]]
    out = []
    for g in itertools.combinations(ids, len(small)):
        g = list(g)
        if set(g) in (set(small), set(ids) - set(small)) or ids[0] not in g:
            continue
        out.append(g)
    return out


SWITCH_CONTRAST = 2.5  # in each run, the other lineage this much further than the run's neighbour
SWITCH_MIN_FRAC = 0.1  # each run covers at least this share of the chromosome
SWITCH_LINEAGE_LEVEL = 3.0  # the far copy at least this x the genome's allelic level
MAX_SWITCH_GAP = 2


def lineage_switches(units, dist, windowed, min_bp):
    """
    {chrom: "HAP1:0.0-39.8Mb~HAP2|40.0-81.4Mb~HAP1B"} for copies that are one
    lineage's sequence along part of their length and another's along the rest.

    The homeologous-exchange readout (residual.py) compares different chromosome
    numbers; when the subgenome copies share a number (an AAB or AABB assembly
    with the sets under one number) an exchange shows instead here. icStrMela3
    HAP1 chr09 is closest to the other A copy (HAP2) over 0-40 Mb (0.004 vs
    0.015 to B) and to the B copy (HAP1B) over 40-81 Mb (0.004 vs 0.018 to
    HAP2): AAB reads ABB there. Along a copy, runs of one nearest other copy
    (gaps of MAX_SWITCH_GAP windows bridged) are kept when they cover
    >= SWITCH_MIN_FRAC of the chromosome and min_bp; two consecutive runs with
    different neighbours X then Y are a switch when, over the first, the copy is
    >= SWITCH_CONTRAST x closer to X than to Y (median over windows) and over
    the second the reverse. In a polysomic genome the nearest copy changes in
    short blocks between about equally close copies (drAriEdul1, daBudDavi1),
    which neither rule passes. The far copy must also sit at a lineage-level
    distance, >= SWITCH_LINEAGE_LEVEL x the genome's allelic level (median over
    all windows of the distance to the closest copy): a switch between two
    allelic haplotypes in an autopolyploid is ordinary recombination.
    """
    by_chrom = defaultdict(list)
    for u in units:
        by_chrom[u["chrom"]].append(u["unit_id"])
    # allelic level: per chromosome, the most allelic copy's median distance to
    # its closest copy; median over chromosomes (a divergent extra set's windows,
    # always closest to another lineage, must not raise it: icStrMela3 0.0067
    # over all windows, 0.003 this way)
    per_chrom = []
    for tracks in windowed.values():
        meds = [statistics.median(min(v for u, v in d.items() if u != anchor)
                                  for _, d in wins.values() if len(d) > (anchor in d))
                for anchor, wins in tracks.items() if wins]
        if meds:
            per_chrom.append(min(meds))
    allelic = statistics.median(per_chrom) if per_chrom else 0.0
    out = {}
    for chrom, ids in by_chrom.items():
        if len(ids) < 3:
            continue
        tracks = windowed.get(f"chr{chrom:02d}", {})
        found = []
        for anchor in sorted(ids):
            wins = tracks.get(anchor, {})
            if not wins:
                continue
            labels = []
            for s_ in sorted(wins):
                e, d = wins[s_]
                others = {u: v for u, v in d.items() if u in ids and u != anchor}
                labels.append((s_, e, min(others, key=others.get) if others else None, others))
            span = labels[-1][1] - labels[0][0] + 1
            runs_, i = [], 0
            while i < len(labels):
                lab, first, last, gap, j = labels[i][2], i, i, 0, i + 1
                while j < len(labels) and gap <= MAX_SWITCH_GAP:
                    if labels[j][2] == lab:
                        last, gap = j, 0
                    else:
                        gap += 1
                    j += 1
                length = labels[last][1] - labels[first][0] + 1
                if lab is not None and length >= max(min_bp, SWITCH_MIN_FRAC * span):
                    runs_.append((labels[first][0], labels[last][1], lab, labels[first:last + 1]))
                i = last + 1

            def contrast(run, near, far):
                vals = [w[3][far] / max(w[3][near], 1e-3) for w in run if near in w[3] and far in w[3]]
                return statistics.median(vals) if vals else 0.0

            def far_level(run, far):
                vals = [w[3][far] for w in run if far in w[3]]
                return statistics.median(vals) if vals else 0.0

            switched = any(a[2] != b[2] and contrast(a[3], a[2], b[2]) >= SWITCH_CONTRAST
                           and contrast(b[3], b[2], a[2]) >= SWITCH_CONTRAST
                           and min(far_level(a[3], b[2]), far_level(b[3], a[2]))
                           >= SWITCH_LINEAGE_LEVEL * allelic
                           for a, b in zip(runs_, runs_[1:]))
            if switched:
                found.append(f"{anchor.split('_')[0]}:" + ";".join(
                    f"{s_ / 1e6:.1f}-{e / 1e6:.1f}Mb~{lab.split('_')[0]}" for s_, e, lab, _ in runs_))
        if found:
            out[chrom] = "|".join(found)
    return out


def quantile(values, q):
    v = sorted(values)
    return v[int(q * (len(v) - 1))] if v else 0.0


def format_segments(hap, segments):
    """'HAP1:1.0-5.8Mb;HAP1:9.2-11.0Mb' for [(start, end)] along that copy."""
    return ";".join(f"{hap}:{s / 1e6:.1f}-{e / 1e6:.1f}Mb" for s, e in segments)


def chromosome_lineages(units, dist, windowed, te_split, thresholds, ibd=None, te_groups=None):
    """
    Per chromosome number: the distance split of its copies, the TE split, and
    where along the chromosome the split holds.

    The windowed extent is tested against a null before it counts. Window
    distances carry real noise, so a run of split windows can appear by chance
    (daBudDavi1: single 2-3 Mb segments on chromosomes whose whole-chromosome
    split is ~1.0). The same scan is run for groupings that cut across the
    observed one (crossing_groupings); their covered fractions, pooled over the
    genome, give the species' noise level. A split counts as `whole`/`regional`
    only when its covered fraction exceeds both that null's 95th percentile and
    every crossing grouping of its own chromosome. `extent_raw` keeps the
    untested reading.
    """
    by_chrom = defaultdict(list)
    for u in units:
        by_chrom[u["chrom"]].append(u["unit_id"])
    rows, null = {}, []
    for chrom, ids in sorted(by_chrom.items()):
        label = f"chr{chrom:02d}"
        row = dict(n_copies=len(ids), group_a="", group_b="", dist_split=None,
                   te_split=te_split.get(label), window_split_frac=None,
                   extent="", extent_raw="", segments="", balanced=False,
                   covered=None, own_null=None, ibd_segments="", ibd_window_frac=None,
                   dist_split_ibd=None, te_split_ibd=None)
        split = split_lineages(ids, dist)
        if split:
            ga, gb, balanced, ratio = split
            row.update(group_a=",".join(ga), group_b=",".join(gb), balanced=balanced,
                       dist_split=ratio)
            reading = windowed_reading(windowed.get(label, {}), ga, thresholds, ibd)
            if reading:
                covered, frac, anchor, segs, ibd_segs, ibd_frac = reading
                alts = [windowed_reading(windowed.get(label, {}), g, thresholds, ibd)
                        for g in crossing_groupings(ids, ga)]
                alts = [a[0] for a in alts if a]
                null.extend(alts)
                row.update(window_split_frac=frac, covered=covered, own_null=max(alts, default=0.0),
                           extent_raw="whole" if covered >= 0.5 else ("regional" if segs else "none"))
                hap = anchor.split("_")[0]
                row["segments"] = format_segments(hap, segs)
                row["ibd_segments"] = format_segments(hap, ibd_segs)
                row["ibd_window_frac"] = ibd_frac if ibd else None
                if ibd and ibd_frac and ratio is not None:
                    row["dist_split_ibd"] = ibd_corrected_split(ratio, windowed.get(label, {}), ga, ibd)
                    if row["te_split"] is not None:
                        row["te_split_ibd"] = ibd_corrected_te_split(
                            row["te_split"], windowed.get(label, {}), (te_groups or {}).get(label, ga), ibd)
        rows[chrom] = row
    q = quantile(null, WINDOW_NULL_QUANTILE)
    for row in rows.values():
        row["window_null"] = q
        if row["covered"] is None:
            continue
        passes = row["covered"] > q and row["covered"] > row["own_null"]
        row["extent"] = row["extent_raw"] if passes else "none"
    return rows

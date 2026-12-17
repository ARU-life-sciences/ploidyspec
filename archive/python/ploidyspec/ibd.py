"""
Identity-by-descent mask for the lineage readings (lineages.py). Recent IBD
(selfing, a bottleneck) leaves two copies of a chromosome near-identical over
megabases; their within-group distance goes to ~0 and cross/within soars with no
divergence between the groups (ddLepDrab1 chr09). A window where a copy is closer
than --ibd-ratio x the genome's allelic level to a copy of its own group has that
within distance floored at the allelic level; the whole-chromosome distance and
TE splits are scaled down to match. Tracts go to ibd_tracts.tsv. See OUTPUTS.md.
"""

import statistics


# identity by descent: a copy pair is near-identical in a window when its distance
# is below this x the genome's allelic level (median distance from each copy's
# window to its nearest other copy). 0 turns the IBD mask off.
DEFAULT_IBD_RATIO = 0.25
IBD_MIN_SEGMENT_FRAC = 0.5  # an IBD tract: near-identical windows over >= this x --min-segment-bp (1 Mb by default)
MIN_ALLELIC_LEVEL = 1e-4  # below this the copies are near-identical genome-wide: no mask


def allelic_level(windowed):
    """The genome's allelic level: median over every copy's windows of the
    distance to its nearest other copy of the same chromosome number."""
    near = [min(d.values()) for by_anchor in windowed.values() for wins in by_anchor.values()
            for _, d in wins.values() if d]
    return statistics.median(near) if near else None


def ibd_cut_for(windowed, ratio):
    """(cut, allelic level): the distance below which a copy pair counts as
    identical by descent, and the level IBD windows are floored at -- or None
    (mask off: ratio 0, no windowed tracks, or copies near-identical genome-wide)."""
    level = allelic_level(windowed) if ratio else None
    if level is None or level < MIN_ALLELIC_LEVEL:
        return None
    return ratio * level, level


def ibd_window_sums(windows_by_anchor, group_a, ibd):
    """(cross, floored within, unfloored within) summed over every anchor's
    windows for one grouping: the inputs of the IBD corrections."""
    cross_sum = within_sum = raw_sum = 0.0
    for anchor, windows in windows_by_anchor.items():
        own = set(group_a) if anchor in group_a else None
        for start in windows:
            dists = windows[start][1]
            own_group = own if own is not None else set(dists) - set(group_a)
            within = [d for u, d in dists.items() if u in own_group and u != anchor]
            cross = [d for u, d in dists.items() if u not in own_group]
            if not (within and cross):
                continue
            w = statistics.mean(within)
            raw_sum += w
            if min(within) < ibd[0]:
                w = max(w, ibd[1])
            cross_sum += statistics.mean(cross)
            within_sum += w
    return cross_sum, within_sum, raw_sum


def ibd_corrected_te_split(te_split, windows_by_anchor, group_a, ibd):
    """The TE-marker split_ratio (cross / within TE-marker fraction) with IBD taken
    out: copies identical by descent share their TE insertions too, so the within
    fraction drops with the within distance (simulated autotetraploid_ibd chr01:
    split_ratio 2.06 with no lineage split). Scaled by unfloored / floored within
    distance for the TE split's own grouping; never raised, unchanged where no
    window is floored."""
    _, within_sum, raw_sum = ibd_window_sums(windows_by_anchor, group_a, ibd)
    if within_sum <= 0 or raw_sum <= 0 or raw_sum >= within_sum:
        return te_split
    return te_split * raw_sum / within_sum


def ibd_corrected_split(ratio, windows_by_anchor, group_a, ibd):
    """The whole-chromosome k-mer dist_split with the IBD inflation taken out:
    ratio x (windowed cross/within with the IBD floor) / (the same without it),
    the windows summed over every anchor. The k-mer ratio is pulled up the way
    the windows are (a pair near-identical over a third of ddLepDrab1 chr09
    reads 1.49 against 1.05 floored), and the windowed ratio tracks it where
    there is no IBD (median 1.00, 0.97-1.23 over 17 panel chromosomes). Never
    raised. Used as distance-split *evidence*; the resolved_lineages bar keeps
    the k-mer ratio, as lineages internally near-identical (drRosCani1, ~40% of
    windows floored) are still lineages -- that call also needs the floored
    windowed split along most of the chromosome, which IBD cannot make.

    Capped by the floored windowed ratio itself (pooled cross / floored within):
    windows only partly inside a tract sit between the cut and the allelic level
    and are not floored, and on short chromosomes they are a large share
    (simulated autotetraploid_ibd chr01: scaled 1.33, floored windowed 1.13).
    Unchanged where no window is floored."""
    cross_sum, within_sum, raw_sum = ibd_window_sums(windows_by_anchor, group_a, ibd)
    if within_sum <= 0 or raw_sum <= 0 or raw_sum >= within_sum:
        return ratio
    return min(ratio * raw_sum / within_sum, cross_sum / within_sum)


IBD_FIELDS = ["chrom", "unit_a", "unit_b", "start", "end", "length", "n_windows", "median_distance"]


def ibd_tracts(windowed, cut, min_bp, max_gap=1):
    """Runs of windows where two copies of a chromosome are near-identical (< cut),
    along unit_a, one direction per pair (unit_a < unit_b), bridging gaps of up to
    max_gap windows, kept if >= min_bp."""
    out = []
    if not cut:
        return out
    for label, by_anchor in sorted(windowed.items()):
        for a, wins in sorted(by_anchor.items()):
            others = sorted({u for _, d in wins.values() for u in d if u > a})
            for b in others:
                run, gap = [], 0
                for start in sorted(wins) + [None]:
                    d = wins[start][1].get(b) if start is not None else None
                    if d is not None and d < cut:
                        run.append((start, wins[start][0], d))
                        gap = 0
                        continue
                    if run and start is not None and gap < max_gap:
                        gap += 1
                        continue
                    if run and run[-1][1] - run[0][0] + 1 >= min_bp:
                        out.append(dict(chrom=label, unit_a=a, unit_b=b, start=run[0][0], end=run[-1][1],
                                        length=run[-1][1] - run[0][0] + 1, n_windows=len(run),
                                        median_distance=f"{statistics.median(x[2] for x in run):.5f}"))
                    run, gap = [], 0
    return out


def ibd_copy_frac(windowed, cut):
    """Share of all copies' windows that have a near-identical other copy."""
    if not cut:
        return None
    flags = [min(d.values()) < cut for by_anchor in windowed.values() for wins in by_anchor.values()
             for _, d in wins.values() if d]
    return sum(flags) / len(flags) if flags else None

import csv
import itertools
import math
import os
import random
import statistics
from collections import defaultdict

from .common import homeologs_dir, log, matrix_dir
from .kmer_tables import load_sequences

DEFAULT_MIN_EFFECT = 0.02
LENGTH_ADJUST_MIN_PAIRS = 10
# subgenome partition (subgenome_partition): the two-group split is read as
# subgenomes when its same-set effect, net of chromosome size, stands this many
# SD above random splits of the same sizes, and the smaller set holds at least
# SUBGENOME_MIN_FRAC of the numbers
SUBGENOME_Z = 10.0
SUBGENOME_MIN_FRAC = 0.25
SUBGENOME_PERMUTATIONS = 200
SUBGENOME_SEED = 20261021
SUBGENOME_TSV = "subgenome_partition.tsv"


def load_distance_matrix(outdir):
    path = os.path.join(matrix_dir(outdir), "whole_chrom_distance_matrix.csv")
    with open(path) as f:
        r = list(csv.reader(f))
    ids = r[0][1:]
    mat = {
        ids[i]: {ids[j]: float(v) for j, v in enumerate(row[1:])}
        for i, row in enumerate(r[1:])
    }
    return ids, mat


def chrom_groups(units):
    groups = defaultdict(list)
    for u in units:
        groups[int(u["chrom"])].append(u["unit_id"])
    return groups


def cross_chrom_distances(groups, mat):
    """Mean k-mer distance between every pair of *different* chromosome numbers,
    averaged over every haplotype-copy combination between the two groups -- i.e.
    treats each chromosome *number* as a single node, independent of how many
    haplotype copies of it happen to be assembled."""
    chrom_nums = sorted(groups)
    pair_dist = {}
    for i, j in itertools.combinations(chrom_nums, 2):
        vals = [mat[a][b] for a in groups[i] for b in groups[j]]
        pair_dist[(i, j)] = statistics.mean(vals)
    return pair_dist


def chrom_lengths(units):
    """{chromosome number: mean length of its copies}"""
    by = defaultdict(list)
    for u in units:
        by[int(u["chrom"])].append(int(u["length"]))
    return {c: statistics.mean(v) for c, v in by.items()}


def _size_design(keys, lengths, sets=None):
    """Rows [1, log La + log Lb, |log La - log Lb|(, same set)] for length_adjust."""
    import numpy as np

    rows = []
    for a, b in keys:
        row = [1.0, math.log(lengths[a]) + math.log(lengths[b]),
               abs(math.log(lengths[a]) - math.log(lengths[b]))]
        if sets is not None:
            row.append(1.0 if sets[a] == sets[b] else 0.0)
        rows.append(row)
    return np.array(rows)


def _robust_fit(X, y):
    """Least squares, twice reweighted to drop points beyond 3 robust SD.
    Returns (beta, robust SD of the residuals)."""
    import numpy as np

    w = np.ones(len(y))
    for _ in range(3):
        beta = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        r = y - X @ beta
        spread = 1.4826 * np.median(np.abs(r - np.median(r))) or 1e-9
        w = (np.abs(r) < 3 * spread).astype(float)
    return beta, spread


def length_adjust(pair_dist, lengths, sets=None):
    """
    Number-to-number distances with the chromosome-size effect removed.

    Whole-chromosome k-mer distance depends on the two chromosomes' sizes, not
    only on their relatedness: in dcCerAlpi1 and the diploid ddMalSylv1 the
    distance correlates 0.8 with the size difference. Clustering then sorts
    chromosomes by size -- dcCerAlpi1's raw "16 vs 20" partition (z = 21) was
    large against small chromosomes.
    The distance is regressed on log(L_a) + log(L_b) and |log L_a - log L_b|,
    twice reweighted to drop pairs more than 3 robust SD from the fit (real
    homeologs must not shape the size model), and each pair keeps its
    residual around the overall mean. A homeolog pair is far closer than its
    sizes predict and stays an outlier; after adjustment dcCerAlpi1 resolves
    into 18 pairs (z = 25.9) while daGleHede1, drSorDevo1 and drTriRepe1 keep
    their pairs and the diploid ddMalSylv1 still has none. Returns the input
    unchanged with fewer than LENGTH_ADJUST_MIN_PAIRS pairs.

    `sets` ({chrom: set index}, from subgenome_partition) adds a same-set term
    to the model and removes only the size terms. Without it, subgenomes that
    differ in size are regressed away with the size: dmRanRepe1's subgenomes
    (chr01-08 and chr09-16, every chromosome of the first larger than its
    homeolog in the second) were read as large-vs-small and the genome as
    diploid-like (2026-10-21).
    """
    import numpy as np

    keys = [k for k in pair_dist if k[0] in lengths and k[1] in lengths]
    if len(keys) < LENGTH_ADJUST_MIN_PAIRS:
        return dict(pair_dist)
    X = _size_design(keys, lengths, sets)
    y = np.array([pair_dist[k] for k in keys])
    beta, _ = _robust_fit(X, y)
    out = dict(pair_dist)
    if sets is None:
        mean = float(np.mean(y))
        for k, ri in zip(keys, y - X @ beta):
            out[k] = mean + float(ri)
        return out
    size = X[:, 1:3] @ beta[1:3]
    for k, yi, si in zip(keys, y, size):
        out[k] = float(yi - si + size.mean())
    return out


def subgenome_partition(pair_dist, lengths, seed=SUBGENOME_SEED):
    """
    Two subgenomes, if the chromosome numbers split into two sets more than
    their sizes explain. Returns a dict (sets {chrom: 0/1}, groups, effect,
    z, accepted) or None when there are too few numbers.

    The split is average linkage on the raw number-to-number distances, cut at
    two groups. Its strength is the same-set coefficient of the size model
    (length_adjust with `sets`), in robust SD of the residuals, against the
    same coefficient for SUBGENOME_PERMUTATIONS random splits of the same
    sizes. The size terms stay in the model, so a size-sorted split in a
    diploid gets no credit for its size: across the panel ddMalSylv1 scores
    z = 2.5 and no species without subgenomes exceeds 5, while dmRanRepe1
    (108), daInuConz1 (185), lpTriTurg1 (147, exactly the A and B
    chromosomes) and dcCerAlpi1 (33) stand far out.

    In an allopolyploid whose subgenomes each carry their own repeats,
    non-homologous chromosomes of one subgenome share more k-mers than
    homeologs across the two: dmRanRepe1's are 0.064 apart within a set and
    0.071 across, against 0.079 for the other cross-set pairs. The homeologs
    are then closer than their cross-set background but not than the genome's,
    and only a cross-set test (run) sees them.
    """
    import numpy as np

    from .structure import agglomerative_merge_sequence

    nums = sorted(lengths)
    keys = [k for k in pair_dist if k[0] in lengths and k[1] in lengths]
    if len(nums) < 6 or len(keys) < LENGTH_ADJUST_MIN_PAIRS:
        return None
    sym = {}
    for (a, b), d in pair_dist.items():
        sym[(a, b)] = sym[(b, a)] = d
    groups = next(c for k, c in agglomerative_merge_sequence(sym, nums) if k == 2)
    sets = {c: gi for gi, g in enumerate(groups) for c in g}
    y = np.array([pair_dist[k] for k in keys])

    def effect(assign):
        beta, spread = _robust_fit(_size_design(keys, lengths, assign), y)
        return -beta[3] / spread

    obs = effect(sets)
    rng = random.Random(seed)
    n0 = len(groups[0])
    null = []
    for _ in range(SUBGENOME_PERMUTATIONS):
        pool = list(nums)
        rng.shuffle(pool)
        null.append(effect({c: 0 if i < n0 else 1 for i, c in enumerate(pool)}))
    z = (obs - statistics.mean(null)) / (statistics.pstdev(null) or 1e-9)
    balanced = min(len(g) for g in groups) >= SUBGENOME_MIN_FRAC * len(nums)
    return dict(sets=sets, groups=[sorted(g) for g in groups], effect=float(obs), z=float(z),
                accepted=bool(balanced and z >= SUBGENOME_Z))


def cross_set_pairs(adjusted, sets, chrom_nums, fdr_alpha, min_effect):
    """detect_homeolog_pairs over the pairs that cross the two sets only, each
    against the cross-set background."""
    cross = {k: d for k, d in adjusted.items() if sets.get(k[0]) != sets.get(k[1])}
    return detect_homeolog_pairs(cross, chrom_nums, fdr_alpha, min_effect)


def write_subgenome_partition(outdir, part, pair_test, pair_dist, accepted, lengths):
    """homeologs/subgenome_partition.tsv: the split, its size-independent z and
    which pair test was used (genome-wide or cross-set)."""
    rows = [("pair_test", pair_test)]
    if part is not None:
        sets = part["sets"]
        hom = {(i, j) for i, j, *_ in accepted}
        within = [d for (a, b), d in pair_dist.items() if sets[a] == sets[b]]
        across = [d for (a, b), d in pair_dist.items() if sets[a] != sets[b] and (a, b) not in hom]
        homd = [pair_dist[k] for k in hom if sets[k[0]] != sets[k[1]]]
        bp = [sum(lengths[c] for c in g) for g in part["groups"]]
        mean = lambda v: f"{statistics.mean(v):.5f}" if v else ""  # noqa: E731
        rows += [
            ("accepted", "yes" if part["accepted"] else "no"),
            ("z_score", f"{part['z']:.2f}"),
            ("same_set_effect_sd", f"{part['effect']:.2f}"),
            ("set_a", ",".join(f"chr{c:02d}" for c in part["groups"][0])),
            ("set_b", ",".join(f"chr{c:02d}" for c in part["groups"][1])),
            ("set_a_bp", int(bp[0])),
            ("set_b_bp", int(bp[1])),
            ("within_set_mean", mean(within)),
            ("cross_set_mean", mean(across)),
            ("cross_set_homeolog_mean", mean(homd)),
        ]
    path = os.path.join(homeologs_dir(outdir), SUBGENOME_TSV)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["metric", "value"])
        w.writerows(rows)


def read_subgenome_partition(outdir):
    """{metric: value} from subgenome_partition.tsv, {} when absent."""
    path = os.path.join(homeologs_dir(outdir), SUBGENOME_TSV)
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        return {r["metric"]: r["value"] for r in csv.DictReader(f, delimiter="\t")}


def load_pair_resolution_flags(outdir):
    """{frozenset({unit_a, unit_b}): resolution_limited bool} from whole_chrom_pairs.tsv.
    Empty dict (not an error) if that file predates the Mash-correction columns."""
    path = os.path.join(matrix_dir(outdir), "whole_chrom_pairs.tsv")
    flags = {}
    if not os.path.exists(path):
        return flags
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if "resolution_limited" not in (reader.fieldnames or []):
            return flags
        for row in reader:
            flags[frozenset((row["unit_a"], row["unit_b"]))] = row[
                "resolution_limited"
            ] in ("True", "true", "1")
    return flags


def chrom_pair_resolution_status(groups, flags, i, j):
    """Resolution status of a chromosome-number pair, aggregated over every
    haplotype-copy combination between the two groups. Returns None if flags
    aren't available (e.g. pre-Mash-correction pairs.tsv) for any combination,
    else (any_limited, n_limited, n_total)."""
    keys = [frozenset((a, b)) for a in groups[i] for b in groups[j]]
    statuses = [flags.get(k) for k in keys]
    if any(s is None for s in statuses):
        return None
    n_limited = sum(1 for s in statuses if s)
    return n_limited > 0, n_limited, len(statuses)


def _fit_background(distances, n_iter=3, clip_sigma=2.0):
    """Iteratively refit mean/stdev of the background, excluding low outliers
    (candidate homeolog pairs) each round so a genome where most chromosomes
    retain a homeolog partner doesn't contaminate its own null estimate."""
    sample = list(distances)
    mean = statistics.mean(sample)
    stdev = statistics.pstdev(sample) or 1e-9
    for _ in range(n_iter):
        kept = [d for d in distances if d >= mean - clip_sigma * stdev]
        if len(kept) < 2 or len(kept) == len(sample):
            break
        sample = kept
        mean = statistics.mean(sample)
        stdev = statistics.pstdev(sample) or 1e-9
    return mean, stdev


def empirical_pvalues(pair_dist):
    """
    Empirical p-value per cross-chromosome-number pair: a one-sided lower-tail
    z-test against a normal approximation fit to the background of all
    cross-chromosome-number distances (sigma-clipped so candidate homeolog
    pairs don't inflate the estimate -- see _fit_background). Not a literal
    reshuffle-and-recompute permutation test (that would need re-deriving
    k-mer distances under permuted labels, real new compute this codebase has
    no machinery for), but the same underlying question: is this pair's
    distance unusually small relative to what unrelated-chromosome
    comparisons look like.

    A naive "fraction of the same n distances that are <= mine" p-value
    (i.e. rank/n) was tried first and rejected after verification caught a
    real degeneracy: it's mathematically identical to feeding
    Benjamini-Hochberg its own expected-value-under-the-null as the observed
    p-value, so q_(k) = p_(k)*n/k = (k/n)*n/k = 1 for every single pair
    regardless of the data -- confirmed empirically on synthetic data with an
    obvious 9-pair signal (0/9 accepted). The p-value has to be able to
    resolve finer than 1/n for FDR correction to do anything at all; a
    parametric fit to the background achieves that.

    Returns (p_values, z_scores). z_scores is reported alongside p in every
    output because p underflows to exactly 0.0 in float64 once |z| gets much
    past ~9 (confirmed on real data: daGleHede1's homeolog pairs sit ~20
    background-stdevs below the mean, since that background happens to be
    unusually tight) -- at that point p and q genuinely are indistinguishable
    from 0 and stop conveying how much evidence there is, while z stays a
    finite, comparable number.
    """
    distances = list(pair_dist.values())
    mean, stdev = _fit_background(distances)
    z_scores = {pair: (d - mean) / stdev for pair, d in pair_dist.items()}
    p_values = {
        pair: 0.5 * (1 + math.erf(z / math.sqrt(2))) for pair, z in z_scores.items()
    }
    return p_values, z_scores


def bh_qvalues(p_by_key):
    """Benjamini-Hochberg FDR-adjusted p-values (q-values), stdlib only --
    q_(rank) = min(1, min_{rank' >= rank} p_(rank') * n / rank'), computed as a
    running minimum from the largest rank down to the smallest so it comes
    out monotone non-decreasing as p increases, per the standard BH procedure."""
    items = list(p_by_key.items())
    n = len(items)
    order = sorted(range(n), key=lambda idx: items[idx][1])
    q_values = [0.0] * n
    running_min = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        p = items[idx][1]
        running_min = min(running_min, p * n / rank)
        q_values[idx] = running_min
    return {items[idx][0]: q_values[idx] for idx in range(n)}


def detect_homeolog_pairs(pair_dist, chrom_nums, fdr_alpha=0.05, min_effect=DEFAULT_MIN_EFFECT):
    """
    Look for a retained ancestral (paleopolyploid/WGD) subgenome pairing among
    *different* chromosome numbers: chromosome pairs whose whole-chromosome
    k-mer distance is unusually low relative to the empirical background of
    every other cross-chromosome-number comparison (see empirical_pvalues),
    with Benjamini-Hochberg FDR correction across all candidates tested
    simultaneously. Pairs with q <= fdr_alpha AND at least min_effect closer
    than the median cross-chromosome distance are accepted, then greedily
    resolved into a 1:1 matching (ascending distance order, each chromosome
    number gets at most one partner) since a chromosome can only have one
    true ancestral partner.

    Returns (accepted, unmatched, background, p_values, q_values, z_scores) --
    the full per-pair evidence is returned alongside the accept/reject decision
    so callers can report candidates that didn't survive FDR correction (see
    rank_candidates/build_ploidy_ancestry_rows) instead of only ever seeing the
    accepted subset. This matters in practice: correction gets more
    conservative as chromosome count grows, so a real, moderate effect size on
    a many-chromosome species can fail significance for the same reason a
    small effect on a few-chromosome species would -- without the full
    p/q/z alongside, that signal just silently disappears.

    The effect-size floor exists because significance alone isn't enough when
    the background is very tight: on simulated diploids (unrelated random
    chromosomes sharing only TE families) the background spans ~0.174-0.176, so
    a pair at 0.173 -- 1.25% below the median, pure noise -- reaches z = -4.
    The 2% default sits between that and the weakest accepted panel pairs
    (daGalBore1 chr01-chr02 and chr03-chr08, ~2.4-2.7% below the median, which
    a 3% floor would drop) and changes no panel call. The margin is narrow on
    both sides: treat pairs within a few percent of background as weak evidence
    whatever their q-value.
    """
    p_values, z_scores = empirical_pvalues(pair_dist)
    q_values = bh_qvalues(p_values)
    max_distance = (1 - min_effect) * statistics.median(pair_dist.values())

    sorted_pairs = sorted(pair_dist.items(), key=lambda kv: kv[1])
    matched = {}
    accepted = []
    for (i, j), d in sorted_pairs:
        if q_values[(i, j)] > fdr_alpha or d > max_distance:
            continue
        if i in matched or j in matched:
            continue
        matched[i] = j
        matched[j] = i
        accepted.append(
            (i, j, d, p_values[(i, j)], q_values[(i, j)], z_scores[(i, j)])
        )

    unmatched = [c for c in chrom_nums if c not in matched]
    accepted_keys = {(i, j) for i, j, *_ in accepted}
    background = [d for pair, d in pair_dist.items() if pair not in accepted_keys]
    return accepted, unmatched, background, p_values, q_values, z_scores


def own_chrom_distances(groups, mat):
    """Mean pairwise distance among a chromosome number's own haplotype
    copies (the contemporary/same-individual signal) -- None if fewer than 2
    copies exist to compare. Used as the denominator for
    build_ploidy_ancestry_rows' distance_ratio diagnostic column."""
    result = {}
    for chrom, unit_ids in groups.items():
        if len(unit_ids) < 2:
            result[chrom] = None
            continue
        vals = [mat[a][b] for a, b in itertools.combinations(unit_ids, 2)]
        result[chrom] = statistics.mean(vals)
    return result


def rank_candidates(pair_dist, p_values, q_values, z_scores, accepted_keys, adjusted=None):
    """Every cross-chromosome-number pair tested, ranked by ascending
    distance, each carrying its full evidence (z/p/q) and whether it was
    accepted into the greedy 1:1 match -- unlike homeolog_pairs.tsv (accepted
    only), this doesn't let a real but FDR-rejected signal silently
    disappear (see detect_homeolog_pairs)."""
    adjusted = adjusted or pair_dist
    rows = []
    for (i, j), d in sorted(pair_dist.items(), key=lambda kv: adjusted[kv[0]]):
        rows.append(
            dict(
                chrom_a=i,
                chrom_b=j,
                distance=d,
                adjusted_distance=adjusted[(i, j)],
                z_score=z_scores[(i, j)],
                p_value=p_values[(i, j)],
                q_value=q_values[(i, j)],
                accepted=(i, j) in accepted_keys,
            )
        )
    return rows


def build_ploidy_ancestry_rows(groups, own_dist, pair_dist, accepted, q_values, z_scores):
    """One row per chromosome number combining contemporary haplotype-copy
    count with ancient homeolog-pairing evidence -- the two signals that were
    previously only visible by cross-referencing ploidy_summary.tsv and
    homeolog_pairs.tsv by hand. Only FDR-accepted partners are reported here
    (see rank_candidates for the full ranked evidence including near-misses).
    distance_ratio (homeolog distance / mean own within-chromosome distance)
    is a diagnostic only, not a classifier -- it doesn't cleanly separate
    ancient from contemporary duplication across the species checked so far
    (confirmed allopolyploid daGleHede1 ~3.6x; confirmed deep ancient signal
    llColAutu1 ~277x; drRosSpin1 ~4x, ambiguous either way)."""
    partner_of = {}
    for i, j, *_ in accepted:
        partner_of[i] = j
        partner_of[j] = i

    rows = []
    for chrom in sorted(groups):
        n_copies = len(groups[chrom])
        own = own_dist.get(chrom)
        partner = partner_of.get(chrom)
        row = dict(
            chrom=chrom,
            n_haplotype_copies=n_copies,
            own_mean_distance=own,
            homeolog_partner=partner,
            homeolog_distance=None,
            homeolog_z=None,
            homeolog_q=None,
            distance_ratio=None,
        )
        if partner is not None:
            key = (chrom, partner) if chrom < partner else (partner, chrom)
            hd = pair_dist[key]
            row["homeolog_distance"] = hd
            row["homeolog_z"] = z_scores[key]
            row["homeolog_q"] = q_values[key]
            partner_own = own_dist.get(partner)
            if own is not None and partner_own is not None:
                denom = (own + partner_own) / 2
                if denom > 0:
                    row["distance_ratio"] = hd / denom
        rows.append(row)
    return rows


def write_ranked_candidates(outdir, ranked):
    path = os.path.join(homeologs_dir(outdir), "homeolog_candidates_ranked.tsv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            ["chrom_a", "chrom_b", "distance", "adjusted_distance", "z_score", "p_value", "q_value",
             "accepted"]
        )
        for r in ranked:
            w.writerow(
                [
                    f"chr{r['chrom_a']:02d}",
                    f"chr{r['chrom_b']:02d}",
                    f"{r['distance']:.6f}",
                    f"{r['adjusted_distance']:.6f}",
                    f"{r['z_score']:.3f}",
                    f"{r['p_value']:.6g}",
                    f"{r['q_value']:.6g}",
                    r["accepted"],
                ]
            )


def write_ploidy_ancestry_summary(outdir, rows):
    path = os.path.join(homeologs_dir(outdir), "ploidy_ancestry_summary.tsv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "chrom",
                "n_haplotype_copies",
                "own_mean_distance",
                "homeolog_partner",
                "homeolog_distance",
                "homeolog_z",
                "homeolog_q",
                "distance_ratio",
            ]
        )
        for r in rows:
            w.writerow(
                [
                    f"chr{r['chrom']:02d}",
                    r["n_haplotype_copies"],
                    "" if r["own_mean_distance"] is None else f"{r['own_mean_distance']:.6f}",
                    "" if r["homeolog_partner"] is None else f"chr{r['homeolog_partner']:02d}",
                    "" if r["homeolog_distance"] is None else f"{r['homeolog_distance']:.6f}",
                    "" if r["homeolog_z"] is None else f"{r['homeolog_z']:.3f}",
                    "" if r["homeolog_q"] is None else f"{r['homeolog_q']:.6g}",
                    "" if r["distance_ratio"] is None else f"{r['distance_ratio']:.2f}",
                ]
            )


def run(seq_tsv, outdir, fdr_alpha=0.05, min_effect=DEFAULT_MIN_EFFECT):
    units = load_sequences(seq_tsv)
    ids, mat = load_distance_matrix(outdir)
    groups = chrom_groups(units)
    chrom_nums = sorted(groups)
    if len(chrom_nums) < 4:
        log(
            f"only {len(chrom_nums)} chromosome numbers -- too few to search for a paleopolyploid pairing"
        )
        return []

    pair_dist = cross_chrom_distances(groups, mat)
    lengths = chrom_lengths(units)
    part = subgenome_partition(pair_dist, lengths)
    sets = part["sets"] if part and part["accepted"] else None
    # pairs are tested on size-adjusted distances; files report the raw ones
    adjusted = length_adjust(pair_dist, lengths)
    accepted, unmatched, background, p_values, q_values, z_scores = detect_homeolog_pairs(
        adjusted, chrom_nums, fdr_alpha, min_effect
    )
    pair_test = "genome"
    if sets is not None:
        # subgenomes: homeologs cross them, tested against the cross-set
        # background on distances that keep the subgenome split; used when
        # that finds more pairs. dcCerAlpi1 keeps its genome-wide 18 (its
        # two-group cut misplaces chr19 and chr27, so only 16 cross it);
        # dmRanRepe1 goes from 0 to 8, lpTriTurg1 from 0 to 7 (1A-1B ... 7A-7B)
        set_adjusted = length_adjust(pair_dist, lengths, sets)
        cross = cross_set_pairs(set_adjusted, sets, chrom_nums, fdr_alpha, min_effect)
        if len(cross[0]) > len(accepted):
            pair_test = "cross_subgenome"
            adjusted = set_adjusted
            accepted, unmatched, background = cross[:3]
            p_values, q_values, z_scores = ({**a, **b} for a, b in
                                            zip((p_values, q_values, z_scores), cross[3:]))
    if part is not None:
        log(f"subgenome partition: {len(part['groups'][0])} vs {len(part['groups'][1])} numbers, "
            f"size-independent z = {part['z']:.1f} ({'accepted' if sets else 'not accepted'}); "
            f"pair test: {pair_test}")
    accepted = [(i, j, pair_dist[(i, j)], p, q, z) for i, j, _, p, q, z in accepted]
    flags = load_pair_resolution_flags(outdir)
    status_by_pair = {
        (i, j): chrom_pair_resolution_status(groups, flags, i, j)
        for i, j, *_ in accepted
    }

    path = os.path.join(homeologs_dir(outdir), "homeolog_pairs.tsv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "chrom_a",
                "chrom_b",
                "mean_distance",
                "z_score",
                "p_value",
                "q_value",
                "n_haplotype_copy_pairs",
                "resolution_limited",
                "n_resolution_limited_of_total",
            ]
        )
        for i, j, d, p, q, z in sorted(accepted, key=lambda x: x[2]):
            status = status_by_pair[(i, j)]
            limited_str = "NA" if status is None else status[0]
            n_limited_str = "NA" if status is None else f"{status[1]}/{status[2]}"
            w.writerow(
                [
                    f"chr{i:02d}",
                    f"chr{j:02d}",
                    f"{d:.6f}",
                    f"{z:.3f}",
                    f"{p:.6g}",
                    f"{q:.6g}",
                    len(groups[i]) * len(groups[j]),
                    limited_str,
                    n_limited_str,
                ]
            )

    bg_mean = statistics.mean(background) if background else float("nan")
    bg_min = min(background) if background else float("nan")
    log(
        f"candidate ancient homeolog pairs: {len(accepted)} pairs across {2 * len(accepted)} of "
        f"{len(chrom_nums)} chromosomes (FDR alpha={fdr_alpha}, background min={bg_min:.4f} mean={bg_mean:.4f})"
    )
    for i, j, d, p, q, z in sorted(accepted, key=lambda x: x[2]):
        status = status_by_pair[(i, j)]
        warn = ""
        if status is not None and status[0]:
            warn = (
                f" [WARNING: {status[1]}/{status[2]} underlying haplotype-pair distances "
                f"are resolution-limited -- this pairing rests on noise-floor estimates]"
            )
        log(
            f"  chr{i:02d} <-> chr{j:02d}: mean distance={d:.4f} z={z:.2f} q={q:.4g}{warn}"
        )
    if unmatched:
        log(
            f"  no significant ancestral partner found for: {', '.join(f'chr{c:02d}' for c in unmatched)}"
        )

    write_subgenome_partition(outdir, part, pair_test, pair_dist, accepted, lengths)
    from .subgenome_sets import run as run_subgenome_sets
    run_subgenome_sets(outdir, units)
    accepted_keys = {(i, j) for i, j, *_ in accepted}
    ranked = rank_candidates(pair_dist, p_values, q_values, z_scores, accepted_keys, adjusted)
    write_ranked_candidates(outdir, ranked)

    own_dist = own_chrom_distances(groups, mat)
    ancestry_rows = build_ploidy_ancestry_rows(
        groups, own_dist, pair_dist, accepted, q_values, z_scores
    )
    write_ploidy_ancestry_summary(outdir, ancestry_rows)
    n_with_partner = sum(1 for r in ancestry_rows if r["homeolog_partner"] is not None)
    log(
        f"  wrote homeolog_candidates_ranked.tsv ({len(ranked)} pairs, including "
        f"FDR-rejected) and ploidy_ancestry_summary.tsv ({n_with_partner}/{len(chrom_nums)} "
        f"chromosomes with an accepted ancient partner)"
    )

    plot_ranked_distances(outdir, pair_dist, accepted)
    plot_reordered_heatmap(outdir, chrom_nums, pair_dist, accepted)
    return [(i, j) for i, j, *_ in accepted]


def plot_ranked_distances(outdir, pair_dist, accepted):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sorted_pairs = sorted(pair_dist.items(), key=lambda kv: kv[1])
    accepted_keys = {(min(i, j), max(i, j)) for i, j, *_ in accepted}

    xs = list(range(len(sorted_pairs)))
    ys = [d for _, d in sorted_pairs]
    colors = [
        (
            "crimson"
            if (min(k[0], k[1]), max(k[0], k[1])) in accepted_keys
            else "steelblue"
        )
        for k, _ in sorted_pairs
    ]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.scatter(xs, ys, c=colors, s=14)
    for idx, ((i, j), d) in enumerate(sorted_pairs):
        if (min(i, j), max(i, j)) in accepted_keys:
            ax.annotate(
                f"{i:02d}-{j:02d}",
                (idx, d),
                fontsize=6,
                xytext=(2, 4),
                textcoords="offset points",
            )
    ax.set_xlabel("cross-chromosome pair rank (ascending mean distance)")
    ax.set_ylabel("mean whole-chromosome k-mer Jaccard distance")
    ax.set_title(
        "Candidate ancestral (paleopolyploid) homeolog pairs -- red = accepted"
    )
    fig.tight_layout()
    fig.savefig(os.path.join(homeologs_dir(outdir), "homeolog_pairs.png"), dpi=150)
    plt.close(fig)


def plot_reordered_heatmap(outdir, chrom_nums, pair_dist, accepted):
    """
    Chromosome-number distance matrix (haplotype copies averaged away),
    reordered by average-linkage clustering -- the same ordering the
    whole-chromosome heatmap uses at the unit level. Nests pairs inside larger
    related groups (llColAutu1's 3-6 chromosome demi-duplication groups,
    ddLepDrab1's pairs of pairs) at whatever level the data supports, which a
    flat sort of accepted pairs can't. FDR-accepted pairs are outlined, so
    individually significant adjacencies stand apart from clustering-implied
    ones. Writes homeologs/homeolog_pairs_reordered_heatmap.png.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    from .whole_matrix import average_linkage_order

    n = len(chrom_nums)
    if n < 3:
        return
    labels = [f"chr{c:02d}" for c in chrom_nums]
    mat = np.zeros((n, n))
    for a, i in enumerate(chrom_nums):
        for b, j in enumerate(chrom_nums):
            if a != b:
                mat[a, b] = pair_dist.get((min(i, j), max(i, j)), np.nan)
    order = average_linkage_order(mat)
    ordered = [labels[i] for i in order]
    ordered_mat = mat[np.ix_(order, order)].copy()
    off_diag = ordered_mat[~np.eye(n, dtype=bool)]
    off_diag = off_diag[~np.isnan(off_diag)]
    if off_diag.size == 0:
        return
    vmin, vmax = np.percentile(off_diag, [2, 98])
    np.fill_diagonal(ordered_mat, np.nan)
    accepted_keys = {frozenset([f"chr{i:02d}", f"chr{j:02d}"]) for i, j, *_ in accepted}

    cmap = plt.get_cmap("viridis_r").copy()
    cmap.set_bad("white")
    fig_w = max(6, n * 0.28)
    fig, ax = plt.subplots(figsize=(fig_w, fig_w))
    im = ax.imshow(ordered_mat, cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(ordered, rotation=90, fontsize=max(4, 9 - n // 15))
    ax.set_yticklabels(ordered, fontsize=max(4, 9 - n // 15))
    for a, x in enumerate(ordered):
        for b, y in enumerate(ordered):
            if a != b and frozenset([x, y]) in accepted_keys:
                ax.add_patch(plt.Rectangle((b - 0.5, a - 0.5), 1, 1, fill=False,
                                           edgecolor="red", linewidth=1.4))
    fig.colorbar(im, ax=ax, shrink=0.7, label="distance")
    species = os.path.basename(os.path.normpath(outdir))
    ax.set_title(
        f"{species}: chromosome-number distance, hierarchically reordered "
        f"(average-linkage)\nred outline = individually FDR-accepted pair "
        f"({len(accepted_keys)} total)\n2nd-98th pct: {vmin:.3f}-{vmax:.3f}",
        fontsize=8,
        wrap=True,
    )
    fig.tight_layout()
    fig.savefig(os.path.join(homeologs_dir(outdir), "homeolog_pairs_reordered_heatmap.png"), dpi=150)
    plt.close(fig)

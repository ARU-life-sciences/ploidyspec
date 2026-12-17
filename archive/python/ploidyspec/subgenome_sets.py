"""K subgenomes from homeolog groups (homeologs/subgenome_sets.tsv).

The two-way subgenome partition (homeologs.subgenome_partition) clusters
chromosome numbers by distance. Where homeologs are far closer than anything
else that clustering merges each homeolog group first and never reaches the
subgenomes: daMimPere1 (allohexaploid, 15 groups of three) split 42 vs 3.

Here the subgenomes are found the way an allopolyploid builds them: each of
K subgenomes takes exactly one member of every homeolog group of size K.
1. Homeolog groups: the average-linkage cut (on the raw number-to-number
   distances) that puts the most chromosome numbers in groups of one size
   K >= 2; groups of other sizes are left out.
2. Labels within each group are searched (coordinate descent from
   RESTARTS random starts) to minimise the mean size-adjusted distance
   between non-homeologous numbers that share a set. Subgenomes that carry
   their own repeats share more k-mers within a set than across.
3. Null: the same search after shuffling the distances between different
   homeolog groups (homeolog distances are never moved, and never enter a
   set). z = (null mean - observed) / null SD.

Across the panel (2026-11-11): allopolyploids score z = 7.5 (daGleHede1) to
29 (drSorDevo1, daMimPere1 28), autopolyploid and old-WGD species score
below 0 (drLytSali1 -3.3, fCorLav1 -3.7, OncMaso1 -1.8, ddSalPent1 -4.0),
and the highest score without known subgenomes is laPotLuce1's 5.5;
SETS_Z = 6 sits between them.
"""
import csv
import itertools
import os
import random
import statistics
from collections import Counter

from .common import homeologs_dir, log

SETS_Z = 6.0
RESTARTS = 10
NULL_REPS = 50
SEED = 20261111
MIN_GROUPS = 3
SETS_TSV = "subgenome_sets.tsv"


def homeolog_groups(pair_dist, nums):
    """(K, groups of size K, other groups) from the average-linkage cut that
    puts the most numbers in equal-sized groups of K >= 2; None if no cut has
    MIN_GROUPS such groups."""
    from .structure import agglomerative_merge_sequence

    sym = {}
    for (a, b), d in pair_dist.items():
        sym[(a, b)] = sym[(b, a)] = d
    best = None
    for m, clusters in agglomerative_merge_sequence(sym, list(nums)):
        if m < MIN_GROUPS or m > len(nums) / 2:
            continue
        sizes = Counter(len(c) for c in clusters if len(c) >= 2)
        if not sizes:
            continue
        K, n = sizes.most_common(1)[0]
        key = (K * n, m)  # most numbers covered, then the finer cut
        if n >= MIN_GROUPS and (best is None or key > best[0]):
            best = (key, K, [sorted(c) for c in clusters])
    if best is None:
        return None
    _, K, clusters = best
    return K, [c for c in clusters if len(c) == K], [c for c in clusters if len(c) != K]


def _within(D, groups, lab, K):
    vals = []
    for s in range(K):
        members = [g[lab[i][s]] for i, g in enumerate(groups)]
        vals += [D[(a, b)] for a, b in itertools.combinations(members, 2)]
    return statistics.mean(vals)


def best_labels(D, groups, K, rng, restarts=RESTARTS):
    """Coordinate descent over within-group label permutations, from
    `restarts` random starts; (score, labels) of the best."""
    perms = list(itertools.permutations(range(K)))
    best = None
    for _ in range(restarts):
        lab = [list(rng.choice(perms)) for _ in groups]
        cur = _within(D, groups, lab, K)
        improved = True
        while improved:
            improved = False
            for i in range(len(groups)):
                keep = lab[i]
                for p in perms:
                    lab[i] = list(p)
                    s = _within(D, groups, lab, K)
                    if s < cur - 1e-12:
                        cur, keep, improved = s, lab[i], True
                lab[i] = keep
        if best is None or cur < best[0]:
            best = (cur, [list(x) for x in lab])
    return best


def subgenome_sets(adjusted, lengths, pair_dist, seed=SEED):
    """dict(K, groups, other, sets, within, cross, z, accepted) or None."""
    nums = sorted(lengths)
    found = homeolog_groups({k: v for k, v in pair_dist.items() if k[0] in lengths and k[1] in lengths},
                            nums)
    if found is None:
        return None
    K, groups, other = found
    D = {}
    for (a, b), d in adjusted.items():
        D[(a, b)] = D[(b, a)] = d
    rng = random.Random(seed)
    obs, lab = best_labels(D, groups, K, rng)
    sets = [sorted(g[lab[i][s]] for i, g in enumerate(groups)) for s in range(K)]
    gid = {c: i for i, g in enumerate(groups) for c in g}
    cross_keys = [(a, b) for a, b in itertools.combinations(sorted(gid), 2) if gid[a] != gid[b]]
    set_of = {c: s for s, members in enumerate(sets) for c in members}
    cross = statistics.mean(D[k] for k in cross_keys if set_of[k[0]] != set_of[k[1]])
    null = []
    vals = [D[k] for k in cross_keys]
    for _ in range(NULL_REPS):
        rng.shuffle(vals)
        Dn = dict(D)
        for (a, b), v in zip(cross_keys, vals):
            Dn[(a, b)] = Dn[(b, a)] = v
        null.append(best_labels(Dn, groups, K, rng, restarts=3)[0])
    z = (statistics.mean(null) - obs) / (statistics.pstdev(null) or 1e-9)
    return dict(K=K, groups=groups, other=other, sets=sets, within=obs, cross=cross, z=z,
                accepted=bool(z >= SETS_Z))


def write_subgenome_sets(outdir, res, lengths):
    rows = []
    if res is not None:
        rows += [("K", res["K"]), ("n_groups", len(res["groups"])),
                 ("groups_left_out", " | ".join(",".join(f"chr{c:02d}" for c in g) for g in res["other"])),
                 ("accepted", "yes" if res["accepted"] else "no"), ("z_score", f"{res['z']:.2f}"),
                 ("within_set_mean", f"{res['within']:.5f}"), ("cross_set_mean", f"{res['cross']:.5f}")]
        for s, members in enumerate(res["sets"]):
            rows += [(f"set_{s + 1}", ",".join(f"chr{c:02d}" for c in members)),
                     (f"set_{s + 1}_bp", int(sum(lengths[c] for c in members)))]
    path = os.path.join(homeologs_dir(outdir), SETS_TSV)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["metric", "value"])
        w.writerows(rows)
    return path


def run(outdir, units=None):
    """Compute and write homeologs/subgenome_sets.tsv from the matrix stage's
    distances (callable on its own for an existing output directory)."""
    from .homeologs import (chrom_groups, chrom_lengths, cross_chrom_distances, length_adjust,
                            load_distance_matrix)
    from .kmer_tables import load_sequences

    units = units or load_sequences(os.path.join(outdir, "sequences.tsv"))
    _, mat = load_distance_matrix(outdir)
    pair_dist = cross_chrom_distances(chrom_groups(units), mat)
    lengths = chrom_lengths(units)
    res = subgenome_sets(length_adjust(pair_dist, lengths), lengths, pair_dist)
    write_subgenome_sets(outdir, res, lengths)
    if res is None:
        log("subgenome sets: no homeolog groups of equal size")
    else:
        log(f"subgenome sets: {res['K']} sets from {len(res['groups'])} homeolog groups of {res['K']}, "
            f"z = {res['z']:.1f} ({'accepted' if res['accepted'] else 'not accepted'})")
    return res

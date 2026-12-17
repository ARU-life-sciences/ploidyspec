"""
Subgenome-specific repeat k-mers (SubPhaser-style), with a shuffle null,
homeologous sets across chromosome numbers, and likelihood window painting:
the `te-subgenomes` stage.

Reads a ploidyspec run (sequences.tsv, chroms/<unit>.fa, re-extracted when
cleaned up; homeologs/homeolog_pairs.tsv; homeologs/homeolog_blocks.tsv and
matrix/whole_chrom_distance_matrix.csv when present) and writes
<outdir>/te_subgenomes/ (whole chromosomes, with painting) and
<outdir>/te_subgenomes_blocks/ (counting restricted to homeology-map blocks).
compute_te_subgenomes runs both and then re-applies the call to the whole run
(step 6). The older te-markers stage compares two copies of one number at a
time without a null; this one needs the same repeats to mark a subgenome
across numbers.

1. Homeologous sets: all copies of one chromosome number, joined with the
   copies of its homeolog partners (homeolog_pairs.tsv), so the stage works
   whether homeologs share a number (wheat A/B as 1A/1B) or not (masu 1/3).
2. Differential k-mers per set: canonical k-mers whose copies split into a
   high group (each >= --min-high occurrences) and a low group at least
   --ratio times lower in density (per Mb; floor 1 occurrence), at the
   largest gap. --ratio defaults to 10 (near-absence), not 2.
3. Consistency: k-mers differential in >= 2 sets. Copies are clustered on
   the phi correlation of their high/low calls over shared k-mers; a k-mer is
   consistent when all its high copies, in every set, fall in one cluster that
   holds none of its low copies. Subgenome-specific repeat history predicts
   the same k-mers mark chr01-A, chr02-A, ...; independent per-set
   differences (autopolyploid haplotypes) do not.
4. Null: per k-mer and per set, the high/low calls are shuffled among the
   set's copies (keeps every per-set split, breaks cross-set linkage), then
   re-clustered and re-scored. z and empirical p per k.
5. Painting: each consistent k-mer marks its cluster. Windows of every copy
   are classified by Poisson likelihood of their marker counts under each
   cluster's rates (rates measured on the copies of that cluster), so marker
   pool sizes cancel. Runs of >= --min-run windows of a foreign cluster are
   candidate exchanges (or phasing/scaffolding switches).
6. Call (call_rule), in order: consistent fraction >= --min-consistent;
   above the null maximum; >= --min-agree-sets informative sets for the
   distance check; clusters agree with the distance lineages on >=
   --min-agree of them; not length-confounded (one cluster taking the shorter
   homeolog), unless the --blocks run, which counts only over homeology-map
   blocks, holds up (blocks_clear). Run --blocks first so the whole-chromosome
   call can use it; --recall re-applies the rule to an existing summary.tsv.

Caveat: markers are learned from the same copies they paint; a short foreign
segment barely moves its copy's genome-wide calls, but painting is not
leave-one-out.
"""

import argparse
import csv
import glob
import os
from collections import defaultdict
import multiprocessing

import numpy as np

from .common import log
from .kmer_tables import ensure_chrom_fasta

LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b"ACGT"):
    LUT[c] = i
    LUT[c + 32] = i

SENTINEL = np.uint32(0xFFFFFFFF)
DIRS = ("te_subgenomes", "te_subgenomes_blocks")
POSITIVE = "subgenome_specific_repeats"
CHUNK = 20_000_000

G = {}  # worker globals (set before fork)
# the workers read G, set in the parent before each pool starts, so they must be
# forked: Python 3.14 made forkserver the default on Linux (and macOS uses spawn)
Pool = multiprocessing.get_context("fork").Pool


def read_fasta_codes(path, seq_id):
    raw = np.fromfile(path, dtype=np.uint8)
    nl = np.flatnonzero(raw == 10)
    header = bytes(raw[1:nl[0]]).split()[0].decode()
    if header != seq_id:
        raise SystemExit(f"{path}: header {header} != {seq_id} (stale chroms cache?)")
    body = raw[nl[0] + 1:]
    body = body[(body != 10) & (body != 13)]
    return LUT[body]


def canonical_codes(b, k):
    """canonical k-mer code per position (uint32, k <= 16); SENTINEL where the k-mer has N."""
    n = len(b) - k + 1
    out = np.empty(max(n, 0), np.uint32)
    for s in range(0, n, CHUNK):
        e = min(n, s + CHUNK)
        m = e - s
        fw = np.zeros(m, np.uint32)
        rc = np.zeros(m, np.uint32)
        bad = np.zeros(m, bool)
        for j in range(k):
            x = b[s + j:s + j + m]
            bad |= x > 3
            xv = (x & 3).astype(np.uint32)
            fw = (fw << np.uint32(2)) | xv
            rc |= (np.uint32(3) - xv) << np.uint32(2 * j)
        c = np.minimum(fw, rc)
        c[bad] = SENTINEL
        out[s:e] = c
    return out


def sorted_counts(codes):
    c = codes[codes != SENTINEL]
    c.sort()
    if len(c) == 0:
        return c, np.zeros(0, np.int64)
    starts = np.concatenate(([0], np.flatnonzero(np.diff(c)) + 1))
    counts = np.diff(np.concatenate((starts, [len(c)])))
    return c[starts], counts


def unit_codes(u):
    b = read_fasta_codes(u["fa"], u["seq_id"])
    return canonical_codes(b, G["k"])


def job_candidates(u):
    uniq, cnt = sorted_counts(unit_codes(u))
    return uniq[cnt >= G["min_high"]]


def job_lookup(u):
    codes = unit_codes(u)
    if u.get("ivals"):
        keep = np.zeros(len(codes), bool)
        for a, b in u["ivals"]:
            keep[a:max(a, b - G["k"] + 1)] = True
        codes = codes[keep]
    uniq, cnt = sorted_counts(codes)
    cand = G["cand"]
    pos = np.searchsorted(uniq, cand)
    pos[pos >= len(uniq)] = 0
    hit = uniq[pos] == cand
    out = np.zeros(len(cand), np.uint32)
    out[hit] = cnt[pos[hit]]
    return out


def job_paint(u):
    codes = unit_codes(u)
    allm, gid, W, ng = G["allm"], G["gid"], G["window"], G["ngroups"]
    pos = np.searchsorted(allm, codes)
    pos[pos >= len(allm)] = 0
    hit = (allm[pos] == codes) & (codes != SENTINEL)
    where = np.flatnonzero(hit)
    nwin = len(codes) // W + 1
    counts = np.bincount((where // W) * ng + gid[pos[where]], minlength=nwin * ng)
    return counts.reshape(nwin, ng)


def load_units(outdir, samtools_bin=None):
    """Units from sequences.tsv, with their per-chromosome FASTA (extracted
    again with samtools when `cleanup` removed it or it is stale)."""
    with open(os.path.join(outdir, "sequences.tsv"), newline="") as f:
        units = [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(f, delimiter="\t")]
    for u in units:
        u["fa"] = ensure_chrom_fasta(samtools_bin, u, outdir) if samtools_bin else \
            os.path.join(outdir, "chroms", u["unit_id"] + ".fa")
        u["chrom"] = int(u["chrom"])
        u["length"] = int(u["length"])
    return units


def homeologous_sets(outdir, units):
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u in units:
        find(u["chrom"])
    pairs = os.path.join(outdir, "homeologs", "homeolog_pairs.tsv")
    n_pairs = 0
    if os.path.exists(pairs):
        with open(pairs) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                a, b = int(r["chrom_a"].replace("chr", "")), int(r["chrom_b"].replace("chr", ""))
                if a in parent and b in parent:
                    parent[find(a)] = find(b)
                    n_pairs += 1
    groups = defaultdict(list)
    for i, u in enumerate(units):
        groups[find(u["chrom"])].append(i)
    sets = [sorted(v) for v in groups.values() if len(v) >= 2]
    return sorted(sets, key=lambda s: min(units[i]["chrom"] for i in s)), n_pairs


def differential(counts, lengths_mb, sets, min_high, ratio):
    """int8 calls (units x kmers): +1 high, -1 low, 0 not differential in that unit's set."""
    n, C = counts.shape
    X = np.zeros((n, C), np.int8)
    nsets = np.zeros(C, np.int16)
    for s in sets:
        idx = np.array(s)
        raw = counts[idx].astype(np.float32)
        L = lengths_mb[idx][:, None].astype(np.float32)
        dens = np.maximum(raw, 1.0) / L  # floor of one occurrence
        order = np.argsort(dens, axis=0)
        sd = np.take_along_axis(dens, order, axis=0)
        gaps = sd[1:] / sd[:-1]
        p = np.argmax(gaps, axis=0)
        best = gaps[p, np.arange(C)]
        thresh = sd[p + 1, np.arange(C)]
        high = dens >= thresh[None, :]
        ok = (best >= ratio) & np.all(np.where(high, raw >= min_high, True), axis=0)
        calls = np.where(high, 1, -1).astype(np.int8)
        calls[:, ~ok] = 0
        X[idx] = calls
        nsets += ok
    return X, nsets


def phi_matrix(X):
    a = (X == 1).astype(np.float32)
    b = (X == -1).astype(np.float32)
    n11, n00 = a @ a.T, b @ b.T
    n10, n01 = a @ b.T, b @ a.T
    den = np.sqrt((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00))
    with np.errstate(invalid="ignore", divide="ignore"):
        phi = (n11 * n00 - n10 * n01) / den
    return np.nan_to_num(phi, nan=0.0)


def _scipy():
    # average linkage as scipy does it: tied distances (copy pairs sharing no informative
    # k-mer sit at exactly 1) are broken by merge order, so a re-implementation regroups
    # copies in about half the panel's matrices; imported here so `check` can report it
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    return fcluster, linkage, squareform


def cluster(phi, k):
    fcluster, linkage, squareform = _scipy()
    d = np.clip(1.0 - phi, 0.0, 2.0)
    np.fill_diagonal(d, 0.0)
    d = (d + d.T) / 2
    Z = linkage(squareform(d, checks=False), method="average")
    return fcluster(Z, k, criterion="maxclust") - 1


def consistent_mask(X, labels):
    a = (X == 1)
    b = (X == -1)
    high_tot = a.sum(0)
    out = np.zeros(X.shape[1], bool)
    owner = np.full(X.shape[1], -1, np.int16)
    for c in np.unique(labels):
        inC = labels == c
        hin = a[inC].sum(0)
        lin = b[inC].sum(0)
        ok = (hin == high_tot) & (high_tot > 0) & (lin == 0)
        owner[ok & ~out] = c
        out |= ok
    return out, owner


def shuffle_within_sets(X, sets, rng):
    Y = X.copy()
    for s in sets:
        idx = np.array(s)
        block = X[idx]
        perm = np.argsort(rng.random(block.shape), axis=0)
        Y[idx] = np.take_along_axis(block, perm, axis=0)
    return Y


def load_distance(outdir):
    path = os.path.join(outdir, "matrix", "whole_chrom_distance_matrix.csv")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        rows = list(csv.reader(f))
    names = rows[0][1:]
    return {(r[0], names[j]): float(v) for r in rows[1:] for j, v in enumerate(r[1:]) if v}


def distance_agreement(sets, units, sub, labels, D):
    """per chromosome number with >= 3 copies that the TE clusters split: does cutting
    those copies' whole-chromosome distances into the same number of groups give the
    same partition? (Within one number only: across homeologs distance separates the
    numbers, not the subgenomes.)"""
    if D is None:
        return []
    fcluster, linkage, squareform = _scipy()
    pos = {i: r for r, i in enumerate(sub)}
    by_num = defaultdict(list)
    for i in sub:
        by_num[units[i]["chrom"]].append(i)
    groups = [(f"chr{num:02d}", s) for num, s in sorted(by_num.items()) if len(s) >= 3]
    # homeologs on different numbers with <= 2 copies each: compare across the set
    for s in sets:
        nums = {units[i]["chrom"] for i in s}
        if len(nums) >= 2 and all(len(by_num[n]) <= 2 for n in nums):
            groups.append(("+".join(f"chr{n:02d}" for n in sorted(nums)), s))
    out = []
    for si, s in groups:
        ids = [units[i]["unit_id"] for i in s]
        te = [labels[pos[i]] for i in s]
        ng = len(set(te))
        if ng < 2:
            continue
        try:
            d = np.array([[0.0 if a == b else D[(a, b)] for b in ids] for a in ids])
        except KeyError:
            continue
        d = (d + d.T) / 2
        dl = fcluster(linkage(squareform(d, checks=False), method="average"), ng, criterion="maxclust")
        def part(lab):
            return sorted(sorted(x for x, lb in zip(ids, lab) if lb == g) for g in set(lab))
        out.append((si, part(te) == part(list(dl)), ";".join(",".join(g) for g in part(te)),
                    ";".join(",".join(g) for g in part(list(dl)))))
    return out


def length_confound(sets, units, sub, labels):
    """Sets spanning >= 2 chromosome numbers whose TE clusters split by number (each
    number in one cluster, numbers in different clusters): which cluster takes the
    shorter number? If one cluster takes it in nearly every such set, the clusters may
    be sorting chromosomes by size (repeat density per Mb differs with size), not by
    subgenome. Returns (n_sets, n_shorter_in_majority_cluster, median length ratio, rows)."""
    pos = {i: r for r, i in enumerate(sub)}
    rows = []
    for s in sets:
        by = defaultdict(list)
        for i in s:
            by[units[i]["chrom"]].append(i)
        if len(by) != 2:
            continue
        cl = {n: {labels[pos[i]] for i in ii} for n, ii in by.items()}
        if any(len(c) != 1 for c in cl.values()):
            continue
        (n1, c1), (n2, c2) = [(n, next(iter(c))) for n, c in cl.items()]
        if c1 == c2:
            continue
        L = {n: np.median([units[i]["length"] for i in by[n]]) for n in by}
        short, long_ = sorted(by, key=lambda n: L[n])
        rows.append((f"chr{short:02d}", f"chr{long_:02d}", L[long_] / L[short],
                     int(next(iter(cl[short]))), int(next(iter(cl[long_])))))
    if not rows:
        return 0, 0, float("nan"), rows
    counts = defaultdict(int)
    for r in rows:
        counts[r[3]] += 1
    return len(rows), max(counts.values()), float(np.median([r[2] for r in rows])), rows


def block_intervals(outdir, units, sets):
    """For copies in sets spanning >= 2 chromosome numbers: 0-based intervals of the
    homeology-map blocks between their number and the set's other numbers. Blocks are
    given on one anchor copy; other copies get them scaled by length (alleles are
    near-colinear). Copies with no block keep the whole chromosome."""
    path = os.path.join(outdir, "homeologs", "homeolog_blocks.tsv")
    if not os.path.exists(path):
        return 0
    blocks = defaultdict(list)  # (chrom, partner) -> [(start, end, anchor_len)]
    L = {u["unit_id"]: u["length"] for u in units}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            c, p = int(r["chrom"].replace("chr", "")), int(r["partner"].replace("chr", ""))
            blocks[(c, p)].append((int(r["start"]) - 1, int(r["end"]), L.get(r["anchor"])))
    n = 0
    for st in sets:
        nums = {units[i]["chrom"] for i in st}
        if len(nums) < 2:
            continue
        for i in st:
            u = units[i]
            iv = []
            for p in nums - {u["chrom"]}:
                for a, b, al in blocks.get((u["chrom"], p), []):
                    f = u["length"] / al if al else 1.0
                    iv.append((int(a * f), min(u["length"], int(b * f))))
            if not iv:
                continue
            iv.sort()
            merged = [list(iv[0])]
            for a, b in iv[1:]:
                if a <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])
            u["ivals"] = [tuple(x) for x in merged]
            u["block_bp"] = sum(b - a for a, b in merged)
            n += 1
    return n


def runs(labels_seq, home, min_run):
    """(start_idx, end_idx, cluster) of runs of >= min_run windows assigned to a foreign cluster."""
    out, i, n = [], 0, len(labels_seq)
    while i < n:
        c = labels_seq[i]
        if c >= 0 and c != home:
            j = i
            while j + 1 < n and labels_seq[j + 1] in (c, -2):  # tolerate 'none' windows inside a run
                j += 1
            while labels_seq[j] != c:
                j -= 1
            if sum(1 for x in labels_seq[i:j + 1] if x == c) >= min_run:
                out.append((i, j, c))
            i = j + 1
        else:
            i += 1
    return out


def blocks_clear(outdir, a):
    """True when the block-restricted run (te_subgenomes_blocks/summary.tsv,
    chosen k) keeps a consistent fraction >= --min-consistent and above its null
    maximum. Counting only over homeology-map blocks removes most of the length
    difference between copies, so a signal that survives it is not a length
    artefact (masu: falls inside its null; Cerastium alpinum: 0.91 vs 0.015)."""
    path = os.path.join(outdir, "te_subgenomes_blocks", "summary.tsv")
    if not os.path.exists(path):
        return False
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["chosen"] == "yes":
                obs, nmax = float(r["consistent_frac"]), float(r["null_max"])
                return obs >= a.min_consistent and obs > nmax
    return False


def is_confounded(n_ls, n_short, ratio, a):
    return n_ls >= 3 and n_short >= a.confound_frac * n_ls and ratio >= a.confound_ratio


def multi_number_units(sets, chrom_of):
    """Units in sets that span >= 2 chromosome numbers (sets: lists of unit ids)."""
    return {u for us in sets if len({chrom_of[u] for u in us}) >= 2 for u in us}


def haplotype_pairs(unit_ids, hap_of, D):
    """Copies that are each other's nearest copy by whole-chromosome distance and come
    from different haplotype files: the two haplotypes of one chromosome. Mutual, so
    in an AAB genome the B copy (nearest to an A copy that is nearer its own A
    partner) is left out; between files, so in a one-haplotype assembly the nearest
    copy (a homeolog in the same file) is left out too."""
    nn = {}
    for u in unit_ids:
        cand = [(D[(u, v)], v) for v in unit_ids if v != u and (u, v) in D]
        if cand:
            nn[u] = min(cand)[1]
    return sorted({tuple(sorted((u, v))) for u, v in nn.items() if nn.get(v) == u and hap_of[u] != hap_of[v]})


def haplotype_coherence(cluster_of, hap_of, chrom_of, sets, D):
    """(pairs in different clusters, pairs) over haplotype pairs inside sets of >= 2
    chromosome numbers. The two haplotypes of a chromosome come from one progenitor,
    so subgenome-specific repeats put them in one cluster; clusters that split them
    follow haplotype differences, not subgenomes. Sets holding a single number carry
    no homeolog, so their copies' clusters are not informative and are left out
    (bread wheat's unpaired seven chromosomes: 7/7 split, 0/14 in homeolog sets)."""
    if not D:
        return 0, 0
    multi = multi_number_units(sets, chrom_of)
    pairs = [p for p in haplotype_pairs(sorted(cluster_of), hap_of, D) if p[0] in multi and p[1] in multi]
    return sum(cluster_of[a] != cluster_of[b] for a, b in pairs), len(pairs)


def call_rule(obs, null_max, agree, confounded, length_cleared, a, hap=None):
    """The call, in order: consistent fraction, null, enough informative sets
    for the distance check, agreement with distance, haplotype coherence
    (hap = (split pairs, pairs); see haplotype_coherence), then the length
    check, which the block-restricted run can clear (length_cleared)."""
    if obs < a.min_consistent:
        return "none"
    if obs <= null_max:
        return "none_within_null"
    if agree[1] < a.min_agree_sets:
        return "none_too_few_sets"
    if agree[0] < a.min_agree * agree[1]:
        return "none_disagrees_with_distance"
    if hap and hap[1] >= a.min_hap_pairs and hap[0] > a.hap_split_max * hap[1]:
        return "none_haplotype_incoherent"
    if confounded and not length_cleared:
        return "none_length_confounded"
    return "subgenome_specific_repeats"


def recall(outdir, a):
    """Re-apply call_rule to an existing summary.tsv without recounting."""
    od = os.path.join(outdir, "te_subgenomes_blocks" if a.blocks else "te_subgenomes")
    path = os.path.join(od, "summary.tsv")
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return
    cleared = True if a.blocks else blocks_clear(outdir, a)
    chosen_hap = stored_coherence(outdir, od)
    for r in rows:
        n, d = (int(x) for x in r["chroms_agreeing_with_distance"].split("/"))
        conf = is_confounded(int(r["length_split_sets"]), int(r["shorter_in_one_cluster"]),
                             float(r["median_length_ratio"]), a)
        if r.get("haplotype_pairs_split"):
            hap = tuple(int(x) for x in r["haplotype_pairs_split"].split("/"))
        else:  # runs from before the guard: clusters.tsv has the chosen k's labels only
            hap = chosen_hap if r["chosen"] == "yes" else None
        r["haplotype_pairs_split"] = f"{hap[0]}/{hap[1]}" if hap else ""
        r["call"] = call_rule(float(r["consistent_frac"]), float(r["null_max"]), (n, d), conf, cleared, a, hap)
    fields = [c for c in rows[0] if c not in ("haplotype_pairs_split", "call")] + ["haplotype_pairs_split", "call"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    best = next(r for r in rows if r["chosen"] == "yes")
    log(f"{od}: k={best['k']} call {best['call']}")


def stored_coherence(outdir, od):
    """haplotype_coherence for the chosen k from <od>/clusters.tsv and sets.tsv."""
    rows = _read(os.path.join(od, "clusters.tsv")) or []
    sets = [r["units"].split(",") for r in _read(os.path.join(od, "sets.tsv")) or []]
    if not rows:
        return None
    return haplotype_coherence({r["unit"]: r["cluster"] for r in rows}, {r["unit"]: r["hap"] for r in rows},
                               {r["unit"]: r["chrom"] for r in rows}, sets, load_distance(outdir))


def _read(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def chosen_row(od):
    """The chosen-k row of <od>/summary.tsv, or None."""
    return next((r for r in _read(os.path.join(od, "summary.tsv")) or [] if r["chosen"] == "yes"), None)


def membership(od):
    """(n copies, n numbers, numbers split across clusters, "S1: chr01,... | S2: ...")
    from clusters.tsv; a number is suffixed with [haps] when its copies are split.
    Numbers whose copies sit in a set with no other number and at most two copies
    (a bare haplotype pair: no homeolog to compare with) are listed apart, as
    "no homeolog in set", and not counted as split: their clusters carry no
    subgenome information."""
    rows = _read(os.path.join(od, "clusters.tsv")) or []
    sets = [r["units"].split(",") for r in _read(os.path.join(od, "sets.tsv")) or []]
    chrom_of = {r["unit"]: r["chrom"] for r in rows}
    bare = {chrom_of[u] for us in sets if len(us) <= 2 and len({chrom_of.get(x) for x in us}) == 1
            for u in us if u in chrom_of}
    by_num = defaultdict(lambda: defaultdict(list))
    for r in rows:
        by_num[r["chrom"]][r["cluster"]].append(r["hap"])
    out = defaultdict(list)
    for num in sorted(by_num):
        if num in bare:
            continue
        cl = by_num[num]
        for c, haps in cl.items():
            out[c].append(num if len(cl) == 1 else f"{num}[{'+'.join(sorted(haps))}]")
    split = [n for n in sorted(by_num) if len(by_num[n]) > 1 and n not in bare]
    text = " | ".join(f"{c}: {','.join(out[c])}" for c in sorted(out))
    if bare:
        text += f" | no homeolog in set: {','.join(sorted(bare))}"
    return len(rows), len(by_num), split, text


def _float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


PANEL_FIELDS = ["species", "call", "k", "consistent_frac", "null_mean", "null_max", "excess_over_null", "p",
                "cluster_sizes", "sets_agreeing", "blocks_call", "blocks_consistent_frac", "blocks_null_max",
                "blocks_sets_agreeing", "n_copies", "n_numbers", "split_numbers", "painted_foreign_frac",
                "clusters"]


def panel_row(outdir):
    """One species' row of te_subgenomes_panel.tsv, or None when the stage has not run.
    blocks_* read "n/a" when the blocks run restricted nothing (same k-mers and score
    as the whole run: no set spans two numbers, or no homeology blocks)."""
    od = os.path.join(outdir, DIRS[0])
    w = chosen_row(od)
    if w is None:
        return None
    b = chosen_row(os.path.join(outdir, DIRS[1])) or {}
    if b and b.get("n_multiset_kmers") == w["n_multiset_kmers"] and b.get("consistent_frac") == w["consistent_frac"]:
        b = dict(call="n/a", consistent_frac="", null_max="", chroms_agreeing_with_distance="")
    cf, nm = _float(w["consistent_frac"]), _float(w["null_max"])
    n_copies, n_numbers, split, text = membership(od)
    ff = [x for x in (_float(r["foreign_frac"]) for r in _read(os.path.join(od, "copies.tsv")) or []) if x is not None]
    return dict(
        species=os.path.basename(os.path.normpath(outdir)), call=w["call"], k=w["k"],
        consistent_frac=w["consistent_frac"], null_mean=w["null_mean"], null_max=w["null_max"],
        excess_over_null=f"{cf - nm:.4f}" if cf is not None and nm is not None else "",
        p=w["p"], cluster_sizes=w["cluster_sizes"], sets_agreeing=w["chroms_agreeing_with_distance"],
        blocks_call=b.get("call", ""), blocks_consistent_frac=b.get("consistent_frac", ""),
        blocks_null_max=b.get("null_max", ""), blocks_sets_agreeing=b.get("chroms_agreeing_with_distance", ""),
        n_copies=n_copies, n_numbers=n_numbers, split_numbers=",".join(split),
        painted_foreign_frac=f"{sum(ff) / len(ff):.3f}" if ff else "", clusters=text)


def write_panel(results_dir, out):
    """te_subgenomes_panel.tsv: one row per species under results_dir that has the stage's output."""
    rows = [r for r in (panel_row(d) for d in sorted(glob.glob(os.path.join(results_dir, "*", "")), key=str.lower))
            if r]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=PANEL_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


def plot_painting(outdir):
    """te_subgenomes/painting.png: every copy as a row of windows coloured by the
    cluster its markers fit best (grey: ambiguous, white: no markers), grouped by
    chromosome number. Returns the path, or None without windows.tsv."""
    od = os.path.join(outdir, DIRS[0])
    wins = _read(os.path.join(od, "windows.tsv"))
    if not wins:
        return None
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    home = {r["unit"]: r["cluster"] for r in _read(os.path.join(od, "clusters.tsv")) or []}
    by_unit = defaultdict(list)
    for r in wins:
        by_unit[r["unit"]].append((int(r["start"]), int(r["end"]), r["assigned"]))
    units = sorted(by_unit, key=lambda u: (u.split("_", 1)[-1], u))
    clusters = sorted({a for v in by_unit.values() for *_, a in v if a.startswith("S")} | set(home.values()))
    palette = ["#2a6fbb", "#d1495b", "#3c9d5d", "#e0a526", "#7b52ab", "#4bb3c4"]
    colour = {c: palette[i % len(palette)] for i, c in enumerate(clusters)}
    colour.update(ambiguous="#bdbdbd", none="#ffffff")
    fig, ax = plt.subplots(figsize=(10, max(2.5, 0.16 * len(units) + 1)))
    y, ticks, prev = 0, [], None
    for u in units:
        num = u.split("_", 1)[-1]
        if prev is not None and num != prev:
            y += 0.6
        prev = num
        for a, b, lab in by_unit[u]:
            ax.barh(y, (b - a + 1) / 1e6, left=(a - 1) / 1e6, height=0.85, color=colour.get(lab, "#bdbdbd"),
                    linewidth=0)
        ticks.append((y, f"{u}  ({home.get(u, '?')})"))
        y += 1
    ax.set_yticks([t for t, _ in ticks])
    ax.set_yticklabels([lab for _, lab in ticks], fontsize=5)
    ax.invert_yaxis()
    ax.set_xlabel("position (Mb)")
    call = (chosen_row(od) or {}).get("call", "")
    ax.set_title(f"{os.path.basename(os.path.normpath(outdir))}: windows painted by subgenome-specific repeat "
                 f"k-mers (call: {call}); label = cluster of the whole copy", fontsize=8)
    ax.legend(handles=[Patch(color=colour[c], label=c) for c in clusters] +
              [Patch(color="#bdbdbd", label="ambiguous")], fontsize=6, loc="lower right", frameon=False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    path = os.path.join(od, "painting.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


DEFAULTS = dict(k=15, min_high=20, ratio=10.0, max_kmers=300_000, null=200, max_k=4, window=500_000,
                llr=5.0, min_run=3, procs=4, seed=1, blocks=False, no_paint=False, k_tolerance=0.9,
                min_consistent=0.15, min_agree=2 / 3, min_agree_sets=5, confound_frac=0.8,
                confound_ratio=1.5, hap_split_max=0.25, min_hap_pairs=5)


def add_arguments(ap):
    """The stage's options (shared by `ploidyspec te-subgenomes` and `all`)."""
    d = DEFAULTS
    ap.add_argument("--te-k", dest="te_k", type=int, default=d["k"],
                    help=f"k-mer size for the repeat k-mers (<= 16; default {d['k']})")
    ap.add_argument("--min-high", type=int, default=d["min_high"],
                    help=f"occurrences a copy needs to count as high for a k-mer (default {d['min_high']})")
    ap.add_argument("--ratio", type=float, default=d["ratio"],
                    help=f"density ratio between high and low copies (default {d['ratio']:g}: near-absence)")
    ap.add_argument("--max-kmers", type=int, default=d["max_kmers"],
                    help="multi-set k-mers kept for clustering and the null")
    ap.add_argument("--null", type=int, default=d["null"], help=f"shuffles (default {d['null']})")
    ap.add_argument("--max-k", type=int, default=d["max_k"], help="most clusters tried")
    ap.add_argument("--te-window", dest="te_window", type=int, default=d["window"],
                    help=f"painting window in bp (default {d['window']})")
    ap.add_argument("--llr", type=float, default=d["llr"], help="nats between best and second cluster")
    ap.add_argument("--min-run", type=int, default=d["min_run"],
                    help="windows in a foreign run reported in foreign_segments.tsv")
    ap.add_argument("--seed", type=int, default=d["seed"])
    ap.add_argument("--no-paint", action="store_true")
    ap.add_argument("--k-tolerance", type=float, default=d["k_tolerance"],
                    help="k = the smallest k whose consistent fraction is >= this times the best")
    ap.add_argument("--min-consistent", type=float, default=d["min_consistent"],
                    help="provisional call threshold on the consistent fraction (panel: allo >= 0.17, auto <= 0.08)")
    ap.add_argument("--min-agree", type=float, default=d["min_agree"],
                    help="fraction of informative chromosomes whose TE split must match the distance split")
    ap.add_argument("--min-agree-sets", type=int, default=d["min_agree_sets"],
                    help="informative chromosomes/sets needed for the distance check; fewer -> none_too_few_sets "
                         "(skate 4/4, Staurocalyptus 2/3, Alchemilla 1/1 were called on too few)")
    ap.add_argument("--confound-frac", type=float, default=d["confound_frac"])
    ap.add_argument("--confound-ratio", type=float, default=d["confound_ratio"],
                    help="length-confounded when one cluster takes the shorter number in >= --confound-frac "
                         "of split cross-number sets and their median length ratio is >= this; the "
                         "block-restricted run, when it holds up, clears it (see blocks_clear)")
    ap.add_argument("--hap-split-max", type=float, default=d["hap_split_max"],
                    help="haplotype guard: largest share of haplotype pairs (in sets of >= 2 chromosome "
                         f"numbers) allowed in different clusters (default {d['hap_split_max']:g}); more -> "
                         "none_haplotype_incoherent")
    ap.add_argument("--min-hap-pairs", type=int, default=d["min_hap_pairs"],
                    help=f"haplotype pairs needed before the guard applies (default {d['min_hap_pairs']})")


def options(args=None, **kw):
    """The stage's options: defaults, then whatever add_arguments put on args
    (--te-k/--te-window land on k/window), then kw."""
    o = dict(DEFAULTS)
    if args is not None:
        o.update({key: getattr(args, key) for key in DEFAULTS
                  if key not in ("k", "window") and hasattr(args, key)})
        o["k"] = getattr(args, "te_k", o["k"])
        o["window"] = getattr(args, "te_window", o["window"])
    o.update(kw)
    return argparse.Namespace(**o)


def compute_te_subgenomes(outdir, a, samtools_bin=None):
    """Whole chromosomes (with painting), then homeology-map blocks (no
    painting, reusing the whole run's candidate k-mers), then the whole run's
    call again so that a blocks run that holds up can clear the length check."""
    whole = argparse.Namespace(**{**vars(a), "blocks": False})
    run_one(outdir, whole, samtools_bin)
    if os.path.exists(os.path.join(outdir, "homeologs", "homeolog_blocks.tsv")):
        run_one(outdir, argparse.Namespace(**{**vars(a), "blocks": True, "no_paint": True}), samtools_bin)
        if os.path.exists(os.path.join(outdir, DIRS[0], "summary.tsv")):
            recall(outdir, whole)
    else:
        log("te-subgenomes: no homeologs/homeolog_blocks.tsv (run windowed-homeologs) -- "
            "no blocks run, so the length check cannot be cleared")
    plot_painting(outdir)
    return chosen_row(os.path.join(outdir, DIRS[0]))


def main(argv=None):
    """Standalone entry (scripts/te_subgenomes.py): one run, whole or --blocks."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    add_arguments(ap)
    ap.add_argument("--procs", type=int, default=DEFAULTS["procs"])
    ap.add_argument("--blocks", action="store_true",
                    help="count copies in cross-number sets only over their homeology-map blocks "
                         "(writes te_subgenomes_blocks/)")
    ap.add_argument("--recall", action="store_true",
                    help="re-apply the call rule to an existing summary.tsv (no counting)")
    ap.add_argument("--samtools", default=None, help="samtools, to re-extract cleaned-up chroms/ FASTAs")
    cli = ap.parse_args(argv)
    args = options(cli, blocks=cli.blocks)
    if cli.recall:
        recall(cli.outdir, args)
        return
    run_one(cli.outdir, args, cli.samtools)
    if not args.blocks:
        plot_painting(cli.outdir)


def run_one(outdir, args, samtools_bin=None):
    """One run (args.blocks picks whole chromosomes or homeology-map blocks)."""
    if args.k > 16:
        raise SystemExit("--k must be <= 16 (uint32 codes)")

    od = os.path.join(outdir, DIRS[1] if args.blocks else DIRS[0])
    os.makedirs(od, exist_ok=True)
    units = load_units(outdir, samtools_bin)
    sets, n_pairs = homeologous_sets(outdir, units)
    if args.blocks:
        nb = block_intervals(outdir, units, sets)
        log(f"block-restricted counting for {nb} copies in cross-number sets")
    lengths_mb = np.array([u.get("block_bp", u["length"]) / 1e6 for u in units])
    log(f"{len(units)} units, {len(sets)} homeologous sets (sizes {sorted(len(s) for s in sets)}), {n_pairs} homeolog pairs used")
    with open(os.path.join(od, "sets.tsv"), "w") as f:
        f.write("set\tunits\n")
        for si, s in enumerate(sets):
            f.write(f"{si}\t{','.join(units[i]['unit_id'] for i in s)}\n")

    in_set = sorted({i for s in sets for i in s})
    G.update(k=args.k, min_high=args.min_high)

    cache = os.path.join(od, f"counts_k{args.k}_h{args.min_high}.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        cand, counts = z["cand"], z["counts"]
        log(f"loaded {cache}: {len(cand)} candidate k-mers")
    else:
        whole = os.path.join(outdir, DIRS[0], f"counts_k{args.k}_h{args.min_high}.npz")
        if args.blocks and os.path.exists(whole):
            cand = np.load(whole)["cand"]
            log(f"candidates from {whole}")
        else:
            log(f"pass 1: k-mers with >= {args.min_high} occurrences per copy")
            with Pool(args.procs) as p:
                parts = p.map(job_candidates, [units[i] for i in in_set], chunksize=1)
            cand = np.unique(np.concatenate(parts))
        log(f"{len(cand)} candidate k-mers; pass 2: their counts in every copy")
        G["cand"] = cand
        with Pool(args.procs) as p:
            rows = p.map(job_lookup, [units[i] for i in in_set], chunksize=1)
        counts = np.zeros((len(units), len(cand)), np.uint32)
        for i, r in zip(in_set, rows):
            counts[i] = r
        np.savez(cache, cand=cand, counts=counts)

    X, nsets = differential(counts, lengths_mb, sets, args.min_high, args.ratio)
    multi = np.flatnonzero(nsets >= 2)
    log(f"differential in >= 1 set: {(nsets >= 1).sum()}, in >= 2 sets: {len(multi)}")
    rng = np.random.default_rng(args.seed)
    if len(multi) > args.max_kmers:
        multi = np.sort(rng.choice(multi, args.max_kmers, replace=False))
    Xm = X[:, multi]
    with open(os.path.join(od, "per_set.tsv"), "w") as f:
        f.write("set\tn_units\tn_differential\n")
        for si, s in enumerate(sets):
            f.write(f"{si}\t{len(s)}\t{int((X[s[0]] != 0).sum())}\n")

    sub = np.array(in_set)
    phi = phi_matrix(Xm[sub])
    with open(os.path.join(od, "phi.tsv"), "w") as f:
        f.write("unit\t" + "\t".join(units[i]["unit_id"] for i in sub) + "\n")
        for r, i in enumerate(sub):
            f.write(units[i]["unit_id"] + "\t" + "\t".join(f"{v:.3f}" for v in phi[r]) + "\n")

    max_set = max(len(s) for s in sets) if sets else 0
    ks = list(range(2, max(2, min(args.max_k, max_set)) + 1))
    sets_local = [[int(np.searchsorted(sub, i)) for i in s] for s in sets]
    results = []
    for k in ks:
        labels = cluster(phi, k)
        cons, owner = consistent_mask(Xm[sub], labels)
        obs = cons.mean() if len(cons) else 0.0
        null = []
        for _ in range(args.null):
            Y = shuffle_within_sets(Xm[sub], sets_local, rng)
            lab = cluster(phi_matrix(Y), k)
            null.append(consistent_mask(Y, lab)[0].mean() if Y.shape[1] else 0.0)
        null = np.array(null)
        sd = null.std()
        z = (obs - null.mean()) / sd if sd > 0 else float("nan")
        p = (1 + (null >= obs).sum()) / (1 + len(null))
        # does the grouping just follow the haplotype files?
        hap_groups = defaultdict(set)
        for r, i in enumerate(sub):
            hap_groups[labels[r]].add(units[i]["hap"])
        hap_pure = all(len(v) == 1 for v in hap_groups.values())
        results.append(dict(k=k, labels=labels, owner=owner, cons=cons, obs=obs, null_mean=null.mean(),
                            null_sd=null.std(), z=z, p=p, hap_pure=hap_pure,
                            sizes=np.bincount(labels, minlength=k).tolist()))
        results[-1]["null_max"] = float(null.max())
        log(f"k={k}: consistent {obs:.4f} vs null {null.mean():.4f}±{null.std():.4f} (max {null.max():.4f}) p={p:.3g} "
            f"sizes={results[-1]['sizes']} clusters_follow_hap_files={hap_pure}")

    if not results:
        log("no sets with >= 2 copies; nothing to cluster")
        return
    # z grows with k as the null tightens; take the smallest k that keeps most of the consistency
    top = max(r["obs"] for r in results)
    best = next(r for r in results if r["obs"] >= args.k_tolerance * top)
    D = load_distance(outdir)
    cleared = True if args.blocks else blocks_clear(outdir, args)
    ids = {i: units[i]["unit_id"] for i in sub}
    hap_of = {ids[i]: units[i]["hap"] for i in sub}
    chrom_of = {ids[i]: units[i]["chrom"] for i in sub}
    id_sets = [[ids[i] for i in s if i in ids] for s in sets]
    for r in results:
        r["hap"] = haplotype_coherence({ids[i]: int(r["labels"][pos]) for pos, i in enumerate(sub)},
                                       hap_of, chrom_of, id_sets, D)
        agr = distance_agreement(sets, units, sub, r["labels"], D)
        r["agree"] = (sum(a[1] for a in agr), len(agr))
        n_ls, n_short, ratio, lrows = length_confound(sets, units, sub, r["labels"])
        r["length"] = (n_ls, n_short, ratio)
        r["confounded"] = is_confounded(n_ls, n_short, ratio, args)
        r["call"] = call_rule(r["obs"], r["null_max"], r["agree"], r["confounded"], cleared, args, r["hap"])
        if r is best:
            best_agr, best_lrows = agr, lrows
    with open(os.path.join(od, "summary.tsv"), "w") as f:
        f.write("k\tchosen\tn_multiset_kmers\tconsistent_frac\tnull_mean\tnull_max\tp\tcluster_sizes\t"
                "clusters_follow_hap_files\tchroms_agreeing_with_distance\tlength_split_sets\t"
                "shorter_in_one_cluster\tmedian_length_ratio\thaplotype_pairs_split\tcall\n")
        for r in results:
            call = r["call"]
            f.write(f"{r['k']}\t{'yes' if r is best else 'no'}\t{Xm.shape[1]}\t{r['obs']:.4f}\t{r['null_mean']:.4f}\t"
                    f"{r['null_max']:.4f}\t{r['p']:.3g}\t{','.join(map(str, r['sizes']))}\t{r['hap_pure']}\t"
                    f"{r['agree'][0]}/{r['agree'][1]}\t{r['length'][0]}\t{r['length'][1]}\t"
                    f"{r['length'][2]:.2f}\t{r['hap'][0]}/{r['hap'][1]}\t{call}\n")
    with open(os.path.join(od, "distance_agreement.tsv"), "w") as f:
        f.write("chrom\tagrees\tte_partition\tdistance_partition\n")
        for row in best_agr:
            f.write("\t".join(map(str, row)) + "\n")
    with open(os.path.join(od, "length_check.tsv"), "w") as f:
        f.write("shorter\tlonger\tlength_ratio\tshorter_cluster\tlonger_cluster\n")
        for a, b, rr, c1, c2 in best_lrows:
            f.write(f"{a}\t{b}\t{rr:.2f}\tS{c1 + 1}\tS{c2 + 1}\n")
    log(f"call: {best['call']}")
    log(f"chosen k={best['k']} (consistent {best['obs']:.4f}); chromosomes agreeing with distance {best['agree'][0]}/{best['agree'][1]}")
    k = best["k"]
    labels = best["labels"]
    with open(os.path.join(od, "clusters.tsv"), "w") as f:
        f.write("unit\thap\tchrom\tset\tcluster\n")
        set_of = {i: si for si, s in enumerate(sets) for i in s}
        for r, i in enumerate(sub):
            u = units[i]
            f.write(f"{u['unit_id']}\t{u['hap']}\tchr{u['chrom']:02d}\t{set_of[i]}\tS{labels[r] + 1}\n")

    # markers: consistent k-mers (from all multi-set k-mers, not just the subsample)
    full_multi = np.flatnonzero(nsets >= 2)
    cons_all, owner_all = consistent_mask(X[sub][:, full_multi], labels)
    mk = full_multi[cons_all]
    mown = owner_all[cons_all]
    log(f"subgenome markers (k={k}): " + ", ".join(f"S{c + 1}={int((mown == c).sum())}" for c in range(k)))
    if len(mk) == 0 or args.no_paint:
        return
    order = np.argsort(cand[mk])
    G.update(allm=cand[mk][order], gid=mown[order].astype(np.int64), window=args.window, ngroups=k)
    with Pool(args.procs) as p:
        painted = p.map(job_paint, [units[i] for i in sub], chunksize=1)

    # rates[g, h]: markers of g per bp in copies of cluster h
    tot = np.zeros((k, k))
    bp = np.zeros(k)
    for r, i in enumerate(sub):
        tot[:, labels[r]] += painted[r].sum(0)
        bp[labels[r]] += units[i]["length"]
    rates = (tot + 1.0) / bp[None, :]
    with open(os.path.join(od, "rates.tsv"), "w") as f:
        f.write("marker_set\t" + "\t".join(f"in_S{h + 1}_per_Mb" for h in range(k)) + "\n")
        for g in range(k):
            f.write(f"S{g + 1}\t" + "\t".join(f"{rates[g, h] * 1e6:.2f}" for h in range(k)) + "\n")

    W = args.window
    seg_rows, copy_rows = [], []
    with open(os.path.join(od, "windows.tsv"), "w") as fw:
        fw.write("unit\tstart\tend\t" + "\t".join(f"n_S{g + 1}" for g in range(k)) + "\tassigned\tllr\n")
        for r, i in enumerate(sub):
            u = units[i]
            home = labels[r]
            seq_labels = []
            for wi, cnt in enumerate(painted[r]):
                start = wi * W
                end = min(u["length"], start + W)
                if end <= start:
                    continue
                lam = rates * (end - start)  # (g, h)
                ll = (cnt[:, None] * np.log(lam) - lam).sum(0)
                o = np.argsort(ll)[::-1]
                llr = ll[o[0]] - ll[o[1]]
                if cnt.sum() == 0:
                    a, lab = "none", -2
                elif llr >= args.llr:
                    a, lab = f"S{o[0] + 1}", int(o[0])
                else:
                    a, lab = "ambiguous", -1
                seq_labels.append(lab)
                fw.write(f"{u['unit_id']}\t{start + 1}\t{end}\t" + "\t".join(map(str, cnt)) + f"\t{a}\t{llr:.1f}\n")
            n = len(seq_labels)
            nh = sum(1 for x in seq_labels if x == home)
            nf = sum(1 for x in seq_labels if x >= 0 and x != home)
            segs = runs(seq_labels, home, args.min_run)
            for s0, s1, c in segs:
                seg_rows.append((u["unit_id"], f"S{home + 1}", f"S{c + 1}", s0 * W, min(u["length"], (s1 + 1) * W)))
            copy_rows.append((u["unit_id"], u["hap"], f"chr{u['chrom']:02d}", f"S{home + 1}", n, nh / n if n else 0,
                              nf / n if n else 0, len(segs)))
    with open(os.path.join(od, "copies.tsv"), "w") as f:
        f.write("unit\thap\tchrom\tcluster\tn_windows\thome_frac\tforeign_frac\tn_foreign_runs\n")
        for row in copy_rows:
            f.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in row) + "\n")
    with open(os.path.join(od, "foreign_segments.tsv"), "w") as f:
        f.write("unit\thome\tforeign\tstart\tend\n")
        for row in seg_rows:
            f.write("\t".join(map(str, row)) + "\n")
    hf = [c[5] for c in copy_rows]
    log(f"painting: median home fraction {np.median(hf):.3f}; {len(seg_rows)} foreign runs >= {args.min_run} windows")



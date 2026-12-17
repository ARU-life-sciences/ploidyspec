"""
Chromosome fusions between haplotype copies (rediploidization, line 1). A fusion
in only some haplotypes splits a tetrasomic quartet into a fused and an unfused
lineage that can no longer pair freely -- the mechanism Xie et al. 2026
documented in the snow carps. Detected by k-mer *containment*: a fused
scaffold contains most of the k-mers of *two* chromosome numbers, where an
ordinary chromosome contains only background levels of any other. Tested on
(a) placed copies much longer than their siblings (reusing the matrix stage's
shared-k-mer counts, no new k-mer work) and (b) unplaced chromosome-length
scaffolds whose headers matched no chromosome number (new k-mer tables, built
only for those few sequences). A placed copy's partner must also be enriched
over the copy's unfused siblings, which rules out shared ancient homeology
and siblings that are only fragments.
"""

import csv
import math
import os
import re
import statistics
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

from .common import log, matrix_dir, rediploidization_dir, run_logex_batch, sum_hist_distinct
from .kmer_tables import build_one, ktab_prefix_path

DEFAULT_LONG_RATIO = 1.4
DEFAULT_ORPHAN_MIN_FRAC = 0.5
DEFAULT_CONTAINMENT_Z = 10.0
DEFAULT_SIBLING_EXCESS = 2.5
MIN_FRAC_OF_TOP = 0.25


# --- fusion detection -------------------------------------------------------


def robust_background(values):
    """(median, scaled MAD) of a list of containment values; MAD floored so a
    near-constant background can't make every small deviation look significant."""
    med = statistics.median(values)
    mad = statistics.median(abs(v - med) for v in values) * 1.4826
    return med, max(mad, 1e-3)


def containment_components(containments, background, z_min):
    """
    Chromosome numbers whose k-mers are contained in a scaffold far above the
    background rate. containments: {chrom: containment of that chromosome's
    best-matching copy in the scaffold}. Returns [(chrom, containment, z)],
    strongest first. Requires a robust z >= z_min, at least twice the
    background median, and at least MIN_FRAC_OF_TOP of the strongest hit. The
    last one matters when the background is near zero (little shared repeat
    content): the MAD then sits at its floor and repeat k-mers shared by every
    chromosome would otherwise clear the z test everywhere (caught on
    simulated genomes, where the shared-TE background is ~0.02 vs ~0.58 for
    the real fusion partner).
    """
    med, mad = background
    top = max(containments.values(), default=0.0)
    hits = []
    for chrom, c in containments.items():
        z = (c - med) / mad
        if z >= z_min and c >= 2 * med and c >= MIN_FRAC_OF_TOP * top:
            hits.append((chrom, c, z))
    return sorted(hits, key=lambda h: -h[1])


def long_copy_outliers(units, long_ratio):
    """Placed copies at >= long_ratio x the median length of their same-chromosome
    siblings -- the length signature of a fusion. Needs >=1 sibling."""
    by_chrom = defaultdict(list)
    for u in units:
        by_chrom[u["chrom"]].append(u)
    out = []
    for chrom, copies in by_chrom.items():
        for u in copies:
            sibs = [int(s["length"]) for s in copies if s["unit_id"] != u["unit_id"]]
            if sibs and int(u["length"]) >= long_ratio * statistics.median(sibs):
                out.append(u)
    return out


def load_pair_counts(outdir):
    """{(unit_a, unit_b): (shared, kmers_a, kmers_b, chosen_k)} from whole_chrom_pairs.tsv,
    keyed both ways round."""
    path = os.path.join(matrix_dir(outdir), "whole_chrom_pairs.tsv")
    counts = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s, na, nb = int(r["shared"]), int(r["kmers_a"]), int(r["kmers_b"])
            k = int(r["chosen_k"])
            counts[(r["unit_a"], r["unit_b"])] = (s, na, nb, k)
            counts[(r["unit_b"], r["unit_a"])] = (s, nb, na, k)
    return counts


def placed_background(units, counts, exclude):
    """Containment of every copy in every *different-chromosome* copy (smaller in
    larger), skipping units in `exclude` -- the species' no-fusion baseline."""
    vals = []
    ids = [u["unit_id"] for u in units if u["unit_id"] not in exclude]
    chrom = {u["unit_id"]: u["chrom"] for u in units}
    for i, a in enumerate(ids):
        for b in ids[i + 1 :]:
            if chrom[a] == chrom[b] or (a, b) not in counts:
                continue
            s, na, nb, _ = counts[(a, b)]
            vals.append(s / max(min(na, nb), 1))
    return vals


def haps_by_chrom(units):
    out = defaultdict(set)
    for u in units:
        out[u["chrom"]].add(u["hap"])
    return out


def fusion_row(scaffold, hap, length, origin, own_chrom, hits, chrom_haps, k):
    """One fusions.tsv row. A fusion needs >=2 component chromosome numbers; it's
    'supported' when every non-own component is missing from this haplotype
    (the partner was absorbed, not duplicated)."""
    components = [h[0] for h in hits]
    if own_chrom is not None and own_chrom not in components:
        components = [own_chrom] + components
    partners = [c for c in components if c != own_chrom]
    if len(components) < 2:
        status = "no_fusion_signal"
    elif hap and all(hap not in chrom_haps.get(c, set()) for c in partners):
        status = "fusion"
    else:
        status = "candidate_partner_present"
    return dict(
        scaffold=scaffold,
        hap=hap,
        length=length,
        origin=origin,
        components="+".join(f"chr{c:02d}" for c in sorted(components)),
        containment=",".join(f"chr{c:02d}:{v:.3f}" for c, v, _ in hits),
        lineage_divergence=",".join(f"chr{c:02d}:{lineage_divergence(v, k):.4f}" for c, v, _ in hits),
        max_z=f"{max((z for _, _, z in hits), default=0):.1f}",
        status=status,
    )


def lineage_divergence(containment, k):
    """Mash-style per-base divergence between the fused lineage and the unfused
    copies of a component chromosome, from k-mer containment: -ln(c)/k. Ranks
    fusions by how long the fused lineage has been diverging (SchYoun1: chr19+22
    ~0.053, chr11+14 ~0.015, matching the order of Xie et al. 2026's waves)."""
    return -math.log(containment) / k if containment > 0 else float("inf")


def own_fraction(counts, a, b):
    """Fraction of a's k-mers shared with b. Normalised by a's own k-mer count, so
    a fragmentary copy reads the same per-k-mer rate as a complete one."""
    s, na, _, _ = counts[(a, b)]
    return s / max(na, 1)


def sibling_excess(units, counts, u, partner_chrom):
    """How enriched partner_chrom is in copy u relative to u's least-enriched
    sibling copy (best partner copy each time). A fused copy carries the partner,
    an unfused sibling only shares background or ancient-homeolog k-mers:
    SchCurv1 HAP3_chr19 has chr22 at 3.4x its unfused siblings, while
    drMyrSpic1 HAP1_chr13 (a full copy next to a 15 Mb fragment) has its
    homeologs chr03/chr09 at 0.9x. None when u has no sibling to compare."""
    partners = [v["unit_id"] for v in units if v["chrom"] == partner_chrom]

    def best(a):
        vals = [own_fraction(counts, a, p) for p in partners if (a, p) in counts]
        return max(vals) if vals else None

    sibs = [best(v["unit_id"]) for v in units
            if v["chrom"] == u["chrom"] and v["unit_id"] != u["unit_id"]]
    sibs = [s for s in sibs if s is not None]
    own = best(u["unit_id"])
    if own is None or not sibs:
        return None
    return own / max(min(sibs), 1e-9)


def detect_placed_fusions(units, counts, long_ratio, z_min, min_excess=DEFAULT_SIBLING_EXCESS):
    long_units = long_copy_outliers(units, long_ratio)
    if not long_units:
        return []
    exclude = {u["unit_id"] for u in long_units}
    bg_vals = placed_background(units, counts, exclude)
    if len(bg_vals) < 10:
        return []
    background = robust_background(bg_vals)
    chrom_haps = haps_by_chrom(units)
    k = max(c[3] for c in counts.values())
    rows = []
    for u in long_units:
        best = {}
        for v in units:
            if v["chrom"] == u["chrom"] or (v["unit_id"], u["unit_id"]) not in counts:
                continue
            s, nv, _, _ = counts[(v["unit_id"], u["unit_id"])]
            best[v["chrom"]] = max(best.get(v["chrom"], 0.0), s / max(nv, 1))
        hits = containment_components(best, background, z_min)
        excess = {c: sibling_excess(units, counts, u, c) for c, _, _ in hits}
        kept = [h for h in hits if excess[h[0]] is None or excess[h[0]] >= min_excess]
        row = fusion_row(u["unit_id"], u["hap"], int(u["length"]), "placed_long_copy",
                         u["chrom"], kept, chrom_haps, k)
        row["sibling_excess"] = ",".join(
            f"chr{c:02d}:{excess[c]:.2f}" for c, _, _ in hits if excess[c] is not None)
        rows.append(row)
    return rows


def orphan_candidates(outdir, units, min_len, orphan_min_frac):
    """Unplaced sequences long enough to be whole (possibly fused) chromosomes."""
    path = os.path.join(outdir, "unplaced.tsv")
    if not os.path.exists(path):
        return []
    median_len = statistics.median(int(u["length"]) for u in units)
    cutoff = max(min_len, orphan_min_frac * median_len)
    hap_of_source = defaultdict(set)
    for u in units:
        hap_of_source[u["source"]].add(u["hap"])
    out = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["reason"] == "below-min-len" or int(r["length"]) < cutoff:
                continue
            haps = hap_of_source.get(r["source"], set())
            out.append(
                dict(
                    unit_id="ORPHAN_" + re.sub(r"[^A-Za-z0-9]+", "_", r["seq_id"]).strip("_"),
                    seq_id=r["seq_id"],
                    source=r["source"],
                    length=r["length"],
                    hap=next(iter(haps)) if len(haps) == 1 else "",
                )
            )
    return out


def orphan_containments(outdir, orphan, units, k, tools, threads):
    """{chrom: best containment of that chromosome's copies in the orphan scaffold},
    cached in rediploidization/orphan_containment.tsv so reruns skip the Logex work."""
    samtools_bin, fastk_bin, logex_bin, histex_bin = tools
    cache = os.path.join(rediploidization_dir(outdir), "orphan_containment.tsv")
    cached = defaultdict(dict)
    if os.path.exists(cache):
        with open(cache) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cached[r["orphan"]][r["unit_id"]] = float(r["containment"])
    per_unit = cached.get(orphan["unit_id"])
    if not per_unit:
        build_one(samtools_bin, fastk_bin, orphan, k, outdir)
        for u in units:  # rebuilds tables removed by --cleanup; no-op otherwise
            build_one(samtools_bin, fastk_bin, u, k, outdir)
        o_prefix = ktab_prefix_path(outdir, orphan["unit_id"], k)
        per_unit = {}

        def do_batch(i, batch):
            prefixes = [o_prefix] + [ktab_prefix_path(outdir, u["unit_id"], k) for u in batch]
            pairs = [(0, j + 1) for j in range(len(batch))]
            tmp = os.path.join(outdir, "tmp_rediploidization", f"{orphan['unit_id']}_{i}")
            shared = run_logex_batch(logex_bin, histex_bin, prefixes, pairs, tmp)
            return {
                u["unit_id"]: shared[(0, j + 1)] / max(sum_hist_distinct(histex_bin, prefixes[j + 1]), 1)
                for j, u in enumerate(batch)
            }

        chunk = 7
        with ThreadPoolExecutor(max_workers=threads) as ex:
            futs = [ex.submit(do_batch, i, units[i : i + chunk]) for i in range(0, len(units), chunk)]
            for fut in as_completed(futs):
                per_unit.update(fut.result())
        new_file = not os.path.exists(cache)
        with open(cache, "a", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            if new_file:
                w.writerow(["orphan", "unit_id", "k", "containment"])
            for uid, c in sorted(per_unit.items()):  # filled in thread completion order
                w.writerow([orphan["unit_id"], uid, k, f"{c:.6f}"])
    chrom_of = {u["unit_id"]: u["chrom"] for u in units}
    best = {}
    for uid, c in per_unit.items():
        if uid in chrom_of:
            best[chrom_of[uid]] = max(best.get(chrom_of[uid], 0.0), c)
    return best


def detect_orphan_fusions(outdir, units, orphans, k, tools, threads, z_min):
    chrom_haps = haps_by_chrom(units)
    rows = []
    for o in orphans:
        log(f"  orphan scaffold {o['seq_id']} ({int(o['length']) / 1e6:.1f} Mb): k-mer containment vs {len(units)} copies")
        best = orphan_containments(outdir, o, units, k, tools, threads)
        if len(best) < 3:
            continue
        hits = containment_components(best, robust_background(list(best.values())), z_min)
        rows.append(
            fusion_row(o["seq_id"], o["hap"], int(o["length"]), "unplaced_scaffold", None, hits, chrom_haps, k)
        )
    return rows

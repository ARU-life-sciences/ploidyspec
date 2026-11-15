"""
Rediploidization: how far, and where, a polyploid genome has returned to
diploid-like (disomic) structure. Combines three lines of evidence that the
other stages already compute, plus one new k-mer test:

1. Chromosome fusions between haplotype copies (the new test). A fusion in
   only some haplotypes splits a tetrasomic quartet into a fused and an unfused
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

2. Lineage structure within each chromosome number (>=3 copies): copies split
   into two groups by whole-chromosome distance (same bipartition as
   te_marker_fraction_by_lineage.tsv), read three ways -- whole-chromosome
   distance split, TE-marker split (if te-markers has run), and *where* along the
   chromosome the split holds, from the windowed track (whole chromosome vs one
   region, e.g. SchCurv1 chr19 vs chr17).

3. Ancient (WGD-derived) pairing between different chromosome numbers, from the
   homeologs stage, with distance_ratio as the resolution measure. Pairs that a
   detected fusion explains are relabelled, not counted as WGD pairs.
   Chromosomes with < 3 copies are pooled with their homeolog partner, or,
   failing that, with their reciprocal best match across a significant
   genome-wide bipartition from the structure stage.

4. Residual tetrasomy between homeologs (residual.py): stretches where a
   homeolog pair's copies are still as close as alleles, from the
   windowed-homeologs tracks. A pooled pair split into lineages on the whole
   chromosome but keeping such stretches reads as partially_resolved.

The state labels are descriptive readings of sequence data from one
individual -- not proof of inheritance mode, which needs segregation data.
Code: fusions.py (1), lineages.py and ibd.py (2), this module (3, 4 and the
driver). Thresholds are provisional (tuned on the snow carp anchors) and exposed as
CLI flags; see OUTPUTS.md.
"""

import csv
import os
import statistics
from collections import Counter, defaultdict

from .common import homeologs_dir, log, rediploidization_dir
from .fusion_profile import PROFILE_FIELDS, fusion_profiles
from .fusions import (
    DEFAULT_SIBLING_EXCESS,
    load_pair_counts,
    haps_by_chrom,
    detect_placed_fusions,
    orphan_candidates,
    detect_orphan_fusions,
)
from .homeology_map import BLOCKS_TSV, read_summary as read_map_summary
from .ibd import DEFAULT_IBD_RATIO, IBD_MIN_SEGMENT_FRAC, ibd_cut_for, IBD_FIELDS, ibd_tracts, ibd_copy_frac
from .kmer_tables import load_sequences
from .lineages import (
    load_windowed,
    load_te_split,
    load_te_groups,
    copy_state,
    split_lineages,
    pooled_state,
    lineage_switches,
    chromosome_lineages,
)
from .residual import FIELDS as RESIDUAL_FIELDS, residual_tetrasomy
from .subgenome_report import load_whole_chrom_distances

DEFAULT_PARTITION_Z = 10.0
PARTITION_MIN_GROUP_FRAC = 0.25


# --- ancient pairing ----------------------------------------------------------


def load_ancient_pairs(outdir):
    """{chrom: (partner_chrom, distance_ratio)} for FDR-accepted homeolog pairs."""
    path = os.path.join(homeologs_dir(outdir), "ploidy_ancestry_summary.tsv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("homeolog_partner"):
                ratio = r.get("distance_ratio")
                out[int(r["chrom"].replace("chr", ""))] = (
                    int(r["homeolog_partner"].replace("chr", "")),
                    float(ratio) if ratio else None,
                )
    return out


def load_chrom_distances(outdir):
    """{(chrom_a, chrom_b): distance} between chromosome numbers (both orders),
    from the homeologs stage's ranked candidates."""
    path = os.path.join(homeologs_dir(outdir), "homeolog_candidates_ranked.tsv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a, b = int(r["chrom_a"].replace("chr", "")), int(r["chrom_b"].replace("chr", ""))
            out[(a, b)] = out[(b, a)] = float(r.get("adjusted_distance") or r["distance"])
    return out


def reciprocal_matches(group_a, group_b, cdist):
    """{chrom: partner} for chromosomes that are each other's closest match in the
    opposite group (both directions recorded)."""
    def nearest(c, others):
        cands = [(cdist[(c, o)], o) for o in others if (c, o) in cdist]
        return min(cands)[1] if cands else None

    out = {}
    for a in group_a:
        b = nearest(a, group_b)
        if b is not None and nearest(b, group_a) == a:
            out[a], out[b] = b, a
    return out


def load_partition_pairs(outdir, z_min):
    """
    Partners from a diffuse genome-wide bipartition, for species where the
    homeologs stage accepted no pairs but the structure stage found a
    significant 2-group split of chromosome numbers (daInuConz1, dmRanRepe1,
    dcCerAlpi1). Uses the k=2 partition when its z >= z_min and the smaller
    group holds >= PARTITION_MIN_GROUP_FRAC of the chromosomes -- a 2-vs-rest
    split is one tight pair, not two subgenomes. Each chromosome is paired with
    its reciprocal best match in the other group. Returns ({chrom: partner}, z).
    """
    path = os.path.join(outdir, "structure", "genome_partition.tsv")
    if not os.path.exists(path):
        return {}, None
    with open(path) as f:
        row = next((r for r in csv.DictReader(f, delimiter="\t") if r["k"] == "2"), None)
    if row is None or float(row["z_score"]) < z_min:
        return {}, None
    groups = [[int(c.strip().replace("chr", "")) for c in g.split(",")]
              for g in row["groups"].split("|")]
    if len(groups) != 2 or min(map(len, groups)) < PARTITION_MIN_GROUP_FRAC * sum(map(len, groups)):
        return {}, None
    return reciprocal_matches(groups[0], groups[1], load_chrom_distances(outdir)), float(row["z_score"])


# --- driver -------------------------------------------------------------------


def _fmt(v, nd=2):
    return "" if v is None else f"{v:.{nd}f}"


def compute_rediploidization(outdir, k_values, min_len, thresholds, tools_fn, threads):
    seq_tsv = os.path.join(outdir, "sequences.tsv")
    units = load_sequences(seq_tsv)
    for u in units:
        u["chrom"] = int(u["chrom"])
    counts = load_pair_counts(outdir)
    dist = load_whole_chrom_distances(outdir)

    log("rediploidization: fusion detection (placed long copies)")
    fusions = detect_placed_fusions(units, counts, thresholds["long_ratio"], thresholds["containment_z"],
                                    thresholds.get("sibling_excess", DEFAULT_SIBLING_EXCESS))
    orphans = orphan_candidates(outdir, units, min_len, thresholds["orphan_min_frac"])
    if orphans:
        k = max((c[3] for c in counts.values()), default=max(k_values))
        log(f"rediploidization: {len(orphans)} unplaced chromosome-length scaffold(s), k={k}")
        fusions += detect_orphan_fusions(outdir, units, orphans, k, tools_fn(), threads, thresholds["containment_z"])

    n_tested = len(fusions)
    fusions = [f for f in fusions if f["status"] != "no_fusion_signal"]
    log(f"rediploidization: {n_tested} long/unplaced scaffold(s) tested, {len(fusions)} with fusion signal")
    profile_rows = []
    if any(f["status"] == "fusion" for f in fusions):
        by_id = {u["unit_id"]: u for u in units}
        by_seq = {o["seq_id"]: o for o in orphans}
        fused_units = {f["scaffold"]: by_id.get(f["scaffold"]) or by_seq.get(f["scaffold"])
                       for f in fusions if f["status"] == "fusion"}
        fused_units = {k: v for k, v in fused_units.items() if v is not None}
        log("rediploidization: divergence along fused chromosomes")
        profile_rows = fusion_profiles(outdir, rediploidization_dir(outdir), units, fusions, fused_units,
                                       tools_fn(), thresholds.get("window_k", 15),
                                       thresholds.get("window", 250_000))

    fused_in = defaultdict(lambda: defaultdict(set))  # chrom -> partner -> haps
    for f in fusions:
        if f["status"] != "fusion":
            continue
        comps = [int(c[3:]) for c in f["components"].split("+")]
        for c in comps:
            for p in comps:
                if p != c:
                    fused_in[c][p].add(f["hap"])

    log("rediploidization: lineage structure per chromosome")
    windowed = load_windowed(outdir)
    ibd = ibd_cut_for(windowed, thresholds.get("ibd_ratio", DEFAULT_IBD_RATIO))
    ibd_cut = ibd[0] if ibd else None
    ibd_min_bp = int(IBD_MIN_SEGMENT_FRAC * thresholds["min_segment_bp"])
    tracts = ibd_tracts(windowed, ibd_cut, ibd_min_bp)
    if ibd:
        log(f"rediploidization: IBD below {ibd_cut:.5f} (k-mer distance; allelic level {ibd[1]:.5f}); "
            f"{len(tracts)} near-identical copy tract(s) >= {ibd_min_bp / 1e6:g} Mb")
    lineages = chromosome_lineages(units, dist, windowed, load_te_split(outdir), thresholds, ibd,
                                   load_te_groups(outdir))
    switches = lineage_switches(units, dist, windowed, thresholds["min_segment_bp"])
    if switches:
        log(f"rediploidization: lineage switches along {len(switches)} chromosome(s)")
    ancient = load_ancient_pairs(outdir)
    partition, partition_z = {}, None
    if not ancient:
        partition, partition_z = load_partition_pairs(
            outdir, thresholds.get("partition_z", DEFAULT_PARTITION_Z))
        if partition:
            log(f"rediploidization: no homeolog pairs; pooling {len(partition)} chromosomes by "
                f"reciprocal match across the k=2 genome partition (z={partition_z:.1f})")
    all_haps = sorted({u["hap"] for u in units})
    chrom_haps = haps_by_chrom(units)
    residual_rows, residual, residual_null = residual_tetrasomy(
        outdir, {u["unit_id"]: u["chrom"] for u in units}, thresholds)
    if residual:
        log(f"rediploidization: residual tetrasomy in {sum(1 for r in residual.values() if r['residual_bp'])}"
            f" of {len(residual)} homeolog-paired chromosomes (null run length {residual_null} windows)")

    ids_by_chrom = defaultdict(list)
    for u in units:
        ids_by_chrom[u["chrom"]].append(u["unit_id"])
    block_partners = load_block_partners(outdir)

    rows = []
    for chrom, lin in sorted(lineages.items()):
        fusion_desc = "; ".join(
            f"with chr{p:02d} in {','.join(sorted(h))}" for p, h in sorted(fused_in[chrom].items())
        )
        partner = ancient.get(chrom)
        if partner is None:
            ancient_state, partner_str, ratio = "unpaired", "", None
        else:
            partner_str, ratio = f"chr{partner[0]:02d}", partner[1]
            ancient_state = "fusion_partner" if partner[0] in fused_in[chrom] else "paired"
        pooled_with = ""
        if fused_in[chrom]:
            state, basis = "fusion_lineages", "fusion"
        elif lin["n_copies"] >= 3:
            state, basis = copy_state(lin["n_copies"], lin["balanced"], lin["dist_split"],
                                      lin["te_split"], lin["extent"], thresholds,
                                      lin.get("dist_split_ibd"), lin.get("te_split_ibd")), "copies"
        else:
            if ancient_state == "paired" and partner[0] in ids_by_chrom:
                mate, pool_basis = partner[0], "homeolog_pool"
            elif partition.get(chrom) in ids_by_chrom:
                mate, pool_basis = partition[chrom], "partition_pool"
            else:
                mate = None
            pooled = split_lineages(ids_by_chrom[chrom] + ids_by_chrom[mate], dist) if mate else None
            if pooled:
                ga, gb, balanced, pooled_ratio = pooled
                lin = dict(lin, group_a=",".join(ga), group_b=",".join(gb),
                           dist_split=pooled_ratio)
                state, basis = pooled_state(balanced, pooled_ratio, thresholds), pool_basis
                pooled_with = f"chr{mate:02d}"
                if state == "resolved_lineages" and residual.get(chrom, {}).get("residual_bp"):
                    state = "partially_resolved"
            else:
                state, basis = "not_assessable", "none"
        outlier = ""
        if state == "one_divergent_copy":
            ga, gb = lin["group_a"].split(","), lin["group_b"].split(",")
            outlier = (ga if len(ga) == 1 else gb)[0].split("_")[0]
        rows.append(
            dict(
                chrom=f"chr{chrom:02d}",
                n_copies=lin["n_copies"],
                haps_missing=",".join(h for h in all_haps if h not in chrom_haps[chrom]),
                fusion=fusion_desc,
                group_a=lin["group_a"],
                group_b=lin["group_b"],
                dist_split=_fmt(lin["dist_split"]),
                dist_split_ibd=_fmt(lin.get("dist_split_ibd")),
                te_split=_fmt(lin["te_split"]),
                te_split_ibd=_fmt(lin.get("te_split_ibd")),
                window_split_frac=_fmt(lin["window_split_frac"]),
                split_extent=lin["extent"],
                split_extent_raw=lin.get("extent_raw", ""),
                window_covered=_fmt(lin.get("covered")),
                window_null_q95=_fmt(lin.get("window_null")),
                split_segments=lin["segments"],
                split_segments_ibd=lin.get("ibd_segments", ""),
                ibd_window_frac=_fmt(lin.get("ibd_window_frac"), 3),
                copy_state=state,
                state_basis=basis,
                pooled_with=pooled_with,
                outlier_hap=outlier,
                ancient_partner=partner_str,
                distance_ratio=_fmt(ratio),
                ancient_state=ancient_state,
                residual_bp=residual[chrom]["residual_bp"] if chrom in residual else "",
                residual_frac=_fmt(residual[chrom]["residual_frac"], 3) if chrom in residual else "",
                residual_terminal_bp=residual[chrom]["terminal_bp"] if chrom in residual else "",
                residual_support=residual.get(chrom, {}).get("residual_support", ""),
                residual_segments=residual.get(chrom, {}).get("residual_segments", ""),
                residual_controlled=residual.get(chrom, {}).get("controlled", ""),
                residual_partners=residual.get(chrom, {}).get("partners", ""),
                exchange_bp=residual[chrom]["exchange_bp"] if chrom in residual else "",
                exchange_support=residual.get(chrom, {}).get("exchange_support", ""),
                exchange_segments=residual.get(chrom, {}).get("exchange_segments", ""),
                block_partners=block_partners.get(chrom, ""),
                lineage_switches=switches.get(chrom, ""),
            )
        )

    rdir = rediploidization_dir(outdir)
    write_tsv(os.path.join(rdir, "fusions.tsv"), fusions,
              ["scaffold", "hap", "length", "origin", "components", "containment",
               "sibling_excess", "lineage_divergence", "max_z", "status", "junction_mb",
               "junction_agreement", "near_junction_div", "arm_end_div", "junction_gradient",
               "fused_within_div"])
    if profile_rows:
        write_tsv(os.path.join(rdir, "fusion_profile.tsv"),
                  [dict(r, d_unfused=f"{r['d_unfused']:.5f}",
                        d_fused="" if r["d_fused"] is None else f"{r['d_fused']:.5f}") for r in profile_rows],
                  PROFILE_FIELDS)
    write_tsv(os.path.join(rdir, "rediploidization_by_chrom.tsv"), rows, list(rows[0]) if rows else [])
    if residual_rows:
        write_tsv(os.path.join(rdir, "residual_tetrasomy.tsv"), residual_rows, RESIDUAL_FIELDS)
    if ibd_cut:
        write_tsv(os.path.join(rdir, "ibd_tracts.tsv"), tracts, IBD_FIELDS)
    ibd_info = None if not ibd else dict(cut=ibd_cut, copy_frac=ibd_copy_frac(windowed, ibd_cut),
                                         n_tracts=len(tracts))
    summary = summarize(rows, fusions, partition_z, residual_null, read_map_summary(outdir), ibd_info)
    write_tsv(os.path.join(rdir, "rediploidization_summary.tsv"), summary, ["metric", "value"])
    log(f"wrote fusions.tsv, rediploidization_by_chrom.tsv, rediploidization_summary.tsv in {rdir}")
    return rows, fusions, summary


def load_block_partners(outdir):
    """{chrom: "chr05:12.3Mb,chr09:4.0Mb"} from the homeology map's blocks (the
    reference haplotype's copy of each chromosome)."""
    path = os.path.join(homeologs_dir(outdir), BLOCKS_TSV)
    if not os.path.exists(path):
        return {}
    bp = defaultdict(lambda: defaultdict(int))
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            bp[int(r["chrom"][3:])][r["partner"]] += int(r["length"])
    return {c: ",".join(f"{p}:{v / 1e6:.1f}Mb" for p, v in sorted(d.items(), key=lambda x: -x[1]))
            for c, d in bp.items()}


def summarize(rows, fusions, partition_z=None, residual_null=None, homeology=None, ibd=None):
    n = len(rows)
    out = [dict(metric="n_chromosome_numbers", value=n)]
    for basis in ("copies", "homeolog_pool", "partition_pool", "fusion", "none"):
        out.append(dict(metric=f"state_basis:{basis}",
                        value=sum(1 for r in rows if r.get("state_basis") == basis)))
    for state in ("tetrasomic_like", "candidate", "partially_resolved", "resolved_lineages",
                  "fusion_lineages", "one_divergent_copy", "not_assessable"):
        k = sum(1 for r in rows if r["copy_state"] == state)
        out.append(dict(metric=f"copy_state:{state}", value=k))
    outliers = Counter(r["outlier_hap"] for r in rows if r.get("outlier_hap"))
    if outliers:
        hap, k = outliers.most_common(1)[0]
        # one haplotype isolated on most chromosomes points at that haplotype
        # (assembly quality, or a divergent copy) rather than per-chromosome biology
        out.append(dict(metric="most_frequent_outlier_hap", value=f"{hap} ({k} chromosomes)"))
    confirmed = [f for f in fusions if f["status"] == "fusion"]
    out.append(dict(metric="n_distinct_fusions", value=len({f["components"] for f in confirmed})))
    out.append(dict(metric="n_fused_scaffolds", value=len(confirmed)))
    out.append(dict(metric="n_fusion_candidates_partner_present",
                    value=sum(1 for f in fusions if f["status"] == "candidate_partner_present")))
    if partition_z is not None:
        out.append(dict(metric="partition_pool_z", value=f"{partition_z:.2f}"))
    paired = [r for r in rows if r["ancient_state"] == "paired"]
    out.append(dict(metric="ancient_paired_chromosomes", value=len(paired)))
    ratios = [float(r["distance_ratio"]) for r in paired if r["distance_ratio"]]
    if ratios:
        out.append(dict(metric="ancient_distance_ratio_median", value=f"{statistics.median(ratios):.2f}"))
        if len(ratios) >= 2 and statistics.mean(ratios) > 0:
            out.append(dict(metric="ancient_distance_ratio_cv",
                            value=f"{statistics.stdev(ratios) / statistics.mean(ratios):.2f}"))
    tested = [r for r in rows if r.get("residual_bp") not in ("", None)]
    if tested:
        hit = [r for r in tested if r["residual_bp"]]
        bp = sum(r["residual_bp"] for r in hit)
        out += [dict(metric="residual_tested_chromosomes", value=len(tested)),
                dict(metric="residual_chromosomes", value=len(hit)),
                dict(metric="residual_bp", value=bp),
                dict(metric="residual_terminal_frac",
                     value=f"{sum(r['residual_terminal_bp'] for r in hit) / bp:.2f}" if bp else ""),
                dict(metric="residual_null_run_windows", value=residual_null),
                dict(metric="residual_controlled", value=tested[0].get("residual_controlled", ""))]
        ex = [r for r in tested if r.get("exchange_bp")]
        out += [dict(metric="exchange_chromosomes", value=len(ex)),
                dict(metric="exchange_bp", value=sum(r["exchange_bp"] for r in ex)),
                dict(metric="exchange_list", value=";".join(
                    f"{r['chrom']}({r['exchange_support']})" for r in ex))]
    if ibd:
        masked = [r for r in rows if r.get("split_segments_ibd")]
        out += [dict(metric="ibd_cut", value=f"{ibd['cut']:.5f}"),
                dict(metric="ibd_copy_frac",
                     value="" if ibd["copy_frac"] is None else f"{ibd['copy_frac']:.3f}"),
                dict(metric="ibd_tracts", value=ibd["n_tracts"]),
                dict(metric="ibd_masked_split_chromosomes", value=len(masked)),
                dict(metric="ibd_masked_split_list", value=";".join(r["chrom"] for r in masked))]
    sw = [r for r in rows if r.get("lineage_switches")]
    out += [dict(metric="lineage_switch_chromosomes", value=len(sw)),
            dict(metric="lineage_switch_list", value=";".join(r["chrom"] for r in sw))]
    # segmental homeology from the genome-wide map (homeology_map.py)
    for key in ("duplicated_frac", "n_blocks", "n_partner_pairs", "multi_partner_chromosomes",
                "multi_partner_list", "block_dist_median", "block_dist_cv", "n_lore_blocks", "lore_bp",
                "lore_frac", "lore_terminal_frac", "lore_pairs", "n_near_allelic_blocks"):
        if homeology and key in homeology:
            out.append(dict(metric=f"map_{key}", value=homeology[key]))
    return out


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

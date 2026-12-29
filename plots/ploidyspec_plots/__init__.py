"""
ploidyspec-plots: the figures for a ploidyspec run, drawn from the tables it
wrote. `ploidyspec-plots --outdir DIR` draws every figure whose tables are present
in a species directory, and `ploidyspec-plots --panel DIR` the panel's poly-space
PCA (poly_space_loadings.tsv and poly_space_pca.png). ploidyspec itself (Rust)
writes the tables and no figures; `ploidyspec all` runs this before the report
when it is on PATH (or named by PLOIDYSPEC_PLOTS).

Each figure goes through the plotting function the Python version (up to 0.3.0)
drew it with (copied to figures.py), with its data read back from the tables. Those
hold distances to 5-6 decimal places where the Python stages plotted
full-precision values, so a figure can differ from the Python stage's in a few
pixels: a heatmap cell one colour step away, a line's antialiasing, a colourbar
tick, and two copies at the same rounded distance in the other order along a
clustered heatmap's axis (dev/golden/plots_compare.py: 702 figures of 17 cases,
122 byte-identical, none different beyond that). A figure from the same tables is
the same file every time.
"""

import csv
import os
from collections import defaultdict

from .figures import log

__version__ = "0.5.0"


def _read(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _float(v):
    return None if v in (None, "") else float(v)


def _chrom(label):
    """'chr07' -> 7"""
    return int(label[3:])


def matrix_plots(outdir):
    import numpy as np

    from .figures import plot_heatmap, plot_heatmap_contrast, plot_k_resolution_diagnostic

    mdir = os.path.join(outdir, "matrix")
    path = os.path.join(mdir, "whole_chrom_distance_matrix.csv")
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    ids = rows[0][1:]
    distance = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    plot_heatmap(outdir, ids, None, distance)
    plot_heatmap_contrast(outdir, ids, None, distance)
    out = ["matrix/whole_chrom_distance_heatmap.png", "matrix/whole_chrom_distance_heatmap_contrast.png"]
    multi = _read(os.path.join(mdir, "whole_chrom_multi_k.tsv"))
    if multi:
        summaries = {}
        for r in multi:
            pk = dict(distance=_float(r["distance"]), resolution_limited=r["resolution_limited"] == "True")
            summaries.setdefault((r["unit_a"], r["unit_b"]), {"per_k": {}})["per_k"][int(r["k"])] = pk
        k_values = sorted({int(r["k"]) for r in multi})
        plot_k_resolution_diagnostic(outdir, k_values, summaries)
        out.append("matrix/k_resolution_diagnostic.png")
    return out


def homeolog_plots(outdir):
    from .figures import plot_ranked_distances, plot_reordered_heatmap

    ranked = _read(os.path.join(outdir, "homeologs", "homeolog_candidates_ranked.tsv"))
    if ranked is None:
        return []
    # cross_chrom_distances' order: itertools.combinations over the sorted numbers
    pairs = sorted((_chrom(r["chrom_a"]), _chrom(r["chrom_b"]), r) for r in ranked)
    pair_dist = {(i, j): float(r["distance"]) for i, j, r in pairs}
    accepted = [(i, j) for i, j, r in pairs if r["accepted"] == "True"]
    chrom_nums = sorted({c for i, j, _ in pairs for c in (i, j)})
    plot_ranked_distances(outdir, pair_dist, accepted)
    plot_reordered_heatmap(outdir, chrom_nums, pair_dist, accepted)
    out = ["homeologs/homeolog_pairs.png"]
    if len(chrom_nums) >= 3:
        out.append("homeologs/homeolog_pairs_reordered_heatmap.png")
    return out


def homeology_map_plot(outdir):
    from .figures import BLOCKS_TSV, MAP_TSV, plot_map

    hdir = os.path.join(outdir, "homeologs")
    rows = _read(os.path.join(hdir, MAP_TSV))
    blocks = _read(os.path.join(hdir, BLOCKS_TSV))
    if not rows or blocks is None:
        return []
    per_anchor = {}
    for r in rows:
        per_anchor.setdefault(r["anchor"], []).append((int(r["win_start"]), int(r["win_end"]), _chrom(r["chrom"])))
    for b in blocks:
        b["start"], b["length"] = int(b["start"]), int(b["length"])
    plot_map(hdir, per_anchor, blocks)
    return ["homeologs/homeology_map.png"]


WINDOWED_SETS = [
    ("windowed", "windowed_all.tsv", "windowed_genome_overview.png",
     "Genome-wide windowed haplotype k-mer divergence (relative chromosome position)"),
    ("homeologs", "windowed_homeologs_all.tsv", "windowed_homeologs_overview.png",
     "Windowed k-mer divergence between candidate ancestral (paleopolyploid) chromosome pairs"),
]


def windowed_plots(outdir):
    from .figures import plot_group, plot_group_heatmap, plot_overview, plot_overview_heatmap

    out = []
    for sub, tsv, png, title in WINDOWED_SETS:
        d = os.path.join(outdir, sub)
        rows = _read(os.path.join(d, tsv))
        if not rows:
            continue
        if "distance" not in rows[0]:
            # tables from before the position-free rewrite (2026-10-07) carry a symmetric
            # jaccard_distance at equal coordinates (OUTPUTS.md: re-run them); the stages
            # still read them, but their figures are not redrawn from them
            log(f"plots: {sub}/{tsv} is in the pre-2026-10 format (jaccard_distance); its figures are skipped")
            continue
        rows_by_label = defaultdict(list)
        for r in rows:
            for k in ("win_start", "win_end", "chrom_a", "chrom_b", "kmers_a", "shared"):
                r[k] = int(r[k])
            r["containment"], r["distance"] = float(r["containment"]), float(r["distance"])
            rows_by_label[r["group"]].append(r)
        for label, label_rows in rows_by_label.items():
            plot_group(d, label, label_rows)
            plot_group_heatmap(d, label, label_rows)
            out += [f"{sub}/windowed_{label}.png", f"{sub}/windowed_{label}_heatmap.png"]
        plot_overview(d, dict(rows_by_label), title, png)
        plot_overview_heatmap(d, dict(rows_by_label), title, png.replace(".png", "_heatmap.png"))
        out += [f"{sub}/{png}", f"{sub}/{png.replace('.png', '_heatmap.png')}"]
    return out


def fusion_plots(outdir):
    from .figures import plot_profile

    rdir = os.path.join(outdir, "rediploidization")
    rows = _read(os.path.join(rdir, "fusion_profile.tsv"))
    fusions = _read(os.path.join(rdir, "fusions.tsv")) or []
    if not rows:
        return []
    by_scaffold = defaultdict(list)
    for r in rows:
        by_scaffold[r["scaffold"]].append(dict(win_start=int(r["win_start"]), win_end=int(r["win_end"]),
                                               component=r["component"], d_unfused=float(r["d_unfused"]),
                                               d_fused=_float(r["d_fused"])))
    out = []
    for f in fusions:
        prof = by_scaffold.get(f["scaffold"])
        if f.get("status") != "fusion" or not prof:
            continue
        safe = "".join(ch if ch.isalnum() else "_" for ch in f["scaffold"])
        title = (f"{f['scaffold']} ({f['components']}): fused vs unfused lineage along the fusion"
                 + (f"; junction {f['junction_mb']} Mb, gradient {f['junction_gradient']}"
                    if f.get("junction_mb") else ""))
        plot_profile(os.path.join(rdir, f"fusion_profile_{safe}.png"), prof, title)
        out.append(f"rediploidization/fusion_profile_{safe}.png")
    return out


def te_marker_plots(outdir):
    from .figures import plot_painted_track

    sdir = os.path.join(outdir, "subgenomes")
    if not os.path.isdir(sdir):
        return []
    out = []
    prefix = "te_markers_windowed_"
    for name in sorted(os.listdir(sdir)):
        if not (name.startswith(prefix) and name.endswith(".tsv")):
            continue
        rows = _read(os.path.join(sdir, name))
        if not rows:
            continue
        stem = name[len(prefix):-len(".tsv")]
        units = sorted({r["unit"] for r in rows})
        # the file is te_markers_windowed_{unit_a}x{unit_b}.tsv; unit ids can hold an x
        pair = next(((a, b) for a in units for b in units if a != b and f"{a}x{b}" == stem), None)
        if pair is None:
            log(f"plots: cannot tell the two units apart in {name}; skipped")
            continue
        for r in rows:
            r["win_start"], r["win_end"] = int(r["win_start"]), int(r["win_end"])
        plot_painted_track(outdir, pair[0], pair[1], rows)
        out.append(f"subgenomes/{prefix}{stem}.png")
    return out


def te_subgenome_plots(outdir):
    from .figures import plot_painting

    path = plot_painting(outdir)
    return [os.path.relpath(path, outdir)] if path else []


SPECIES_PLOTS = [matrix_plots, homeolog_plots, homeology_map_plot, windowed_plots, fusion_plots,
                 te_marker_plots, te_subgenome_plots]


def species_plots(outdir):
    out = []
    for fn in SPECIES_PLOTS:
        out += fn(outdir)
    log(f"plots: {len(out)} figure(s) in {outdir}")
    return out


def panel_plots(panel_dir, categories_path=None):
    """poly_space_loadings.tsv and poly_space_pca.png from the panel's
    panel_summary.tsv and rediploidization_panel.tsv: the same features the panel
    stage computes (panel.features), so the PCA is the Python panel's."""
    from .figures import features, poly_space, read_tsv

    summary = {r["species"]: r for r in read_tsv(os.path.join(panel_dir, "panel_summary.tsv")) or []}
    if not summary:
        log(f"plots: no panel_summary.tsv in {panel_dir}")
        return []
    redip = {r["species"]: r for r in read_tsv(os.path.join(panel_dir, "rediploidization_panel.tsv")) or []}
    categories = {}
    if categories_path:
        categories = {r["species"]: r["category"] for r in read_tsv(categories_path) or []}
    supp = os.path.join(panel_dir, "supplementary")
    os.makedirs(supp, exist_ok=True)
    poly_space(features(summary, None, redip), categories, supp)
    return [p for p in ("supplementary/poly_space_loadings.tsv", "supplementary/poly_space_pca.png")
            if os.path.exists(os.path.join(panel_dir, p))]


def main(argv=None):
    import argparse

    p = argparse.ArgumentParser(
        prog="ploidyspec-plots",
        description="Draw ploidyspec's figures from the tables a species directory (or a panel "
        "directory) holds; the Rust ploidyspec writes the tables and no figures.")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--outdir", help="species results directory")
    g.add_argument("--panel", help="panel directory (panel_summary.tsv, rediploidization_panel.tsv)")
    p.add_argument("--categories", default=None,
                   help="with --panel: optional TSV (species, category) used only to colour the PCA plot")
    p.add_argument("--version", action="version", version=f"ploidyspec-plots {_version()}")
    args = p.parse_args(argv)
    if args.panel:
        panel_plots(args.panel, args.categories)
    else:
        species_plots(args.outdir)


def _version():
    return __version__

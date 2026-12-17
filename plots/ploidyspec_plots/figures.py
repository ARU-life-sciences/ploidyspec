"""
The figures ploidyspec draws, one function per figure: the plotting functions of
the archived Python version (archive/python/ploidyspec/), copied verbatim so the
figures stay the same file for file, with the few helpers they need. The
drawing code is maintained here; the archived copies are not.
"""

import csv
import math
import os
import sys
import time
from collections import defaultdict

import numpy as np


# from common.py
def log(msg):
    ts = time.strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", file=sys.stderr, flush=True)


# from common.py
def _output_subdir(outdir, name):
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    return d


# from common.py
def matrix_dir(outdir):
    """Whole-chromosome distance matrix, ploidy/homology reports, heatmaps."""
    return _output_subdir(outdir, "matrix")


# from common.py
def homeologs_dir(outdir):
    """Ancient (paleopolyploid) homeolog pairs and their windowed tracks."""
    return _output_subdir(outdir, "homeologs")


# from common.py
def subgenomes_dir(outdir):
    """Fossil-TE marker output, windowed subgenome painting, auto/allo index."""
    return _output_subdir(outdir, "subgenomes")


# from whole_matrix.py
def average_linkage_order(distance):
    """Pure-numpy agglomerative (average-linkage) leaf ordering -- no scipy dependency."""
    n = distance.shape[0]
    if n <= 2:
        return list(range(n))

    dist = {}
    for i in range(n):
        for j in range(i + 1, n):
            dist[(i, j)] = float(distance[i, j])

    def get_d(a, b):
        return dist[(a, b)] if a < b else dist[(b, a)]

    size = {i: 1 for i in range(n)}
    children = {}
    active = list(range(n))
    next_id = n
    while len(active) > 1:
        best = None
        for ii in range(len(active)):
            for jj in range(ii + 1, len(active)):
                a, b = active[ii], active[jj]
                d = get_d(a, b)
                if best is None or d < best[0]:
                    best = (d, a, b)
        _, a, b = best
        na, nb = size[a], size[b]
        new_id = next_id
        next_id += 1
        for c in active:
            if c == a or c == b:
                continue
            newd = (na * get_d(a, c) + nb * get_d(b, c)) / (na + nb)
            key = (new_id, c) if new_id < c else (c, new_id)
            dist[key] = newd
        size[new_id] = na + nb
        children[new_id] = (a, b)
        active = [c for c in active if c not in (a, b)] + [new_id]

    order = []

    def visit(node):
        if node < n:
            order.append(node)
        else:
            left, right = children[node]
            visit(left)
            visit(right)

    visit(active[0])
    return order


# from whole_matrix.py
def plot_heatmap(outdir, ids, units, distance):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(ids)
    order = average_linkage_order(distance)

    ordered_ids = [ids[i] for i in order]
    ordered_mat = distance[np.ix_(order, order)]

    # Mash-corrected distances are an estimated substitution rate, not a bounded
    # [0,1] Jaccard fraction -- most real comparisons land well under 0.2, so a
    # fixed vmax=1 (appropriate for raw Jaccard) leaves the whole matrix looking
    # washed out. Calibrate to the data's own max instead.
    vmax = float(np.max(distance)) if distance.size else 1.0
    if vmax <= 0:
        vmax = 1.0

    fig_w = max(6, n * 0.25)
    fig, ax = plt.subplots(figsize=(fig_w, fig_w))
    im = ax.imshow(ordered_mat, cmap="viridis_r", vmin=0, vmax=vmax)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(ordered_ids, rotation=90, fontsize=max(3, 8 - n // 20))
    ax.set_yticklabels(ordered_ids, fontsize=max(3, 8 - n // 20))
    ax.set_title(
        f"Whole-chromosome Mash-corrected k-mer divergence (multi-k consensus)\n"
        f"color scale: 0-{vmax:.3f}",
        fontsize=9,
        wrap=True,
    )
    fig.colorbar(im, ax=ax, shrink=0.7, label="distance")
    fig.tight_layout()
    fig.savefig(
        os.path.join(matrix_dir(outdir), "whole_chrom_distance_heatmap.png"), dpi=150
    )
    plt.close(fig)


# from whole_matrix.py
def plot_heatmap_contrast(outdir, ids, units, distance):
    """Diagonal-masked, contrast-stretched version of plot_heatmap. The fixed
    0-1 color scale wastes most of its dynamic range on the near-zero
    true-homolog block (and the trivial 0 diagonal), compressing whatever
    structure exists in the unrelated-pair background into a flat band.
    Masking the diagonal and rescaling color to the 2nd-98th percentile of the
    remaining off-diagonal values -- the same trick used to make Hi-C contact
    maps readable -- surfaces that structure, e.g. subgenome block patterns."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    n = len(ids)
    order = average_linkage_order(distance)
    ordered_ids = [ids[i] for i in order]
    ordered_mat = distance[np.ix_(order, order)].copy()

    off_diag = ordered_mat[~np.eye(n, dtype=bool)]
    if off_diag.size == 0:
        return
    vmin, vmax = np.percentile(off_diag, [2, 98])
    np.fill_diagonal(ordered_mat, np.nan)

    cmap = plt.get_cmap("viridis_r").copy()
    cmap.set_bad("white")

    fig_w = max(6, n * 0.25)
    fig, ax = plt.subplots(figsize=(fig_w, fig_w))
    im = ax.imshow(ordered_mat, cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(ordered_ids, rotation=90, fontsize=max(3, 8 - n // 20))
    ax.set_yticklabels(ordered_ids, fontsize=max(3, 8 - n // 20))
    ax.set_title(
        f"Diagonal-masked, contrast-stretched distance\n"
        f"(2nd-98th pct: {vmin:.3f}-{vmax:.3f})",
        fontsize=9,
        wrap=True,
    )
    fig.colorbar(im, ax=ax, shrink=0.7, label="distance")
    fig.tight_layout()
    fig.savefig(
        os.path.join(matrix_dir(outdir), "whole_chrom_distance_heatmap_contrast.png"),
        dpi=150,
    )
    plt.close(fig)


# from whole_matrix.py
def plot_k_resolution_diagnostic(outdir, k_values, summaries):
    """Per-pair distance-vs-k, marking where pairs cross into resolution-limited
    territory -- the empirical version of "how far back can this k-mer sweep see"."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ks_sorted = sorted(k_values)
    fig, ax = plt.subplots(figsize=(7, 5))
    for s in summaries.values():
        xs, ys, colors = [], [], []
        for k in ks_sorted:
            pk = s["per_k"][k]
            if pk["distance"] is None:
                continue
            xs.append(k)
            ys.append(pk["distance"])
            colors.append("crimson" if pk["resolution_limited"] else "steelblue")
        if len(xs) < 2:
            continue
        ax.plot(xs, ys, color="0.75", linewidth=0.6, alpha=0.5, zorder=1)
        ax.scatter(xs, ys, c=colors, s=6, alpha=0.6, zorder=2)

    ax.set_xlabel("k")
    ax.set_ylabel("Mash-corrected distance")
    ax.set_title(
        "Per-pair distance vs k\nred = below the chance-collision noise floor at that k",
        fontsize=9,
        wrap=True,
    )
    ax.set_xticks(ks_sorted)
    all_dists = [
        pk["distance"]
        for s in summaries.values()
        for pk in s["per_k"].values()
        if pk["distance"] is not None
    ]
    ax.set_ylim(0, max(all_dists) * 1.05 if all_dists else 1)
    fig.tight_layout()
    fig.savefig(
        os.path.join(matrix_dir(outdir), "k_resolution_diagnostic.png"), dpi=150
    )
    plt.close(fig)


# from homeologs.py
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


# from homeologs.py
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


# from homeology_map.py
MAP_TSV = "homeology_map.tsv"


# from homeology_map.py
BLOCKS_TSV = "homeolog_blocks.tsv"


# from homeology_map.py
def plot_map(hdir, per_anchor, blocks):
    """Each chromosome a bar, painted by the chromosome its blocks lie on."""
    if not per_anchor:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    anchors = sorted(per_anchor, key=lambda a: per_anchor[a][0][2])
    chroms = sorted({x[2] for a in anchors for x in per_anchor[a][:1]})
    cmap = plt.get_cmap("tab20")
    color = {f"chr{c:02d}": cmap(i % 20) for i, c in enumerate(chroms)}
    fig, ax = plt.subplots(figsize=(10, max(2.5, 0.28 * len(anchors) + 1)))
    for y, a in enumerate(anchors):
        end = per_anchor[a][-1][1]
        ax.barh(y, end / 1e6, color="0.88", height=0.7)
        for b in (b for b in blocks if b["anchor"] == a):
            matched = b.get("reciprocal") == "yes"
            ax.barh(y, b["length"] / 1e6, left=b["start"] / 1e6, color=color.get(b["partner"], "k"),
                    height=0.7, alpha=1.0 if matched else 0.45, hatch=None if matched else "////",
                    edgecolor="white" if not matched else None, linewidth=0)
            if b["length"] / 1e6 > 0.08 * end / 1e6:
                ax.text((b["start"] + b["length"] / 2) / 1e6, y, b["partner"][3:], ha="center",
                        va="center", fontsize=6)
    ax.set_yticks(range(len(anchors)))
    ax.set_yticklabels([f"chr{per_anchor[a][0][2]:02d}" for a in anchors], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("position (Mb)")
    ax.set_title("Homeolog blocks: each chromosome painted by the chromosome its duplicate lies on\n"
                 "(hatched: no block back from the partner, not counted; grey: none detected)", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(hdir, "homeology_map.png"), dpi=150)
    plt.close(fig)


# from windowed.py
def _pair_key_and_label(r):
    """
    Grouping key for a plotted series. Same-chromosome-number rows (the standard
    per-chromosome windowed stage) key on haplotype label alone, e.g. "HAP1 vs HAP2"
    -- consistent and comparable across every chromosome subplot. Cross-chromosome
    rows (the homeolog-pair stage) key on the specific unit pair instead: with only
    2 chromosome numbers per group but potentially several haplotype copies, two
    different unit pairs (e.g. HAP1_chr01-HAP2_chr05 and HAP2_chr01-HAP1_chr05) can
    share the same (hap_a, hap_b) label while being genuinely different comparisons,
    so collapsing them onto one line would silently interleave unrelated series.
    """
    if r["chrom_a"] == r["chrom_b"]:
        return (r["hap_a"], r["hap_b"]), f"{r['hap_a']} vs {r['hap_b']}"
    return (r["unit_a"], r["unit_b"]), f"{r['unit_a']} vs {r['unit_b']}"


# from windowed.py
def plot_group(outdir, label, rows):
    if not rows:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    keyed = {}
    for r in rows:
        key, lbl = _pair_key_and_label(r)
        keyed.setdefault(key, (lbl, []))[1].append(r)

    fig, ax = plt.subplots(figsize=(10, 4))
    for key in sorted(keyed):
        lbl, sub = keyed[key]
        sub = sorted(sub, key=lambda r: r["win_start"])
        xs = [(r["win_start"] + r["win_end"]) / 2 / 1e6 for r in sub]
        ys = [r["distance"] for r in sub]
        ax.plot(xs, ys, marker="o", markersize=2, linewidth=1, label=lbl)
    ax.set_xlabel("position (Mb)")
    ax.set_ylabel("windowed k-mer distance (-ln c / k)")
    ax.set_title(f"{label} windowed divergence")
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"windowed_{label}.png"), dpi=150)
    plt.close(fig)


# from windowed.py
def _pair_matrix(rows):
    """rows -> (row_labels, windows, 2D array of distance, NaN where a pair has no
    value at a given window). Each row is one directional pair along its unit_a's
    own coordinates; window starts are a shared grid, so copies of different
    lengths simply end at different columns."""
    import numpy as np

    keyed = {}
    for r in rows:
        key, lbl = _pair_key_and_label(r)
        keyed.setdefault(key, (lbl, []))[1].append(r)
    pair_keys = sorted(keyed)
    windows = sorted(set((r["win_start"], r["win_end"]) for r in rows))
    win_index = {w: i for i, w in enumerate(windows)}

    mat = np.full((len(pair_keys), len(windows)), np.nan)
    row_labels = []
    for i, key in enumerate(pair_keys):
        lbl, sub = keyed[key]
        row_labels.append(lbl)
        for r in sub:
            j = win_index.get((r["win_start"], r["win_end"]))
            if j is not None:
                mat[i, j] = r["distance"]
    return row_labels, windows, mat


# from windowed.py
def plot_group_heatmap(outdir, label, rows):
    """One row per haplotype pair, one column per window, color = jaccard distance
    -- makes mosaic/patchy divergence along a chromosome visible at a glance, which
    the line-plot equivalent (plot_group) does not do well once there are more than
    a couple of pairs."""
    if not rows:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    row_labels, windows, mat = _pair_matrix(rows)
    finite = mat[np.isfinite(mat)]
    vmin, vmax = np.percentile(finite, [2, 98]) if finite.size else (0.0, 1.0)
    if vmin == vmax:
        vmax = vmin + 1e-6

    cmap = plt.get_cmap("viridis_r").copy()
    cmap.set_bad("0.85")
    maxend = windows[-1][1] if windows else 1

    fig, ax = plt.subplots(figsize=(10, max(1.5, 0.35 * len(row_labels) + 0.5)))
    im = ax.imshow(
        mat,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        aspect="auto",
        extent=[0, maxend / 1e6, len(row_labels), 0],
    )
    ax.set_yticks([i + 0.5 for i in range(len(row_labels))])
    ax.set_yticklabels(row_labels, fontsize=7)
    ax.set_xlabel("position (Mb)")
    ax.set_title(f"{label} windowed divergence (2nd-98th pct: {vmin:.3f}-{vmax:.3f})")
    fig.colorbar(im, ax=ax, shrink=0.7, label="distance (-ln c / k)")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"windowed_{label}_heatmap.png"), dpi=150)
    plt.close(fig)


# from windowed.py
def plot_overview_heatmap(outdir, rows_by_label, title, filename):
    """Same idea as plot_group_heatmap but one subplot per chromosome (or homeolog
    pair) group, all sharing one color scale so patterns are comparable across the
    whole genome, not just within one chromosome."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    labels = sorted(rows_by_label)
    all_rows = [r for rows in rows_by_label.values() for r in rows]
    if not all_rows:
        return
    all_dist = np.array([r["distance"] for r in all_rows])
    vmin, vmax = np.percentile(all_dist, [2, 98])
    if vmin == vmax:
        vmax = vmin + 1e-6

    cmap = plt.get_cmap("viridis_r").copy()
    cmap.set_bad("0.85")

    ncols = min(4, len(labels))
    nrows_grid = math.ceil(len(labels) / ncols)
    max_pairs = max(
        len(set(_pair_key_and_label(r)[0] for r in rows_by_label[lab])) for lab in labels
    )
    fig, axes = plt.subplots(
        nrows_grid,
        ncols,
        figsize=(4 * ncols, max(1.8, 0.3 * max_pairs) * nrows_grid),
        squeeze=False,
    )
    axes = axes.flatten()

    im = None
    for ax, label in zip(axes, labels):
        row_labels, windows, mat = _pair_matrix(rows_by_label[label])
        maxend = windows[-1][1] if windows else 1
        im = ax.imshow(
            mat,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            aspect="auto",
            extent=[0, maxend / 1e6, len(row_labels), 0],
        )
        ax.set_yticks([i + 0.5 for i in range(len(row_labels))])
        ax.set_yticklabels(row_labels, fontsize=5)
        ax.set_title(label, fontsize=9)

    for ax in axes[len(labels) :]:
        ax.axis("off")

    fig.suptitle(f"{title}\n(2nd-98th pct: {vmin:.3f}-{vmax:.3f})")
    fig.tight_layout(rect=[0, 0, 0.93, 0.90])
    fig.colorbar(
        im, ax=axes[: len(labels)].tolist(), shrink=0.6, label="distance (-ln c / k)"
    )
    fig.savefig(os.path.join(outdir, filename), dpi=150)
    plt.close(fig)


# from windowed.py
def plot_overview(outdir, rows_by_label, title, filename):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = sorted(rows_by_label)
    all_rows = [r for rows in rows_by_label.values() for r in rows]
    all_keys = sorted(
        set(_pair_key_and_label(r) for r in all_rows), key=lambda kl: kl[1]
    )
    cmap = plt.get_cmap("tab10")
    color_of = {key: cmap(i % 10) for i, (key, _) in enumerate(all_keys)}
    label_of = dict(all_keys)
    # same-chromosome mode (standard windowed stage): a color means the same haplotype
    # pair on every subplot, so one shared legend at the bottom is meaningful. Cross-
    # chromosome mode (homeolog pairs): colors aren't comparable across subplots (each
    # subplot compares a different pair of chromosome numbers), so each gets its own.
    same_chrom_mode = all(r["chrom_a"] == r["chrom_b"] for r in all_rows)

    ncols = min(4, len(labels))
    nrows = math.ceil(len(labels) / ncols)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(4 * ncols, 2.5 * nrows), sharey=True, squeeze=False
    )
    axes = axes.flatten()

    for ax, label in zip(axes, labels):
        rows = rows_by_label[label]
        maxend = max(r["win_end"] for r in rows)
        keyed = {}
        for r in rows:
            key, _ = _pair_key_and_label(r)
            keyed.setdefault(key, []).append(r)
        for key, sub in sorted(keyed.items()):
            lbl = label_of[key]
            sub = sorted(sub, key=lambda r: r["win_start"])
            xs = [100 * (r["win_start"] + r["win_end"]) / 2 / maxend for r in sub]
            ys = [r["distance"] for r in sub]
            ax.plot(
                xs,
                ys,
                linewidth=1,
                color=color_of[key],
                label=lbl if not same_chrom_mode else None,
            )
        ax.set_title(label, fontsize=9)
        ax.set_ylim(bottom=0)
        if not same_chrom_mode:
            ax.legend(fontsize=5, loc="lower left")

    for ax in axes[len(labels) :]:
        ax.axis("off")

    fig.suptitle(title)
    if same_chrom_mode:
        handles = [
            plt.Line2D([0], [0], color=color_of[key], label=lbl)
            for key, lbl in all_keys
        ]
        fig.legend(
            handles=handles, loc="lower center", ncol=min(len(all_keys), 6), fontsize=7
        )
        fig.tight_layout(rect=[0, 0.06, 1, 0.96])
    else:
        fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(outdir, filename), dpi=150)
    plt.close(fig)


# from fusion_profile.py
def plot_profile(path, rows, title):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 3.2))
    comps = sorted({r["component"] for r in rows})
    for c in comps:
        xs = [(r["win_start"] + r["win_end"]) / 2e6 for r in rows if r["component"] == c]
        ys = [r["d_unfused"] for r in rows if r["component"] == c]
        ax.plot(xs, ys, ".", markersize=3, label=f"vs unfused {c}")
    fx = [(r["win_start"] + r["win_end"]) / 2e6 for r in rows if r["d_fused"] is not None]
    fy = [r["d_fused"] for r in rows if r["d_fused"] is not None]
    if fx:
        ax.plot(fx, fy, ".", color="0.6", markersize=3, label="vs other fused copy")
    ax.set_xlabel("position along the fused sequence (Mb)")
    ax.set_ylabel("window distance (-ln c / k)")
    ax.set_ylim(bottom=0)
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# from te_markers.py
def plot_painted_track(outdir, unit_a, unit_b, rows):
    """Painted-ideogram-style plot: one horizontal color-coded strip per unit,
    x = chromosome position, color = which subgenome's marker set each window
    matches (grey = ambiguous/none) -- a visual break in an otherwise-uniform
    strip is a candidate homeologous-exchange/introgression region."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    color_of = {"a": 0, "b": 1, "ambiguous": 2, "none": 3}
    cmap = matplotlib.colors.ListedColormap(
        ["steelblue", "crimson", "0.75", "0.9"]
    )

    units = sorted(set(r["unit"] for r in rows))
    fig, axes = plt.subplots(
        len(units), 1, figsize=(10, 1.2 * len(units)), squeeze=False
    )
    maxend = max(r["win_end"] for r in rows)
    for ax, unit_id in zip(axes[:, 0], units):
        sub = sorted(
            (r for r in rows if r["unit"] == unit_id), key=lambda r: r["win_start"]
        )
        codes = np.array([[color_of[r["assigned"]] for r in sub]])
        ax.imshow(
            codes,
            cmap=cmap,
            vmin=0,
            vmax=3,
            aspect="auto",
            extent=[0, maxend / 1e6, 0, 1],
        )
        ax.set_yticks([])
        ax.set_ylabel(unit_id, rotation=0, ha="right", va="center", fontsize=8)
    axes[-1, 0].set_xlabel("position (Mb)")
    handles = [
        matplotlib.patches.Patch(color="steelblue", label=f"matches {unit_a}"),
        matplotlib.patches.Patch(color="crimson", label=f"matches {unit_b}"),
        matplotlib.patches.Patch(color="0.75", label="ambiguous"),
        matplotlib.patches.Patch(color="0.9", label="no markers"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=7)
    fig.suptitle(f"{unit_a} x {unit_b}: windowed fossil-TE marker assignment")
    fig.tight_layout(rect=[0, 0.08, 1, 0.95])
    fig.savefig(
        os.path.join(
            subgenomes_dir(outdir), f"te_markers_windowed_{unit_a}x{unit_b}.png"
        ),
        dpi=150,
    )
    plt.close(fig)


# from te_subgenomes.py
DIRS = ("te_subgenomes", "te_subgenomes_blocks")


# from te_subgenomes.py
def _read(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# from te_subgenomes.py
def chosen_row(od):
    """The chosen-k row of <od>/summary.tsv, or None."""
    return next((r for r in _read(os.path.join(od, "summary.tsv")) or [] if r["chosen"] == "yes"), None)


# from te_subgenomes.py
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


# from panel.py
FEATURE_COLS = [
    "allelic_distance_median",
    "duplicated_fraction",
    "paired_fraction",
    "partition_best_z",
    "resolved_fraction",
    "tetrasomic_fraction",
]


# from panel.py
def read_tsv(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))


# from panel.py
def features(summary, te_rows, redip):
    def num(v):
        return float(v) if v not in (None, "") else None

    out = {}
    for sp, row in summary.items():
        r = redip.get(sp, {})
        n = num(r.get("n_chromosome_numbers"))
        assessable = (n - (num(r.get("copy_state:not_assessable")) or 0)) if n else None

        def frac(*states):
            # nothing assessable (a diploid-like genome): no chromosome split or
            # tetrasomic, rather than unknown
            if assessable == 0:
                return 0.0
            if not assessable:
                return None
            return sum(num(r.get(f"copy_state:{s}")) or 0 for s in states) / assessable

        paired = num(r.get("ancient_paired_chromosomes"))
        out[sp] = {
            "allelic_distance_median": num(row["allelic_distance_median"]),
            "paired_fraction": paired / n if paired is not None and n else None,
            # the homeology map (absent for one haplotype or runs before it)
            "duplicated_fraction": num(r.get("map_duplicated_frac")),
            # no partition reported means none reached |z| >= 2
            "partition_best_z": num(row["partition_best_z"]) or 0.0,
            "resolved_fraction": frac("resolved_lineages", "fusion_lineages"),
            "tetrasomic_fraction": frac("tetrasomic_like"),
        }
    return out


# from panel.py
def poly_space(raw, categories, outdir):
    kept = [sp for sp in sorted(raw) if all(raw[sp][c] is not None for c in FEATURE_COLS)]
    excluded = [sp for sp in sorted(raw) if sp not in kept]
    if excluded:
        log(f"poly-space: {len(excluded)} species lack a feature and are left out "
            f"({', '.join(excluded[:8])}{', ...' if len(excluded) > 8 else ''})")
    if len(kept) < 3:
        log(f"poly-space: only {len(kept)} species with every feature -- skipping PCA")
        return
    X = np.array([[raw[sp][c] for c in FEATURE_COLS] for sp in kept])

    with open(os.path.join(outdir, "poly_space_features.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["species", "status"] + FEATURE_COLS)
        for i, sp in enumerate(kept):
            w.writerow([sp, "in_pca"] + [f"{x:.4f}" for x in X[i]])
        for sp in excluded:
            w.writerow([sp, "excluded"] + ["" if raw[sp][c] is None else f"{raw[sp][c]:.4f}"
                                           for c in FEATURE_COLS])

    sigma = X.std(axis=0)
    sigma[sigma == 0] = 1.0
    Xz = (X - X.mean(axis=0)) / sigma
    U, S, Vt = np.linalg.svd(Xz, full_matrices=False)
    scores = U * S
    explained = (S**2) / np.sum(S**2)

    with open(os.path.join(outdir, "poly_space_loadings.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["feature", "PC1", "PC2"])
        for j, col in enumerate(FEATURE_COLS):
            w.writerow([col, f"{Vt[0, j]:.4f}", f"{Vt[1, j]:.4f}"])

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(11, 9))
    cats = sorted({categories.get(sp, "data-only / unresolved") for sp in kept})
    cmap = plt.get_cmap("tab10")
    colour = {c: cmap(i % 10) for i, c in enumerate(cats)}
    for i, sp in enumerate(kept):
        cat = categories.get(sp, "data-only / unresolved")
        ax.scatter(scores[i, 0], scores[i, 1], color=colour[cat], marker="o", s=60)
        ax.annotate(sp, (scores[i, 0], scores[i, 1]), fontsize=7, xytext=(3, 3),
                    textcoords="offset points")
    for c, col in colour.items():
        ax.scatter([], [], color=col, label=c)
    ax.legend(fontsize=8, loc="best")
    ax.set_xlabel(f"PC1 ({explained[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({explained[1] * 100:.1f}% variance)")
    ax.set_title("Poly-space (exploratory): PCA over the core per-species numbers\n"
                 "(colours are prior reads from --categories, not PCA input)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "poly_space_pca.png"), dpi=150)
    plt.close(fig)
    log(f"poly-space PCA over {len(kept)} species: PC1 {explained[0] * 100:.1f}%, "
        f"PC2 {explained[1] * 100:.1f}%")

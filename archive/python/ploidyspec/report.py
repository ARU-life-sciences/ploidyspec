"""
Self-contained HTML report per species: embeds already-generated plots
(base64 data URIs, no external file references) and renders the key TSV
tables. Degrades gracefully when a stage hasn't been run -- the report must
never error on a partial pipeline, since most species in the panel don't
have every stage run (te-markers in particular is opt-in).
"""

import base64
import csv
import glob
import html
import os

from .common import (
    homeologs_dir,
    matrix_dir,
    subgenomes_dir,
    windowed_dir,
)

RANKED_CANDIDATES_LIMIT = 20


def _read_tsv(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _embed_image(path):
    if not os.path.exists(path):
        return None
    with open(path, "rb") as f:
        data = base64.b64encode(f.read()).decode("ascii")
    return f"data:image/png;base64,{data}"


def collect_species_data(outdir):
    """Gathers whatever's present per stage directory into a plain dict of
    tables (list-of-dict, or None if the file doesn't exist) and images
    (data URI, or None). Never raises on missing files/stages -- the report
    must work on however much of the pipeline has actually been run."""
    mdir = matrix_dir(outdir)
    wdir = windowed_dir(outdir)
    hdir = homeologs_dir(outdir)
    sdir = subgenomes_dir(outdir)

    data = {
        "species": os.path.basename(os.path.normpath(outdir)),
        "matrix": {
            "ploidy_summary": _read_tsv(os.path.join(mdir, "ploidy_summary.tsv")),
            "homologous_chromosomes": _read_tsv(
                os.path.join(mdir, "homologous_chromosomes.tsv")
            ),
            "heatmap": _embed_image(
                os.path.join(mdir, "whole_chrom_distance_heatmap.png")
            ),
            "heatmap_contrast": _embed_image(
                os.path.join(mdir, "whole_chrom_distance_heatmap_contrast.png")
            ),
            "k_resolution": _embed_image(
                os.path.join(mdir, "k_resolution_diagnostic.png")
            ),
        },
        "windowed": {
            "overview": _embed_image(
                os.path.join(wdir, "windowed_genome_overview.png")
            ),
            "overview_heatmap": _embed_image(
                os.path.join(wdir, "windowed_genome_overview_heatmap.png")
            ),
        },
        "homeologs": {
            "homeolog_pairs": _read_tsv(os.path.join(hdir, "homeolog_pairs.tsv")),
            "ploidy_ancestry_summary": _read_tsv(
                os.path.join(hdir, "ploidy_ancestry_summary.tsv")
            ),
            "ranked_candidates": _read_tsv(
                os.path.join(hdir, "homeolog_candidates_ranked.tsv")
            ),
            "homeolog_pairs_plot": _embed_image(
                os.path.join(hdir, "homeolog_pairs.png")
            ),
            "homeolog_pairs_reordered_heatmap": _embed_image(
                os.path.join(hdir, "homeolog_pairs_reordered_heatmap.png")
            ),
        },
        "subgenomes": None,
        "te_subgenomes": None,
        "rediploidization": None,
        "structure": None,
        "summary": _read_tsv(os.path.join(outdir, "summary.tsv")),
    }

    stdir = os.path.join(outdir, "structure")
    if os.path.isdir(stdir):
        data["structure"] = {
            "synchrony": _read_tsv(os.path.join(stdir, "pair_synchrony.tsv")),
            "partitions": _read_tsv(os.path.join(stdir, "genome_partition.tsv")),
        }

    rdir = os.path.join(outdir, "rediploidization")
    if os.path.isdir(rdir):
        data["rediploidization"] = {
            "summary": _read_tsv(os.path.join(rdir, "rediploidization_summary.tsv")),
            "fusions": _read_tsv(os.path.join(rdir, "fusions.tsv")),
            "by_chrom": _read_tsv(os.path.join(rdir, "rediploidization_by_chrom.tsv")),
        }

    tdir = os.path.join(outdir, "te_subgenomes")
    if os.path.exists(os.path.join(tdir, "summary.tsv")):
        data["te_subgenomes"] = {
            "summary": _read_tsv(os.path.join(tdir, "summary.tsv")),
            "blocks_summary": _read_tsv(os.path.join(outdir, "te_subgenomes_blocks", "summary.tsv")),
            "rates": _read_tsv(os.path.join(tdir, "rates.tsv")),
            "copies": _read_tsv(os.path.join(tdir, "copies.tsv")),
            "foreign_segments": _read_tsv(os.path.join(tdir, "foreign_segments.tsv")),
            "painting": _embed_image(os.path.join(tdir, "painting.png")),
        }

    auto_allo = _read_tsv(os.path.join(sdir, "auto_allo_index.tsv"))
    if auto_allo is not None:
        windowed_pngs = sorted(
            glob.glob(os.path.join(sdir, "te_markers_windowed_*.png"))
        )
        by_lineage = _read_tsv(os.path.join(sdir, "te_marker_fraction_by_lineage.tsv"))
        if by_lineage:
            by_lineage.sort(
                key=lambda r: float(r["split_ratio"]) if r["split_ratio"] else 0.0,
                reverse=True,
            )
        data["subgenomes"] = {
            "auto_allo_index": auto_allo,
            "by_lineage": by_lineage,
            "windows_summary": _read_tsv(
                os.path.join(sdir, "subgenome_windows_summary.tsv")
            ),
            "windowed_plots": [_embed_image(p) for p in windowed_pngs],
        }

    return data


def _table_html(rows, max_rows=None):
    if not rows:
        return '<p class="empty">No data.</p>'
    columns = list(rows[0].keys())
    limited = rows if max_rows is None else rows[:max_rows]
    header = "".join(f"<th>{html.escape(c)}</th>" for c in columns)
    body_rows = []
    for r in limited:
        cells = "".join(f"<td>{html.escape(str(r.get(c, '')))}</td>" for c in columns)
        body_rows.append(f"<tr>{cells}</tr>")
    out = f"<table><thead><tr>{header}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"
    if max_rows is not None and len(rows) > max_rows:
        out += f'<p class="note">showing top {max_rows} of {len(rows)} rows</p>'
    return out


def _img_html(data_uri, alt):
    if not data_uri:
        return ""
    return f'<img src="{data_uri}" alt="{html.escape(alt)}">'


def render_report_html(data):
    """Pure: takes a dict shaped like collect_species_data's output and
    returns a complete HTML document as a string. No file I/O -- testable
    with hand-constructed dicts."""
    species = html.escape(data.get("species", ""))
    sections = []

    summ = data.get("summary")
    if summ:
        titles = dict(ploidy="Ploidy", origin_like_structure="Auto-like or allo-like?",
                      te_markers="TE markers", rediploidization="Rediploidization")
        items = "".join(
            f"<h3>{titles.get(r['question'], r['question'])}</h3>"
            f"<p>{html.escape(r['answer'])}</p>"
            f"<p class=\"note\">Confidence: {html.escape(r['confidence'])}"
            + (f". Evidence: {html.escape(r['evidence'])}" if r.get("evidence") else "") + "</p>"
            for r in summ)
        sections.append(f"""<section>
  <h2>Summary</h2>
  <p class="note">Structure in this individual's assembly, read from the sections below;
  not inheritance and not origin. See docs/guide, Chapter 6.</p>
  {items}
</section>""")

    m = data.get("matrix") or {}
    h = data.get("homeologs") or {}
    if m.get("ploidy_summary") is not None or m.get("heatmap"):
        sections.append(
            f"""<section>
  <h2>Copy number and copy divergence (whole-chromosome matrix)</h2>
  {_img_html(m.get('heatmap'), 'distance heatmap')}
  {_img_html(m.get('heatmap_contrast'), 'contrast-stretched distance heatmap')}
  {_img_html(m.get('k_resolution'), 'k-resolution diagnostic')}
  <h3>Hierarchically reordered, chromosome-number resolution</h3>
  <p class="note">Same distance data as the heatmaps above, but collapsed
  to one value per chromosome NUMBER (haplotype copies aggregated away)
  and reordered by average-linkage clustering -- shows cross-chromosome
  (subgenome/ancestral-pair) structure cleanly, including diffuse structure
  with no individually FDR-significant pair. Red outlines mark individually
  FDR-accepted pairs from the homeolog test below. See INTERPRETATION.md's
  "checkerboard" section.</p>
  {_img_html(h.get('homeolog_pairs_reordered_heatmap'), 'homeolog pairs hierarchically reordered')}
  <h3>Ploidy summary</h3>
  {_table_html(m.get('ploidy_summary'))}
  <h3>Homologous chromosome pairs</h3>
  {_table_html(m.get('homologous_chromosomes'))}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>Copy number and copy divergence (whole-chromosome matrix)</h2>'
            '<p class="empty">Not run yet.</p></section>'
        )

    if h.get("homeolog_pairs") is not None or h.get("ranked_candidates") is not None:
        sections.append(
            f"""<section>
  <h2>Ancient homeolog pairing</h2>
  {_img_html(h.get('homeolog_pairs_plot'), 'homeolog pairs')}
  <p class="note">See the hierarchically-reordered chromosome-number
  heatmap in the "Copy number and copy divergence" section above.</p>
  <h3>Accepted pairs</h3>
  {_table_html(h.get('homeolog_pairs'))}
  <h3>Pair synchrony</h3>
  <p class="note">Spread of divergence depth across the accepted pairs:
  one duplication diverges every pair to about the same depth.</p>
  {_table_html((data.get('structure') or dict()).get('synchrony'))}
  <h3>Ploidy / ancestry summary</h3>
  {_table_html(h.get('ploidy_ancestry_summary'))}
  <h3>All candidates (ranked by distance)</h3>
  {_table_html(h.get('ranked_candidates'), max_rows=RANKED_CANDIDATES_LIMIT)}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>Ancient homeolog pairing</h2>'
            '<p class="empty">Not run yet.</p></section>'
        )

    st = data.get("structure") or {}
    if st.get("partitions") is not None:
        sections.append(
            f"""<section>
  <h2>Genome partition</h2>
  <p class="note">Whether the chromosome numbers factor into k groups more
  than chance (permutation null), at every k with |z| &ge; 2. Picks up
  subgenome structure that no single homeolog pair shows.</p>
  {_table_html(st.get('partitions'))}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>Genome partition</h2>'
            '<p class="empty">Not run yet.</p></section>'
        )

    r = data.get("rediploidization")
    if r:
        sections.append(
            f"""<section>
  <h2>Rediploidization</h2>
  <p class="note">Fusions between haplotype copies, lineage structure within
  each chromosome number (whole-chromosome distance split, TE-marker split,
  and where along the chromosome the split holds), and ancient pairing.
  States are descriptive readings of one individual's sequence, not proof of
  inheritance mode. See OUTPUTS.md.</p>
  <h3>Summary</h3>
  {_table_html(r.get('summary'))}
  <h3>Chromosome fusions</h3>
  {_table_html(r.get('fusions'))}
  <h3>Per chromosome</h3>
  {_table_html(r.get('by_chrom'))}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>Rediploidization</h2>'
            '<p class="empty">Not run yet.</p></section>'
        )

    w = data.get("windowed") or {}
    if w.get("overview"):
        sections.append(
            f"""<section>
  <h2>Divergence along chromosomes (windowed)</h2>
  <p class="note">Each copy's windows against each other copy's whole
  chromosome (position-free), along the first copy's own coordinates.</p>
  {_img_html(w.get('overview'), 'windowed genome overview')}
  {_img_html(w.get('overview_heatmap'), 'windowed genome overview heatmap')}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>Divergence along chromosomes (windowed)</h2>'
            '<p class="empty">Not run yet.</p></section>'
        )

    sections.append('<h2 class="part">Supplementary</h2>')

    t = data.get("te_subgenomes")
    if t:
        blocks = (f"<h3>Blocks-only run (homeology-map blocks; clears the length check)</h3>"
                  f"{_table_html(t.get('blocks_summary'))}") if t.get("blocks_summary") else ""
        sections.append(
            f"""<section>
  <h2>Subgenome-specific repeats (te-subgenomes)</h2>
  <p class="note">Repeat k-mers near-absent from some copies of a chromosome number and
  abundant in others. A k-mer is consistent when its high copies fall in one cluster in
  every set it splits; allopolyploid subgenomes with separate TE histories give many such
  k-mers, autopolyploid copies few. The null shuffles each k-mer's high/low calls within each
  set. The row marked chosen gives the call.</p>
  {_table_html(t.get('summary'))}
  {blocks}
  <h3>Painting</h3>
  {_img_html(t.get('painting'), 'windows painted by subgenome-specific repeat k-mers')}
  <h3>Marker density per cluster (per Mb)</h3>
  {_table_html(t.get('rates'))}
  <h3>Copies</h3>
  {_table_html(t.get('copies'))}
  <h3>Foreign segments (runs painted as another cluster)</h3>
  {_table_html(t.get('foreign_segments'), max_rows=50)}
</section>"""
        )

    s = data.get("subgenomes")
    if s:
        plot_imgs = "".join(
            _img_html(p, "te-marker windowed track")
            for p in s.get("windowed_plots", [])
            if p
        )
        sections.append(
            f"""<section>
  <h2>TE markers (pairwise index)</h2>
  <p class="note">Supplementary; superseded by the subgenome-specific repeat test above where
  that has run. Read the within-genome contrast
  (split_ratio by lineage), not absolute te_marker_fraction: a confirmed
  diploid (ddMalSylv1) reaches 0.25 per chromosome, above some allo
  anchors.</p>
  <h3>te_marker_fraction per chromosome</h3>
  {_table_html(s.get('auto_allo_index'))}
  <h3>te_marker_fraction by lineage (chromosomes with &ge;3 copies, split by whole-chromosome distance)</h3>
  {_table_html(s.get('by_lineage'))}
  <h3>Window assignment summary</h3>
  {_table_html(s.get('windows_summary'))}
  {plot_imgs}
</section>"""
        )
    else:
        sections.append(
            '<section><h2>TE markers</h2>'
            '<p class="empty">te-markers not run for this species.</p></section>'
        )

    body = "\n".join(sections)
    return f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>ploidyspec report: {species}</title>
<style>
{_CSS}
</style>
</head>
<body>
<h1>ploidyspec report: {species}</h1>
{body}
</body>
</html>
"""


_CSS = """
body { font-family: -apple-system, sans-serif; max-width: 1000px; margin: 2rem auto; padding: 0 1rem; color: #222; }
h1 { border-bottom: 2px solid #333; padding-bottom: 0.5rem; }
section { margin-bottom: 2.5rem; }
table { border-collapse: collapse; width: 100%; font-size: 0.85rem; margin-bottom: 1rem; }
th, td { border: 1px solid #ccc; padding: 4px 8px; text-align: left; }
th { background: #f0f0f0; }
img { max-width: 100%; display: block; margin: 0.5rem 0; }
.empty { color: #888; font-style: italic; }
h2.part { border-top: 2px solid #333; padding-top: 1rem; color: #555; }
.note { color: #888; font-size: 0.85rem; }
"""


def generate_report(outdir):
    data = collect_species_data(outdir)
    html_doc = render_report_html(data)
    path = os.path.join(outdir, "report.html")
    with open(path, "w") as f:
        f.write(html_doc)
    return path

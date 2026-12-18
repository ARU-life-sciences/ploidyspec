//! `report`: one self-contained HTML page per species, from whatever stages have
//! run (tables rendered, plots embedded as base64 data URIs). A port of
//! ploidyspec/report.py; the page is byte-identical to the Python version's when
//! the plots are the same files.

use std::fs;
use std::path::Path;

use anyhow::Result;

use crate::log;
use crate::pycsv;

const RANKED_CANDIDATES_LIMIT: usize = 20;

/// html.escape(s, quote=True)
fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;").replace('\'', "&#x27;")
}

/// csv.DictReader rows: columns in header order (a repeated name once, at its
/// first place, holding its last value); a row short of fields reads None there.
struct Table {
    cols: Vec<String>,
    rows: Vec<Vec<Option<String>>>,
}

impl Table {
    fn col(&self, name: &str) -> Option<usize> {
        self.cols.iter().position(|c| c == name)
    }
}

fn read_table(path: &Path) -> Option<Table> {
    let text = fs::read_to_string(path).ok()?;
    // open() in text mode: universal newlines
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut it = pycsv::parse(&text).into_iter();
    let Some(header) = it.next() else { return Some(Table { cols: Vec::new(), rows: Vec::new() }) };
    let mut cols: Vec<String> = Vec::new();
    for h in &header {
        if !cols.contains(h) {
            cols.push(h.clone());
        }
    }
    let last: Vec<usize> = cols.iter().map(|c| header.iter().rposition(|h| h == c).unwrap()).collect();
    let rows = it.map(|r| last.iter().map(|&i| r.get(i).cloned()).collect()).collect();
    Some(Table { cols, rows })
}

fn cell(v: &Option<String>) -> &str {
    v.as_deref().unwrap_or("None")
}

fn b64(data: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for ch in data.chunks(3) {
        let b = [ch[0], *ch.get(1).unwrap_or(&0), *ch.get(2).unwrap_or(&0)];
        let n = (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32;
        out.push(A[(n >> 18) as usize & 63] as char);
        out.push(A[(n >> 12) as usize & 63] as char);
        out.push(if ch.len() > 1 { A[(n >> 6) as usize & 63] as char } else { '=' });
        out.push(if ch.len() > 2 { A[n as usize & 63] as char } else { '=' });
    }
    out
}

fn embed(path: &Path) -> Option<String> {
    let data = fs::read(path).ok()?;
    Some(format!("data:image/png;base64,{}", b64(&data)))
}

fn table_html(t: Option<&Table>, max_rows: Option<usize>) -> String {
    let Some(t) = t.filter(|t| !t.rows.is_empty()) else { return "<p class=\"empty\">No data.</p>".into() };
    let header: String = t.cols.iter().map(|c| format!("<th>{}</th>", esc(c))).collect();
    let n = max_rows.map_or(t.rows.len(), |m| m.min(t.rows.len()));
    let body: String = t.rows[..n].iter().map(|r| format!("<tr>{}</tr>", r.iter().map(|v| format!("<td>{}</td>", esc(cell(v)))).collect::<String>())).collect();
    let mut out = format!("<table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table>");
    if let Some(m) = max_rows.filter(|m| t.rows.len() > *m) {
        out.push_str(&format!("<p class=\"note\">showing top {m} of {} rows</p>", t.rows.len()));
    }
    out
}

fn img_html(uri: &Option<String>, alt: &str) -> String {
    match uri {
        Some(u) if !u.is_empty() => format!("<img src=\"{u}\" alt=\"{}\">", esc(alt)),
        _ => String::new(),
    }
}

const CSS: &str = "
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
";

/// The section for a stage that has not run.
fn not_run(title: &str, text: &str) -> String {
    format!("<section><h2>{title}</h2><p class=\"empty\">{text}</p></section>")
}

fn render(outdir: &Path) -> String {
    let species = outdir.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    // collect_species_data makes the stage directories it looks in
    let [mdir, wdir, hdir, sdir] = ["matrix", "windowed", "homeologs", "subgenomes"].map(|d| {
        let p = outdir.join(d);
        let _ = fs::create_dir_all(&p);
        p
    });
    let mut sections: Vec<String> = Vec::new();

    if let Some(summ) = read_table(&outdir.join("summary.tsv")).filter(|t| !t.rows.is_empty()) {
        let get = |r: &Vec<Option<String>>, k: &str| summ.col(k).map_or("None".to_string(), |i| cell(&r[i]).to_string());
        let items: String = summ
            .rows
            .iter()
            .map(|r| {
                let q = get(r, "question");
                let title = match q.as_str() {
                    "ploidy" => "Ploidy",
                    "origin_like_structure" => "Auto-like or allo-like?",
                    "te_markers" => "TE markers",
                    "rediploidization" => "Rediploidization",
                    other => other,
                };
                let ev = summ.col("evidence").and_then(|i| r[i].clone()).filter(|e| !e.is_empty());
                format!(
                    "<h3>{title}</h3><p>{}</p><p class=\"note\">Confidence: {}{}</p>",
                    esc(&get(r, "answer")),
                    esc(&get(r, "confidence")),
                    ev.map_or(String::new(), |e| format!(". Evidence: {}", esc(&e)))
                )
            })
            .collect();
        sections.push(format!(
            "<section>
  <h2>Summary</h2>
  <p class=\"note\">Structure in this individual's assembly, read from the sections below;
  not inheritance and not origin. See docs/guide, Chapter 6.</p>
  {items}
</section>"
        ));
    }

    let ploidy_summary = read_table(&mdir.join("ploidy_summary.tsv"));
    let homologous = read_table(&mdir.join("homologous_chromosomes.tsv"));
    let heatmap = embed(&mdir.join("whole_chrom_distance_heatmap.png"));
    let heatmap_contrast = embed(&mdir.join("whole_chrom_distance_heatmap_contrast.png"));
    let k_resolution = embed(&mdir.join("k_resolution_diagnostic.png"));
    let overview = embed(&wdir.join("windowed_genome_overview.png"));
    let overview_heatmap = embed(&wdir.join("windowed_genome_overview_heatmap.png"));
    let pairs = read_table(&hdir.join("homeolog_pairs.tsv"));
    let ancestry = read_table(&hdir.join("ploidy_ancestry_summary.tsv"));
    let ranked = read_table(&hdir.join("homeolog_candidates_ranked.tsv"));
    let pairs_plot = embed(&hdir.join("homeolog_pairs.png"));
    let reordered = embed(&hdir.join("homeolog_pairs_reordered_heatmap.png"));
    let stdir = outdir.join("structure");
    let (synchrony, partitions) = if stdir.is_dir() {
        (read_table(&stdir.join("pair_synchrony.tsv")), read_table(&stdir.join("genome_partition.tsv")))
    } else {
        (None, None)
    };

    if ploidy_summary.is_some() || heatmap.as_ref().is_some_and(|h| !h.is_empty()) {
        sections.push(format!(
            "<section>
  <h2>Copy number and copy divergence (whole-chromosome matrix)</h2>
  {}
  {}
  {}
  <h3>Hierarchically reordered, chromosome-number resolution</h3>
  <p class=\"note\">Same distance data as the heatmaps above, but collapsed
  to one value per chromosome NUMBER (haplotype copies aggregated away)
  and reordered by average-linkage clustering -- shows cross-chromosome
  (subgenome/ancestral-pair) structure cleanly, including diffuse structure
  with no individually FDR-significant pair. Red outlines mark individually
  FDR-accepted pairs from the homeolog test below. See INTERPRETATION.md's
  \"checkerboard\" section.</p>
  {}
  <h3>Ploidy summary</h3>
  {}
  <h3>Homologous chromosome pairs</h3>
  {}
</section>",
            img_html(&heatmap, "distance heatmap"),
            img_html(&heatmap_contrast, "contrast-stretched distance heatmap"),
            img_html(&k_resolution, "k-resolution diagnostic"),
            img_html(&reordered, "homeolog pairs hierarchically reordered"),
            table_html(ploidy_summary.as_ref(), None),
            table_html(homologous.as_ref(), None),
        ));
    } else {
        sections.push(not_run("Copy number and copy divergence (whole-chromosome matrix)", "Not run yet."));
    }

    if pairs.is_some() || ranked.is_some() {
        sections.push(format!(
            "<section>
  <h2>Ancient homeolog pairing</h2>
  {}
  <p class=\"note\">See the hierarchically-reordered chromosome-number
  heatmap in the \"Copy number and copy divergence\" section above.</p>
  <h3>Accepted pairs</h3>
  {}
  <h3>Pair synchrony</h3>
  <p class=\"note\">Spread of divergence depth across the accepted pairs:
  one duplication diverges every pair to about the same depth.</p>
  {}
  <h3>Ploidy / ancestry summary</h3>
  {}
  <h3>All candidates (ranked by distance)</h3>
  {}
</section>",
            img_html(&pairs_plot, "homeolog pairs"),
            table_html(pairs.as_ref(), None),
            table_html(synchrony.as_ref(), None),
            table_html(ancestry.as_ref(), None),
            table_html(ranked.as_ref(), Some(RANKED_CANDIDATES_LIMIT)),
        ));
    } else {
        sections.push(not_run("Ancient homeolog pairing", "Not run yet."));
    }

    if partitions.is_some() {
        sections.push(format!(
            "<section>
  <h2>Genome partition</h2>
  <p class=\"note\">Whether the chromosome numbers factor into k groups more
  than chance (permutation null), at every k with |z| &ge; 2. Picks up
  subgenome structure that no single homeolog pair shows.</p>
  {}
</section>",
            table_html(partitions.as_ref(), None)
        ));
    } else {
        sections.push(not_run("Genome partition", "Not run yet."));
    }

    let rdir = outdir.join("rediploidization");
    if rdir.is_dir() {
        sections.push(format!(
            "<section>
  <h2>Rediploidization</h2>
  <p class=\"note\">Fusions between haplotype copies, lineage structure within
  each chromosome number (whole-chromosome distance split, TE-marker split,
  and where along the chromosome the split holds), and ancient pairing.
  States are descriptive readings of one individual's sequence, not proof of
  inheritance mode. See OUTPUTS.md.</p>
  <h3>Summary</h3>
  {}
  <h3>Chromosome fusions</h3>
  {}
  <h3>Per chromosome</h3>
  {}
</section>",
            table_html(read_table(&rdir.join("rediploidization_summary.tsv")).as_ref(), None),
            table_html(read_table(&rdir.join("fusions.tsv")).as_ref(), None),
            table_html(read_table(&rdir.join("rediploidization_by_chrom.tsv")).as_ref(), None),
        ));
    } else {
        sections.push(not_run("Rediploidization", "Not run yet."));
    }

    if overview.as_ref().is_some_and(|o| !o.is_empty()) {
        sections.push(format!(
            "<section>
  <h2>Divergence along chromosomes (windowed)</h2>
  <p class=\"note\">Each copy's windows against each other copy's whole
  chromosome (position-free), along the first copy's own coordinates.</p>
  {}
  {}
</section>",
            img_html(&overview, "windowed genome overview"),
            img_html(&overview_heatmap, "windowed genome overview heatmap"),
        ));
    } else {
        sections.push(not_run("Divergence along chromosomes (windowed)", "Not run yet."));
    }

    sections.push("<h2 class=\"part\">Supplementary</h2>".into());

    let tdir = outdir.join("te_subgenomes");
    if tdir.join("summary.tsv").exists() {
        let blocks_summary = read_table(&outdir.join("te_subgenomes_blocks").join("summary.tsv")).filter(|t| !t.rows.is_empty());
        let blocks = match &blocks_summary {
            Some(b) => format!("<h3>Blocks-only run (homeology-map blocks; clears the length check)</h3>{}", table_html(Some(b), None)),
            None => String::new(),
        };
        sections.push(format!(
            "<section>
  <h2>Subgenome-specific repeats (te-subgenomes)</h2>
  <p class=\"note\">Repeat k-mers near-absent from some copies of a chromosome number and
  abundant in others. A k-mer is consistent when its high copies fall in one cluster in
  every set it splits; allopolyploid subgenomes with separate TE histories give many such
  k-mers, autopolyploid copies few. The null shuffles each k-mer's high/low calls within each
  set. The row marked chosen gives the call.</p>
  {}
  {blocks}
  <h3>Painting</h3>
  {}
  <h3>Marker density per cluster (per Mb)</h3>
  {}
  <h3>Copies</h3>
  {}
  <h3>Foreign segments (runs painted as another cluster)</h3>
  {}
</section>",
            table_html(read_table(&tdir.join("summary.tsv")).as_ref(), None),
            img_html(&embed(&tdir.join("painting.png")), "windows painted by subgenome-specific repeat k-mers"),
            table_html(read_table(&tdir.join("rates.tsv")).as_ref(), None),
            table_html(read_table(&tdir.join("copies.tsv")).as_ref(), None),
            table_html(read_table(&tdir.join("foreign_segments.tsv")).as_ref(), Some(50)),
        ));
    }

    if let Some(auto_allo) = read_table(&sdir.join("auto_allo_index.tsv")) {
        let mut pngs: Vec<String> = fs::read_dir(&sdir)
            .map(|d| {
                d.filter_map(|e| e.ok())
                    .map(|e| e.file_name().to_string_lossy().to_string())
                    .filter(|n| n.starts_with("te_markers_windowed_") && n.ends_with(".png"))
                    .map(|n| sdir.join(n).to_string_lossy().to_string())
                    .collect()
            })
            .unwrap_or_default();
        pngs.sort();
        let mut by_lineage = read_table(&sdir.join("te_marker_fraction_by_lineage.tsv"));
        if let Some(t) = by_lineage.as_mut().filter(|t| !t.rows.is_empty()) {
            // split_contrast, or split_ratio in outputs from before 0.5.0 (the same order)
            let i = t.col("split_contrast").or_else(|| t.col("split_ratio")).expect("split_contrast column");
            let key = |r: &Vec<Option<String>>| -> f64 {
                match &r[i] {
                    Some(v) if !v.is_empty() => crate::summary::num(Some(v)).expect("split_contrast"),
                    _ => 0.0,
                }
            };
            t.rows.sort_by(|a, b| key(b).partial_cmp(&key(a)).unwrap_or(std::cmp::Ordering::Equal));
        }
        let plot_imgs: String = pngs.iter().map(|p| img_html(&embed(Path::new(p)), "te-marker windowed track")).collect();
        sections.push(format!(
            "<section>
  <h2>TE markers (pairwise index)</h2>
  <p class=\"note\">Supplementary; superseded by the subgenome-specific repeat test above where
  that has run. Read the within-genome contrast
  (split_contrast by lineage), not absolute te_marker_fraction: a confirmed
  diploid (ddMalSylv1) reaches 0.25 per chromosome, above some allo
  anchors.</p>
  <h3>te_marker_fraction per chromosome</h3>
  {}
  <h3>te_marker_fraction by lineage (chromosomes with &ge;3 copies, split by whole-chromosome distance)</h3>
  {}
  <h3>Window assignment summary</h3>
  {}
  {plot_imgs}
</section>",
            table_html(Some(&auto_allo), None),
            table_html(by_lineage.as_ref(), None),
            table_html(read_table(&sdir.join("subgenome_windows_summary.tsv")).as_ref(), None),
        ));
    } else {
        sections.push(not_run("TE markers", "te-markers not run for this species."));
    }

    let species = esc(&species);
    format!(
        "<!doctype html>
<html>
<head>
<meta charset=\"utf-8\">
<title>ploidyspec report: {species}</title>
<style>
{CSS}
</style>
</head>
<body>
<h1>ploidyspec report: {species}</h1>
{}
</body>
</html>
",
        sections.join("\n")
    )
}

pub fn report(outdir: &Path) -> Result<()> {
    let page = render(outdir);
    let path = outdir.join("report.html");
    fs::write(&path, page)?;
    log(&format!("wrote {}", path.display()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_as_python() {
        // base64.b64encode(...).decode()
        assert_eq!(b64(b""), "");
        assert_eq!(b64(b"f"), "Zg==");
        assert_eq!(b64(b"fo"), "Zm8=");
        assert_eq!(b64(b"foo"), "Zm9v");
        assert_eq!(b64(&[0xff, 0xfe, 0x00, 0x10]), "//4AEA==");
    }

    #[test]
    fn escape_as_python() {
        assert_eq!(esc("a<b>&\"c'"), "a&lt;b&gt;&amp;&quot;c&#x27;");
    }
}

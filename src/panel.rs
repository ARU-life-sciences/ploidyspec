//! `panel`: cross-species tables from each species' outputs under a results
//! directory (panel_summary.tsv, genome_partition.tsv, rediploidization_panel.tsv,
//! species_summaries.tsv, te_subgenomes_panel.tsv, supplementary/te_markers_panel.tsv
//! and poly_space_features.tsv). A port of ploidyspec/panel.py. The exploratory
//! PCA (poly_space_loadings.tsv and its figure) stays in the Python version: its
//! LAPACK SVD's signs cannot be reproduced, and it exists for the figure.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::Result;

use crate::log;
use crate::omap::OMap;
use crate::pycsv;
use crate::pynum::{self, fmt_f};
use crate::summary::{read_rows, summarize_species, FIELDS as SUMMARY_TSV_FIELDS};

const STATES: [&str; 7] = ["tetrasomic_like", "candidate", "partially_resolved", "resolved_lineages", "fusion_lineages", "one_divergent_copy", "not_assessable"];
const FEATURE_COLS: [&str; 6] = ["allelic_distance_median", "duplicated_fraction", "paired_fraction", "partition_best_z", "resolved_fraction", "tetrasomic_fraction"];
const TE_FIELDS: [&str; 4] = ["species", "n_chromosomes", "te_split_median", "te_marker_fraction_mean"];
const PARTITION_FIELDS: [&str; 7] = ["species", "k", "group_sizes", "separation_ratio", "null_mean_ratio", "z_score", "groups"];

type Row = HashMap<String, String>;

fn g_(r: &Row, k: &str) -> String {
    r.get(k).cloned().unwrap_or_default()
}

/// (median same-number distance, median cross-number distance) from whole_chrom_pairs.tsv.
pub fn copy_divergence(path: &Path) -> (Option<f64>, Option<f64>) {
    let (mut same, mut cross) = (Vec::new(), Vec::new());
    for r in read_rows(&path.join("matrix").join("whole_chrom_pairs.tsv")).unwrap_or_default() {
        let ca = g_(&r, "unit_a").rsplit_once("_chr").map(|x| x.1.to_string()).unwrap_or_default();
        let cb = g_(&r, "unit_b").rsplit_once("_chr").map(|x| x.1.to_string()).unwrap_or_default();
        let d: f64 = g_(&r, "distance").parse().unwrap();
        if ca == cb { &mut same } else { &mut cross }.push(d);
    }
    let med = |v: &[f64]| (!v.is_empty()).then(|| pynum::median(v));
    (med(&same), med(&cross))
}

/// (the most common copy number, chromosome numbers) from ploidy_summary.tsv.
pub fn modal_copies(path: &Path) -> (String, usize) {
    let rows = read_rows(&path.join("matrix").join("ploidy_summary.tsv")).unwrap_or_default();
    let mut counts: OMap<String, usize> = OMap::new();
    for r in &rows {
        *counts.entry_or(g_(r, "n_haplotype_copies"), || 0) += 1;
    }
    let mut best: Option<(&String, usize)> = None;
    for (c, n) in counts.iter() {
        if best.is_none_or(|(_, m)| *n > m) {
            best = Some((c, *n));
        }
    }
    (best.map_or(String::new(), |b| b.0.clone()), rows.len())
}

#[derive(Clone, Debug)]
pub struct TeRow {
    pub species: String,
    pub n_chromosomes: usize,
    pub te_split_median: String,
    pub te_marker_fraction_mean: String,
}

pub fn te_markers_row(species: &str, path: &Path) -> Option<TeRow> {
    let sdir = path.join("subgenomes");
    let index = read_rows(&sdir.join("auto_allo_index.tsv"))?;
    let fracs: Vec<f64> = index.iter().filter(|r| !g_(r, "te_marker_fraction").is_empty()).map(|r| g_(r, "te_marker_fraction").parse().unwrap()).collect();
    let lineage = read_rows(&sdir.join("te_marker_fraction_by_lineage.tsv")).unwrap_or_default();
    let splits: Vec<f64> = lineage.iter().filter(|r| !g_(r, "split_ratio").is_empty()).map(|r| g_(r, "split_ratio").parse().unwrap()).collect();
    Some(TeRow {
        species: species.to_string(),
        n_chromosomes: index.iter().map(|r| g_(r, "chrom")).collect::<BTreeSet<_>>().len(),
        te_split_median: if splits.is_empty() { String::new() } else { fmt_f(pynum::median(&splits), 3) },
        te_marker_fraction_mean: if fracs.is_empty() { String::new() } else { fmt_f(pynum::mean(&fracs), 4) },
    })
}

fn species_dirs(results: &Path) -> Vec<(String, PathBuf)> {
    let mut names: Vec<String> = fs::read_dir(results).map(|d| d.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().to_string()).collect()).unwrap_or_default();
    names.sort();
    names
        .into_iter()
        .map(|d| {
            let p = results.join(&d);
            (d, p)
        })
        .filter(|(_, p)| p.join("matrix").join("whole_chrom_distance_matrix.csv").exists())
        .collect()
}

/// (pair_synchrony row, genome_partition rows), computed in memory when the
/// structure stage has not run.
fn species_structure(species: &str, path: &Path) -> (Row, Vec<Row>) {
    let sdir = path.join("structure");
    match (read_rows(&sdir.join("pair_synchrony.tsv")), read_rows(&sdir.join("genome_partition.tsv"))) {
        (Some(sync), Some(parts)) => (sync.into_iter().next().unwrap_or_default(), parts),
        _ => {
            let sync_fields = ["species", "n_accepted_pairs", "pair_depth_median", "pair_depth_cv"];
            let sync: Row = sync_fields.iter().map(|s| s.to_string()).zip(crate::structure::pair_synchrony_row(path, species)).collect();
            let parts = crate::structure::partition_rows(path, species)
                .into_iter()
                .map(|r| PARTITION_FIELDS.iter().map(|s| s.to_string()).zip(r).collect())
                .collect();
            (sync, parts)
        }
    }
}

fn fmt4(v: Option<f64>, nd: usize) -> String {
    v.map_or(String::new(), |x| fmt_f(x, nd))
}

fn summary_row(species: &str, path: &Path, sync: &Row, parts: &[Row], redip: Option<&Row>) -> Row {
    let (copies, n_chrom) = modal_copies(path);
    let (same, cross) = copy_divergence(path);
    let k2: Vec<f64> = parts.iter().filter(|r| g_(r, "k") == "2").map(|r| g_(r, "z_score").parse().unwrap()).collect();
    let mut best: Option<&Row> = None;
    for r in parts {
        let z: f64 = g_(r, "z_score").parse().unwrap();
        if best.is_none_or(|b| z > g_(b, "z_score").parse::<f64>().unwrap()) {
            best = Some(r);
        }
    }
    let rd = |k: &str| redip.and_then(|r| r.get(k)).cloned().unwrap_or_default();
    let mut row: Row = [
        ("species", species.to_string()),
        ("n_chromosome_numbers", n_chrom.to_string()),
        ("copies_per_chromosome", copies),
        ("allelic_distance_median", fmt4(same, 4)),
        ("cross_chrom_distance_median", fmt4(cross, 4)),
        ("n_accepted_pairs", g_(sync, "n_accepted_pairs")),
        ("pair_depth_median", g_(sync, "pair_depth_median")),
        ("pair_depth_cv", g_(sync, "pair_depth_cv")),
        ("partition_k2_z", k2.first().map_or(String::new(), |z| fmt_f(*z, 2))),
        ("partition_best_k", best.map_or(String::new(), |b| g_(b, "k"))),
        ("partition_best_z", best.map_or(String::new(), |b| g_(b, "z_score"))),
        ("n_distinct_fusions", rd("n_distinct_fusions")),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    for s in STATES {
        row.insert(format!("n_{s}"), rd(&format!("copy_state:{s}")));
    }
    row
}

fn write_tsv(path: &Path, fields: &[String], rows: &[Row]) -> Result<()> {
    let mut text = pycsv::row(fields);
    for r in rows {
        text.push_str(&pycsv::row(&fields.iter().map(|f| g_(r, f)).collect::<Vec<_>>()));
    }
    fs::write(path, text)?;
    Ok(())
}

/// The core per-species numbers the poly-space features are built from.
fn features(summary: &BTreeMap<String, Row>, redip: &HashMap<String, Row>) -> BTreeMap<String, [Option<f64>; 6]> {
    let numv = |v: Option<&String>| v.filter(|s| !s.is_empty()).map(|s| s.parse::<f64>().unwrap());
    summary
        .iter()
        .map(|(sp, row)| {
            let empty = Row::new();
            let r = redip.get(sp).unwrap_or(&empty);
            let n = numv(r.get("n_chromosome_numbers"));
            let assessable = n.filter(|n| *n != 0.0).map(|n| n - numv(r.get("copy_state:not_assessable")).filter(|v| *v != 0.0).unwrap_or(0.0));
            let frac = |states: &[&str]| -> Option<f64> {
                match assessable {
                    Some(a) if a == 0.0 => Some(0.0),
                    None => None,
                    Some(a) => Some(states.iter().map(|s| numv(r.get(&format!("copy_state:{s}"))).filter(|v| *v != 0.0).unwrap_or(0.0)).sum::<f64>() / a),
                }
            };
            let paired = numv(r.get("ancient_paired_chromosomes"));
            // in FEATURE_COLS order
            let f = [
                numv(row.get("allelic_distance_median")),
                numv(r.get("map_duplicated_frac")),
                match (paired, n) {
                    (Some(p), Some(n)) if n != 0.0 => Some(p / n),
                    _ => None,
                },
                Some(numv(row.get("partition_best_z")).filter(|v| *v != 0.0).unwrap_or(0.0)),
                frac(&["resolved_lineages", "fusion_lineages"]),
                frac(&["tetrasomic_like"]),
            ];
            (sp.clone(), f)
        })
        .collect()
}

pub fn panel(results: &Path, outdir: &Path) -> Result<()> {
    let supp = outdir.join("supplementary");
    fs::create_dir_all(&supp)?;
    let (mut summary, mut partitions): (BTreeMap<String, Row>, Vec<Row>) = (BTreeMap::new(), Vec::new());
    let (mut redip, mut te_rows, mut te_sub): (HashMap<String, Row>, BTreeMap<String, TeRow>, Vec<(String, HashMap<&'static str, String>)>) = (HashMap::new(), BTreeMap::new(), Vec::new());
    let dirs = species_dirs(results);
    for (species, path) in &dirs {
        let (sync, parts) = species_structure(species, path);
        partitions.extend(parts.iter().cloned());
        let r: Option<Row> = read_rows(&path.join("rediploidization").join("rediploidization_summary.tsv")).map(|rows| {
            let mut m: Row = rows.iter().map(|x| (g_(x, "metric"), g_(x, "value"))).collect();
            m.insert("species".into(), species.clone());
            m
        });
        if let Some(t) = te_markers_row(species, path) {
            te_rows.insert(species.clone(), t);
        }
        if let Some(ts) = crate::te_subgenomes::panel_row(path) {
            te_sub.push((species.clone(), ts));
        }
        summary.insert(species.clone(), summary_row(species, path, &sync, &parts, r.as_ref()));
        if let Some(r) = r {
            redip.insert(species.clone(), r);
        }
    }
    log(&format!("panel: {} species from {}", summary.len(), results.display()));
    let sf: Vec<String> = [
        "species", "n_chromosome_numbers", "copies_per_chromosome", "allelic_distance_median", "cross_chrom_distance_median", "n_accepted_pairs",
        "pair_depth_median", "pair_depth_cv", "partition_k2_z", "partition_best_k", "partition_best_z", "n_distinct_fusions",
    ]
    .iter()
    .map(|s| s.to_string())
    .chain(STATES.iter().map(|s| format!("n_{s}")))
    .collect();
    write_tsv(&outdir.join("panel_summary.tsv"), &sf, &summary.values().cloned().collect::<Vec<_>>())?;
    write_tsv(&outdir.join("genome_partition.tsv"), &PARTITION_FIELDS.iter().map(|s| s.to_string()).collect::<Vec<_>>(), &partitions)?;
    if !redip.is_empty() {
        let mut names: Vec<&String> = redip.keys().collect();
        names.sort();
        let rows: Vec<Row> = names.iter().map(|s| redip[*s].clone()).collect();
        let mut keys: Vec<String> = rows.iter().flat_map(|r| r.keys().cloned()).filter(|k| k != "species").collect::<BTreeSet<_>>().into_iter().collect();
        keys.sort_by(|a, b| (!a.starts_with("n_chrom"), a).cmp(&(!b.starts_with("n_chrom"), b)));
        let fields: Vec<String> = std::iter::once("species".to_string()).chain(keys).collect();
        write_tsv(&outdir.join("rediploidization_panel.tsv"), &fields, &rows)?;
    }
    let mut text = pycsv::row(&SUMMARY_TSV_FIELDS);
    for (_, path) in &dirs {
        for r in summarize_species(path) {
            text.push_str(&pycsv::row(&r));
        }
    }
    fs::write(outdir.join("species_summaries.tsv"), text)?;
    if !te_sub.is_empty() {
        te_sub.sort_by(|a, b| a.0.to_lowercase().cmp(&b.0.to_lowercase()));
        let fields = crate::te_subgenomes::PANEL_FIELDS;
        let mut text = pycsv::row(&fields);
        for (_, r) in &te_sub {
            text.push_str(&pycsv::row(&fields.iter().map(|f| r.get(f).cloned().unwrap_or_default()).collect::<Vec<_>>()));
        }
        fs::write(outdir.join("te_subgenomes_panel.tsv"), text)?;
    }
    let mut text = pycsv::row(&TE_FIELDS);
    for t in te_rows.values() {
        text.push_str(&pycsv::row(&[t.species.clone(), t.n_chromosomes.to_string(), t.te_split_median.clone(), t.te_marker_fraction_mean.clone()]));
    }
    fs::write(supp.join("te_markers_panel.tsv"), text)?;

    // poly-space features (the PCA itself is drawn by the Python version)
    let raw = features(&summary, &redip);
    let kept: Vec<&String> = raw.iter().filter(|(_, f)| f.iter().all(|x| x.is_some())).map(|(s, _)| s).collect();
    let excluded: Vec<&String> = raw.keys().filter(|s| !kept.contains(s)).collect();
    if !excluded.is_empty() {
        log(&format!(
            "poly-space: {} species lack a feature and are left out ({}{})",
            excluded.len(),
            excluded.iter().take(8).map(|s| s.as_str()).collect::<Vec<_>>().join(", "),
            if excluded.len() > 8 { ", ..." } else { "" }
        ));
    }
    if kept.len() < 3 {
        log(&format!("poly-space: only {} species with every feature -- skipping PCA", kept.len()));
    } else {
        let mut text = pycsv::row(&std::iter::once("species").chain(std::iter::once("status")).chain(FEATURE_COLS).collect::<Vec<_>>());
        for sp in &kept {
            let mut r = vec![sp.to_string(), "in_pca".into()];
            r.extend(raw[*sp].iter().map(|x| fmt_f(x.unwrap(), 4)));
            text.push_str(&pycsv::row(&r));
        }
        for sp in &excluded {
            let mut r = vec![sp.to_string(), "excluded".into()];
            r.extend(raw[*sp].iter().map(|x| x.map_or(String::new(), |v| fmt_f(v, 4))));
            text.push_str(&pycsv::row(&r));
        }
        fs::write(supp.join("poly_space_features.tsv"), text)?;
    }
    log(&format!("wrote panel tables in {} and te_markers_panel.tsv, poly_space_features.tsv in {}", outdir.display(), supp.display()));
    Ok(())
}

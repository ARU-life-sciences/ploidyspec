//! `matrix`: all-vs-all whole-chromosome k-mer distances across the k sweep, a
//! per pair the Mash distance at the largest k above the chance floor, and the
//! matrix/ tables. A port of
//! ploidyspec/whole_matrix.py with mmkt's `shared` (one pass over all tables per
//! k, as the Python version does when mmkt is on PATH). Figures are drawn by the
//! Python version for now (decision 3 of the Rust scope).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Result};

use crate::kmers::{ktab_prefix_path, load_sequences, UnitRow};
use crate::log;
use crate::mash::{summarize_pair_across_k, Summary};
use crate::pycsv;
use crate::reconcile;

pub fn matrix_dir(outdir: &Path) -> Result<PathBuf> {
    let d = outdir.join("matrix");
    fs::create_dir_all(&d)?;
    Ok(d)
}

/// Python's str(bool).
fn py_bool(b: bool) -> &'static str {
    if b {
        "True"
    } else {
        "False"
    }
}

/// f"{x:.6f}", or "" for None.
fn f6(x: Option<f64>) -> String {
    x.map(|v| format!("{v:.6}")).unwrap_or_default()
}

/// Per k: (distinct k-mers per unit, shared k-mers per pair i < j, row-major).
fn pairwise_shared(units: &[UnitRow], outdir: &Path, k: usize, threads: usize) -> Result<(Vec<u64>, Vec<u64>)> {
    let n = units.len();
    log(&format!("  k={k}: mmkt shared over {n} tables"));
    let tables = units
        .iter()
        .map(|u| mmkt::Table::open(ktab_prefix_path(outdir, &u["unit_id"], k)))
        .collect::<Result<Vec<_>, _>>()?;
    let s = mmkt::shared::shared(&tables, &mmkt::shared::SharedOptions { threads, ..Default::default() })?;
    let totals = (0..n).map(|i| s.kmers(i)).collect();
    let mut shared = vec![0u64; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let c = s.shared(i, j);
            shared[i * n + j] = c;
            shared[j * n + i] = c;
        }
    }
    Ok((totals, shared))
}

pub struct Matrix {
    pub ids: Vec<String>,
    pub units: Vec<UnitRow>,
    /// n x n, row-major; 1.0 for unresolved pairs, 0 on the diagonal
    pub distance: Vec<f64>,
    /// (i, j) with i < j
    pub summaries: BTreeMap<(usize, usize), Summary>,
}

pub fn compute_matrix(outdir: &Path, k_values: &[usize], threads: usize) -> Result<Matrix> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` and `kmers` stages first", seq_tsv.display());
    }
    let units = load_sequences(&seq_tsv)?;
    let n = units.len();
    if n < 2 {
        bail!(
            "only {n} chromosome-scale unit(s) in {} -- nothing to compare. Check --chrom-regex/--hap-regex \
             against this species' FASTA headers (see unplaced.tsv for why sequences were excluded).",
            seq_tsv.display()
        );
    }
    let ks: Vec<String> = k_values.iter().map(|k| k.to_string()).collect();
    log(&format!(
        "computing whole-chromosome pairwise k-mer intersections for {n} units ({} pairs) across k={}",
        n * (n - 1) / 2,
        ks.join(",")
    ));
    let per_k: Vec<(usize, Vec<u64>, Vec<u64>)> = k_values
        .iter()
        .map(|&k| pairwise_shared(&units, outdir, k, threads).map(|(t, s)| (k, t, s)))
        .collect::<Result<_>>()?;

    let mut distance = vec![0.0f64; n * n];
    let mut summaries = BTreeMap::new();
    let mut limited = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            let stats: Vec<(usize, u64, u64, u64)> =
                per_k.iter().map(|(k, t, s)| (*k, s[i * n + j], t[i], t[j])).collect();
            let s = summarize_pair_across_k(&stats);
            let d = s.distance.unwrap_or(1.0);
            distance[i * n + j] = d;
            distance[j * n + i] = d;
            if s.resolution_limited {
                limited += 1;
            }
            summaries.insert((i, j), s);
        }
    }
    let kl: Vec<String> = k_values.iter().map(|k| k.to_string()).collect();
    log(&format!(
        "  {limited}/{} pairs resolution-limited at every swept k (no k in [{}] cleared the chance-collision noise floor)",
        n * (n - 1) / 2,
        kl.join(", ")
    ));
    let ids = units.iter().map(|u| u["unit_id"].clone()).collect();
    Ok(Matrix { ids, units, distance, summaries })
}

pub fn write_outputs(outdir: &Path, m: &Matrix, k_values: &[usize]) -> Result<()> {
    let n = m.ids.len();
    let mdir = matrix_dir(outdir)?;
    let k_sweep = k_values.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(",");
    let max_k = *k_values.iter().max().unwrap();

    let mut text = pycsv::row_d(&std::iter::once(String::new()).chain(m.ids.iter().cloned()).collect::<Vec<_>>(), ',');
    for (i, uid) in m.ids.iter().enumerate() {
        let mut row = vec![uid.clone()];
        row.extend((0..n).map(|j| format!("{:.6}", m.distance[i * n + j])));
        text.push_str(&pycsv::row_d(&row, ','));
    }
    fs::write(mdir.join("whole_chrom_distance_matrix.csv"), text)?;

    let mut text = pycsv::row(&[
        "unit_a", "unit_b", "k_sweep", "chosen_k", "kmers_a", "kmers_b", "shared", "union",
        "jaccard_at_chosen_k", "containment_at_chosen_k", "distance", "containment_p", "resolution_limited",
        "k_consistency_spread",
    ]);
    for ((i, j), s) in &m.summaries {
        let ref_k = s.chosen_k.unwrap_or(max_k);
        let pk = s.at(ref_k);
        text.push_str(&pycsv::row(&[
            m.ids[*i].clone(),
            m.ids[*j].clone(),
            k_sweep.clone(),
            ref_k.to_string(),
            pk.n1.to_string(),
            pk.n2.to_string(),
            pk.shared.to_string(),
            (pk.n1 + pk.n2 - pk.shared).to_string(),
            format!("{:.6}", pk.jaccard),
            format!("{:.6}", pk.containment),
            f6(s.distance),
            f6(s.containment_p),
            py_bool(s.resolution_limited).to_string(),
            f6(s.k_consistency_spread),
        ]));
    }
    fs::write(mdir.join("whole_chrom_pairs.tsv"), text)?;

    let mut text = pycsv::row(&[
        "unit_a", "unit_b", "k", "shared", "kmers_a", "kmers_b", "jaccard", "containment", "distance",
        "resolution_limited", "z",
    ]);
    for ((i, j), s) in &m.summaries {
        for &k in k_values {
            let pk = s.at(k);
            text.push_str(&pycsv::row(&[
                m.ids[*i].clone(),
                m.ids[*j].clone(),
                k.to_string(),
                pk.shared.to_string(),
                pk.n1.to_string(),
                pk.n2.to_string(),
                format!("{:.6}", pk.jaccard),
                format!("{:.6}", pk.containment),
                f6(pk.distance),
                py_bool(pk.resolution_limited).to_string(),
                pk.z.map(|z| format!("{z:.4}")).unwrap_or_default(),
            ]));
        }
    }
    fs::write(mdir.join("whole_chrom_multi_k.tsv"), text)?;

    write_ploidy_and_homology_reports(&mdir, m)
}

fn write_ploidy_and_homology_reports(mdir: &Path, m: &Matrix) -> Result<()> {
    let mut groups: BTreeMap<i64, Vec<&UnitRow>> = BTreeMap::new();
    for u in &m.units {
        groups.entry(u["chrom"].parse()?).or_default().push(u);
    }
    let mut text = pycsv::row(&["chrom", "n_haplotype_copies", "haplotype_labels"]);
    for (chrom, group) in &groups {
        let mut haps: Vec<&str> = group.iter().map(|u| u["hap"].as_str()).collect();
        haps.sort_unstable();
        text.push_str(&pycsv::row(&[format!("chr{chrom:02}"), group.len().to_string(), haps.join(",")]));
    }
    fs::write(mdir.join("ploidy_summary.tsv"), text)?;

    let index: std::collections::HashMap<&str, usize> = m.ids.iter().enumerate().map(|(i, u)| (u.as_str(), i)).collect();
    let mut text = pycsv::row(&["chrom", "unit_a", "unit_b", "hap_a", "hap_b", "distance", "resolution_limited"]);
    for (chrom, group) in &groups {
        let mut g = group.clone();
        g.sort_by(|a, b| a["hap"].cmp(&b["hap"])); // stable, as Python's sorted
        for i in 0..g.len() {
            for j in (i + 1)..g.len() {
                let (gi, gj) = (index[g[i]["unit_id"].as_str()], index[g[j]["unit_id"].as_str()]);
                let s = &m.summaries[&(gi.min(gj), gi.max(gj))];
                text.push_str(&pycsv::row(&[
                    format!("chr{chrom:02}"),
                    g[i]["unit_id"].clone(),
                    g[j]["unit_id"].clone(),
                    g[i]["hap"].clone(),
                    g[j]["hap"].clone(),
                    f6(s.distance),
                    py_bool(s.resolution_limited).to_string(),
                ]));
            }
        }
    }
    fs::write(mdir.join("homologous_chromosomes.tsv"), text)?;
    Ok(())
}

pub fn matrix(outdir: &Path, k_values: &[usize], threads: usize) -> Result<()> {
    let mut m = compute_matrix(outdir, k_values, threads)?;
    // chrom numbers come from each source file independently: reconcile them
    // before any chrom-grouped output (renames files, rewrites sequences.tsv)
    let mdir = matrix_dir(outdir)?;
    let n = m.ids.len();
    reconcile::reconcile_chrom_labels(outdir, &mdir, &outdir.join("sequences.tsv"), &mut m.units, &reconcile::Dist { d: &m.distance, n })?;
    m.ids = m.units.iter().map(|u| u["unit_id"].clone()).collect();
    write_outputs(outdir, &m, k_values)?;
    log(&format!("wrote whole_chrom_distance_matrix.csv, ploidy_summary.tsv and homologous_chromosomes.tsv in {}", mdir.display()));
    Ok(())
}

//! `structure`: genome-wide chromosome partitions (genome_partition.tsv) and
//! homeolog pair synchrony (pair_synchrony.tsv) from the homeologs outputs; a
//! port of ploidyspec/structure.py (exact: statistics and random.Random via pynum).

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use anyhow::Result;

use crate::homeologs::agglomerative_merge_sequence;
use crate::log;
use crate::pycsv;
use crate::pynum::{self, fmt_f, PyRandom};

const N_PERMUTATIONS: usize = 500;
const MIN_Z: f64 = 2.0;
const PARTITION_SEED: u64 = 20260906;

type Dist = HashMap<(i64, i64), f64>;

fn chr(c: i64) -> String {
    format!("chr{c:02}")
}

fn read_rows(path: &Path) -> Option<Vec<HashMap<String, String>>> {
    fs::read_to_string(path).ok().map(|t| pycsv::dict_rows(&t))
}

/// float(mean_distance) of the accepted pairs, when homeolog_pairs.tsv exists.
fn depths(outdir: &Path) -> Option<Vec<f64>> {
    let rows = read_rows(&outdir.join("homeologs").join("homeolog_pairs.tsv"))?;
    Some(rows.iter().filter_map(|r| r.get("mean_distance").filter(|v| !v.is_empty())).map(|v| v.parse().unwrap()).collect())
}

/// The pair_synchrony.tsv row (also the panel's, when the stage has not run).
pub fn pair_synchrony_row(outdir: &Path, species: &str) -> Vec<String> {
    let d = depths(outdir);
    let n = d.as_ref().map_or(0, |v| v.len());
    let cv = d.as_ref().filter(|v| v.len() >= 2).and_then(|v| {
        let mean = pynum::mean(v);
        (mean != 0.0).then(|| pynum::pstdev(v) / mean)
    });
    let median = d.as_ref().filter(|v| !v.is_empty()).map(|v| pynum::median(v));
    vec![
        species.to_string(),
        n.to_string(),
        median.map_or(String::new(), |m| fmt_f(m, 4)),
        cv.map_or(String::new(), |c| fmt_f(c, 4)),
    ]
}

/// {(a, b): adjusted distance} both ways, and the chromosome numbers sorted.
fn load_chrom_distance_matrix(outdir: &Path) -> Option<(Dist, Vec<i64>)> {
    let rows = read_rows(&outdir.join("homeologs").join("homeolog_candidates_ranked.tsv"))?;
    let mut dist = Dist::new();
    let mut chroms = std::collections::BTreeSet::new();
    let num = |s: &str| s[3..].parse::<i64>().unwrap();
    for r in rows {
        let (a, b) = (num(&r["chrom_a"]), num(&r["chrom_b"]));
        let v = r.get("adjusted_distance").filter(|v| !v.is_empty()).unwrap_or(&r["distance"]);
        let d: f64 = v.parse().unwrap();
        dist.insert((a, b), d);
        dist.insert((b, a), d);
        chroms.insert(a);
        chroms.insert(b);
    }
    Some((dist, chroms.into_iter().collect()))
}

fn separation_ratio(dist: &Dist, clusters: &[Vec<i64>]) -> Option<f64> {
    let (mut within, mut between) = (Vec::new(), Vec::new());
    for (idx, c) in clusters.iter().enumerate() {
        for (ai, a) in c.iter().enumerate() {
            for b in &c[ai + 1..] {
                if let Some(&d) = dist.get(&(*a, *b)) {
                    within.push(d);
                }
            }
        }
        for other in &clusters[idx + 1..] {
            for a in c {
                for b in other {
                    if let Some(&d) = dist.get(&(*a, *b)) {
                        between.push(d);
                    }
                }
            }
        }
    }
    if within.is_empty() || between.is_empty() {
        return None;
    }
    Some(pynum::mean(&between) / pynum::mean(&within))
}

struct Partition {
    k: usize,
    sizes: Vec<usize>,
    obs: f64,
    null_mean: f64,
    z: f64,
    groups: Vec<Vec<i64>>,
}

fn analyze(dist: &Dist, chroms: &[i64]) -> Vec<Partition> {
    let mut rng = PyRandom::new(PARTITION_SEED);
    if chroms.len() < 4 {
        return Vec::new();
    }
    let mut results = Vec::new();
    for (k, clusters) in agglomerative_merge_sequence(dist, chroms) {
        if k < 2 || k + 2 > chroms.len() {
            continue;
        }
        let mut sizes: Vec<usize> = clusters.iter().map(|c| c.len()).collect();
        sizes.sort_unstable();
        if sizes[0] < 2 {
            continue;
        }
        let Some(obs) = separation_ratio(dist, &clusters) else { continue };
        let mut null = Vec::with_capacity(N_PERMUTATIONS);
        let mut pool = chroms.to_vec();
        for _ in 0..N_PERMUTATIONS {
            rng.shuffle(&mut pool);
            let mut groups = Vec::with_capacity(sizes.len());
            let mut idx = 0;
            for &s in &sizes {
                groups.push(pool[idx..idx + s].to_vec());
                idx += s;
            }
            if let Some(r) = separation_ratio(dist, &groups) {
                null.push(r);
            }
        }
        if null.len() < 10 {
            continue;
        }
        let null_mean = pynum::mean(&null);
        let null_std = pynum::pstdev(&null);
        if null_std == 0.0 {
            continue;
        }
        let z = (obs - null_mean) / null_std;
        results.push(Partition { k, sizes, obs, null_mean, z, groups: clusters });
    }
    // results.sort(key=-abs(z)): stable
    results.sort_by(|a, b| (-a.z.abs()).partial_cmp(&(-b.z.abs())).unwrap());
    results
}

/// genome_partition.tsv rows: partitions with |z| >= MIN_Z, strongest first.
pub fn partition_rows(outdir: &Path, species: &str) -> Vec<Vec<String>> {
    let Some((dist, chroms)) = load_chrom_distance_matrix(outdir) else { return Vec::new() };
    analyze(&dist, &chroms)
        .into_iter()
        .filter(|p| p.z.abs() >= MIN_Z)
        .map(|p| {
            vec![
                species.to_string(),
                p.k.to_string(),
                p.sizes.iter().map(|s| s.to_string()).collect::<Vec<_>>().join(","),
                fmt_f(p.obs, 4),
                fmt_f(p.null_mean, 4),
                fmt_f(p.z, 2),
                p.groups.iter().map(|g| g.iter().map(|&c| chr(c)).collect::<Vec<_>>().join(",")).collect::<Vec<_>>().join(" | "),
            ]
        })
        .collect()
}

pub fn structure(outdir: &Path) -> Result<()> {
    let species = outdir.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    let sdir = outdir.join("structure");
    fs::create_dir_all(&sdir)?;
    fs::create_dir_all(outdir.join("homeologs"))?; // as homeologs_dir() does in the Python version
    let mut text = pycsv::row(&["species", "n_accepted_pairs", "pair_depth_median", "pair_depth_cv"]);
    text.push_str(&pycsv::row(&pair_synchrony_row(outdir, &species)));
    fs::write(sdir.join("pair_synchrony.tsv"), text)?;

    let mut text = pycsv::row(&["species", "k", "group_sizes", "separation_ratio", "null_mean_ratio", "z_score", "groups"]);
    let rows = partition_rows(outdir, &species);
    let n = rows.len();
    for r in &rows {
        text.push_str(&pycsv::row(r));
    }
    fs::write(sdir.join("genome_partition.tsv"), text)?;
    let stale = sdir.join("inheritance_metrics.tsv");
    if stale.exists() {
        fs::remove_file(stale)?;
    }
    log(&format!(
        "wrote pair_synchrony.tsv and genome_partition.tsv ({n} partition(s) with |z| >= {MIN_Z:.1}) in {}",
        sdir.display()
    ));
    Ok(())
}

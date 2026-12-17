//! Genome-wide segmental homeology (homeologs/homeology_map.tsv,
//! homeolog_blocks.tsv, homeology_map_summary.tsv): a port of
//! ploidyspec/homeology_map.py. Every window of every chromosome of the
//! reference haplotype is compared with every other chromosome of it
//! (windowed_groups at k = 23, repeat-capped), then windows are scored, runs of
//! one closest chromosome become blocks against a shuffled null, and blocks are
//! read for reciprocity and low divergence.
//!
//! Exactness: the analysis reads the raw window table back from disk as the
//! Python version does (distances at 6 decimals). statistics.median, builtin
//! sum() and random.Random come from pynum; the size slope is np.polyfit, whose
//! LAPACK least squares is reproduced only to rounding (see homeologs.rs).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::Result;

use crate::homeologs::lstsq;
use crate::kmers::{load_sequences, UnitRow};
use crate::log;
use crate::pycsv;
use crate::pynum::{self, fmt_f, PyNum, PyRandom};
use crate::windowed::{windowed_groups, GroupOptions};

pub const MAP_K: usize = 23;
const MAP_Z: f64 = 3.0;
const MIN_BLOCK_WINDOWS: usize = 6;
const MAX_GAP: usize = 2;
const NULL_PERMUTATIONS: usize = 100;
const NULL_QUANTILE: f64 = 0.95;
pub const MIN_TARGETS: usize = 3;
const PAIR_MIN_BP: i64 = 2_000_000;
const LORE_FRAC: f64 = 0.6;
const NEAR_ALLELIC_FRAC: f64 = 0.25;
const LORE_MIN_BLOCKS: usize = 6;
pub const WINDOWS_TSV: &str = "windowed_homeology_map.tsv";
const MAP_TSV: &str = "homeology_map.tsv";
const BLOCKS_TSV: &str = "homeolog_blocks.tsv";
pub const SUMMARY_TSV: &str = "homeology_map_summary.tsv";
pub const DEFAULT_MAP_MAX_COUNT: u16 = 3;

/// The haplotype with the most units (ties: first by name).
pub fn reference_hap(units: &[UnitRow]) -> Option<String> {
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    for u in units {
        *counts.entry(u["hap"].as_str()).or_default() += 1;
    }
    counts.iter().min_by_key(|(h, n)| (std::cmp::Reverse(**n), **h)).map(|(h, _)| h.to_string())
}

/// One window of an anchor: (win_end, chrom_a, [(chrom_b, distance)] in file order).
type Win = (i64, i64, Vec<(i64, f64)>);
/// {anchor: {win_start: Win}}, both in first-seen order (Python dicts).
type Windows = Vec<(String, Vec<(i64, Win)>)>;

fn load_map_windows(path: &Path) -> Result<Windows> {
    let text = fs::read_to_string(path)?;
    let mut out: Windows = Vec::new();
    let mut ai: HashMap<String, usize> = HashMap::new();
    let mut wi: Vec<HashMap<i64, usize>> = Vec::new();
    for r in pycsv::dict_rows(&text) {
        let a = r["unit_a"].clone();
        let idx = *ai.entry(a.clone()).or_insert_with(|| {
            out.push((a.clone(), Vec::new()));
            wi.push(HashMap::new());
            out.len() - 1
        });
        let s: i64 = r["win_start"].parse()?;
        let wins = &mut out[idx].1;
        let w = *wi[idx].entry(s).or_insert_with(|| {
            wins.push((s, (r["win_end"].parse().unwrap(), r["chrom_a"].parse().unwrap(), Vec::new())));
            wins.len() - 1
        });
        let (cb, d): (i64, f64) = (r["chrom_b"].parse()?, r["distance"].parse()?);
        let dists = &mut wins[w].1 .2;
        match dists.iter_mut().find(|x| x.0 == cb) {
            Some(x) => x.1 = d,
            None => dists.push((cb, d)),
        }
    }
    Ok(out)
}

/// (best, best_dist, second, second_dist, median, z); None with too few targets.
fn score_window(dists: &[(i64, f64)]) -> Option<(i64, f64, i64, f64, f64, f64)> {
    if dists.len() < MIN_TARGETS {
        return None;
    }
    let mut ranked = dists.to_vec();
    ranked.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let values: Vec<f64> = ranked.iter().map(|x| x.1).collect();
    let med = pynum::median(&values);
    let mad = pynum::median(&values.iter().map(|v| (v - med).abs()).collect::<Vec<_>>());
    let spread = pynum_max(1.4826 * mad, 1e-4);
    Some((ranked[0].0, ranked[0].1, ranked[1].0, ranked[1].1, med, (med - ranked[0].1) / spread))
}

/// Python's max(a, b)
fn pynum_max(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}

/// Runs of one repeated label, bridging up to MAX_GAP windows of anything else:
/// (label, first, last, n labelled).
fn label_runs(labels: &[Option<i64>]) -> Vec<(i64, usize, usize, usize)> {
    let mut out = Vec::new();
    let (mut i, n) = (0, labels.len());
    while i < n {
        let Some(lab) = labels[i] else {
            i += 1;
            continue;
        };
        let (first, mut last) = (i, i);
        let (mut count, mut gap, mut j) = (1, 0, i + 1);
        while j < n && gap <= MAX_GAP {
            if labels[j] == Some(lab) {
                last = j;
                count += 1;
                gap = 0;
            } else {
                gap += 1;
            }
            j += 1;
        }
        out.push((lab, first, last, count));
        i = last + 1;
    }
    out
}

fn null_block_run(tracks: &[Vec<Option<i64>>]) -> usize {
    let mut rng = PyRandom::new(0);
    let mut pooled: Vec<Option<i64>> = tracks.iter().flatten().copied().collect();
    let lengths: Vec<usize> = tracks.iter().map(|t| t.len()).collect();
    let mut maxima = Vec::with_capacity(NULL_PERMUTATIONS);
    for _ in 0..NULL_PERMUTATIONS {
        rng.shuffle(&mut pooled);
        let (mut best, mut offset) = (0, 0);
        for &n in &lengths {
            for r in label_runs(&pooled[offset..offset + n]) {
                best = best.max(r.3);
            }
            offset += n;
        }
        maxima.push(best);
    }
    maxima.sort_unstable();
    if maxima.is_empty() {
        0
    } else {
        maxima[(NULL_QUANTILE * (maxima.len() - 1) as f64) as usize]
    }
}

fn position(start: i64, end: i64, span_start: i64, span_end: i64) -> &'static str {
    let frac = 0.1;
    let lo = span_start as f64 + frac * (span_end - span_start) as f64;
    let hi = span_end as f64 - frac * (span_end - span_start) as f64;
    let (s, e) = (start as f64, end as f64);
    if s <= lo && e >= hi {
        "whole"
    } else if s <= lo {
        "start"
    } else if e >= hi {
        "end"
    } else {
        "interior"
    }
}

/// np.polyfit(x, y, 1) -> (slope, intercept): columns [x, 1] scaled by their
/// norms, least squares (rcond = len(x) eps), unscaled.
fn polyfit1(x: &[f64], y: &[f64]) -> (f64, f64) {
    let sx = pynum::np_sum(&x.iter().map(|v| v * v).collect::<Vec<_>>()).sqrt();
    let s1 = (x.len() as f64).sqrt();
    let lhs: Vec<Vec<f64>> = x.iter().map(|v| vec![v / sx, 1.0 / s1]).collect();
    let c = lstsq(&lhs, y);
    (c[0] / sx, c[1] / s1)
}

/// Slope of window distance on log(target length), robust (size_slope); (slope, mean log length).
fn size_slope(windows: &Windows, lengths: &HashMap<i64, i64>) -> (f64, f64) {
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    for (_, wins) in windows {
        for (_, (_, _, dists)) in wins {
            for &(c, d) in dists {
                if let Some(&l) = lengths.get(&c) {
                    xs.push((l as f64).ln());
                    ys.push(d);
                }
            }
        }
    }
    let distinct: HashSet<u64> = xs.iter().map(|v| v.to_bits()).collect();
    if distinct.len() < 3 {
        return (0.0, 0.0);
    }
    let mut keep = vec![true; ys.len()];
    let mut b = 0.0;
    for _ in 0..3 {
        let (kx, ky): (Vec<f64>, Vec<f64>) = xs.iter().zip(&ys).zip(&keep).filter(|(_, k)| **k).map(|((x, y), _)| (*x, *y)).unzip();
        let (bb, a) = polyfit1(&kx, &ky);
        b = bb;
        let r: Vec<f64> = xs.iter().zip(&ys).map(|(x, y)| y - (a + b * x)).collect();
        let med = pynum::np_median(&r);
        let mut spread = 1.4826 * pynum::np_median(&r.iter().map(|v| (v - med).abs()).collect::<Vec<_>>());
        if spread == 0.0 {
            spread = 1e-9;
        }
        keep = r.iter().map(|v| v.abs() < 3.0 * spread).collect();
    }
    (b, pynum::np_mean(&xs))
}

/// {chrom: set index} when the homeolog pairs came from the cross-subgenome test.
fn cross_set_targets(outdir: &Path) -> Option<HashMap<i64, usize>> {
    let text = fs::read_to_string(outdir.join("homeologs").join("subgenome_partition.tsv")).ok()?;
    let part: HashMap<String, String> = pycsv::dict_rows(&text).into_iter().map(|r| (r["metric"].clone(), r["value"].clone())).collect();
    if part.get("pair_test").map(String::as_str) != Some("cross_subgenome") {
        return None;
    }
    let mut out = HashMap::new();
    for (i, key) in ["set_a", "set_b"].iter().enumerate() {
        for c in part.get(*key).map(String::as_str).unwrap_or("").split(',').filter(|c| !c.is_empty()) {
            out.insert(c[3..].parse().unwrap(), i);
        }
    }
    Some(out)
}

struct Block {
    anchor: String,
    chrom: String,
    partner: String,
    start: i64,
    end: i64,
    length: i64,
    n_windows: usize,
    median_dist: String,
    median_z: String,
    position: &'static str,
    reciprocal: &'static str,
    low_divergence: &'static str,
}

impl Block {
    fn md(&self) -> f64 {
        self.median_dist.parse().unwrap()
    }
    fn pair(&self) -> (String, String) {
        if self.chrom <= self.partner {
            (self.chrom.clone(), self.partner.clone())
        } else {
            (self.partner.clone(), self.chrom.clone())
        }
    }
}

/// Marks low_divergence on every block; (indices of LORe-like blocks, n near-allelic).
fn low_divergence_blocks(blocks: &mut [Block], order: &[usize]) -> (Vec<usize>, usize) {
    for b in blocks.iter_mut() {
        b.low_divergence = "no";
    }
    let recip: Vec<usize> = order.iter().copied().filter(|&i| blocks[i].reciprocal == "yes").collect();
    if recip.len() < LORE_MIN_BLOCKS {
        return (Vec::new(), 0);
    }
    let med = pynum::median(&recip.iter().map(|&i| blocks[i].md()).collect::<Vec<_>>());
    let near: Vec<usize> = recip.iter().copied().filter(|&i| blocks[i].md() < NEAR_ALLELIC_FRAC * med).collect();
    let band: Vec<usize> = recip
        .iter()
        .copied()
        .filter(|&i| NEAR_ALLELIC_FRAC * med <= blocks[i].md() && blocks[i].md() < LORE_FRAC * med)
        .collect();
    let directions: HashSet<(String, String)> = band.iter().map(|&i| (blocks[i].chrom.clone(), blocks[i].partner.clone())).collect();
    let low: Vec<usize> = band.iter().copied().filter(|&i| directions.contains(&(blocks[i].partner.clone(), blocks[i].chrom.clone()))).collect();
    for &i in &low {
        blocks[i].low_divergence = "yes";
    }
    for &i in &near {
        blocks[i].low_divergence = "near_allelic";
    }
    (low, near.len())
}

fn py_f(x: PyNum) -> f64 {
    match x {
        PyNum::Int(i) => i as f64,
        PyNum::Float(f) => f,
    }
}

/// analyse_map: blocks and summary from the raw window table; the summary rows.
pub fn analyse_map(outdir: &Path, min_segment_bp: i64) -> Result<Option<Vec<(String, String)>>> {
    let hdir = outdir.join("homeologs");
    let path = hdir.join(WINDOWS_TSV);
    if !path.exists() {
        return Ok(None);
    }
    let mut windows = load_map_windows(&path)?;
    if let Some(sets) = cross_set_targets(outdir) {
        for (_, wins) in windows.iter_mut() {
            for (_, (_, c, dists)) in wins.iter_mut() {
                let sc = sets.get(c).copied();
                dists.retain(|(t, _)| sets.get(t).copied() != sc);
            }
        }
    }
    let anchors: HashSet<&str> = windows.iter().map(|(a, _)| a.as_str()).collect();
    let lengths: HashMap<i64, i64> = match load_sequences(&outdir.join("sequences.tsv")) {
        Ok(units) => units
            .iter()
            .filter(|u| anchors.contains(u["unit_id"].as_str()))
            .map(|u| (u["chrom"].trim().parse().unwrap(), u["length"].trim().parse().unwrap()))
            .collect(),
        Err(_) => HashMap::new(),
    };
    let (slope, mean_log) = size_slope(&windows, &lengths);

    // per anchor (sorted): scored windows (start, end, chrom, label, best_dist, median, z)
    type Scored = (i64, i64, i64, Option<i64>, f64, f64, f64);
    let mut map_text = pycsv::row(&["anchor", "chrom", "win_start", "win_end", "best", "best_dist", "second", "second_dist", "median_dist", "z", "homeolog_like"]);
    let mut per_anchor: Vec<(String, Vec<Scored>)> = Vec::new();
    let mut tracks = Vec::new();
    let mut sorted_w: Vec<&(String, Vec<(i64, Win)>)> = windows.iter().collect();
    sorted_w.sort_by(|a, b| a.0.cmp(&b.0));
    for (anchor, wins) in sorted_w {
        let mut ws: Vec<&(i64, Win)> = wins.iter().collect();
        ws.sort_by_key(|w| w.0);
        let mut scored: Vec<Scored> = Vec::new();
        for (s, (e, chrom, dists)) in ws {
            let rel: Vec<(i64, f64)> = dists
                .iter()
                .map(|&(c, d)| (c, lengths.get(&c).map_or(d, |&l| d - slope * ((l as f64).ln() - mean_log))))
                .collect();
            let Some((best, _, second, _, _, z)) = score_window(&rel) else { continue };
            let get = |c: i64| dists.iter().find(|x| x.0 == c).unwrap().1;
            let (bd, sd) = (get(best), get(second));
            let med = pynum::median(&dists.iter().map(|x| x.1).collect::<Vec<_>>());
            let like = z >= MAP_Z;
            scored.push((*s, *e, *chrom, if like { Some(best) } else { None }, bd, med, z));
            map_text.push_str(&pycsv::row(&[
                anchor.clone(),
                format!("chr{chrom:02}"),
                s.to_string(),
                e.to_string(),
                format!("chr{best:02}"),
                fmt_f(bd, 5),
                format!("chr{second:02}"),
                fmt_f(sd, 5),
                fmt_f(med, 5),
                fmt_f(z, 2),
                if like { "yes" } else { "no" }.to_string(),
            ]));
        }
        if !scored.is_empty() {
            tracks.push(scored.iter().map(|x| x.3).collect::<Vec<_>>());
            per_anchor.push((anchor.clone(), scored));
        }
    }
    let null = null_block_run(&tracks);
    let min_run = MIN_BLOCK_WINDOWS.max(null + 1);

    let mut blocks: Vec<Block> = Vec::new();
    for (anchor, scored) in &per_anchor {
        let chrom = scored[0].2;
        let (span_start, span_end) = (scored[0].0, scored.last().unwrap().1);
        let labels: Vec<Option<i64>> = scored.iter().map(|x| x.3).collect();
        for (lab, i, j, n) in label_runs(&labels) {
            let (s, e) = (scored[i].0, scored[j].1);
            if n < min_run || e - s + 1 < min_segment_bp {
                continue;
            }
            let inside: Vec<&Scored> = scored[i..=j].iter().filter(|x| x.3 == Some(lab)).collect();
            blocks.push(Block {
                anchor: anchor.clone(),
                chrom: format!("chr{chrom:02}"),
                partner: format!("chr{lab:02}"),
                start: s,
                end: e,
                length: e - s + 1,
                n_windows: n,
                median_dist: fmt_f(pynum::median(&inside.iter().map(|x| x.4).collect::<Vec<_>>()), 5),
                median_z: fmt_f(pynum::median(&inside.iter().map(|x| x.6).collect::<Vec<_>>()), 2),
                position: position(s, e, span_start, span_end),
                reciprocal: "no",
                low_divergence: "no",
            });
        }
    }
    let mut partners_of: HashMap<String, HashSet<String>> = HashMap::new();
    for b in &blocks {
        partners_of.entry(b.chrom.clone()).or_default().insert(b.partner.clone());
    }
    for i in 0..blocks.len() {
        let rec = partners_of.get(&blocks[i].partner).is_some_and(|p| p.contains(&blocks[i].chrom));
        blocks[i].reciprocal = if rec { "yes" } else { "no" };
    }

    // summarize_map
    let total: i64 = per_anchor.iter().flat_map(|(_, s)| s.iter().map(|x| x.1 - x.0 + 1)).sum();
    let unmatched: Vec<usize> = (0..blocks.len()).filter(|&i| blocks[i].reciprocal != "yes").collect();
    let recip: Vec<usize> = (0..blocks.len()).filter(|&i| blocks[i].reciprocal == "yes").collect();
    let covered: i64 = recip.iter().map(|&i| blocks[i].length).sum();
    let mut pair_bp: HashMap<(String, String), i64> = HashMap::new();
    for &i in &recip {
        *pair_bp.entry(blocks[i].pair()).or_default() += blocks[i].length;
    }
    let pairs: BTreeSet<(String, String)> = pair_bp.into_iter().filter(|(_, bp)| *bp >= PAIR_MIN_BP).map(|(p, _)| p).collect();
    let mut partners: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for &i in &recip {
        if pairs.contains(&blocks[i].pair()) {
            partners.entry(blocks[i].chrom.clone()).or_default().insert(blocks[i].partner.clone());
        }
    }
    let multi: Vec<&String> = partners.iter().filter(|(_, p)| p.len() >= 2).map(|(c, _)| c).collect();
    let dists: Vec<f64> = recip.iter().map(|&i| blocks[i].md()).collect();
    let mut cv = String::new();
    if dists.len() >= 3 {
        let w: Vec<i64> = recip.iter().map(|&i| blocks[i].length).collect();
        let sw: i64 = w.iter().sum();
        let mean = py_f(pynum::py_sum(&dists.iter().zip(&w).map(|(d, x)| PyNum::Float(d * *x as f64)).collect::<Vec<_>>())) / sw as f64;
        let var = py_f(pynum::py_sum(&dists.iter().zip(&w).map(|(d, x)| PyNum::Float(*x as f64 * (d - mean).powf(2.0))).collect::<Vec<_>>())) / sw as f64;
        if mean > 0.0 {
            cv = fmt_f(var.sqrt() / mean, 3);
        }
    }
    let order: Vec<usize> = unmatched.iter().chain(&recip).copied().collect();
    let (lore, n_near) = low_divergence_blocks(&mut blocks, &order);
    let lore_bp: i64 = lore.iter().map(|&i| blocks[i].length).sum();
    let lore_pairs: BTreeSet<(String, String)> = lore.iter().map(|&i| blocks[i].pair()).collect();
    let terminal: i64 = lore.iter().filter(|&&i| matches!(blocks[i].position, "start" | "end")).map(|&i| blocks[i].length).sum();
    let join_pairs = |p: &BTreeSet<(String, String)>| p.iter().map(|(a, b)| format!("{a}x{b}")).collect::<Vec<_>>().join(";");
    let summary: Vec<(String, String)> = vec![
        ("n_chromosomes", per_anchor.len().to_string()),
        ("n_blocks", recip.len().to_string()),
        ("n_blocks_unmatched", unmatched.len().to_string()),
        ("duplicated_frac", if total != 0 { fmt_f(covered as f64 / total as f64, 3) } else { "0.000".into() }),
        ("duplicated_bp", covered.to_string()),
        ("n_partner_pairs", pairs.len().to_string()),
        ("partner_pairs", join_pairs(&pairs)),
        ("multi_partner_chromosomes", multi.len().to_string()),
        (
            "multi_partner_list",
            multi.iter().map(|c| format!("{c}:{}", partners[*c].iter().cloned().collect::<Vec<_>>().join("+"))).collect::<Vec<_>>().join(";"),
        ),
        ("block_dist_median", if dists.is_empty() { String::new() } else { fmt_f(pynum::median(&dists), 4) }),
        ("block_dist_cv", cv),
        ("n_lore_blocks", lore.len().to_string()),
        ("lore_bp", lore_bp.to_string()),
        ("lore_frac", if covered != 0 { fmt_f(lore_bp as f64 / covered as f64, 3) } else { "0.000".into() }),
        ("lore_terminal_frac", if lore_bp != 0 { fmt_f(terminal as f64 / lore_bp as f64, 3) } else { String::new() }),
        ("lore_pairs", join_pairs(&lore_pairs)),
        ("n_near_allelic_blocks", n_near.to_string()),
        ("null_run_windows", null.to_string()),
        ("min_block_windows", min_run.to_string()),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();

    fs::write(hdir.join(MAP_TSV), map_text)?;
    let mut text = pycsv::row(&[
        "anchor", "chrom", "partner", "start", "end", "length", "n_windows", "median_dist", "median_z", "position", "reciprocal",
        "low_divergence",
    ]);
    for b in &blocks {
        text.push_str(&pycsv::row(&[
            b.anchor.clone(),
            b.chrom.clone(),
            b.partner.clone(),
            b.start.to_string(),
            b.end.to_string(),
            b.length.to_string(),
            b.n_windows.to_string(),
            b.median_dist.clone(),
            b.median_z.clone(),
            b.position.to_string(),
            b.reciprocal.to_string(),
            b.low_divergence.to_string(),
        ]));
    }
    fs::write(hdir.join(BLOCKS_TSV), text)?;
    let mut text = pycsv::row(&["metric", "value"]);
    for (k, v) in &summary {
        text.push_str(&pycsv::row(&[k.as_str(), v.as_str()]));
    }
    fs::write(hdir.join(SUMMARY_TSV), text)?;
    let get = |k: &str| summary.iter().find(|x| x.0 == k).unwrap().1.clone();
    log(&format!(
        "homeology map: {} reciprocal homeolog block(s) ({} unmatched) covering {} of the genome; {} chromosome pair(s); \
         {} chromosome(s) with blocks on 2+ others; {} low-divergence (LORe-like) block(s)",
        get("n_blocks"),
        get("n_blocks_unmatched"),
        get("duplicated_frac"),
        get("n_partner_pairs"),
        get("multi_partner_chromosomes"),
        get("n_lore_blocks")
    ));
    Ok(Some(summary))
}

/// compute_homeology_map: the raw window table (unless reused), then analyse_map.
pub fn compute_homeology_map(outdir: &Path, window: usize, step: usize, threads: usize, min_segment_bp: i64, reuse: bool, max_count: u16) -> Result<()> {
    let units = load_sequences(&outdir.join("sequences.tsv"))?;
    let Some(rf) = reference_hap(&units) else { return Ok(()) };
    let group: Vec<UnitRow> = units.into_iter().filter(|u| u["hap"] == rf).collect();
    if group.len() <= MIN_TARGETS {
        log(&format!("homeology map: only {} chromosomes in {rf} -- skipping", group.len()));
        return Ok(());
    }
    let hdir = outdir.join("homeologs");
    let raw = hdir.join(WINDOWS_TSV);
    if reuse && raw.exists() {
        let have: HashSet<String> = load_map_windows(&raw)?.into_iter().map(|x| x.0).collect();
        let want: HashSet<String> = group.iter().map(|u| u["unit_id"].clone()).collect();
        if have == want {
            log(&format!("homeology map: reusing {WINDOWS_TSV} ({} chromosomes of {rf})", group.len()));
            analyse_map(outdir, min_segment_bp)?;
            return Ok(());
        }
        log(&format!("homeology map: {WINDOWS_TSV} does not match the current chromosomes -- recomputing"));
    }
    log(&format!(
        "homeology map: {} chromosomes of {rf}, each window against every other chromosome (k={MAP_K}{})",
        group.len(),
        if max_count > 0 { format!(", k-mers occurring > {max_count}x left out") } else { String::new() }
    ));
    let labeled: BTreeMap<String, Vec<UnitRow>> = [("map".to_string(), group)].into_iter().collect();
    let o = GroupOptions { k: MAP_K, window, step, threads, all_tsv_name: WINDOWS_TSV, only_cross_chrom: true, per_group: false, max_count };
    windowed_groups(&labeled, &hdir, outdir, &o)?;
    analyse_map(outdir, min_segment_bp)?;
    Ok(())
}

/// [(chrom_a, chrom_b)] from the map summary's partner_pairs.
pub fn partner_pairs(outdir: &Path) -> Vec<(i64, i64)> {
    let Ok(text) = fs::read_to_string(outdir.join("homeologs").join(SUMMARY_TSV)) else { return Vec::new() };
    let s: HashMap<String, String> = pycsv::dict_rows(&text).into_iter().map(|r| (r["metric"].clone(), r["value"].clone())).collect();
    s.get("partner_pairs")
        .map(String::as_str)
        .unwrap_or("")
        .split(';')
        .filter(|p| !p.is_empty())
        .map(|p| {
            let (a, b) = p.split_once('x').unwrap();
            (a[3..].parse().unwrap(), b[3..].parse().unwrap())
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    // expected values from the Python oracle (homeology_map.py)
    #[test]
    fn runs_bridge_short_gaps() {
        let l = [Some(1), Some(1), None, Some(2), Some(1), None, None, None, Some(1)];
        assert_eq!(label_runs(&l), vec![(1, 0, 4, 3), (1, 8, 8, 1)]);
    }

    #[test]
    fn null_and_position_like_python() {
        let t = vec![
            vec![Some(1), Some(1), None, Some(2), Some(1), None, Some(3), Some(3), Some(3), Some(3)],
            vec![None, Some(2), Some(2), Some(2), Some(1)],
        ];
        assert_eq!(null_block_run(&t), 4);
        assert_eq!(
            [position(100, 900, 1, 1000), position(50, 500, 1, 1000), position(500, 1000, 1, 1000), position(300, 600, 1, 1000)],
            ["start", "start", "end", "interior"]
        );
    }
}

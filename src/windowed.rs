//! `windowed`: k-mer divergence along each chromosome copy against every other
//! copy of the same number (windowed/windowed_chrNN.tsv, windowed_all.tsv). A
//! port of ploidyspec/windowed.py's mmkt path: each copy is tiled along its own
//! k-mer positions and each window's positions are looked up in its own table
//! (valid positions) and in every other copy's table (shared), in one
//! mmkt::windows pass per copy, in process. Figures are drawn by the Python version.
//!
//! windowed_groups is the core the homeolog stages reuse (windowed-homeologs,
//! residual-tetrasomy controls), as compute_windowed_groups is in Python.

use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Result};

use crate::kmers::{build_one, chrom_fasta_path, ktab_prefix_path, load_sequences, Sources, UnitRow};
use crate::log;
use crate::pycsv;

pub const FIELDNAMES: [&str; 13] = [
    "group", "win_start", "win_end", "unit_a", "unit_b", "hap_a", "hap_b", "chrom_a", "chrom_b", "kmers_a", "shared",
    "containment", "distance",
];
// Measured FastK -p memory, kept for the same log line as the Python version
const PROFILE_BYTES_PER_BP: f64 = 14.0;
/// with a repeat cap, a window keeps a score only when at least this share of
/// its k-mer positions is rare enough in its own chromosome to count
const MIN_CAPPED_KMER_FRAC: f64 = 0.1;

/// 1-based inclusive windows over positions 1..=minlen; a short tail window is
/// kept when at least max(1000, window / 10) long.
/// Rows of a windowed table as (row, distance), as the Python version's
/// common.window_rows reads them. Current tables carry a directional `distance`
/// (-ln containment / k, along unit_a). Tables from before the position-free rewrite
/// carry a symmetric `jaccard_distance` at equal coordinates: each such row is given
/// once per direction (the second with unit_a/unit_b and hap_a/hap_b swapped), so
/// readers see one format. Panel results from that time (ddHypPerf1's homeolog tracks,
/// ddAraThal4's windowed_all.tsv) are read rather than panicking on a missing column.
pub fn window_rows(text: &str) -> Vec<(HashMap<String, String>, f64)> {
    let mut out = Vec::new();
    for r in pycsv::dict_rows(text) {
        if let Some(d) = r.get("distance") {
            let d = d.parse().unwrap();
            out.push((r, d));
        } else {
            let d: f64 = r["jaccard_distance"].parse().unwrap();
            let mut swapped = r.clone();
            swapped.insert("unit_a".into(), r["unit_b"].clone());
            swapped.insert("unit_b".into(), r["unit_a"].clone());
            for (to, from) in [("hap_a", "hap_b"), ("hap_b", "hap_a")] {
                match r.get(from) {
                    Some(v) => swapped.insert(to.into(), v.clone()),
                    None => swapped.remove(to),
                };
            }
            out.push((r, d));
            out.push((swapped, d));
        }
    }
    out
}

pub fn make_windows(minlen: i64, window: i64, step: i64) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    let min_tail = 1000.max(window / 10);
    let mut start = 1;
    while start <= minlen {
        let end = (start + window - 1).min(minlen);
        if end - start + 1 >= min_tail {
            out.push((start, end));
        }
        start += step;
    }
    out
}

fn window_informative(valid: u64, s: i64, e: i64, max_count: u16) -> bool {
    if valid == 0 {
        return false;
    }
    if max_count == 0 {
        return true;
    }
    valid as f64 >= MIN_CAPPED_KMER_FRAC * (e - s + 1) as f64
}

/// (containment, distance): c = min(shared / total, 1), -ln(c)/k, 1.0 when nothing is shared.
pub fn containment_distance(shared: u64, total: u64, k: usize) -> (f64, f64) {
    let c = (shared as f64 / total as f64).min(1.0);
    (c, if c > 0.0 { -c.ln() / k as f64 } else { 1.0 })
}

/// {(start, end) 1-based: counts per table} for the one sequence in `fasta`
/// against `prefixes` (mmkt windows: presence, or at most max_count copies).
pub(crate) fn mmkt_windows(fasta: &Path, prefixes: &[PathBuf], window: usize, step: usize, max_count: u16, threads: usize) -> Result<HashMap<(i64, i64), Vec<u64>>> {
    let tables = prefixes
        .iter()
        .enumerate()
        .map(|(i, p)| mmkt::Table::open(p).map(|t| t.with_name(i.to_string())))
        .collect::<Result<Vec<_>, _>>()?;
    let opts = mmkt::windows::WindowOptions { window, step, max_count, threads, ..Default::default() };
    let mut buf = Vec::new();
    mmkt::windows::windows_files(&[fasta], &tables, &opts, &mut buf)?;
    let text = String::from_utf8(buf)?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or_else(|| anyhow!("mmkt windows: no output for {}", fasta.display()))?.trim_start_matches('#').split('\t').collect();
    let idx: Vec<usize> = (0..prefixes.len())
        .map(|i| header.iter().position(|c| *c == i.to_string()).ok_or_else(|| anyhow!("mmkt windows: no column {i}")))
        .collect::<Result<_>>()?;
    let mut out = HashMap::new();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let key = (f[1].parse::<i64>()? + 1, f[2].parse::<i64>()?);
        out.insert(key, idx.iter().map(|&j| f[j].parse::<u64>()).collect::<Result<Vec<_>, _>>()?);
    }
    Ok(out)
}

#[derive(Clone)]
pub struct Row {
    pub group: String,
    pub win_start: i64,
    pub win_end: i64,
    pub unit_a: String,
    pub unit_b: String,
    pub hap_a: String,
    pub hap_b: String,
    pub chrom_a: i64,
    pub chrom_b: i64,
    pub kmers_a: u64,
    pub shared: u64,
    pub containment: f64,
    pub distance: f64,
}

impl Row {
    fn fields(&self) -> Vec<String> {
        vec![
            self.group.clone(),
            self.win_start.to_string(),
            self.win_end.to_string(),
            self.unit_a.clone(),
            self.unit_b.clone(),
            self.hap_a.clone(),
            self.hap_b.clone(),
            self.chrom_a.to_string(),
            self.chrom_b.to_string(),
            self.kmers_a.to_string(),
            self.shared.to_string(),
            format!("{:.6}", self.containment),
            format!("{:.6}", self.distance),
        ]
    }
}

/// sorted(rows, key=(win_start, hap_a, hap_b)), stable
fn sorted_rows(rows: &[Row]) -> Vec<&Row> {
    let mut v: Vec<&Row> = rows.iter().collect();
    v.sort_by(|a, b| (a.win_start, &a.hap_a, &a.hap_b).cmp(&(b.win_start, &b.hap_a, &b.hap_b)));
    v
}

fn write_rows<'a>(path: &Path, rows: impl IntoIterator<Item = &'a Row>) -> Result<()> {
    let mut text = pycsv::row(&FIELDNAMES);
    for r in rows {
        text.push_str(&pycsv::row(&r.fields()));
    }
    fs::write(path, text)?;
    Ok(())
}

fn chrom_of(u: &UnitRow) -> i64 {
    u["chrom"].trim().parse().unwrap()
}

pub struct GroupOptions<'a> {
    pub k: usize,
    pub window: usize,
    pub step: usize,
    pub threads: usize,
    pub all_tsv_name: &'a str,
    pub only_cross_chrom: bool,
    /// write windowed_<label>.tsv per group (Python: plots=True)
    pub per_group: bool,
    pub max_count: u16,
}

/// compute_windowed_groups: rows per label, windowed_<label>.tsv per group and
/// the all-windows table in `outdir`.
pub fn windowed_groups(labeled: &BTreeMap<String, Vec<UnitRow>>, outdir: &Path, species_outdir: &Path, o: &GroupOptions) -> Result<BTreeMap<String, Vec<Row>>> {
    fs::create_dir_all(outdir)?;
    let mut sources = Sources::default();
    let mut rows_by_label = BTreeMap::new();
    for (label, group) in labeled {
        let mut group = group.clone();
        group.sort_by(|a, b| (&a["hap"], chrom_of(a)).cmp(&(&b["hap"], chrom_of(b))));
        if group.len() < 2 {
            log(&format!("{label}: only {} unit present, skipping windowed comparison", group.len()));
            continue;
        }
        for u in &group {
            build_one(&mut sources, u, o.k, species_outdir, o.threads)?;
        }
        let n = group.len();
        let pairs: Vec<(usize, usize)> = (0..n)
            .flat_map(|a| (0..n).map(move |b| (a, b)))
            .filter(|&(a, b)| a != b && !(o.only_cross_chrom && group[a]["chrom"] == group[b]["chrom"]))
            .collect();
        let longest = group.iter().map(|u| u["length"].trim().parse::<f64>().unwrap()).fold(0.0, f64::max);
        let peak_gb = (o.threads.min(n * n) as f64) * PROFILE_BYTES_PER_BP * longest / 1e9;
        log(&format!(
            "{label}: {n} units, {} directional comparisons ({}bp windows, step {}bp; ~{peak_gb:.1} GB peak with {} threads)",
            pairs.len(),
            o.window,
            o.step,
            o.threads
        ));
        // one mmkt windows pass per copy (its own table first, then each copy it is
        // compared with), `threads` copies at a time on one thread each, as the
        // Python version runs them: a pass is mostly serial (opening and walking
        // its tables), so threads inside one pass sat idle (OncMaso1's map 1.9x slower)
        let targets_of = |a: usize| -> Vec<usize> { std::iter::once(a).chain(pairs.iter().filter(|p| p.0 == a).map(|p| p.1)).collect() };
        let results: Vec<std::sync::Mutex<Option<Result<HashMap<(i64, i64), Vec<u64>>>>>> = (0..n).map(|_| std::sync::Mutex::new(None)).collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let done = std::sync::atomic::AtomicUsize::new(0);
        std::thread::scope(|sc| {
            for _ in 0..o.threads.max(1).min(n) {
                sc.spawn(|| loop {
                    let a = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    if a >= n {
                        break;
                    }
                    let prefixes: Vec<PathBuf> =
                        targets_of(a).iter().map(|&t| ktab_prefix_path(species_outdir, &group[t]["unit_id"], o.k)).collect();
                    let res = mmkt_windows(&chrom_fasta_path(species_outdir, &group[a]["unit_id"]), &prefixes, o.window, o.step, o.max_count, 1);
                    *results[a].lock().unwrap() = Some(res);
                    let d = done.fetch_add(1, std::sync::atomic::Ordering::SeqCst) + 1;
                    if d % 1.max(n / 5) == 0 || d == n {
                        log(&format!("  {label}: [{d}/{n}] copies windowed (mmkt)"));
                    }
                });
            }
        });
        let mut per_window: HashMap<(usize, usize), HashMap<(i64, i64), u64>> = HashMap::new();
        for (a, slot) in results.into_iter().enumerate() {
            let res = slot.into_inner().unwrap().expect("every copy windowed")?;
            for (ti, &t) in targets_of(a).iter().enumerate() {
                per_window.insert((a, t), res.iter().map(|(w, v)| (*w, v[ti])).collect());
            }
        }
        let counts = |a: usize, b: usize, windows: &[(i64, i64)]| -> Result<Vec<u64>> {
            let got = &per_window[&(a, b)];
            windows
                .iter()
                .map(|w| {
                    got.get(w).copied().ok_or_else(|| {
                        anyhow!("mmkt windows gave no window {w:?} for {} vs {}", group[a]["unit_id"], group[b]["unit_id"])
                    })
                })
                .collect()
        };
        let mut rows = Vec::new();
        for &(a, b) in &pairs {
            let (ua, ub) = (&group[a], &group[b]);
            let len: i64 = ua["length"].trim().parse()?;
            let windows = make_windows(len - o.k as i64 + 1, o.window as i64, o.step as i64);
            let valid = counts(a, a, &windows)?;
            let shared = counts(a, b, &windows)?;
            for ((&(s, e), &nv), &m) in windows.iter().zip(&valid).zip(&shared) {
                if !window_informative(nv, s, e, o.max_count) {
                    continue;
                }
                let (c, d) = containment_distance(m, nv, o.k);
                rows.push(Row {
                    group: label.clone(),
                    win_start: s,
                    win_end: e,
                    unit_a: ua["unit_id"].clone(),
                    unit_b: ub["unit_id"].clone(),
                    hap_a: ua["hap"].clone(),
                    hap_b: ub["hap"].clone(),
                    chrom_a: chrom_of(ua),
                    chrom_b: chrom_of(ub),
                    kmers_a: nv,
                    shared: m,
                    containment: c,
                    distance: d,
                });
            }
        }
        if o.per_group {
            write_rows(&outdir.join(format!("windowed_{label}.tsv")), sorted_rows(&rows))?;
        }
        rows_by_label.insert(label.clone(), rows);
    }
    write_rows(&outdir.join(o.all_tsv_name), rows_by_label.values().flat_map(|rows| sorted_rows(rows)))?;
    Ok(rows_by_label)
}

pub fn windowed(outdir: &Path, k: usize, window: usize, step: Option<usize>, threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` and `kmers` stages first", seq_tsv.display());
    }
    let units = load_sequences(&seq_tsv)?;
    let mut labeled: BTreeMap<String, Vec<UnitRow>> = BTreeMap::new();
    for u in units {
        labeled.entry(format!("chr{:02}", chrom_of(&u))).or_default().push(u);
    }
    let wdir = outdir.join("windowed");
    let o = GroupOptions {
        k,
        window,
        step: step.unwrap_or(window),
        threads,
        all_tsv_name: "windowed_all.tsv",
        only_cross_chrom: false,
        per_group: true,
        max_count: 0,
    };
    windowed_groups(&labeled, &wdir, outdir, &o)?;
    log(&format!("wrote per-chromosome windowed_chrNN.tsv, windowed_all.tsv in {}", wdir.display()));
    Ok(())
}

pub const CONTROLS_TSV: &str = "windowed_homeolog_controls.tsv";

/// One unrelated chromosome per paired chromosome, for the residual-tetrasomy
/// control (windowed.control_pairs).
pub fn control_pairs(homeolog_pairs: &[(i64, i64)], chroms: &[i64]) -> Vec<(i64, i64)> {
    let pairs: Vec<(i64, i64)> = homeolog_pairs.iter().copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let mut sorted_chroms = chroms.to_vec();
    sorted_chroms.sort_unstable();
    let out: Vec<(i64, i64)> = if pairs.len() >= 2 {
        (0..pairs.len()).map(|i| (pairs[i].0, pairs[(i + 1) % pairs.len()].1)).collect()
    } else if pairs.len() == 1 {
        let (a, b) = pairs[0];
        match sorted_chroms.iter().find(|&&c| c != a && c != b) {
            Some(&o) => vec![(a, o), (b, o)],
            None => vec![],
        }
    } else {
        return vec![];
    };
    let mut partners: HashMap<i64, std::collections::HashSet<i64>> = HashMap::new();
    for &(a, b) in &pairs {
        partners.entry(a).or_default().insert(b);
        partners.entry(b).or_default().insert(a);
    }
    let (mut fixed, mut seen) = (Vec::new(), std::collections::HashSet::new());
    for (a, mut c) in out {
        let pa = partners.get(&a).cloned().unwrap_or_default();
        if pa.contains(&c) || c == a {
            match sorted_chroms.iter().find(|&&x| x != a && !pa.contains(&x)) {
                Some(&x) => c = x,
                None => continue,
            }
        }
        if seen.insert((a.min(c), a.max(c))) {
            fixed.push((a, c));
        }
    }
    fixed
}

pub struct HomeologOptions {
    pub window_k: usize,
    pub window: usize,
    pub step: Option<usize>,
    pub threads: usize,
    pub min_segment_bp: i64,
    pub map_max_count: u16,
    pub controls_only: bool,
    pub no_homeology_map: bool,
    pub map_only: bool,
    pub reuse_map_windows: bool,
}

/// `windowed-homeologs`: the homeology map, then windowed tracks for every
/// homeolog pair (whole-chromosome pairs and the map's block pairs) and the
/// residual-tetrasomy controls (cmd_windowed_homeologs).
pub fn windowed_homeologs(outdir: &Path, o: &HomeologOptions) -> Result<()> {
    use crate::homeology_map::{compute_homeology_map, partner_pairs, reference_hap, MIN_TARGETS};
    let seq_tsv = outdir.join("sequences.tsv");
    let hdir = outdir.join("homeologs");
    let pairs_tsv = hdir.join("homeolog_pairs.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` and `kmers` stages first", seq_tsv.display());
    }
    if !pairs_tsv.exists() {
        bail!("{} not found -- run the `homeologs` stage first", pairs_tsv.display());
    }
    let whole: Vec<(i64, i64)> = pycsv::dict_rows(&fs::read_to_string(&pairs_tsv)?)
        .iter()
        .map(|r| (r["chrom_a"].replace("chr", "").parse().unwrap(), r["chrom_b"].replace("chr", "").parse().unwrap()))
        .collect();
    let step = o.step.unwrap_or(o.window);
    let units = load_sequences(&seq_tsv)?;
    let rf = reference_hap(&units);
    let n_ref = units.iter().filter(|u| Some(&u["hap"]) == rf.as_ref()).count();
    if !o.controls_only && !o.no_homeology_map && n_ref > MIN_TARGETS {
        compute_homeology_map(outdir, o.window, step, o.threads, o.min_segment_bp, o.reuse_map_windows, o.map_max_count)?;
        if o.map_only {
            return Ok(());
        }
    }
    let whole_set: std::collections::BTreeSet<(i64, i64)> = whole.iter().copied().collect();
    let mut all = whole_set.clone();
    for p in partner_pairs(outdir) {
        if !whole_set.contains(&p) && !whole_set.contains(&(p.1, p.0)) {
            all.insert(p);
        }
    }
    let pairs: Vec<(i64, i64)> = all.into_iter().collect();
    if pairs.is_empty() {
        log(&format!(
            "{} has no accepted homeolog pairs and the homeology map no blocks -- skipping windowed-homeologs",
            pairs_tsv.display()
        ));
        return Ok(());
    }
    if pairs.len() > whole_set.len() {
        log(&format!(
            "windowed-homeologs: {} whole-chromosome pair(s) + {} pair(s) from homeolog blocks",
            whole_set.len(),
            pairs.len() - whole_set.len()
        ));
    }
    let mut groups: BTreeMap<i64, Vec<UnitRow>> = BTreeMap::new();
    for u in &units {
        groups.entry(chrom_of(u)).or_default().push(u.clone());
    }
    let both = |a: i64, b: i64| -> Vec<UnitRow> {
        groups.get(&a).cloned().unwrap_or_default().into_iter().chain(groups.get(&b).cloned().unwrap_or_default()).collect()
    };
    let base = GroupOptions {
        k: o.window_k,
        window: o.window,
        step,
        threads: o.threads,
        all_tsv_name: "windowed_homeologs_all.tsv",
        only_cross_chrom: true,
        per_group: true,
        max_count: 0,
    };
    if !o.controls_only {
        let labeled: BTreeMap<String, Vec<UnitRow>> = pairs.iter().map(|&(a, b)| (format!("chr{a:02}x{b:02}"), both(a, b))).collect();
        windowed_groups(&labeled, &hdir, outdir, &base)?;
    }
    let chroms: Vec<i64> = groups.keys().copied().collect();
    let labeled: BTreeMap<String, Vec<UnitRow>> =
        control_pairs(&pairs, &chroms).into_iter().map(|(a, c)| (format!("chr{a:02}x{c:02}ctl"), both(a, c))).collect();
    windowed_groups(&labeled, &hdir, outdir, &GroupOptions { all_tsv_name: CONTROLS_TSV, per_group: false, ..base })?;
    log(&format!("wrote windowed_chrAAxBB.tsv per pair, windowed_homeologs_all.tsv and {CONTROLS_TSV} in {}", hdir.display()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn window_rows_reads_legacy_tables_both_ways() {
        // ddHypPerf1's homeolog tracks (2026-08): a symmetric jaccard_distance, no distance
        let legacy = "group\twin_start\twin_end\tunit_a\tunit_b\thap_a\thap_b\tchrom_a\tchrom_b\tjaccard_distance\r\n\
                      chr01x05\t0\t250000\tHAP1_chr01\tHAP1_chr05\tHAP1\tHAP1\t1\t5\t0.993725\r\n";
        let rows = window_rows(legacy);
        assert_eq!(rows.len(), 2);
        assert_eq!((rows[0].0["unit_a"].as_str(), rows[0].0["unit_b"].as_str(), rows[0].1), ("HAP1_chr01", "HAP1_chr05", 0.993725));
        assert_eq!((rows[1].0["unit_a"].as_str(), rows[1].0["unit_b"].as_str(), rows[1].1), ("HAP1_chr05", "HAP1_chr01", 0.993725));
        // current tables: one row each, the directional distance
        let current = "group\twin_start\twin_end\tunit_a\tunit_b\tdistance\r\nchr01\t0\t250000\tHAP1_chr01\tHAP2_chr01\t0.01\r\n";
        let rows = window_rows(current);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].1, 0.01);
    }

    #[test]
    fn control_pairs_like_python() {
        // expected values from windowed.control_pairs
        assert_eq!(control_pairs(&[(1, 5), (2, 6), (3, 7)], &[1, 2, 3, 4, 5, 6, 7]), vec![(1, 6), (2, 7), (3, 5)]);
        assert_eq!(control_pairs(&[(2, 4)], &[1, 2, 3, 4]), vec![(2, 1), (4, 1)]);
        assert_eq!(control_pairs(&[(1, 2), (1, 3)], &[1, 2, 3, 4]), vec![(1, 4)]);
        assert!(control_pairs(&[], &[1, 2]).is_empty());
    }

    #[test]
    fn windows_like_python() {
        // tail of 500 is shorter than max(1000, 250) and dropped
        assert_eq!(make_windows(2500, 1000, 1000), vec![(1, 1000), (1001, 2000)]);
        assert_eq!(make_windows(10_000, 4000, 2000), vec![(1, 4000), (2001, 6000), (4001, 8000), (6001, 10_000), (8001, 10_000)]);
    }

    #[test]
    fn distance_of_full_containment_is_negative_zero_as_in_python() {
        let (c, d) = containment_distance(10, 10, 15);
        assert_eq!(c, 1.0);
        assert_eq!(format!("{d:.6}"), "-0.000000"); // Python: f"{-math.log(1.0) / 15:.6f}"
        assert_eq!(containment_distance(0, 10, 15).1, 1.0);
    }
}

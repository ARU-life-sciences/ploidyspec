//! `te-markers` and `te-markers-windowed`: differential high-copy k-mer markers
//! between haplotype copies of each chromosome (subgenomes/te_markers_*.tsv), and
//! each copy's windows painted by those markers. A port of ploidyspec/te_markers.py
//! on mmkt:
//!
//! - markers: one streaming `mmkt::enrich::enrich_pair` pass per pair of copies
//!   (both tables merged in k-mer order, never loaded whole). A k-mer with at least
//!   --min-count copies on one side is a marker for that side when enrich's score
//!   E = log2((a+1)/N_A) - log2((b+1)/N_B) (N each copy's k-mer total) is at least
//!   log2(--min-ratio) (`--marker-rule enrich`, the default since 0.5.0). The Python
//!   version's rule (`--marker-rule floor`) read every count below --min-count as 0
//!   before asking for --min-ratio x max(other, 1), so a k-mer at 150 and 99 was a
//!   marker (150 against 0): 13-92% of its markers per species were such floor
//!   artefacts (dev/te_marker_rules/). `floor` still reproduces those markers byte
//!   for byte.
//! - painting: each window's k-mers counted in memory (`Counter::count_seqs` over
//!   the window's bases) and the markers looked up, instead of a FastK table and a
//!   text dump per window; the same k-mers count (mmkt's rules are the ones the
//!   oracle's FastK replacement used).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::{anyhow, bail, Result};

use crate::kmers::{build_one, ktab_prefix_path, load_sequences, Sources, UnitRow};
use crate::log;
use crate::pycsv;
use crate::windowed::make_windows;

pub const DEFAULT_MARKER_K: usize = 13;
pub const DEFAULT_MIN_COUNT: u16 = 100;
pub const DEFAULT_MIN_RATIO: f64 = 2.0;

fn subgenomes_dir(outdir: &Path) -> Result<std::path::PathBuf> {
    let d = outdir.join("subgenomes");
    fs::create_dir_all(&d)?;
    Ok(d)
}

/// One marker: (kmer, count_a, count_b, side).
type Marker = (String, u32, u32, char);

/// How te-markers calls a marker (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum MarkerRule {
    /// enrich's length-normalised score: |E| >= log2(--min-ratio), true counts
    Enrich,
    /// the Python version's: counts below --min-count read as 0, then --min-ratio x
    Floor,
}

/// Markers of one pair from one enrich pass: (markers, n_a, n_b, n_highcopy_a, n_highcopy_b).
/// The high-copy counts (k-mers >= min_count in each copy) are the same for both rules.
fn pair_markers(a: &mmkt::Table, b: &mmkt::Table, min_count: u16, min_ratio: f64, rule: MarkerRule, threads: usize) -> Result<(Vec<Marker>, usize, usize, usize, usize)> {
    let opts = mmkt::enrich::EnrichOptions { min_max: min_count, min_abs_log2: 0.0, threads, ..Default::default() };
    let mut buf = Vec::new();
    mmkt::enrich::enrich_pair(a, b, &opts, &mut buf)?;
    let text = String::from_utf8(buf)?;
    let (mut markers, mut na, mut nb, mut hca, mut hcb) = (Vec::new(), 0, 0, 0, 0);
    let mc = min_count as u32;
    let min_log2 = min_ratio.log2();
    for line in text.lines().skip(1) {
        let mut f = line.split('\t');
        let (Some(kmer), Some(ca), Some(cb), Some(e)) = (f.next(), f.next(), f.next(), f.next()) else { bail!("enrich: bad line {line:?}") };
        let (ca, cb): (u32, u32) = (ca.parse()?, cb.parse()?);
        hca += (ca >= mc) as usize;
        hcb += (cb >= mc) as usize;
        if rule == MarkerRule::Enrich {
            let e: f64 = e.parse()?;
            let side = if e >= min_log2 {
                na += 1;
                'a'
            } else if e <= -min_log2 {
                nb += 1;
                'b'
            } else {
                continue;
            };
            markers.push((kmer.to_ascii_lowercase(), ca, cb, side));
            continue;
        }
        // floor: what the per-copy dumps of k-mers >= min_count held
        let (ca, cb) = (if ca >= mc { ca } else { 0 }, if cb >= mc { cb } else { 0 });
        let side = if ca as f64 >= min_ratio * cb.max(1) as f64 {
            na += 1;
            'a'
        } else if cb as f64 >= min_ratio * ca.max(1) as f64 {
            nb += 1;
            'b'
        } else {
            continue;
        };
        markers.push((kmer.to_ascii_lowercase(), ca, cb, side));
    }
    Ok((markers, na, nb, hca, hcb))
}

/// The marker rules `marker_rules` tallies, in its output order.
pub const MARKER_RULES: [&str; 5] = ["floor", "raw2", "raw4", "e1", "e2"];

/// (research, dev/te_marker_rules/) Every same-chromosome pair's markers under several
/// rules, from one enrich pass per pair, written to `out` (one row per pair and rule):
///
/// - floor: the te-markers rule: counts below --min-count read as 0, then 2x;
/// - raw2, raw4: the larger count >= --min-count, then 2x (4x) on the true counts;
/// - e1, e2: the larger count >= --min-count and |E| >= 1 (2), with enrich's
///   E = log2((a+1)/N_A) - log2((b+1)/N_B), N the tables' sums of counts.
///
/// The high-copy counts (k-mers >= --min-count in each copy, the te_marker_fraction
/// denominator) are the same for every rule. Reads the outdir's marker-k tables and
/// writes nothing there.
pub fn marker_rules(outdir: &Path, out: &Path, marker_k: usize, min_count: u16, threads: usize) -> Result<()> {
    let units = load_sequences(&outdir.join("sequences.tsv"))?;
    let mut groups: BTreeMap<i64, Vec<UnitRow>> = BTreeMap::new();
    for u in units {
        groups.entry(u["chrom"].trim().parse()?).or_default().push(u);
    }
    let mut text = pycsv::row(&["unit_a", "unit_b", "chrom", "rule", "n_markers_a", "n_markers_b", "n_highcopy_a", "n_highcopy_b"]);
    let mc = min_count as u32;
    for (chrom, group) in &groups {
        let mut group = group.clone();
        group.sort_by(|a, b| a["hap"].cmp(&b["hap"]));
        if group.len() < 2 {
            continue;
        }
        let tables = group
            .iter()
            .map(|u| mmkt::Table::open(ktab_prefix_path(outdir, &u["unit_id"], marker_k)))
            .collect::<Result<Vec<_>, _>>()?;
        for i in 0..group.len() {
            for j in (i + 1)..group.len() {
                let opts = mmkt::enrich::EnrichOptions { min_max: min_count, min_abs_log2: 0.0, threads, ..Default::default() };
                let mut buf = Vec::new();
                mmkt::enrich::enrich_pair(&tables[i], &tables[j], &opts, &mut buf)?;
                let (mut n, mut hca, mut hcb) = ([[0usize; 2]; MARKER_RULES.len()], 0usize, 0usize);
                for line in std::str::from_utf8(&buf)?.lines().skip(1) {
                    let mut f = line.split('\t').skip(1);
                    let (Some(ca), Some(cb), Some(e)) = (f.next(), f.next(), f.next()) else { bail!("enrich: bad line {line:?}") };
                    let (ca, cb, e): (u32, u32, f64) = (ca.parse()?, cb.parse()?, e.parse()?);
                    hca += (ca >= mc) as usize;
                    hcb += (cb >= mc) as usize;
                    let (fa, fb) = (if ca >= mc { ca } else { 0 }, if cb >= mc { cb } else { 0 });
                    let ratio = |x: u32, y: u32, r: f64| -> Option<usize> {
                        if x as f64 >= r * y.max(1) as f64 {
                            Some(0)
                        } else if y as f64 >= r * x.max(1) as f64 {
                            Some(1)
                        } else {
                            None
                        }
                    };
                    let score = |t: f64| if e >= t { Some(0) } else if e <= -t { Some(1) } else { None };
                    for (r, side) in [ratio(fa, fb, 2.0), ratio(ca, cb, 2.0), ratio(ca, cb, 4.0), score(1.0), score(2.0)].into_iter().enumerate() {
                        if let Some(s) = side {
                            n[r][s] += 1;
                        }
                    }
                }
                for (r, rule) in MARKER_RULES.iter().enumerate() {
                    text.push_str(&pycsv::row(&[
                        group[i]["unit_id"].clone(),
                        group[j]["unit_id"].clone(),
                        format!("chr{chrom:02}"),
                        rule.to_string(),
                        n[r][0].to_string(),
                        n[r][1].to_string(),
                        hca.to_string(),
                        hcb.to_string(),
                    ]));
                }
            }
        }
        log(&format!("marker rules: chr{chrom:02} ({} copies)", group.len()));
    }
    fs::write(out, text)?;
    Ok(())
}

pub fn te_markers(outdir: &Path, marker_k: usize, min_count: u16, min_ratio: f64, rule: MarkerRule, threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` and `kmers` stages first", seq_tsv.display());
    }
    let units = load_sequences(&seq_tsv)?;
    let mut groups: BTreeMap<i64, Vec<UnitRow>> = BTreeMap::new();
    for u in units {
        groups.entry(u["chrom"].trim().parse()?).or_default().push(u);
    }
    if groups.values().all(|g| g.len() < 2) {
        log(&format!(
            "no chromosome number has >=2 haplotype-copy units (found {} chromosome numbers, all single-copy) -- nothing \
             to compare, te-markers needs at least 2 haplotype-scale assemblies of the same individual; writing an empty \
             te_markers_summary.tsv",
            groups.len()
        ));
    }
    let sdir = subgenomes_dir(outdir)?;
    let mut sources = Sources::default();
    let mut summary = pycsv::row(&["unit_a", "unit_b", "chrom", "n_markers_a", "n_markers_b", "n_highcopy_a", "n_highcopy_b"]);
    for (chrom, group) in &groups {
        let mut group = group.clone();
        group.sort_by(|a, b| a["hap"].cmp(&b["hap"]));
        if group.len() < 2 {
            continue;
        }
        log(&format!("chr{chrom:02}: building marker-k={marker_k} tables for {} units", group.len()));
        for u in &group {
            build_one(&mut sources, u, marker_k, outdir, threads)?;
        }
        let tables = group
            .iter()
            .map(|u| mmkt::Table::open(ktab_prefix_path(outdir, &u["unit_id"], marker_k)))
            .collect::<Result<Vec<_>, _>>()?;
        for i in 0..group.len() {
            for j in (i + 1)..group.len() {
                let (ua, ub) = (&group[i]["unit_id"], &group[j]["unit_id"]);
                let (mut markers, na, nb, hca, hcb) = pair_markers(&tables[i], &tables[j], min_count, min_ratio, rule, threads)?;
                // sorted by -max(count_a, count_b), then k-mer (te_markers.write_markers_tsv)
                markers.sort_by(|x, y| (std::cmp::Reverse(x.1.max(x.2)), &x.0).cmp(&(std::cmp::Reverse(y.1.max(y.2)), &y.0)));
                let mut text = pycsv::row(&["kmer", "count_a", "count_b", "assigned"]);
                for (kmer, ca, cb, side) in &markers {
                    text.push_str(&pycsv::row(&[kmer.clone(), ca.to_string(), cb.to_string(), side.to_string()]));
                }
                fs::write(sdir.join(format!("te_markers_{ua}x{ub}.tsv")), text)?;
                log(&format!("  {ua} x {ub}: {na} markers favoring {ua}, {nb} favoring {ub}"));
                summary.push_str(&pycsv::row(&[
                    ua.clone(),
                    ub.clone(),
                    format!("chr{chrom:02}"),
                    na.to_string(),
                    nb.to_string(),
                    hca.to_string(),
                    hcb.to_string(),
                ]));
            }
        }
    }
    fs::write(sdir.join("te_markers_summary.tsv"), summary)?;
    log(&format!("wrote te_markers_<unit_a>x<unit_b>.tsv per same-chromosome haplotype pair and te_markers_summary.tsv in {}", sdir.display()));
    Ok(())
}

fn classify_window(a: usize, b: usize, min_ratio: f64) -> &'static str {
    if a == 0 && b == 0 {
        "none"
    } else if a as f64 >= min_ratio * b.max(1) as f64 {
        "a"
    } else if b as f64 >= min_ratio * a.max(1) as f64 {
        "b"
    } else {
        "ambiguous"
    }
}

pub fn te_markers_windowed(outdir: &Path, marker_k: usize, min_ratio: f64, window: usize, step: Option<usize>, threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` and `kmers` stages first", seq_tsv.display());
    }
    let sdir = subgenomes_dir(outdir)?;
    let summary_path = sdir.join("te_markers_summary.tsv");
    if !summary_path.exists() {
        bail!("{} not found -- run the `te-markers` stage first", summary_path.display());
    }
    let step = step.unwrap_or(window);
    let units: HashMap<String, UnitRow> = load_sequences(&seq_tsv)?.into_iter().map(|u| (u["unit_id"].clone(), u)).collect();
    let counter = mmkt::Counter::new(marker_k)?.threads(threads);
    let mut sources = Sources::default();
    for row in pycsv::dict_rows(&fs::read_to_string(&summary_path)?) {
        let (ua, ub) = (&row["unit_a"], &row["unit_b"]);
        let text = fs::read_to_string(sdir.join(format!("te_markers_{ua}x{ub}.tsv")))?;
        let (mut a_set, mut b_set) = (HashSet::new(), HashSet::new());
        for r in pycsv::dict_rows(&text) {
            if r["assigned"] == "a" { &mut a_set } else { &mut b_set }.insert(r["kmer"].clone());
        }
        if a_set.is_empty() && b_set.is_empty() {
            log(&format!("{ua} x {ub}: no markers -- skipping windowed painting"));
            continue;
        }
        log(&format!("{ua} x {ub}: painting windows against {} A-markers, {} B-markers", a_set.len(), b_set.len()));
        // one k-mer set for the pair; each list position's side
        let mut all = String::new();
        for k in a_set.iter().chain(b_set.iter()) {
            all.push_str(k);
            all.push('\n');
        }
        let list = mmkt::list::KmerList::parse(all.as_bytes(), "markers", &mmkt::list::ListOptions { k: Some(marker_k), ..Default::default() })?;
        let markers: Vec<(mmkt::Kmer, u8)> = list
            .iter()
            .map(|(kmer, _)| {
                let s = kmer.to_string().to_ascii_lowercase();
                if a_set.contains(&s) {
                    Ok((kmer, b'a'))
                } else if b_set.contains(&s) {
                    Ok((kmer, b'b'))
                } else {
                    Err(anyhow!("marker {s} not found in the marker sets (not canonical?)"))
                }
            })
            .collect::<Result<_>>()?;
        let mut rows: Vec<(String, i64, i64, usize, usize, &'static str)> = Vec::new();
        for uid in [ua, ub] {
            let u = units.get(uid).ok_or_else(|| anyhow!("{uid} not in sequences.tsv"))?;
            let seq = sources.fetch(&u["source"], &u["seq_id"], threads)?.0;
            let len: i64 = u["length"].trim().parse()?;
            let windows = make_windows(len, window as i64, step as i64);
            let (mut n_a, mut n_b) = (0, 0);
            for (s, e) in windows {
                // the window's k-mers, counted in memory (mmkt 0.2; 0.3 adds
                // Counter::count_set_seqs, which counts only the markers)
                let counts = counter.count_seqs([&seq[(s - 1) as usize..e as usize]])?;
                let (mut ah, mut bh) = (0, 0);
                for &(kmer, sd) in &markers {
                    if counts.get(kmer).is_some() {
                        if sd == b'a' {
                            ah += 1
                        } else {
                            bh += 1
                        }
                    }
                }
                let assigned = classify_window(ah, bh, min_ratio);
                n_a += (assigned == "a") as usize;
                n_b += (assigned == "b") as usize;
                rows.push((uid.clone(), s, e, ah, bh, assigned));
            }
            let n = rows.iter().filter(|r| &r.0 == uid).count();
            log(&format!("  {uid}: {n_a}/{n} windows assigned 'a', {n_b}/{n} assigned 'b'"));
        }
        rows.sort_by(|x, y| (&x.0, x.1).cmp(&(&y.0, y.1)));
        let frac = |h: usize, n: usize| if n > 0 { h as f64 / n as f64 } else { 0.0 };
        let mut text = pycsv::row(&["unit", "win_start", "win_end", "a_hits", "b_hits", "a_frac", "b_frac", "assigned"]);
        for (unit, s, e, ah, bh, assigned) in &rows {
            text.push_str(&pycsv::row(&[
                unit.clone(),
                s.to_string(),
                e.to_string(),
                ah.to_string(),
                bh.to_string(),
                format!("{:.4}", frac(*ah, a_set.len())),
                format!("{:.4}", frac(*bh, b_set.len())),
                assigned.to_string(),
            ]));
        }
        fs::write(sdir.join(format!("te_markers_windowed_{ua}x{ub}.tsv")), text)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// dev/te_marker_rules/: a k-mer at 150 copies in one copy and 99 in the other is a
    /// marker under the floor rule (99 reads as 0) though its true ratio is 1.5; under
    /// the enrich rule it is not. A k-mer at 400 and 0 is a marker under both.
    #[test]
    fn floor_artefact_is_not_an_enrich_marker() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("ploidyspec-te-rule-{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (x, y) = (b"ACGTTGCAAGCTA".to_vec(), b"TTGACCGTAGGCA".to_vec());
        let mut state = 11u64;
        let bg: Vec<u8> = (0..20_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 32) as usize % 4]
            })
            .collect();
        let opts = mmkt::TableOptions::default();
        let a: Vec<&[u8]> = std::iter::repeat_n(&x[..], 150).chain(std::iter::repeat_n(&y[..], 400)).chain([&bg[..]]).collect();
        let b: Vec<&[u8]> = std::iter::repeat_n(&x[..], 99).chain([&bg[..]]).collect();
        let pa = mmkt::Counter::new(13)?.threads(1).count_seqs(a)?.write_table(dir.join("a"), &opts)?;
        let pb = mmkt::Counter::new(13)?.threads(1).count_seqs(b)?.write_table(dir.join("b"), &opts)?;
        let (ta, tb) = (mmkt::Table::open(pa)?, mmkt::Table::open(pb)?);
        let (floor, fa, fb, ha, hb) = pair_markers(&ta, &tb, 100, 2.0, MarkerRule::Floor, 1)?;
        let (enrich, ea, eb, ha2, hb2) = pair_markers(&ta, &tb, 100, 2.0, MarkerRule::Enrich, 1)?;
        fs::remove_dir_all(&dir)?;
        let kmer = |k: &[u8]| String::from_utf8(k.to_vec()).unwrap().to_ascii_lowercase();
        let canon = |k: &[u8]| {
            let rc: Vec<u8> = k.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
            kmer(k).min(kmer(rc.as_slice()))
        };
        let names = |m: &[Marker]| m.iter().map(|x| x.0.clone()).collect::<BTreeSet<_>>();
        assert_eq!(names(&floor), [canon(&x[..]), canon(&y[..])].into_iter().collect());
        assert_eq!(names(&enrich), [canon(&y[..])].into_iter().collect());
        assert_eq!((fa, fb, ea, eb), (2, 0, 1, 0));
        // the denominators (k-mers >= 100 in each copy) do not depend on the rule
        assert_eq!((ha, hb), (2, 0));
        assert_eq!((ha2, hb2), (ha, hb));
        Ok(())
    }

    #[test]
    fn windows_classify_like_python() {
        assert_eq!(classify_window(0, 0, 2.0), "none");
        assert_eq!(classify_window(2, 0, 2.0), "a");
        assert_eq!(classify_window(1, 0, 2.0), "ambiguous"); // 1 < 2 * max(0, 1)
        assert_eq!(classify_window(3, 6, 2.0), "b");
    }
}

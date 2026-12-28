//! The `te` stage's TE markers: differential high-copy k-mers between the haplotype
//! copies of each chromosome (subgenomes/te_markers_*.tsv), and (`te --paint`) each
//! copy's windows painted by its pair's markers. A port of ploidyspec/te_markers.py:
//!
//! - counts: each copy's canonical k-mers at --marker-k, counted in memory into one dense
//!   array per copy (4^k entries) and capped at 32,767 as in a FastK or mmkt table. Up to
//!   0.4.0 these were k-mer tables on disk read by one `mmkt::enrich::enrich_pair` pass
//!   per pair; the counts, the normalisers and so the markers are the same, byte for byte
//!   (tests below), without the tables.
//! - markers: a k-mer with at least --min-count copies on one side is a marker for that
//!   side when enrich's score E = log2((a+1)/N_A) - log2((b+1)/N_B) (N each copy's sum of
//!   counts) is at least log2(--min-ratio) (`--marker-rule enrich`, the default since
//!   0.5.0). The Python version's rule (`--marker-rule floor`) read every count below
//!   --min-count as 0 before asking for --min-ratio x max(other, 1), so a k-mer at 150
//!   and 99 was a marker (150 against 0): 13-92% of its markers per species were such
//!   floor artefacts (dev/te_marker_rules/). `floor` still reproduces those markers byte
//!   for byte.
//! - painting: each window's k-mers counted in memory (`Counter::count_seqs` over the
//!   window's bases) and the markers looked up; the same k-mers count as in the Python
//!   version's FastK tables.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::{anyhow, bail, Result};

use crate::kmers::{load_sequences, Sources, UnitRow};
use crate::log;
use crate::pycsv;
use crate::windowed::make_windows;

pub const DEFAULT_MARKER_K: usize = 13;
pub const DEFAULT_MIN_COUNT: u16 = 100;
pub const DEFAULT_MIN_RATIO: f64 = 2.0;
/// Largest --marker-k: the counts are 4^k two-byte cells per copy (k = 13: 134 MB).
const MAX_MARKER_K: usize = 14;
/// FastK's and mmkt's count cap.
const MAX_COUNT: u16 = 0x7fff;

fn subgenomes_dir(outdir: &Path) -> Result<std::path::PathBuf> {
    let d = outdir.join("subgenomes");
    fs::create_dir_all(&d)?;
    Ok(d)
}

/// One marker: (kmer, count_a, count_b, side).
type Marker = (String, u32, u32, char);

/// How the markers are called (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum MarkerRule {
    /// enrich's length-normalised score: |E| >= log2(--min-ratio), true counts
    Enrich,
    /// the Python version's: counts below --min-count read as 0, then --min-ratio x
    Floor,
}

/// One copy's canonical k-mer counts: dense over the 4^k codes (A=0 C=1 G=2 T=3, first
/// base in the high bits; canonical = the smaller code of a k-mer and its reverse
/// complement), capped at MAX_COUNT; their sum (enrich's normaliser); and the codes with
/// at least --min-count copies, in order.
struct Counts {
    c: Vec<u16>,
    total: u64,
    high: Vec<u32>,
}

/// Counts of one copy's bases. Lower case counts as its base; any other letter ends the
/// k-mers that hold it (as FastK and mmkt count).
fn count_copy(seq: &[u8], k: usize, min_count: u16) -> Counts {
    let mut c = vec![0u16; 1usize << (2 * k)];
    let mask: u64 = (1u64 << (2 * k)) - 1;
    let (mut fw, mut rc, mut run) = (0u64, 0u64, 0usize);
    for &b in seq {
        let x: u64 = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => {
                run = 0;
                continue;
            }
        };
        fw = ((fw << 2) | x) & mask;
        rc = (rc >> 2) | ((3 - x) << (2 * (k - 1)));
        run += 1;
        if run >= k {
            let cell = &mut c[fw.min(rc) as usize];
            if *cell < MAX_COUNT {
                *cell += 1;
            }
        }
    }
    let (mut total, mut high) = (0u64, Vec::new());
    for (code, &n) in c.iter().enumerate() {
        total += n as u64;
        if n >= min_count {
            high.push(code as u32);
        }
    }
    Counts { c, total, high }
}

/// The k-mer of a code, lower case.
fn kmer_string(code: u32, k: usize) -> String {
    (0..k).rev().map(|i| b"acgt"[((code >> (2 * i)) & 3) as usize] as char).collect()
}

/// Every copy of one chromosome number counted, up to `threads` at a time.
fn count_group(group: &[UnitRow], k: usize, min_count: u16, threads: usize) -> Result<Vec<Counts>> {
    let slots: Vec<std::sync::Mutex<Option<Result<Counts>>>> = group.iter().map(|_| std::sync::Mutex::new(None)).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads.max(1).min(group.len()) {
            sc.spawn(|| {
                let mut sources = Sources::default();
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    if i >= group.len() {
                        break;
                    }
                    let r = sources.fetch(&group[i]["source"], &group[i]["seq_id"], 1).map(|(seq, _)| count_copy(&seq, k, min_count));
                    *slots[i].lock().unwrap() = Some(r);
                }
            });
        }
    });
    slots.into_iter().map(|s| s.into_inner().unwrap().expect("every copy counted")).collect()
}

/// Markers of one pair: (markers, n_a, n_b, n_highcopy_a, n_highcopy_b). The k-mers
/// looked at are enrich's with --min-max = --min-count: at least --min-count copies on
/// one side. The high-copy counts (k-mers >= min_count in each copy) are the same for
/// both rules.
fn pair_markers(a: &Counts, b: &Counts, k: usize, min_count: u16, min_ratio: f64, rule: MarkerRule) -> (Vec<Marker>, usize, usize, usize, usize) {
    let mut union: Vec<u32> = Vec::with_capacity(a.high.len() + b.high.len());
    let (mut i, mut j) = (0, 0);
    while i < a.high.len() || j < b.high.len() {
        let next = match (a.high.get(i), b.high.get(j)) {
            (Some(&x), Some(&y)) if x == y => {
                i += 1;
                j += 1;
                x
            }
            (Some(&x), Some(&y)) if x < y => {
                i += 1;
                x
            }
            (Some(_), Some(&y)) => {
                j += 1;
                y
            }
            (Some(&x), None) => {
                i += 1;
                x
            }
            (None, Some(&y)) => {
                j += 1;
                y
            }
            (None, None) => unreachable!(),
        };
        union.push(next);
    }
    let (mut markers, mut na, mut nb, mut hca, mut hcb) = (Vec::new(), 0, 0, 0, 0);
    let mc = min_count as u32;
    let min_log2 = min_ratio.log2();
    let (norm_a, norm_b) = (a.total as f64, b.total as f64);
    for code in union {
        let (ca, cb) = (a.c[code as usize] as u32, b.c[code as usize] as u32);
        hca += (ca >= mc) as usize;
        hcb += (cb >= mc) as usize;
        if rule == MarkerRule::Enrich {
            // enrich's E as it computes it, read back from its 6-decimal output as before
            let e = ((ca as f64 + 1.0) / norm_a).log2() - ((cb as f64 + 1.0) / norm_b).log2();
            let e: f64 = format!("{e:.6}").parse().unwrap();
            let side = if e >= min_log2 {
                na += 1;
                'a'
            } else if e <= -min_log2 {
                nb += 1;
                'b'
            } else {
                continue;
            };
            markers.push((kmer_string(code, k), ca, cb, side));
            continue;
        }
        // floor: what the per-copy dumps of k-mers >= min_count held
        let (fa, fb) = (if ca >= mc { ca } else { 0 }, if cb >= mc { cb } else { 0 });
        let side = if fa as f64 >= min_ratio * fb.max(1) as f64 {
            na += 1;
            'a'
        } else if fb as f64 >= min_ratio * fa.max(1) as f64 {
            nb += 1;
            'b'
        } else {
            continue;
        };
        markers.push((kmer_string(code, k), fa, fb, side));
    }
    (markers, na, nb, hca, hcb)
}

pub fn te_markers(outdir: &Path, marker_k: usize, min_count: u16, min_ratio: f64, rule: MarkerRule, threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` stage first", seq_tsv.display());
    }
    if !(1..=MAX_MARKER_K).contains(&marker_k) {
        bail!("--marker-k must be 1 to {MAX_MARKER_K} (each copy's counts are a 4^k array)");
    }
    let units = load_sequences(&seq_tsv)?;
    let mut groups: BTreeMap<i64, Vec<UnitRow>> = BTreeMap::new();
    for u in units {
        groups.entry(u["chrom"].trim().parse()?).or_default().push(u);
    }
    if groups.values().all(|g| g.len() < 2) {
        log(&format!(
            "no chromosome number has >=2 haplotype-copy units (found {} chromosome numbers, all single-copy) -- nothing \
             to compare, the TE markers need at least 2 haplotype-scale assemblies of the same individual; writing an \
             empty te_markers_summary.tsv",
            groups.len()
        ));
    }
    let sdir = subgenomes_dir(outdir)?;
    let mut summary = pycsv::row(&["unit_a", "unit_b", "chrom", "n_markers_a", "n_markers_b", "n_highcopy_a", "n_highcopy_b"]);
    for (chrom, group) in &groups {
        let mut group = group.clone();
        group.sort_by(|a, b| a["hap"].cmp(&b["hap"]));
        if group.len() < 2 {
            continue;
        }
        log(&format!("chr{chrom:02}: counting {marker_k}-mers in {} copies", group.len()));
        let counts = count_group(&group, marker_k, min_count, threads)?;
        for i in 0..group.len() {
            for j in (i + 1)..group.len() {
                let (ua, ub) = (&group[i]["unit_id"], &group[j]["unit_id"]);
                let (mut markers, na, nb, hca, hcb) = pair_markers(&counts[i], &counts[j], marker_k, min_count, min_ratio, rule);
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
        bail!("{} not found -- run the `te` stage first", summary_path.display());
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

    fn xorshift(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    fn random_bases(n: usize, state: &mut u64) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(xorshift(state) >> 32) as usize % 4]).collect()
    }

    /// Up to 0.4.0's markers: k-mer tables and one enrich pass per pair, E read from
    /// enrich's output. The in-memory counts must give the same markers.
    fn enrich_markers(seq_a: &[u8], seq_b: &[u8], k: usize, min_count: u16, min_ratio: f64, rule: MarkerRule, dir: &Path) -> (Vec<Marker>, usize, usize, usize, usize) {
        let opts = mmkt::TableOptions { min_count: 1, parts: 1, threads: 1 };
        let pa = mmkt::Counter::new(k).unwrap().threads(1).count_seqs([seq_a]).unwrap().write_table(dir.join("a"), &opts).unwrap();
        let pb = mmkt::Counter::new(k).unwrap().threads(1).count_seqs([seq_b]).unwrap().write_table(dir.join("b"), &opts).unwrap();
        let (ta, tb) = (mmkt::Table::open(pa).unwrap(), mmkt::Table::open(pb).unwrap());
        let eo = mmkt::enrich::EnrichOptions { min_max: min_count, min_abs_log2: 0.0, threads: 1, ..Default::default() };
        let mut buf = Vec::new();
        mmkt::enrich::enrich_pair(&ta, &tb, &eo, &mut buf).unwrap();
        let (mut markers, mut na, mut nb, mut hca, mut hcb) = (Vec::new(), 0, 0, 0, 0);
        let mc = min_count as u32;
        for line in String::from_utf8(buf).unwrap().lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            let (ca, cb, e): (u32, u32, f64) = (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap());
            hca += (ca >= mc) as usize;
            hcb += (cb >= mc) as usize;
            let (xa, xb) = if rule == MarkerRule::Floor { (if ca >= mc { ca } else { 0 }, if cb >= mc { cb } else { 0 }) } else { (ca, cb) };
            let side = match rule {
                MarkerRule::Enrich if e >= min_ratio.log2() => 'a',
                MarkerRule::Enrich if e <= -min_ratio.log2() => 'b',
                MarkerRule::Floor if xa as f64 >= min_ratio * xb.max(1) as f64 => 'a',
                MarkerRule::Floor if xb as f64 >= min_ratio * xa.max(1) as f64 => 'b',
                _ => continue,
            };
            if side == 'a' { na += 1 } else { nb += 1 }
            markers.push((f[0].to_ascii_lowercase(), xa, xb, side));
        }
        (markers, na, nb, hca, hcb)
    }

    /// Two random copies sharing a background, with repeat families planted at many
    /// different copy numbers on each side, lower case and N runs: the in-memory markers
    /// equal the markers from mmkt's tables and enrich, for both rules and several
    /// thresholds, and so do the high-copy counts.
    #[test]
    fn markers_match_mmkt_enrich() {
        let dir = std::env::temp_dir().join(format!("ploidyspec-te-mem-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let mut st = 7u64;
        let bg = random_bases(30_000, &mut st);
        let (mut a, mut b) = (bg.clone(), bg.clone());
        for fam in 0..40 {
            let unit = random_bases(9 + fam % 13, &mut st);
            let (na, nb) = ((xorshift(&mut st) % 60) as usize, (xorshift(&mut st) % 60) as usize);
            for (seq, n) in [(&mut a, na), (&mut b, nb)] {
                for r in 0..n {
                    seq.extend_from_slice(if r % 3 == 0 { b"n" } else { b"N" });
                    if fam % 4 == 0 {
                        seq.extend(unit.iter().map(|c| c.to_ascii_lowercase()));
                    } else {
                        seq.extend_from_slice(&unit);
                    }
                }
            }
        }
        b.extend_from_slice(b"RYACGTACGTAAAA");
        for (k, min_count, min_ratio) in [(13, 10, 2.0), (9, 20, 2.0), (11, 5, 4.0)] {
            for rule in [MarkerRule::Enrich, MarkerRule::Floor] {
                let want = enrich_markers(&a, &b, k, min_count, min_ratio, rule, &dir);
                let (ca, cb) = (count_copy(&a, k, min_count), count_copy(&b, k, min_count));
                let got = pair_markers(&ca, &cb, k, min_count, min_ratio, rule);
                assert!(want.1 + want.2 > 10, "k={k}: too few markers to test ({} + {})", want.1, want.2);
                assert_eq!(got, want, "k={k} min_count={min_count} ratio={min_ratio} {rule:?}");
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    /// Counts stop at FastK's 32,767, as in the tables the markers were read from.
    #[test]
    fn counts_are_capped_like_a_table() {
        let mut seq = Vec::new();
        for _ in 0..40_000 {
            seq.extend_from_slice(b"ACGTTGCAAGCTAN");
        }
        let c = count_copy(&seq, 13, 100);
        let code = c.high[0];
        assert_eq!(c.high.len(), 1);
        assert_eq!(c.c[code as usize], MAX_COUNT);
        assert_eq!(c.total, MAX_COUNT as u64);
        assert_eq!(kmer_string(code, 13), "acgttgcaagcta".min("tagcttgcaacgt"));
    }

    /// dev/te_marker_rules/: a k-mer at 150 copies in one copy and 99 in the other is a
    /// marker under the floor rule (99 reads as 0) though its true ratio is 1.5; under
    /// the enrich rule it is not. A k-mer at 400 and 0 is a marker under both.
    #[test]
    fn floor_artefact_is_not_an_enrich_marker() {
        let (x, y) = (b"ACGTTGCAAGCTA".to_vec(), b"TTGACCGTAGGCA".to_vec());
        let mut st = 11u64;
        let bg = random_bases(20_000, &mut st);
        let join = |parts: Vec<&[u8]>| parts.join(&b'N');
        let a = join(std::iter::repeat_n(&x[..], 150).chain(std::iter::repeat_n(&y[..], 400)).chain([&bg[..]]).collect());
        let b = join(std::iter::repeat_n(&x[..], 99).chain([&bg[..]]).collect());
        let (ca, cb) = (count_copy(&a, 13, 100), count_copy(&b, 13, 100));
        let (floor, fa, fb, ha, hb) = pair_markers(&ca, &cb, 13, 100, 2.0, MarkerRule::Floor);
        let (enrich, ea, eb, ha2, hb2) = pair_markers(&ca, &cb, 13, 100, 2.0, MarkerRule::Enrich);
        let kmer = |k: &[u8]| String::from_utf8(k.to_vec()).unwrap().to_ascii_lowercase();
        let canon = |k: &[u8]| {
            let rc: Vec<u8> = k.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
            kmer(k).min(kmer(rc.as_slice()))
        };
        let names = |m: &[Marker]| m.iter().map(|x| x.0.clone()).collect::<std::collections::BTreeSet<_>>();
        assert_eq!(names(&floor), [canon(&x[..]), canon(&y[..])].into_iter().collect());
        assert_eq!(names(&enrich), [canon(&y[..])].into_iter().collect());
        assert_eq!((fa, fb, ea, eb), (2, 0, 1, 0));
        // the denominators (k-mers >= 100 in each copy) do not depend on the rule
        assert_eq!((ha, hb), (2, 0));
        assert_eq!((ha2, hb2), (ha, hb));
    }

    #[test]
    fn windows_classify_like_python() {
        assert_eq!(classify_window(0, 0, 2.0), "none");
        assert_eq!(classify_window(2, 0, 2.0), "a");
        assert_eq!(classify_window(1, 0, 2.0), "ambiguous"); // 1 < 2 * max(0, 1)
        assert_eq!(classify_window(3, 6, 2.0), "b");
    }
}

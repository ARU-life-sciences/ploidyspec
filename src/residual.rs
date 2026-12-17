//! Residual tetrasomy and homeologous exchange between homeologs (rediploidization,
//! line 4): a port of ploidyspec/residual.py. The windowed tracks are held in
//! file order (OMap) as the Python dicts are; the shuffle null draws with
//! Python's random.Random.sample (pynum), window complexity with C zlib (pynum).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

use crate::kmers::chrom_fasta_path;
use crate::omap::OMap;
use crate::pycsv;
use crate::pynum::{self, fmt_f, PyRandom};
use crate::redip_lineages::Thresholds;

const RESIDUAL_NULL_QUANTILE: f64 = 0.95;
const ALLELE_FLOOR: f64 = 1e-3;
const TERMINAL_FRAC: f64 = 0.1;
const ALLELE_CAP: f64 = 1.5;
const LOW_COMPLEXITY_FRAC: f64 = 0.75;
const EXCHANGE_RATIO: f64 = 2.0;
const REVERSE_FRAC: f64 = 0.5;
const REVERSE_MIN_RUN: usize = 3;
const REVERSE_SLACK: f64 = 0.1;

pub const FIELDS: [&str; 19] = [
    "chrom", "partner", "anchor", "control", "n_windows", "n_near_allelic", "n_shared_with_control", "allele_level", "longest_run",
    "null_max_run", "segments", "covered_bp", "covered_frac", "n_exchange", "exchange_segments", "exchange_bp",
    "exchange_reverse_windows", "exchange_one_way_bp", "n_low_complexity",
];

/// {start: (end, {unit_b: distance})}
type Wins = OMap<i64, (i64, OMap<String, f64>)>;

/// {(anchor, partner chrom): windows}, file order.
fn load_tracks(path: &Path) -> OMap<(String, i64), Wins> {
    let mut out = OMap::new();
    let Ok(text) = fs::read_to_string(path) else { return out };
    for r in pycsv::dict_rows(&text) {
        let key = (r["unit_a"].clone(), r["chrom_b"].parse::<i64>().unwrap());
        let s: i64 = r["win_start"].parse().unwrap();
        let e: i64 = r["win_end"].parse().unwrap();
        let entry = out.entry_or(key, Wins::new).entry_or(s, || (e, OMap::new()));
        entry.1.insert(r["unit_b"].clone(), r["distance"].parse().unwrap());
    }
    out
}

/// {(anchor, other copy): {start: distance}}, file order.
fn own_pair_tracks(path: &Path) -> OMap<(String, String), OMap<i64, f64>> {
    let mut out = OMap::new();
    let Ok(text) = fs::read_to_string(path) else { return out };
    for r in pycsv::dict_rows(&text) {
        out.entry_or((r["unit_a"].clone(), r["unit_b"].clone()), OMap::new).insert(r["win_start"].parse().unwrap(), r["distance"].parse().unwrap());
    }
    out
}

fn py_min2(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

fn first_min(v: impl IntoIterator<Item = f64>) -> Option<f64> {
    v.into_iter().fold(None, |acc, x| match acc {
        Some(a) if x >= a => Some(a),
        _ => Some(x),
    })
}

/// {anchor: allelic level}: per copy pair the lower direction's median, per anchor
/// its closest copy, then per chromosome the median, capped at ALLELE_CAP x the genome's.
fn allele_levels(pairs: &OMap<(String, String), OMap<i64, f64>>, chrom_of: &HashMap<String, i64>) -> OMap<String, f64> {
    let mut med: OMap<(String, String), f64> = OMap::new();
    for (k, v) in pairs.iter() {
        if !v.is_empty() {
            med.insert(k.clone(), pynum::median(&v.values().copied().collect::<Vec<_>>()));
        }
    }
    let mut per: OMap<String, Vec<f64>> = OMap::new();
    for ((a, b), m) in med.iter() {
        let back = med.get(&(b.clone(), a.clone())).copied().unwrap_or(*m);
        per.entry_or(a.clone(), Vec::new).push(py_min2(*m, back));
    }
    let mut levels: OMap<String, f64> = OMap::new();
    for (a, v) in per.iter() {
        levels.insert(a.clone(), first_min(v.iter().copied()).unwrap());
    }
    let mut by_chrom: OMap<Option<i64>, Vec<f64>> = OMap::new();
    for (a, v) in levels.iter() {
        by_chrom.entry_or(chrom_of.get(a).copied(), Vec::new).push(*v);
    }
    let chrom_level: OMap<Option<i64>, f64> = {
        let mut m = OMap::new();
        for (c, v) in by_chrom.iter() {
            m.insert(*c, pynum::median(v));
        }
        m
    };
    if chrom_level.is_empty() {
        return OMap::new();
    }
    let cap = ALLELE_CAP * pynum::median(&chrom_level.values().copied().collect::<Vec<_>>());
    let mut out = OMap::new();
    for a in levels.keys() {
        out.insert(a.clone(), py_min2(*chrom_level.get(&chrom_of.get(a).copied()).unwrap(), cap));
    }
    out
}

/// {(anchor, start): distance to the anchor's closest own-number copy}
fn own_copy_distances(pairs: &OMap<(String, String), OMap<i64, f64>>) -> HashMap<(String, i64), f64> {
    let mut out: HashMap<(String, i64), f64> = HashMap::new();
    for ((a, _), track) in pairs.iter() {
        for (s, d) in track.iter() {
            let k = (a.clone(), *s);
            let cur = out.get(&k).copied().unwrap_or(*d);
            out.insert(k, py_min2(*d, cur));
        }
    }
    out
}

/// Runs of true, bridging up to one false: (first, last, n true).
fn runs(flags: &[bool]) -> Vec<(usize, usize, usize)> {
    let max_gap = 1;
    let (mut out, mut first, mut last, mut n, mut gap) = (Vec::new(), None::<usize>, 0usize, 0usize, 0usize);
    for (i, &f) in flags.iter().enumerate() {
        if f {
            if first.is_none() {
                first = Some(i);
            }
            last = i;
            n += 1;
            gap = 0;
        } else if let Some(fi) = first {
            gap += 1;
            if gap > max_gap {
                out.push((fi, last, n));
                first = None;
                n = 0;
                gap = 0;
            }
        }
    }
    if let Some(fi) = first {
        out.push((fi, last, n));
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn reverse_far_windows(pairs: &OMap<(String, String), OMap<i64, f64>>, anchor: &str, seg: (i64, i64), anchor_len: i64, floor: f64, low: &HashMap<String, HashSet<i64>>) -> Option<usize> {
    let (f0, f1) = (seg.0 as f64 / anchor_len as f64, seg.1 as f64 / anchor_len as f64);
    let spans = [(f0 - REVERSE_SLACK, f1 + REVERSE_SLACK), (1.0 - f1 - REVERSE_SLACK, 1.0 - f0 + REVERSE_SLACK)];
    let mut counts = Vec::new();
    for ((b, a), track) in pairs.iter() {
        if a != anchor || track.is_empty() {
            continue;
        }
        let mut starts: Vec<i64> = track.keys().copied().collect();
        starts.sort_unstable();
        let step = starts.windows(2).map(|w| w[1] - w[0]).min().unwrap_or(1);
        let length = *starts.last().unwrap() + step;
        let empty = HashSet::new();
        let skip = low.get(b).unwrap_or(&empty);
        let flags: Vec<bool> = starts.iter().map(|x| *track.get(x).unwrap() > floor && !skip.contains(x)).collect();
        let mut best = 0;
        for (lo, hi) in spans {
            let mut n = 0;
            for (i, j, _) in runs(&flags) {
                if j - i + 1 < REVERSE_MIN_RUN {
                    continue;
                }
                n += (i..=j).filter(|&k| flags[k] && lo <= starts[k] as f64 / length as f64 && starts[k] as f64 / length as f64 <= hi).count();
            }
            best = best.max(n);
        }
        counts.push(best);
    }
    counts.into_iter().min()
}

/// {anchor: {start: zlib ratio}}, cached in windowed/window_complexity.tsv.
fn window_complexity(outdir: &Path, windows_by_anchor: &[(String, Vec<(i64, i64)>)]) -> HashMap<String, HashMap<i64, f64>> {
    let path = outdir.join("windowed").join("window_complexity.tsv");
    let mut cached: HashMap<String, HashMap<i64, f64>> = HashMap::new();
    if let Ok(text) = fs::read_to_string(&path) {
        for r in pycsv::dict_rows(&text) {
            cached.entry(r["anchor"].clone()).or_default().insert(r["win_start"].parse().unwrap(), r["ratio"].parse().unwrap());
        }
    }
    let (mut out, mut new) = (HashMap::new(), Vec::new());
    for (anchor, starts) in windows_by_anchor {
        if let Some(c) = cached.get(anchor) {
            if starts.iter().all(|(s, _)| c.contains_key(s)) {
                out.insert(anchor.clone(), c.clone());
                continue;
            }
        }
        let fa = chrom_fasta_path(outdir, anchor);
        let Ok(raw) = fs::read(&fa) else { continue };
        let mut seq: Vec<u8> = Vec::with_capacity(raw.len());
        for line in raw.split(|&b| b == b'\n') {
            if line.first() == Some(&b'>') {
                continue;
            }
            seq.extend(line.trim_ascii().iter().map(|b| b.to_ascii_uppercase()));
        }
        let mut m = HashMap::new();
        for &(s, e) in starts {
            let lo = ((s - 1).max(0) as usize).min(seq.len());
            let hi = (e.max(0) as usize).min(seq.len()).max(lo);
            let r = pynum::zlib_ratio_level1(&seq[lo..hi]);
            m.insert(s, r);
            new.push((anchor.clone(), s, r));
        }
        out.insert(anchor.clone(), m);
    }
    if !new.is_empty() {
        let _ = fs::create_dir_all(path.parent().unwrap());
        let mut text = if path.exists() { String::new() } else { pycsv::row(&["anchor", "win_start", "ratio"]) };
        for (a, s, r) in &new {
            text.push_str(&pycsv::row(&[a.clone(), s.to_string(), fmt_f(*r, 4)]));
        }
        use std::io::Write;
        if let Ok(mut f) = fs::OpenOptions::new().create(true).append(true).open(&path) {
            let _ = f.write_all(text.as_bytes());
        }
    }
    out
}

fn low_complexity(complexity: &HashMap<String, HashMap<i64, f64>>) -> HashMap<String, HashSet<i64>> {
    let values: Vec<f64> = complexity.values().flat_map(|p| p.values().copied()).collect();
    if values.is_empty() {
        return HashMap::new();
    }
    let cut = LOW_COMPLEXITY_FRAC * pynum::median(&values);
    complexity.iter().map(|(a, p)| (a.clone(), p.iter().filter(|(_, r)| **r < cut).map(|(s, _)| *s).collect())).collect()
}

/// [(start, end, exchange)]
fn exchange_track(anchor: &str, windows: &Wins, own: &HashMap<(String, i64), f64>, allele: f64, ratio: f64, low: &HashSet<i64>) -> Vec<(i64, i64, bool)> {
    let floor = ratio * if ALLELE_FLOOR > allele { ALLELE_FLOOR } else { allele };
    let mut starts: Vec<i64> = windows.keys().copied().collect();
    starts.sort_unstable();
    starts
        .into_iter()
        .map(|s| {
            let (e, d) = windows.get(&s).unwrap();
            let d_own = own.get(&(anchor.to_string(), s)).copied();
            let d_hom = first_min(d.values().copied()).unwrap();
            let hit = d_own.is_some_and(|o| o > floor && d_hom < o / EXCHANGE_RATIO) && !low.contains(&s);
            (s, *e, hit)
        })
        .collect()
}

/// [(start, end, near_allelic, shared_with_control)]
#[allow(clippy::too_many_arguments)]
fn near_allelic_track(windows: &Wins, allele: f64, ratio: f64, control: Option<&Wins>, ceiling: f64, own: &HashMap<i64, Option<f64>>, low: &HashSet<i64>) -> Vec<(i64, i64, bool, bool)> {
    let cut = py_min2(ratio * if ALLELE_FLOOR > allele { ALLELE_FLOOR } else { allele }, ceiling);
    let mut starts: Vec<i64> = windows.keys().copied().collect();
    starts.sort_unstable();
    starts
        .into_iter()
        .map(|s| {
            let (e, d) = windows.get(&s).unwrap();
            let mut near = first_min(d.values().copied()).unwrap() < cut;
            if near && !own.is_empty() {
                if let Some(Some(o)) = own.get(&s) {
                    if *o > cut {
                        near = false;
                    }
                }
            }
            let shared = control.and_then(|c| c.get(&s)).is_some_and(|(_, cd)| first_min(cd.values().copied()).unwrap() < cut);
            (s, *e, near && !shared && !low.contains(&s), near && shared)
        })
        .collect()
}

/// The quantile of the genome-wide longest run when n_true labels are scattered
/// over tracks of the given lengths (random.Random(seed).sample).
fn null_max_run(lengths: &[usize], n_true: usize, n_perm: usize, seed: u64) -> usize {
    let total: usize = lengths.iter().sum();
    if total == 0 || n_true == 0 {
        return 0;
    }
    let mut rng = PyRandom::new(seed);
    let mut maxima = Vec::with_capacity(n_perm);
    for _ in 0..n_perm {
        let hits: HashSet<usize> = rng.sample_range(total, n_true).into_iter().collect();
        let (mut best, mut offset) = (0, 0);
        for &l in lengths {
            let flags: Vec<bool> = (0..l).map(|i| hits.contains(&(offset + i))).collect();
            for r in runs(&flags) {
                best = best.max(r.2);
            }
            offset += l;
        }
        maxima.push(best);
    }
    maxima.sort_unstable();
    maxima[(RESIDUAL_NULL_QUANTILE * (maxima.len() - 1) as f64) as usize]
}

fn position(s: i64, e: i64, span_start: i64, span_end: i64) -> &'static str {
    let lo = span_start as f64 + TERMINAL_FRAC * (span_end - span_start) as f64;
    let hi = span_end as f64 - TERMINAL_FRAC * (span_end - span_start) as f64;
    if s as f64 <= lo {
        "start"
    } else if e as f64 >= hi {
        "end"
    } else {
        "interior"
    }
}

/// One chromosome's reading (residual.residual_tetrasomy's `out` values).
#[derive(Clone, Debug, Default)]
pub struct Reading {
    pub residual_bp: i64,
    pub residual_frac: f64,
    pub partners: String,
    pub residual_support: String,
    pub controlled: String,
    pub residual_segments: String,
    pub terminal_bp: i64,
    pub exchange_bp: i64,
    pub exchange_segments: String,
    pub exchange_support: String,
}

/// (rows per anchor, {chrom: reading}, null run) -- empty without the
/// windowed-homeologs tracks.
pub fn residual_tetrasomy(outdir: &Path, chrom_of: &HashMap<String, i64>, t: &Thresholds) -> (Vec<Vec<String>>, BTreeMap<i64, Reading>, Option<usize>) {
    let tracks = load_tracks(&outdir.join("homeologs").join("windowed_homeologs_all.tsv"));
    if tracks.is_empty() {
        return (Vec::new(), BTreeMap::new(), None);
    }
    let own_pairs = own_pair_tracks(&outdir.join("windowed").join("windowed_all.tsv"));
    let alleles = allele_levels(&own_pairs, chrom_of);
    let controls = load_tracks(&outdir.join("homeologs").join(crate::windowed::CONTROLS_TSV));
    let mut control_of: HashMap<String, (i64, &Wins)> = HashMap::new();
    for ((a, c), w) in controls.iter() {
        control_of.insert(a.clone(), (*c, w));
    }
    let ratio = t.residual_ratio;
    let min_bp = t.min_segment_bp;
    let homeolog_level = pynum::median(&tracks.values().flat_map(|w| w.values().map(|(_, d)| first_min(d.values().copied()).unwrap())).collect::<Vec<_>>());
    let ceiling = t.residual_homeolog_frac * homeolog_level;
    let own = own_copy_distances(&own_pairs);
    let mut starts: OMap<String, OMap<i64, i64>> = OMap::new();
    for ((anchor, _), w) in tracks.iter() {
        let m = starts.entry_or(anchor.clone(), OMap::new);
        for (s, (e, _)) in w.iter() {
            m.insert(*s, *e);
        }
    }
    let by_anchor: Vec<(String, Vec<(i64, i64)>)> = starts
        .iter()
        .map(|(a, v)| {
            let mut x: Vec<(i64, i64)> = v.iter().map(|(s, e)| (*s, *e)).collect();
            x.sort();
            (a.clone(), x)
        })
        .collect();
    let low = low_complexity(&window_complexity(outdir, &by_anchor));
    let empty_low = HashSet::new();
    let low_of = |a: &str| low.get(a).unwrap_or(&empty_low);

    // built: sorted by (anchor, partner)
    let mut keys: Vec<&(String, i64)> = tracks.keys().collect();
    keys.sort();
    let mut built: Vec<((String, i64), Vec<(i64, i64, bool, bool)>)> = Vec::new();
    for key in keys {
        let (anchor, _) = key;
        let Some(&allele) = alleles.get(anchor) else { continue };
        let windows = tracks.get(key).unwrap();
        let own_here: HashMap<i64, Option<f64>> = windows.keys().map(|s| (*s, own.get(&(anchor.clone(), *s)).copied())).collect();
        let ctl = control_of.get(anchor).map(|x| x.1);
        built.push((key.clone(), near_allelic_track(windows, allele, ratio, ctl, ceiling, &own_here, low_of(anchor))));
    }
    let lengths: Vec<usize> = built.iter().map(|(_, t)| t.len()).collect();
    let n_true = built.iter().flat_map(|(_, t)| t.iter()).filter(|x| x.2).count();
    let null = null_max_run(&lengths, n_true, t.residual_permutations, 0).max(t.residual_min_run);
    let ex_tracks: Vec<Vec<(i64, i64, bool)>> = built
        .iter()
        .map(|((a, p), _)| exchange_track(a, tracks.get(&(a.clone(), *p)).unwrap(), &own, *alleles.get(a).unwrap(), ratio, low_of(a)))
        .collect();
    let ex_null = null_max_run(
        &ex_tracks.iter().map(|t| t.len()).collect::<Vec<_>>(),
        ex_tracks.iter().flatten().filter(|x| x.2).count(),
        t.residual_permutations,
        1,
    )
    .max(t.residual_min_run);

    // (all runs, segments, span) of a track's flags
    type Seg = (i64, i64, &'static str);
    let segments = |track: &[(i64, i64, bool)], threshold: usize| -> (Vec<(usize, usize, usize)>, Vec<Seg>, i64) {
        let (span_start, span_end) = (track[0].0, track.last().unwrap().1);
        let all = runs(&track.iter().map(|x| x.2).collect::<Vec<_>>());
        let mut segs = Vec::new();
        for &(i, j, n) in &all {
            let (s, e) = (track[i].0, track[j].1);
            if n > threshold && e - s + 1 >= min_bp {
                segs.push((s, e, position(s, e, span_start, span_end)));
            }
        }
        (all, segs, span_end - span_start + 1)
    };
    let mut ex_segments: Vec<Vec<Seg>> = Vec::new();
    let mut reverse: Vec<String> = Vec::new();
    let mut one_way: Vec<i64> = Vec::new();
    for (bi, et) in ex_tracks.iter().enumerate() {
        let anchor = &built[bi].0 .0;
        let floor = ratio * if ALLELE_FLOOR > *alleles.get(anchor).unwrap() { ALLELE_FLOOR } else { *alleles.get(anchor).unwrap() };
        let (mut kept, mut counts, mut dropped) = (Vec::new(), Vec::new(), 0i64);
        for seg in segments(et, ex_null).1 {
            let n = et.iter().filter(|x| x.2 && seg.0 <= x.0 && x.0 <= seg.1).count();
            let back = reverse_far_windows(&own_pairs, anchor, (seg.0, seg.1), et.last().unwrap().1, floor, &low);
            counts.push(back.map_or(String::new(), |b| b.to_string()));
            if back.is_some_and(|b| (b as f64) < REVERSE_FRAC * n as f64) {
                dropped += seg.1 - seg.0 + 1;
            } else {
                kept.push(seg);
            }
        }
        ex_segments.push(kept);
        reverse.push(counts.join(";"));
        one_way.push(dropped);
    }

    struct Read<'a> {
        chrom: i64,
        partner: i64,
        anchor: &'a str,
        covered: i64,
        frac: f64,
        segs: Vec<Seg>,
        ex_bp: i64,
        ex_segs: Vec<Seg>,
    }
    let mut rows = Vec::new();
    let mut reads_by_pair: OMap<(i64, i64), Vec<Read>> = OMap::new();
    let fmt_segs = |segs: &[Seg]| segs.iter().map(|(s, e, p)| format!("{}-{}Mb({p})", fmt_f(*s as f64 / 1e6, 2), fmt_f(*e as f64 / 1e6, 2))).collect::<Vec<_>>().join(";");
    for (bi, ((anchor, partner), track)) in built.iter().enumerate() {
        let tb: Vec<(i64, i64, bool)> = track.iter().map(|x| (x.0, x.1, x.2)).collect();
        let (all_runs, segs, span) = segments(&tb, null);
        let ex_segs = &ex_segments[bi];
        let covered: i64 = segs.iter().map(|(s, e, _)| e - s + 1).sum();
        let ex_bp: i64 = ex_segs.iter().map(|(s, e, _)| e - s + 1).sum();
        let chrom = chrom_of[anchor];
        let ctl = control_of.get(anchor).map(|x| x.0);
        let lowa = low_of(anchor);
        rows.push(vec![
            format!("chr{chrom:02}"),
            format!("chr{partner:02}"),
            anchor.clone(),
            ctl.map_or(String::new(), |c| format!("chr{c:02}")),
            track.len().to_string(),
            track.iter().filter(|x| x.2).count().to_string(),
            track.iter().filter(|x| x.3).count().to_string(),
            fmt_f(*alleles.get(anchor).unwrap(), 5),
            all_runs.iter().map(|r| r.2).max().unwrap_or(0).to_string(),
            null.to_string(),
            fmt_segs(&segs),
            covered.to_string(),
            fmt_f(covered as f64 / span as f64, 3),
            ex_tracks[bi].iter().filter(|x| x.2).count().to_string(),
            fmt_segs(ex_segs),
            ex_bp.to_string(),
            reverse[bi].clone(),
            one_way[bi].to_string(),
            track.iter().filter(|x| lowa.contains(&x.0)).count().to_string(),
        ]);
        let key = if chrom <= *partner { (chrom, *partner) } else { (*partner, chrom) };
        reads_by_pair.entry_or(key, Vec::new).push(Read {
            chrom,
            partner: *partner,
            anchor,
            covered,
            frac: covered as f64 / span as f64,
            segs,
            ex_bp,
            ex_segs: ex_segs.clone(),
        });
    }

    struct Acc {
        residual_bp: i64,
        residual_frac: f64,
        partners: Vec<i64>,
        support: Vec<String>,
        segments: Vec<String>,
        terminal_bp: i64,
        exchange_bp: i64,
        exchange_segments: Vec<String>,
        exchange_support: Vec<String>,
    }
    let mut readings: OMap<i64, Acc> = OMap::new();
    let hap = |a: &str| a.split('_').next().unwrap().to_string();
    for (_, reads) in reads_by_pair.iter() {
        let votes: Vec<bool> = reads.iter().map(|r| r.covered > 0).collect();
        let n_yes = votes.iter().filter(|&&v| v).count();
        let passes = n_yes as f64 > votes.len() as f64 / 2.0;
        let chroms: BTreeSet<i64> = reads.iter().map(|r| r.chrom).collect();
        for chrom in chroms {
            let mine: Vec<&Read> = reads.iter().filter(|r| r.chrom == chrom).collect();
            let partner = mine[0].partner;
            let rd = readings.entry_or(chrom, || Acc {
                residual_bp: 0,
                residual_frac: 0.0,
                partners: Vec::new(),
                support: Vec::new(),
                segments: Vec::new(),
                terminal_bp: 0,
                exchange_bp: 0,
                exchange_segments: Vec::new(),
                exchange_support: Vec::new(),
            });
            rd.partners.push(partner);
            rd.support.push(format!("chr{partner:02}:{n_yes}/{}", votes.len()));
            if passes {
                // max(mine, key=(covered, anchor)): the first largest
                let mut best = mine[0];
                for r in &mine[1..] {
                    if (r.covered, r.anchor) > (best.covered, best.anchor) {
                        best = r;
                    }
                }
                rd.residual_bp += best.covered;
                rd.residual_frac += best.frac;
                rd.terminal_bp += best.segs.iter().filter(|(_, _, p)| *p != "interior").map(|(s, e, _)| e - s + 1).sum::<i64>();
                for (s, e, p) in &best.segs {
                    rd.segments.push(format!("{}:{}-{}Mb({p})~chr{partner:02}", hap(best.anchor), fmt_f(*s as f64 / 1e6, 1), fmt_f(*e as f64 / 1e6, 1)));
                }
            }
            let ex: Vec<&&Read> = mine.iter().filter(|r| r.ex_bp != 0).collect();
            if !ex.is_empty() {
                let mut top = ex[0];
                for r in &ex[1..] {
                    if (r.ex_bp, r.anchor) > (top.ex_bp, top.anchor) {
                        top = r;
                    }
                }
                rd.exchange_bp += top.ex_bp;
                for (s, e, p) in &top.ex_segs {
                    rd.exchange_segments.push(format!("{}:{}-{}Mb({p})~chr{partner:02}", hap(top.anchor), fmt_f(*s as f64 / 1e6, 1), fmt_f(*e as f64 / 1e6, 1)));
                }
                rd.exchange_support.push(format!("chr{partner:02}:{}/{}", ex.len(), mine.len()));
            }
        }
    }
    let controlled = if controls.is_empty() { "no" } else { "yes" };
    let out: BTreeMap<i64, Reading> = readings
        .iter()
        .map(|(c, rd)| {
            (
                *c,
                Reading {
                    residual_bp: rd.residual_bp,
                    residual_frac: py_min2(rd.residual_frac, 1.0),
                    partners: rd.partners.iter().map(|p| format!("chr{p:02}")).collect::<Vec<_>>().join(","),
                    residual_support: rd.support.join(";"),
                    controlled: controlled.to_string(),
                    residual_segments: rd.segments.join(";"),
                    terminal_bp: rd.terminal_bp,
                    exchange_bp: rd.exchange_bp,
                    exchange_segments: rd.exchange_segments.join(";"),
                    exchange_support: rd.exchange_support.join(";"),
                },
            )
        })
        .collect();
    (rows, out, Some(null))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_and_null_like_python() {
        // residual.runs([True, False, True, False, False, True]) == [(0, 2, 2), (5, 5, 1)]
        assert_eq!(runs(&[true, false, true, false, false, true]), vec![(0, 2, 2), (5, 5, 1)]);
        // residual.null_max_run(...) from Python: random.sample's rejection branch
        // (100 positions, 12 drawn), then its pool branch (1000, 400)
        assert_eq!(null_max_run(&[30, 20, 50], 12, 50, 0), 3);
        assert_eq!(null_max_run(&[300, 200, 500], 400, 50, 1), 16);
    }
}

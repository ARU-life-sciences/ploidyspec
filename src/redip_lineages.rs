//! Lineage structure within each chromosome number and the identity-by-descent
//! mask (rediploidization, line 2): a port of ploidyspec/lineages.py and ibd.py.
//! The windowed table is held in file order (OMap) because the IBD sums run
//! over it in that order, as the Python dicts do.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

use crate::omap::OMap;
use crate::pycsv;
use crate::pynum::{self, fmt_f};
use crate::subgenome_report::{bipartition_by_distance, lineage_fractions, te_contrast};

pub type Win = (i64, OMap<String, f64>);
pub type Track = OMap<i64, Win>;
pub type ByAnchor = OMap<String, Track>;
pub type Windowed = OMap<String, ByAnchor>;
pub type Dist = HashMap<(String, String), f64>;

pub const IBD_MIN_SEGMENT_FRAC: f64 = 0.5;
const MIN_ALLELIC_LEVEL: f64 = 1e-4;
const WINDOW_NULL_QUANTILE: f64 = 0.95;
const SWITCH_CONTRAST: f64 = 2.5;
const SWITCH_MIN_FRAC: f64 = 0.1;
const SWITCH_LINEAGE_LEVEL: f64 = 3.0;
const MAX_SWITCH_GAP: usize = 2;

#[derive(Clone, Debug)]
pub struct Thresholds {
    pub long_ratio: f64,
    pub orphan_min_frac: f64,
    pub containment_z: f64,
    pub sibling_excess: f64,
    pub partition_z: f64,
    pub dist_split: f64,
    pub te_contrast: f64,
    pub window_split: f64,
    pub ibd_ratio: f64,
    pub min_segment_bp: i64,
    pub residual_ratio: f64,
    pub residual_homeolog_frac: f64,
    pub residual_min_run: usize,
    pub residual_permutations: usize,
    pub window: usize,
    pub window_k: usize,
}

/// windowed/windowed_all.tsv: {label: {anchor: {start: (end, {other: distance})}}}, file order.
pub fn load_windowed(outdir: &Path) -> Windowed {
    let mut out = Windowed::new();
    let Ok(text) = fs::read_to_string(outdir.join("windowed").join("windowed_all.tsv")) else { return out };
    for (r, d) in crate::windowed::window_rows(&text) {
        let label = r.get("group").cloned().unwrap_or_else(|| format!("chr{:02}", r["chrom"].parse::<i64>().unwrap()));
        let s: i64 = r["win_start"].parse().unwrap();
        let e: i64 = r["win_end"].parse().unwrap();
        let entry = out.entry_or(label, ByAnchor::new).entry_or(r["unit_a"].clone(), Track::new).entry_or(s, || (e, OMap::new()));
        entry.1.insert(r["unit_b"].clone(), d);
    }
    out
}

/// Python's min() over an iterable of floats: the first smallest.
fn py_min(v: impl IntoIterator<Item = f64>) -> Option<f64> {
    v.into_iter().fold(None, |acc, x| match acc {
        Some(a) if x >= a => Some(a),
        _ => Some(x),
    })
}

// ---------- IBD ----------

fn allelic_level(w: &Windowed) -> Option<f64> {
    let near: Vec<f64> = w
        .values()
        .flat_map(|ba| ba.values())
        .flat_map(|t| t.values())
        .filter(|(_, d)| !d.is_empty())
        .map(|(_, d)| py_min(d.values().copied()).unwrap())
        .collect();
    (!near.is_empty()).then(|| pynum::median(&near))
}

/// (cut, allelic level), or None (mask off).
pub fn ibd_cut_for(w: &Windowed, ratio: f64) -> Option<(f64, f64)> {
    if ratio == 0.0 {
        return None;
    }
    let level = allelic_level(w)?;
    if level < MIN_ALLELIC_LEVEL {
        return None;
    }
    Some((ratio * level, level))
}

fn within_cross(dists: &OMap<String, f64>, anchor: &str, group_a: &HashSet<&str>, own: bool) -> (Vec<f64>, Vec<f64>) {
    // own group: group_a when the anchor is in it, else every copy here outside group_a
    let in_own = |u: &str| if own { group_a.contains(u) } else { !group_a.contains(u) };
    let within = dists.iter().filter(|(u, _)| in_own(u) && u.as_str() != anchor).map(|(_, d)| *d).collect();
    let cross = dists.iter().filter(|(u, _)| !in_own(u)).map(|(_, d)| *d).collect();
    (within, cross)
}

fn ibd_window_sums(by_anchor: Option<&ByAnchor>, group_a: &[String], ibd: (f64, f64)) -> (f64, f64, f64) {
    let ga: HashSet<&str> = group_a.iter().map(String::as_str).collect();
    let (mut cross_sum, mut within_sum, mut raw_sum) = (0.0, 0.0, 0.0);
    let Some(ba) = by_anchor else { return (0.0, 0.0, 0.0) };
    for (anchor, windows) in ba.iter() {
        let own = ga.contains(anchor.as_str());
        for (_, (_, dists)) in windows.iter() {
            let (within, cross) = within_cross(dists, anchor, &ga, own);
            if within.is_empty() || cross.is_empty() {
                continue;
            }
            let mut w = pynum::mean(&within);
            raw_sum += w;
            if py_min(within.iter().copied()).unwrap() < ibd.0 {
                w = if ibd.1 > w { ibd.1 } else { w };
            }
            cross_sum += pynum::mean(&cross);
            within_sum += w;
        }
    }
    (cross_sum, within_sum, raw_sum)
}

/// The TE contrast with the within-lineage marker fraction corrected for identity by
/// descent: scaled by floored / unfloored within distance of the windowed tracks (copies
/// identical by descent share their TE insertions, so too few markers fall within).
fn ibd_corrected_te_contrast(fractions: (f64, f64), ba: Option<&ByAnchor>, group_a: &[String], ibd: (f64, f64)) -> f64 {
    let (w, c) = fractions;
    let (_, within, raw) = ibd_window_sums(ba, group_a, ibd);
    if within <= 0.0 || raw <= 0.0 || raw >= within {
        return te_contrast(w, c);
    }
    te_contrast(w * within / raw, c)
}

fn ibd_corrected_split(ratio: f64, ba: Option<&ByAnchor>, group_a: &[String], ibd: (f64, f64)) -> f64 {
    let (cross, within, raw) = ibd_window_sums(ba, group_a, ibd);
    if within <= 0.0 || raw <= 0.0 || raw >= within {
        return ratio;
    }
    let a = ratio * raw / within;
    let b = cross / within;
    if b < a {
        b
    } else {
        a
    }
}

pub const IBD_FIELDS: [&str; 8] = ["chrom", "unit_a", "unit_b", "start", "end", "length", "n_windows", "median_distance"];

/// Runs of windows where two copies are near-identical (< cut), one direction
/// per pair (unit_a < unit_b), bridging gaps of up to one window, >= min_bp.
pub fn ibd_tracts(w: &Windowed, cut: Option<f64>, min_bp: i64) -> Vec<Vec<String>> {
    let mut out = Vec::new();
    let Some(cut) = cut.filter(|c| *c != 0.0) else { return out };
    let max_gap = 1;
    let mut labels: Vec<&String> = w.keys().collect();
    labels.sort();
    for label in labels {
        let ba = w.get(label).unwrap();
        let mut anchors: Vec<&String> = ba.keys().collect();
        anchors.sort();
        for a in anchors {
            let wins = ba.get(a).unwrap();
            let others: BTreeSet<&String> = wins.values().flat_map(|(_, d)| d.keys()).filter(|u| *u > a).collect();
            let mut starts: Vec<i64> = wins.keys().copied().collect();
            starts.sort_unstable();
            for b in others {
                let (mut run, mut gap): (Vec<(i64, i64, f64)>, usize) = (Vec::new(), 0);
                for start in starts.iter().map(Some).chain(std::iter::once(None)) {
                    let d = start.and_then(|s| wins.get(s).unwrap().1.get(b).copied());
                    if let Some(d) = d.filter(|d| *d < cut) {
                        let s = *start.unwrap();
                        run.push((s, wins.get(&s).unwrap().0, d));
                        gap = 0;
                        continue;
                    }
                    if !run.is_empty() && start.is_some() && gap < max_gap {
                        gap += 1;
                        continue;
                    }
                    if !run.is_empty() && run.last().unwrap().1 - run[0].0 + 1 >= min_bp {
                        let (s, e) = (run[0].0, run.last().unwrap().1);
                        out.push(vec![
                            label.clone(),
                            a.clone(),
                            b.clone(),
                            s.to_string(),
                            e.to_string(),
                            (e - s + 1).to_string(),
                            run.len().to_string(),
                            fmt_f(pynum::median(&run.iter().map(|x| x.2).collect::<Vec<_>>()), 5),
                        ]);
                    }
                    run.clear();
                    gap = 0;
                }
            }
        }
    }
    out
}

pub fn ibd_copy_frac(w: &Windowed, cut: Option<f64>) -> Option<f64> {
    let cut = cut.filter(|c| *c != 0.0)?;
    let flags: Vec<bool> = w
        .values()
        .flat_map(|ba| ba.values())
        .flat_map(|t| t.values())
        .filter(|(_, d)| !d.is_empty())
        .map(|(_, d)| py_min(d.values().copied()).unwrap() < cut)
        .collect();
    (!flags.is_empty()).then(|| flags.iter().filter(|&&f| f).count() as f64 / flags.len() as f64)
}

// ---------- lineages ----------

fn window_split_track(windows: &Track, anchor: &str, group_a: &[String], ibd: Option<(f64, f64)>, mut masked: Option<&mut BTreeSet<i64>>) -> Vec<(i64, i64, f64)> {
    let ga: HashSet<&str> = group_a.iter().map(String::as_str).collect();
    let own = ga.contains(anchor);
    let mut starts: Vec<i64> = windows.keys().copied().collect();
    starts.sort_unstable();
    let mut track = Vec::new();
    for s in starts {
        let (e, dists) = windows.get(&s).unwrap();
        let (within, cross) = within_cross(dists, anchor, &ga, own);
        if within.is_empty() || cross.is_empty() {
            continue;
        }
        let mut w = pynum::mean(&within);
        if let Some((cut, level)) = ibd {
            if py_min(within.iter().copied()).unwrap() < cut {
                if let Some(m) = masked.as_deref_mut() {
                    m.insert(s);
                }
                w = if level > w { level } else { w };
            }
        }
        track.push((s, *e, if w > 0.0 { pynum::mean(&cross) / w } else { f64::INFINITY }));
    }
    track
}

fn split_segments(track: &[(i64, i64, f64)], threshold: f64, min_bp: i64) -> Vec<(i64, i64)> {
    let max_gap = 1;
    let mut segs = Vec::new();
    let (mut rs, mut re): (Option<i64>, i64) = (None, 0);
    let mut gap = 0;
    for &(s, e, r) in track {
        if r >= threshold {
            if rs.is_none() {
                rs = Some(s);
            }
            re = e;
            gap = 0;
        } else if rs.is_some() {
            gap += 1;
            if gap > max_gap {
                segs.push((rs.unwrap(), re));
                rs = None;
                gap = 0;
            }
        }
    }
    if let Some(s) = rs {
        segs.push((s, re));
    }
    segs.into_iter().filter(|(s, e)| e - s + 1 >= min_bp).collect()
}

/// {chrom: (within, cross) TE-marker fractions} from te_marker_fraction_by_lineage.tsv.
pub fn load_te_fractions(outdir: &Path) -> HashMap<String, (f64, f64)> {
    fs::read_to_string(outdir.join("subgenomes").join("te_marker_fraction_by_lineage.tsv"))
        .map(|t| pycsv::dict_rows(&t).into_iter().filter_map(|r| lineage_fractions(&r).map(|f| (r["chrom"].clone(), f))).collect())
        .unwrap_or_default()
}

pub fn load_te_groups(outdir: &Path) -> HashMap<String, Vec<String>> {
    fs::read_to_string(outdir.join("subgenomes").join("te_marker_fraction_by_lineage.tsv"))
        .map(|t| {
            pycsv::dict_rows(&t)
                .into_iter()
                .filter(|r| lineage_fractions(r).is_some() && r.get("group_a").is_some_and(|v| !v.is_empty()))
                .map(|r| (r["chrom"].clone(), r["group_a"].split(',').map(String::from).collect()))
                .collect()
        })
        .unwrap_or_default()
}

#[allow(clippy::too_many_arguments)]
pub fn copy_state(n_copies: usize, balanced: bool, dist_split: Option<f64>, te_contrast: Option<f64>, extent: &str, t: &Thresholds, dist_split_ibd: Option<f64>, te_contrast_ibd: Option<f64>) -> &'static str {
    if n_copies < 3 {
        return "not_assessable";
    }
    let evidence = dist_split_ibd.or(dist_split);
    let te = te_contrast_ibd.or(te_contrast);
    let support = [evidence.is_some_and(|e| e >= t.dist_split), te.is_some_and(|e| e >= t.te_contrast), extent == "whole" || extent == "regional"];
    if !balanced {
        return if support[0] || support[1] { "one_divergent_copy" } else { "tetrasomic_like" };
    }
    if dist_split.is_some_and(|d| d >= 2.0 * t.dist_split) && extent == "whole" {
        return "resolved_lineages";
    }
    match support.iter().filter(|&&s| s).count() {
        0 => "tetrasomic_like",
        1 => "candidate",
        _ => "partially_resolved",
    }
}

/// (group_a, group_b, balanced, cross/within) of a 2-way split by distance.
pub fn split_lineages(ids: &[String], dist: &Dist) -> Option<(Vec<String>, Vec<String>, bool, Option<f64>)> {
    let mut sorted = ids.to_vec();
    sorted.sort();
    let (ga, gb) = bipartition_by_distance(&sorted, dist)?;
    let mut within = Vec::new();
    for g in [&ga, &gb] {
        for (i, x) in g.iter().enumerate() {
            for y in &g[i + 1..] {
                within.push(dist[&(x.clone(), y.clone())]);
            }
        }
    }
    let cross: Vec<f64> = ga.iter().flat_map(|x| gb.iter().map(move |y| dist[&(x.clone(), y.clone())])).collect();
    let ratio = if !within.is_empty() && pynum::mean(&within) > 0.0 { Some(pynum::mean(&cross) / pynum::mean(&within)) } else { None };
    let balanced = ga.len().min(gb.len()) >= 2;
    Some((ga, gb, balanced, ratio))
}

pub fn pooled_state(balanced: bool, dist_split: Option<f64>, t: &Thresholds) -> &'static str {
    let Some(d) = dist_split else { return "not_assessable" };
    if !balanced {
        return if d >= t.dist_split { "one_divergent_copy" } else { "tetrasomic_like" };
    }
    if d >= 2.0 * t.dist_split {
        "resolved_lineages"
    } else if d >= t.dist_split {
        "candidate"
    } else {
        "tetrasomic_like"
    }
}

type Reading = (f64, f64, String, Vec<(i64, i64)>, Vec<(i64, i64)>, f64);

fn windowed_reading(ba: Option<&ByAnchor>, group_a: &[String], t: &Thresholds, ibd: Option<(f64, f64)>) -> Option<Reading> {
    let ba = ba?;
    let (thr, min_bp) = (t.window_split, t.min_segment_bp);
    let mut anchors: Vec<&String> = ba.keys().collect();
    anchors.sort();
    let mut reads: Vec<Reading> = Vec::new();
    for anchor in anchors {
        let windows = ba.get(anchor).unwrap();
        let mut masked = BTreeSet::new();
        let track = window_split_track(windows, anchor, group_a, ibd, Some(&mut masked));
        if track.is_empty() {
            continue;
        }
        let n_split = track.iter().filter(|x| x.2 >= thr).count();
        let segs = split_segments(&track, thr, min_bp);
        let span = track.last().unwrap().1 - track[0].0 + 1;
        let covered = segs.iter().map(|(s, e)| e - s + 1).sum::<i64>() as f64 / span as f64;
        let mut ibd_segs = Vec::new();
        if !masked.is_empty() {
            let split_now: HashSet<i64> = track.iter().filter(|x| x.2 >= thr).map(|x| x.0).collect();
            let starts: Vec<i64> = track.iter().map(|x| x.0).collect();
            for (s, e) in split_segments(&window_split_track(windows, anchor, group_a, None, None), thr, min_bp) {
                let inside: Vec<i64> = starts.iter().copied().filter(|w| s <= *w && *w <= e).collect();
                let half = inside.len() as f64 / 2.0;
                if !inside.is_empty()
                    && inside.iter().filter(|w| masked.contains(w)).count() as f64 >= half
                    && (inside.iter().filter(|w| split_now.contains(w)).count() as f64) < half
                {
                    ibd_segs.push((s, e));
                }
            }
        }
        reads.push((covered, n_split as f64 / track.len() as f64, anchor.clone(), segs, ibd_segs, masked.len() as f64 / track.len() as f64));
    }
    if reads.is_empty() {
        return None;
    }
    let frac_med = pynum::median(&reads.iter().map(|r| r.1).collect::<Vec<_>>());
    let ibd_mean = pynum::mean(&reads.iter().map(|r| r.5).collect::<Vec<_>>());
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (&reads[a], &reads[b]);
        x.0.partial_cmp(&y.0).unwrap().then(x.1.partial_cmp(&y.1).unwrap()).then(x.2.cmp(&y.2))
    });
    let m = &reads[order[(reads.len() - 1) / 2]];
    Some((m.0, frac_med, m.2.clone(), m.3.clone(), m.4.clone(), ibd_mean))
}

fn crossing_groupings(ids: &[String], group_a: &[String]) -> Vec<Vec<String>> {
    let mut ids = ids.to_vec();
    ids.sort();
    let small: Vec<String> = if group_a.len() <= ids.len() - group_a.len() {
        group_a.to_vec()
    } else {
        ids.iter().filter(|x| !group_a.contains(x)).cloned().collect()
    };
    if small.len() == 1 {
        return ids.iter().filter(|x| **x != small[0]).map(|x| vec![x.clone()]).collect();
    }
    let ss: BTreeSet<&String> = small.iter().collect();
    let comp: BTreeSet<&String> = ids.iter().filter(|x| !ss.contains(x)).collect();
    let mut out = Vec::new();
    let r = small.len();
    let n = ids.len();
    let mut idx: Vec<usize> = (0..r).collect();
    if r > n {
        return out;
    }
    loop {
        let g: Vec<String> = idx.iter().map(|&i| ids[i].clone()).collect();
        let gs: BTreeSet<&String> = g.iter().collect();
        if gs != ss && gs != comp && g.contains(&ids[0]) {
            out.push(g);
        }
        // next combination (itertools.combinations order)
        let Some(i) = (0..r).rev().find(|&i| idx[i] != i + n - r) else { break };
        idx[i] += 1;
        for j in i + 1..r {
            idx[j] = idx[j - 1] + 1;
        }
    }
    out
}

/// {chrom: "HAP1:0.0-39.8Mb~HAP2|..."} for copies switching between lineages.
pub fn lineage_switches(units: &[(String, i64)], w: &Windowed, min_bp: i64) -> HashMap<i64, String> {
    let mut by_chrom: OMap<i64, Vec<String>> = OMap::new();
    for (id, c) in units {
        by_chrom.entry_or(*c, Vec::new).push(id.clone());
    }
    let mut per_chrom = Vec::new();
    for tracks in w.values() {
        let meds: Vec<f64> = tracks
            .iter()
            .filter(|(_, wins)| !wins.is_empty())
            .map(|(anchor, wins)| {
                let v: Vec<f64> = wins
                    .values()
                    .filter(|(_, d)| d.len() > d.contains_key(anchor) as usize)
                    .map(|(_, d)| py_min(d.iter().filter(|(u, _)| *u != anchor).map(|(_, v)| *v)).unwrap())
                    .collect();
                pynum::median(&v)
            })
            .collect();
        if let Some(m) = py_min(meds) {
            per_chrom.push(m);
        }
    }
    let allelic = if per_chrom.is_empty() { 0.0 } else { pynum::median(&per_chrom) };
    let mut out = HashMap::new();
    let empty = ByAnchor::new();
    for (chrom, ids) in by_chrom.iter() {
        if ids.len() < 3 {
            continue;
        }
        let tracks = w.get(&format!("chr{chrom:02}")).unwrap_or(&empty);
        let mut found = Vec::new();
        let mut sorted_ids = ids.clone();
        sorted_ids.sort();
        for anchor in &sorted_ids {
            let Some(wins) = tracks.get(anchor).filter(|w| !w.is_empty()) else { continue };
            let mut starts: Vec<i64> = wins.keys().copied().collect();
            starts.sort_unstable();
            // (start, end, nearest other copy, {other: distance} in file order)
            let labels: Vec<(i64, i64, Option<String>, OMap<String, f64>)> = starts
                .iter()
                .map(|s| {
                    let (e, d) = wins.get(s).unwrap();
                    let mut others = OMap::new();
                    for (u, v) in d.iter() {
                        if ids.contains(u) && u != anchor {
                            others.insert(u.clone(), *v);
                        }
                    }
                    let mut lab: Option<(&String, f64)> = None;
                    for (u, v) in others.iter() {
                        if lab.is_none_or(|(_, b)| *v < b) {
                            lab = Some((u, *v));
                        }
                    }
                    (*s, *e, lab.map(|x| x.0.clone()), others.clone())
                })
                .collect();
            let span = labels.last().unwrap().1 - labels[0].0 + 1;
            let mut runs_: Vec<(i64, i64, String, usize, usize)> = Vec::new();
            let mut i = 0;
            while i < labels.len() {
                let lab = &labels[i].2;
                let (first, mut last, mut gap, mut j) = (i, i, 0, i + 1);
                while j < labels.len() && gap <= MAX_SWITCH_GAP {
                    if &labels[j].2 == lab {
                        last = j;
                        gap = 0;
                    } else {
                        gap += 1;
                    }
                    j += 1;
                }
                let length = labels[last].1 - labels[first].0 + 1;
                let floor = if SWITCH_MIN_FRAC * span as f64 > min_bp as f64 { SWITCH_MIN_FRAC * span as f64 } else { min_bp as f64 };
                if let Some(l) = lab {
                    if length as f64 >= floor {
                        runs_.push((labels[first].0, labels[last].1, l.clone(), first, last));
                    }
                }
                i = last + 1;
            }
            let contrast = |r: &(i64, i64, String, usize, usize), near: &String, far: &String| -> f64 {
                let v: Vec<f64> = labels[r.3..=r.4]
                    .iter()
                    .filter(|w| w.3.contains_key(near) && w.3.contains_key(far))
                    .map(|w| {
                        let n = *w.3.get(near).unwrap();
                        w.3.get(far).unwrap() / if n > 1e-3 { n } else { 1e-3 }
                    })
                    .collect();
                if v.is_empty() {
                    0.0
                } else {
                    pynum::median(&v)
                }
            };
            let far_level = |r: &(i64, i64, String, usize, usize), far: &String| -> f64 {
                let v: Vec<f64> = labels[r.3..=r.4].iter().filter_map(|w| w.3.get(far).copied()).collect();
                if v.is_empty() {
                    0.0
                } else {
                    pynum::median(&v)
                }
            };
            let switched = runs_.windows(2).any(|p| {
                let (a, b) = (&p[0], &p[1]);
                let (fa, fb) = (far_level(a, &b.2), far_level(b, &a.2));
                a.2 != b.2 && contrast(a, &a.2, &b.2) >= SWITCH_CONTRAST && contrast(b, &b.2, &a.2) >= SWITCH_CONTRAST && (if fb < fa { fb } else { fa }) >= SWITCH_LINEAGE_LEVEL * allelic
            });
            if switched {
                found.push(format!(
                    "{}:{}",
                    anchor.split('_').next().unwrap(),
                    runs_.iter().map(|(s, e, l, _, _)| format!("{}-{}Mb~{}", fmt_f(*s as f64 / 1e6, 1), fmt_f(*e as f64 / 1e6, 1), l.split('_').next().unwrap())).collect::<Vec<_>>().join(";")
                ));
            }
        }
        if !found.is_empty() {
            out.insert(*chrom, found.join("|"));
        }
    }
    out
}

fn quantile(values: &[f64], q: f64) -> f64 {
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if v.is_empty() {
        0.0
    } else {
        v[(q * (v.len() - 1) as f64) as usize]
    }
}

pub fn format_segments(hap: &str, segs: &[(i64, i64)]) -> String {
    segs.iter().map(|(s, e)| format!("{hap}:{}-{}Mb", fmt_f(*s as f64 / 1e6, 1), fmt_f(*e as f64 / 1e6, 1))).collect::<Vec<_>>().join(";")
}

#[derive(Clone, Debug, Default)]
pub struct LinRow {
    pub n_copies: usize,
    pub group_a: String,
    pub group_b: String,
    pub dist_split: Option<f64>,
    pub te_contrast: Option<f64>,
    pub window_split_frac: Option<f64>,
    pub extent: String,
    pub extent_raw: String,
    pub segments: String,
    pub balanced: bool,
    pub covered: Option<f64>,
    pub own_null: Option<f64>,
    pub ibd_segments: String,
    pub ibd_window_frac: Option<f64>,
    pub dist_split_ibd: Option<f64>,
    pub te_contrast_ibd: Option<f64>,
    pub window_null: Option<f64>,
}

pub fn chromosome_lineages(units: &[(String, i64)], dist: &Dist, w: &Windowed, te_fractions: &HashMap<String, (f64, f64)>, t: &Thresholds, ibd: Option<(f64, f64)>, te_groups: &HashMap<String, Vec<String>>) -> BTreeMap<i64, LinRow> {
    let mut by_chrom: BTreeMap<i64, Vec<String>> = BTreeMap::new();
    for (id, c) in units {
        by_chrom.entry(*c).or_default().push(id.clone());
    }
    let (mut rows, mut null) = (BTreeMap::new(), Vec::new());
    for (chrom, ids) in &by_chrom {
        let label = format!("chr{chrom:02}");
        let mut row = LinRow { n_copies: ids.len(), te_contrast: te_fractions.get(&label).map(|&(fw, fc)| te_contrast(fw, fc)), ..Default::default() };
        if let Some((ga, gb, balanced, ratio)) = split_lineages(ids, dist) {
            row.group_a = ga.join(",");
            row.group_b = gb.join(",");
            row.balanced = balanced;
            row.dist_split = ratio;
            let ba = w.get(&label);
            if let Some((covered, frac, anchor, segs, ibd_segs, ibd_frac)) = windowed_reading(ba, &ga, t, ibd) {
                let alts: Vec<f64> = crossing_groupings(ids, &ga).iter().filter_map(|g| windowed_reading(ba, g, t, ibd)).map(|a| a.0).collect();
                null.extend(alts.iter().copied());
                row.window_split_frac = Some(frac);
                row.covered = Some(covered);
                row.own_null = Some(alts.iter().copied().fold(None, |acc: Option<f64>, x| match acc {
                    Some(a) if x <= a => Some(a),
                    _ => Some(x),
                }).unwrap_or(0.0));
                row.extent_raw = if covered >= 0.5 { "whole" } else if !segs.is_empty() { "regional" } else { "none" }.to_string();
                let hap = anchor.split('_').next().unwrap();
                row.segments = format_segments(hap, &segs);
                row.ibd_segments = format_segments(hap, &ibd_segs);
                row.ibd_window_frac = ibd.map(|_| ibd_frac);
                if let (Some(ibd), Some(r)) = (ibd, ratio) {
                    if ibd_frac != 0.0 {
                        row.dist_split_ibd = Some(ibd_corrected_split(r, ba, &ga, ibd));
                        if let Some(&fr) = te_fractions.get(&label) {
                            let g = te_groups.get(&label).cloned().unwrap_or_else(|| ga.clone());
                            row.te_contrast_ibd = Some(ibd_corrected_te_contrast(fr, ba, &g, ibd));
                        }
                    }
                }
            }
        }
        rows.insert(*chrom, row);
    }
    let q = quantile(&null, WINDOW_NULL_QUANTILE);
    for row in rows.values_mut() {
        row.window_null = Some(q);
        let Some(c) = row.covered else { continue };
        let passes = c > q && c > row.own_null.unwrap();
        row.extent = if passes { row.extent_raw.clone() } else { "none".to_string() };
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_groupings_like_python() {
        let ids: Vec<String> = ["d", "a", "c", "b"].iter().map(|s| s.to_string()).collect();
        // lineages.crossing_groupings(['d','a','c','b'], ['a','b']) == [['a','c'], ['a','d']]
        assert_eq!(crossing_groupings(&ids, &["a".into(), "b".into()]), vec![vec!["a".to_string(), "c".into()], vec!["a".to_string(), "d".into()]]);
        assert_eq!(crossing_groupings(&ids, &["c".into()]), vec![vec!["a".to_string()], vec!["b".into()], vec!["d".into()]]);
    }
}

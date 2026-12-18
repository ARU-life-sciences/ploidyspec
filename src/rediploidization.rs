//! `rediploidization`: chromosome fusions, lineage structure per chromosome,
//! ancient pairing and residual tetrasomy, combined per chromosome
//! (rediploidization/). A port of ploidyspec/rediploidization.py, fusions.py
//! and fusion_profile.py; lineages, IBD and residual tetrasomy are in
//! redip_lineages.rs and residual.rs. Figures are drawn by the Python version.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::{bail, Result};

use crate::kmers::{build_one, chrom_fasta_path, ktab_prefix_path, load_sequences, Sources, UnitRow};
use crate::log;
use crate::omap::OMap;
use crate::pycsv;
use crate::pynum::{self, fmt_f};
use crate::redip_lineages::{self as lin, Thresholds};
use crate::residual;
use crate::subgenome_report::load_whole_chrom_distances;
use crate::windowed::{containment_distance, make_windows, mmkt_windows};

const MIN_FRAC_OF_TOP: f64 = 0.25;
const PARTITION_MIN_GROUP_FRAC: f64 = 0.25;
const ARM_FRAC: f64 = 0.2;
pub const FUSION_FIELDS: [&str; 16] = [
    "scaffold", "hap", "length", "origin", "components", "containment", "sibling_excess", "lineage_divergence", "max_z", "status",
    "junction_mb", "junction_agreement", "near_junction_div", "arm_end_div", "junction_gradient", "fused_within_div",
];
const PROFILE_FIELDS: [&str; 6] = ["scaffold", "win_start", "win_end", "component", "d_unfused", "d_fused"];

/// A unit (chrom as a number) with its sequences.tsv row.
struct RUnit {
    row: UnitRow,
    id: String,
    hap: String,
    chrom: i64,
    length: i64,
}

type Counts = HashMap<(String, String), (u64, u64, u64, usize)>;
type Row = HashMap<&'static str, String>;

fn f_or_empty(v: Option<f64>, nd: usize) -> String {
    v.map_or(String::new(), |x| fmt_f(x, nd))
}

// ---------- fusions ----------

fn robust_background(values: &[f64]) -> (f64, f64) {
    let med = pynum::median(values);
    let mad = pynum::median(&values.iter().map(|v| (v - med).abs()).collect::<Vec<_>>()) * 1.4826;
    (med, if 1e-3 > mad { 1e-3 } else { mad })
}

/// [(chrom, containment, z)], strongest first (stable).
fn containment_components(containments: &OMap<i64, f64>, bg: (f64, f64), z_min: f64) -> Vec<(i64, f64, f64)> {
    let (med, mad) = bg;
    let top = containments.values().copied().fold(None, |a: Option<f64>, x| match a {
        Some(t) if x <= t => Some(t),
        _ => Some(x),
    }).unwrap_or(0.0);
    let mut hits: Vec<(i64, f64, f64)> = containments
        .iter()
        .filter_map(|(c, &v)| {
            let z = (v - med) / mad;
            (z >= z_min && v >= 2.0 * med && v >= MIN_FRAC_OF_TOP * top).then_some((*c, v, z))
        })
        .collect();
    hits.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    hits
}

fn load_pair_counts(outdir: &Path) -> Result<Counts> {
    let mut out = Counts::new();
    for r in pycsv::dict_rows(&fs::read_to_string(outdir.join("matrix").join("whole_chrom_pairs.tsv"))?) {
        let (s, na, nb): (u64, u64, u64) = (r["shared"].parse()?, r["kmers_a"].parse()?, r["kmers_b"].parse()?);
        let k: usize = r["chosen_k"].parse()?;
        out.insert((r["unit_a"].clone(), r["unit_b"].clone()), (s, na, nb, k));
        out.insert((r["unit_b"].clone(), r["unit_a"].clone()), (s, nb, na, k));
    }
    Ok(out)
}

fn haps_by_chrom(units: &[RUnit]) -> HashMap<i64, HashSet<String>> {
    let mut out: HashMap<i64, HashSet<String>> = HashMap::new();
    for u in units {
        out.entry(u.chrom).or_default().insert(u.hap.clone());
    }
    out
}

fn lineage_divergence(c: f64, k: usize) -> f64 {
    if c > 0.0 {
        -c.ln() / k as f64
    } else {
        f64::INFINITY
    }
}

#[allow(clippy::too_many_arguments)]
fn fusion_row(scaffold: &str, hap: &str, length: i64, origin: &str, own: Option<i64>, hits: &[(i64, f64, f64)], chrom_haps: &HashMap<i64, HashSet<String>>, k: usize) -> Row {
    let mut comps: Vec<i64> = hits.iter().map(|h| h.0).collect();
    if let Some(o) = own {
        if !comps.contains(&o) {
            comps.insert(0, o);
        }
    }
    let partners: Vec<i64> = comps.iter().copied().filter(|c| Some(*c) != own).collect();
    let status = if comps.len() < 2 {
        "no_fusion_signal"
    } else if !hap.is_empty() && partners.iter().all(|c| !chrom_haps.get(c).is_some_and(|h| h.contains(hap))) {
        "fusion"
    } else {
        "candidate_partner_present"
    };
    let mut sorted = comps.clone();
    sorted.sort_unstable();
    let max_z = hits.iter().map(|h| h.2).fold(None, |a: Option<f64>, z| match a {
        Some(m) if z <= m => Some(m),
        _ => Some(z),
    }).unwrap_or(0.0);
    let mut r = Row::new();
    r.insert("scaffold", scaffold.to_string());
    r.insert("hap", hap.to_string());
    r.insert("length", length.to_string());
    r.insert("origin", origin.to_string());
    r.insert("components", sorted.iter().map(|c| format!("chr{c:02}")).collect::<Vec<_>>().join("+"));
    r.insert("containment", hits.iter().map(|(c, v, _)| format!("chr{c:02}:{}", fmt_f(*v, 3))).collect::<Vec<_>>().join(","));
    r.insert("lineage_divergence", hits.iter().map(|(c, v, _)| format!("chr{c:02}:{}", fmt_f(lineage_divergence(*v, k), 4))).collect::<Vec<_>>().join(","));
    r.insert("max_z", fmt_f(max_z, 1));
    r.insert("status", status.to_string());
    r
}

fn own_fraction(counts: &Counts, a: &str, b: &str) -> f64 {
    let (s, na, _, _) = counts[&(a.to_string(), b.to_string())];
    s as f64 / na.max(1) as f64
}

fn sibling_excess(units: &[RUnit], counts: &Counts, u: &RUnit, partner_chrom: i64) -> Option<f64> {
    let partners: Vec<&str> = units.iter().filter(|v| v.chrom == partner_chrom).map(|v| v.id.as_str()).collect();
    let best = |a: &str| -> Option<f64> {
        partners
            .iter()
            .filter(|p| counts.contains_key(&(a.to_string(), p.to_string())))
            .map(|p| own_fraction(counts, a, p))
            .fold(None, |acc, x| match acc {
                Some(m) if x <= m => Some(m),
                _ => Some(x),
            })
    };
    let sibs: Vec<f64> = units.iter().filter(|v| v.chrom == u.chrom && v.id != u.id).filter_map(|v| best(&v.id)).collect();
    let own = best(&u.id)?;
    if sibs.is_empty() {
        return None;
    }
    let m = sibs.iter().copied().fold(f64::INFINITY, |a, x| if x < a { x } else { a });
    Some(own / if 1e-9 > m { 1e-9 } else { m })
}

fn detect_placed_fusions(units: &[RUnit], counts: &Counts, t: &Thresholds) -> Vec<Row> {
    // long copies: >= long_ratio x the median length of their siblings
    let mut by_chrom: OMap<i64, Vec<usize>> = OMap::new();
    for (i, u) in units.iter().enumerate() {
        by_chrom.entry_or(u.chrom, Vec::new).push(i);
    }
    let mut long_units: Vec<usize> = Vec::new();
    for copies in by_chrom.values() {
        for &i in copies {
            let sibs: Vec<f64> = copies.iter().filter(|&&j| units[j].id != units[i].id).map(|&j| units[j].length as f64).collect();
            if !sibs.is_empty() && units[i].length as f64 >= t.long_ratio * pynum::median(&sibs) {
                long_units.push(i);
            }
        }
    }
    if long_units.is_empty() {
        return Vec::new();
    }
    let exclude: HashSet<&str> = long_units.iter().map(|&i| units[i].id.as_str()).collect();
    let ids: Vec<&RUnit> = units.iter().filter(|u| !exclude.contains(u.id.as_str())).collect();
    let mut bg = Vec::new();
    for (i, a) in ids.iter().enumerate() {
        for b in &ids[i + 1..] {
            if a.chrom == b.chrom {
                continue;
            }
            if let Some(&(s, na, nb, _)) = counts.get(&(a.id.clone(), b.id.clone())) {
                bg.push(s as f64 / na.min(nb).max(1) as f64);
            }
        }
    }
    if bg.len() < 10 {
        return Vec::new();
    }
    let background = robust_background(&bg);
    let chrom_haps = haps_by_chrom(units);
    let k = counts.values().map(|c| c.3).max().unwrap();
    let mut rows = Vec::new();
    for &ui in &long_units {
        let u = &units[ui];
        let mut best: OMap<i64, f64> = OMap::new();
        for v in units {
            if v.chrom == u.chrom {
                continue;
            }
            let Some(&(s, nv, _, _)) = counts.get(&(v.id.clone(), u.id.clone())) else { continue };
            let c = s as f64 / nv.max(1) as f64;
            let cur = best.get(&v.chrom).copied().unwrap_or(0.0);
            best.insert(v.chrom, if c > cur { c } else { cur });
        }
        let hits = containment_components(&best, background, t.containment_z);
        let excess: HashMap<i64, Option<f64>> = hits.iter().map(|h| (h.0, sibling_excess(units, counts, u, h.0))).collect();
        let kept: Vec<(i64, f64, f64)> = hits.iter().copied().filter(|h| excess[&h.0].is_none_or(|e| e >= t.sibling_excess)).collect();
        let mut row = fusion_row(&u.id, &u.hap, u.length, "placed_long_copy", Some(u.chrom), &kept, &chrom_haps, k);
        row.insert("sibling_excess", hits.iter().filter_map(|h| excess[&h.0].map(|e| format!("chr{:02}:{}", h.0, fmt_f(e, 2)))).collect::<Vec<_>>().join(","));
        rows.push(row);
    }
    rows
}

/// Unplaced sequences long enough to be whole (possibly fused) chromosomes.
fn orphan_candidates(outdir: &Path, units: &[RUnit], min_len: i64, frac: f64) -> Vec<UnitRow> {
    let Ok(text) = fs::read_to_string(outdir.join("unplaced.tsv")) else { return Vec::new() };
    let median = pynum::median(&units.iter().map(|u| u.length as f64).collect::<Vec<_>>());
    let cutoff = if frac * median > min_len as f64 { frac * median } else { min_len as f64 };
    let mut hap_of_source: HashMap<&str, BTreeSet<&str>> = HashMap::new();
    for u in units {
        hap_of_source.entry(u.row["source"].as_str()).or_default().insert(u.hap.as_str());
    }
    let re = fancy_regex::Regex::new(r"[^A-Za-z0-9]+").unwrap();
    let mut out = Vec::new();
    for r in pycsv::dict_rows(&text) {
        let len: i64 = r["length"].parse().unwrap();
        if r["reason"] == "below-min-len" || (len as f64) < cutoff {
            continue;
        }
        let haps = hap_of_source.get(r["source"].as_str());
        let mut o = UnitRow::new();
        o.insert("unit_id".into(), format!("ORPHAN_{}", re.replace_all(&r["seq_id"], "_").trim_matches('_')));
        o.insert("seq_id".into(), r["seq_id"].clone());
        o.insert("source".into(), r["source"].clone());
        o.insert("length".into(), r["length"].clone());
        o.insert("hap".into(), haps.filter(|h| h.len() == 1).map_or(String::new(), |h| h.iter().next().unwrap().to_string()));
        out.push(o);
    }
    out
}

/// {chrom: best containment of its copies in the orphan}, cached in
/// rediploidization/orphan_containment.tsv.
fn orphan_containments(outdir: &Path, orphan: &UnitRow, units: &[RUnit], k: usize, threads: usize, sources: &mut Sources) -> Result<OMap<i64, f64>> {
    let rdir = outdir.join("rediploidization");
    fs::create_dir_all(&rdir)?;
    let cache = rdir.join("orphan_containment.tsv");
    let mut per_unit: OMap<String, f64> = OMap::new();
    if let Ok(text) = fs::read_to_string(&cache) {
        for r in pycsv::dict_rows(&text) {
            if r["orphan"] == orphan["unit_id"] {
                per_unit.insert(r["unit_id"].clone(), r["containment"].parse()?);
            }
        }
    }
    if per_unit.is_empty() {
        build_one(sources, orphan, k, outdir, threads)?;
        for u in units {
            build_one(sources, &u.row, k, outdir, threads)?;
        }
        let o_table = mmkt::Table::open(ktab_prefix_path(outdir, &orphan["unit_id"], k))?;
        for batch in units.chunks(7) {
            let mut tables = vec![o_table.clone()];
            for u in batch {
                tables.push(mmkt::Table::open(ktab_prefix_path(outdir, &u.id, k))?);
            }
            let s = mmkt::shared::shared(&tables, &mmkt::shared::SharedOptions { threads, ..Default::default() })?;
            for (j, u) in batch.iter().enumerate() {
                per_unit.insert(u.id.clone(), s.shared(0, j + 1) as f64 / s.kmers(j + 1).max(1) as f64);
            }
        }
        let mut text = if cache.exists() { String::new() } else { pycsv::row(&["orphan", "unit_id", "k", "containment"]) };
        let mut sorted: Vec<(&String, &f64)> = per_unit.iter().collect();
        sorted.sort_by(|a, b| a.0.cmp(b.0));
        for (uid, c) in sorted {
            text.push_str(&pycsv::row(&[orphan["unit_id"].clone(), uid.clone(), k.to_string(), fmt_f(*c, 6)]));
        }
        use std::io::Write;
        fs::OpenOptions::new().create(true).append(true).open(&cache)?.write_all(text.as_bytes())?;
    }
    let chrom_of: HashMap<&str, i64> = units.iter().map(|u| (u.id.as_str(), u.chrom)).collect();
    let mut best: OMap<i64, f64> = OMap::new();
    for (uid, c) in per_unit.iter() {
        if let Some(&ch) = chrom_of.get(uid.as_str()) {
            let cur = best.get(&ch).copied().unwrap_or(0.0);
            best.insert(ch, if *c > cur { *c } else { cur });
        }
    }
    Ok(best)
}

// ---------- fusion profiles ----------

/// Index where labels[..i] are mostly one component and labels[i..] the other.
fn junction(labels: &[i64]) -> Option<(usize, i64, i64, f64)> {
    let comps: BTreeSet<i64> = labels.iter().copied().collect();
    if comps.len() < 2 || labels.len() < 4 {
        return None;
    }
    let mut best: Option<(usize, i64, i64, usize)> = None;
    for &a in &comps {
        for &b in &comps {
            if a == b {
                continue;
            }
            for i in 1..labels.len() {
                let agree = labels[..i].iter().filter(|&&c| c == a).count() + labels[i..].iter().filter(|&&c| c == b).count();
                if best.is_none_or(|x| agree > x.3) {
                    best = Some((i, a, b, agree));
                }
            }
        }
    }
    best.map(|(i, a, b, agree)| (i, a, b, agree as f64 / labels.len() as f64))
}

/// Window rows (scaffold, start, end, component, d_unfused, d_fused) and the summary.
#[allow(clippy::type_complexity)]
fn profile_fusion(outdir: &Path, fused: &UnitRow, unfused: &[&RUnit], sibs: &[UnitRow], t: &Thresholds, threads: usize, sources: &mut Sources) -> Result<(Vec<(String, i64, i64, String, f64, Option<f64>)>, Vec<(&'static str, String)>)> {
    let k = t.window_k;
    build_one(sources, fused, k, outdir, threads)?;
    for u in unfused {
        build_one(sources, &u.row, k, outdir, threads)?;
    }
    for u in sibs {
        build_one(sources, u, k, outdir, threads)?;
    }
    let targets: Vec<String> = unfused.iter().map(|u| u.id.clone()).chain(sibs.iter().map(|u| u["unit_id"].clone())).collect();
    let len: i64 = fused["length"].parse()?;
    let windows = make_windows(len - k as i64 + 1, t.window as i64, t.window as i64);
    let prefixes: Vec<std::path::PathBuf> = std::iter::once(fused["unit_id"].clone()).chain(targets.iter().cloned()).map(|id| ktab_prefix_path(outdir, &id, k)).collect();
    let res = mmkt_windows(&chrom_fasta_path(outdir, &fused["unit_id"]), &prefixes, t.window, t.window, 0, 1)?;
    for w in &windows {
        if !res.contains_key(w) {
            bail!("mmkt windows gave no window {w:?} for {}", fused["unit_id"]);
        }
    }
    // {target: {start: (end, distance)}} in target order
    let mut by_target: OMap<String, HashMap<i64, (i64, f64)>> = OMap::new();
    for (ti, tid) in targets.iter().enumerate() {
        let m: HashMap<i64, (i64, f64)> = windows
            .iter()
            .filter(|w| res[w][0] > 0)
            .map(|&(s, e)| (s, (e, containment_distance(res[&(s, e)][ti + 1], res[&(s, e)][0], k).1)))
            .collect();
        by_target.insert(tid.clone(), m);
    }
    let chrom_of: HashMap<&str, i64> = unfused.iter().map(|u| (u.id.as_str(), u.chrom)).collect();
    let starts: BTreeSet<i64> = by_target.values().flat_map(|m| m.keys().copied()).collect();
    let scaffold = if fused["unit_id"].starts_with("ORPHAN_") { fused["seq_id"].clone() } else { fused["unit_id"].clone() };
    let mut rows = Vec::new();
    for s in starts {
        let mut per_comp: OMap<i64, f64> = OMap::new();
        for (tid, track) in by_target.iter() {
            if let (Some(&c), Some(&(_, d))) = (chrom_of.get(tid.as_str()), track.get(&s)) {
                let cur = per_comp.get(&c).copied().unwrap_or(1.0);
                per_comp.insert(c, if d < cur { d } else { cur });
            }
        }
        if per_comp.is_empty() {
            continue;
        }
        let mut comp: Option<(i64, f64)> = None;
        for (c, v) in per_comp.iter() {
            if comp.is_none_or(|(_, b)| *v < b) {
                comp = Some((*c, *v));
            }
        }
        let (comp, dun) = comp.unwrap();
        let d_f: Vec<f64> = sibs.iter().filter_map(|u| by_target.get(&u["unit_id"]).and_then(|m| m.get(&s)).map(|x| x.1)).collect();
        let end = by_target.values().find_map(|m| m.get(&s).map(|x| x.0)).unwrap();
        let dfmin = d_f.iter().copied().fold(None, |a: Option<f64>, x| match a {
            Some(m) if x >= m => Some(m),
            _ => Some(x),
        });
        rows.push((scaffold.clone(), s, end, format!("chr{comp:02}"), dun, dfmin));
    }
    let mut summary: Vec<(&'static str, String)> = ["junction_mb", "junction_agreement", "near_junction_div", "arm_end_div", "junction_gradient", "fused_within_div"]
        .iter()
        .map(|k| (*k, String::new()))
        .collect();
    let labels: Vec<i64> = rows.iter().map(|r| r.3[3..].parse().unwrap()).collect();
    if let Some((i, _, _, agree)) = junction(&labels) {
        let (left, right) = (&rows[..i], &rows[i..]);
        let n_l = 1.max((ARM_FRAC * left.len() as f64) as usize);
        let n_r = 1.max((ARM_FRAC * right.len() as f64) as usize);
        let near: Vec<f64> = left[left.len() - n_l..].iter().chain(&right[..n_r]).map(|r| r.4).collect();
        let far: Vec<f64> = left[..n_l].iter().chain(&right[right.len() - n_r..]).map(|r| r.4).collect();
        let (near_m, far_m) = (pynum::median(&near), pynum::median(&far));
        let within: Vec<f64> = rows.iter().filter_map(|r| r.5).collect();
        summary = vec![
            ("junction_mb", fmt_f(rows[i].1 as f64 / 1e6, 1)),
            ("junction_agreement", fmt_f(agree, 2)),
            ("near_junction_div", fmt_f(near_m, 4)),
            ("arm_end_div", fmt_f(far_m, 4)),
            ("junction_gradient", if far_m > 0.0 { fmt_f(near_m / far_m, 2) } else { String::new() }),
            ("fused_within_div", if within.is_empty() { String::new() } else { fmt_f(pynum::median(&within), 4) }),
        ];
    }
    Ok((rows, summary))
}

// ---------- ancient pairing ----------

fn load_ancient_pairs(outdir: &Path) -> HashMap<i64, (i64, Option<f64>)> {
    let Ok(text) = fs::read_to_string(outdir.join("homeologs").join("ploidy_ancestry_summary.tsv")) else { return HashMap::new() };
    pycsv::dict_rows(&text)
        .into_iter()
        .filter(|r| !r.get("homeolog_partner").is_none_or(|p| p.is_empty()))
        .map(|r| {
            let ratio = r.get("distance_ratio").filter(|v| !v.is_empty()).map(|v| v.parse().unwrap());
            (r["chrom"].replace("chr", "").parse().unwrap(), (r["homeolog_partner"].replace("chr", "").parse().unwrap(), ratio))
        })
        .collect()
}

fn load_chrom_distances(outdir: &Path) -> HashMap<(i64, i64), f64> {
    let mut out = HashMap::new();
    let Ok(text) = fs::read_to_string(outdir.join("homeologs").join("homeolog_candidates_ranked.tsv")) else { return out };
    for r in pycsv::dict_rows(&text) {
        let (a, b): (i64, i64) = (r["chrom_a"].replace("chr", "").parse().unwrap(), r["chrom_b"].replace("chr", "").parse().unwrap());
        let v = r.get("adjusted_distance").filter(|v| !v.is_empty()).unwrap_or(&r["distance"]).parse().unwrap();
        out.insert((a, b), v);
        out.insert((b, a), v);
    }
    out
}

fn reciprocal_matches(ga: &[i64], gb: &[i64], cdist: &HashMap<(i64, i64), f64>) -> HashMap<i64, i64> {
    let nearest = |c: i64, others: &[i64]| -> Option<i64> {
        let mut best: Option<(f64, i64)> = None;
        for &o in others {
            if let Some(&d) = cdist.get(&(c, o)) {
                if best.is_none_or(|(bd, bo)| d < bd || (d == bd && o < bo)) {
                    best = Some((d, o));
                }
            }
        }
        best.map(|x| x.1)
    };
    let mut out = HashMap::new();
    for &a in ga {
        if let Some(b) = nearest(a, gb) {
            if nearest(b, ga) == Some(a) {
                out.insert(a, b);
                out.insert(b, a);
            }
        }
    }
    out
}

fn load_partition_pairs(outdir: &Path, z_min: f64) -> (HashMap<i64, i64>, Option<f64>) {
    let Ok(text) = fs::read_to_string(outdir.join("structure").join("genome_partition.tsv")) else { return (HashMap::new(), None) };
    let Some(row) = pycsv::dict_rows(&text).into_iter().find(|r| r["k"] == "2") else { return (HashMap::new(), None) };
    let z: f64 = row["z_score"].parse().unwrap();
    if z < z_min {
        return (HashMap::new(), None);
    }
    let groups: Vec<Vec<i64>> = row["groups"].split('|').map(|g| g.split(',').map(|c| c.trim().replace("chr", "").parse().unwrap()).collect()).collect();
    let total: usize = groups.iter().map(|g| g.len()).sum();
    if groups.len() != 2 || (groups.iter().map(|g| g.len()).min().unwrap() as f64) < PARTITION_MIN_GROUP_FRAC * total as f64 {
        return (HashMap::new(), None);
    }
    (reciprocal_matches(&groups[0], &groups[1], &load_chrom_distances(outdir)), Some(z))
}

fn load_block_partners(outdir: &Path) -> HashMap<i64, String> {
    let Ok(text) = fs::read_to_string(outdir.join("homeologs").join("homeolog_blocks.tsv")) else { return HashMap::new() };
    let mut bp: OMap<i64, OMap<String, i64>> = OMap::new();
    for r in pycsv::dict_rows(&text) {
        let m = bp.entry_or(r["chrom"][3..].parse().unwrap(), OMap::new);
        let cur = m.get(&r["partner"]).copied().unwrap_or(0);
        m.insert(r["partner"].clone(), cur + r["length"].parse::<i64>().unwrap());
    }
    bp.iter()
        .map(|(c, d)| {
            let mut v: Vec<(&String, &i64)> = d.iter().collect();
            v.sort_by(|a, b| b.1.cmp(a.1)); // sorted by -bp, stable
            (*c, v.iter().map(|(p, x)| format!("{p}:{}Mb", fmt_f(**x as f64 / 1e6, 1))).collect::<Vec<_>>().join(","))
        })
        .collect()
}

fn write_rows(path: &Path, fields: &[&str], rows: &[Row]) -> Result<()> {
    let mut text = pycsv::row(fields);
    for r in rows {
        text.push_str(&pycsv::row(&fields.iter().map(|f| r.get(f).cloned().unwrap_or_default()).collect::<Vec<_>>()));
    }
    fs::write(path, text)?;
    Ok(())
}

// ---------- the stage ----------

pub fn rediploidization(outdir: &Path, k_values: &[usize], min_len: i64, t: &Thresholds, threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    let pairs_tsv = outdir.join("matrix").join("whole_chrom_pairs.tsv");
    if !seq_tsv.exists() || !pairs_tsv.exists() {
        bail!("need sequences.tsv and {} -- run `prepare`, `kmers`, `matrix` first", pairs_tsv.display());
    }
    let units: Vec<RUnit> = load_sequences(&seq_tsv)?
        .into_iter()
        .map(|r| RUnit { id: r["unit_id"].clone(), hap: r["hap"].clone(), chrom: r["chrom"].trim().parse().unwrap(), length: r["length"].trim().parse().unwrap(), row: r })
        .collect();
    let counts = load_pair_counts(outdir)?;
    let dist = load_whole_chrom_distances(outdir);
    let mut sources = Sources::default();

    log("rediploidization: fusion detection (placed long copies)");
    let mut fusions = detect_placed_fusions(&units, &counts, t);
    let orphans = orphan_candidates(outdir, &units, min_len, t.orphan_min_frac);
    if !orphans.is_empty() {
        let k = counts.values().map(|c| c.3).max().unwrap_or(*k_values.iter().max().unwrap());
        log(&format!("rediploidization: {} unplaced chromosome-length scaffold(s), k={k}", orphans.len()));
        let chrom_haps = haps_by_chrom(&units);
        for o in &orphans {
            log(&format!(
                "  orphan scaffold {} ({} Mb): k-mer containment vs {} copies",
                o["seq_id"],
                fmt_f(o["length"].parse::<f64>()? / 1e6, 1),
                units.len()
            ));
            let best = orphan_containments(outdir, o, &units, k, threads, &mut sources)?;
            if best.len() < 3 {
                continue;
            }
            let hits = lin_free_components(&best, t.containment_z);
            fusions.push(fusion_row(&o["seq_id"], &o["hap"], o["length"].parse()?, "unplaced_scaffold", None, &hits, &chrom_haps, k));
        }
    }
    let n_tested = fusions.len();
    fusions.retain(|f| f["status"] != "no_fusion_signal");
    log(&format!("rediploidization: {n_tested} long/unplaced scaffold(s) tested, {} with fusion signal", fusions.len()));

    let mut profile_rows = Vec::new();
    if fusions.iter().any(|f| f["status"] == "fusion") {
        let by_id: HashMap<&str, &RUnit> = units.iter().map(|u| (u.id.as_str(), u)).collect();
        let by_seq: HashMap<&str, &UnitRow> = orphans.iter().map(|o| (o["seq_id"].as_str(), o)).collect();
        let mut fused_units: OMap<String, UnitRow> = OMap::new();
        for f in fusions.iter().filter(|f| f["status"] == "fusion") {
            let s = f["scaffold"].as_str();
            if let Some(u) = by_id.get(s).map(|u| u.row.clone()).or_else(|| by_seq.get(s).map(|o| (*o).clone())) {
                fused_units.insert(s.to_string(), u);
            }
        }
        log("rediploidization: divergence along fused chromosomes");
        let fused_ids: HashSet<String> = fused_units.values().map(|u| u["unit_id"].clone()).collect();
        let confirmed: Vec<usize> = (0..fusions.len()).filter(|&i| fusions[i]["status"] == "fusion" && fused_units.contains_key(&fusions[i]["scaffold"])).collect();
        for &fi in &confirmed {
            let comps: Vec<i64> = fusions[fi]["components"].split('+').map(|c| c[3..].parse().unwrap()).collect();
            let fused = fused_units.get(&fusions[fi]["scaffold"]).unwrap().clone();
            let unfused: Vec<&RUnit> = units.iter().filter(|u| comps.contains(&u.chrom) && !fused_ids.contains(&u.id)).collect();
            let sibs: Vec<UnitRow> = confirmed
                .iter()
                .filter(|&&g| g != fi && fusions[g]["components"] == fusions[fi]["components"])
                .map(|&g| fused_units.get(&fusions[g]["scaffold"]).unwrap().clone())
                .collect();
            if unfused.is_empty() {
                continue;
            }
            log(&format!(
                "  fusion profile: {} ({}) against {} unfused and {} fused cop(ies)",
                fusions[fi]["scaffold"],
                fusions[fi]["components"],
                unfused.len(),
                sibs.len()
            ));
            let (rows, summary) = profile_fusion(outdir, &fused, &unfused, &sibs, t, threads, &mut sources)?;
            for (k, v) in summary {
                fusions[fi].insert(k, v);
            }
            profile_rows.extend(rows);
        }
    }

    let mut fused_in: BTreeMap<i64, BTreeMap<i64, BTreeSet<String>>> = BTreeMap::new();
    for f in fusions.iter().filter(|f| f["status"] == "fusion") {
        let comps: Vec<i64> = f["components"].split('+').map(|c| c[3..].parse().unwrap()).collect();
        for &c in &comps {
            for &p in &comps {
                if p != c {
                    fused_in.entry(c).or_default().entry(p).or_default().insert(f["hap"].clone());
                }
            }
        }
    }

    log("rediploidization: lineage structure per chromosome");
    let windowed = lin::load_windowed(outdir);
    let ibd = lin::ibd_cut_for(&windowed, t.ibd_ratio);
    let ibd_cut = ibd.map(|x| x.0);
    let ibd_min_bp = (lin::IBD_MIN_SEGMENT_FRAC * t.min_segment_bp as f64) as i64;
    let tracts = lin::ibd_tracts(&windowed, ibd_cut, ibd_min_bp);
    if let Some((cut, level)) = ibd {
        log(&format!(
            "rediploidization: IBD below {} (k-mer distance; allelic level {}); {} near-identical copy tract(s) >= {} Mb",
            fmt_f(cut, 5),
            fmt_f(level, 5),
            tracts.len(),
            pynum::fmt_g(ibd_min_bp as f64 / 1e6, 6)
        ));
    }
    let id_chrom: Vec<(String, i64)> = units.iter().map(|u| (u.id.clone(), u.chrom)).collect();
    let lineages = lin::chromosome_lineages(&id_chrom, &dist, &windowed, &lin::load_te_fractions(outdir), t, ibd, &lin::load_te_groups(outdir));
    let switches = lin::lineage_switches(&id_chrom, &windowed, t.min_segment_bp);
    if !switches.is_empty() {
        log(&format!("rediploidization: lineage switches along {} chromosome(s)", switches.len()));
    }
    let ancient = load_ancient_pairs(outdir);
    let (mut partition, mut partition_z) = (HashMap::new(), None);
    if ancient.is_empty() {
        (partition, partition_z) = load_partition_pairs(outdir, t.partition_z);
        if !partition.is_empty() {
            log(&format!(
                "rediploidization: no homeolog pairs; pooling {} chromosomes by reciprocal match across the k=2 genome partition (z={})",
                partition.len(),
                fmt_f(partition_z.unwrap(), 1)
            ));
        }
    }
    let all_haps: BTreeSet<&str> = units.iter().map(|u| u.hap.as_str()).collect();
    let chrom_haps = haps_by_chrom(&units);
    let chrom_of: HashMap<String, i64> = units.iter().map(|u| (u.id.clone(), u.chrom)).collect();
    let (residual_rows, residual, residual_null) = residual::residual_tetrasomy(outdir, &chrom_of, t);
    if !residual.is_empty() {
        log(&format!(
            "rediploidization: residual tetrasomy in {} of {} homeolog-paired chromosomes (null run length {} windows)",
            residual.values().filter(|r| r.residual_bp != 0).count(),
            residual.len(),
            residual_null.unwrap()
        ));
    }
    let mut ids_by_chrom: HashMap<i64, Vec<String>> = HashMap::new();
    for u in &units {
        ids_by_chrom.entry(u.chrom).or_default().push(u.id.clone());
    }
    let block_partners = load_block_partners(outdir);

    const COLS: [&str; 37] = [
        "chrom", "n_copies", "haps_missing", "fusion", "group_a", "group_b", "dist_split", "dist_split_ibd", "te_contrast", "te_contrast_ibd",
        "window_split_frac", "split_extent", "split_extent_raw", "window_covered", "window_null_q95", "split_segments",
        "split_segments_ibd", "ibd_window_frac", "copy_state", "state_basis", "pooled_with", "outlier_hap", "ancient_partner",
        "distance_ratio", "ancient_state", "residual_bp", "residual_frac", "residual_terminal_bp", "residual_support",
        "residual_segments", "residual_controlled", "residual_partners", "exchange_bp", "exchange_support", "exchange_segments",
        "block_partners", "lineage_switches",
    ];
    let cols = &COLS[..];
    let mut rows: Vec<Row> = Vec::new();
    let empty = BTreeMap::new();
    for (chrom, l) in &lineages {
        let fin = fused_in.get(chrom).unwrap_or(&empty);
        let fusion_desc = fin.iter().map(|(p, h)| format!("with chr{p:02} in {}", h.iter().cloned().collect::<Vec<_>>().join(","))).collect::<Vec<_>>().join("; ");
        let partner = ancient.get(chrom);
        let (ancient_state, partner_str, ratio) = match partner {
            None => ("unpaired", String::new(), None),
            Some((p, r)) => (if fin.contains_key(p) { "fusion_partner" } else { "paired" }, format!("chr{p:02}"), *r),
        };
        let mut l = l.clone();
        let mut pooled_with = String::new();
        let (state, basis): (&str, &str);
        if !fin.is_empty() {
            (state, basis) = ("fusion_lineages", "fusion");
        } else if l.n_copies >= 3 {
            (state, basis) = (lin::copy_state(l.n_copies, l.balanced, l.dist_split, l.te_contrast, &l.extent, t, l.dist_split_ibd, l.te_contrast_ibd), "copies");
        } else {
            let mate = if ancient_state == "paired" && ids_by_chrom.contains_key(&partner.unwrap().0) {
                Some((partner.unwrap().0, "homeolog_pool"))
            } else {
                partition.get(chrom).filter(|m| ids_by_chrom.contains_key(m)).map(|m| (*m, "partition_pool"))
            };
            let pooled = mate.and_then(|(m, _)| {
                let ids: Vec<String> = ids_by_chrom[chrom].iter().chain(&ids_by_chrom[&m]).cloned().collect();
                lin::split_lineages(&ids, &dist)
            });
            if let (Some((ga, gb, balanced, pr)), Some((m, pool_basis))) = (pooled, mate) {
                l.group_a = ga.join(",");
                l.group_b = gb.join(",");
                l.dist_split = pr;
                let mut s = lin::pooled_state(balanced, pr, t);
                if s == "resolved_lineages" && residual.get(chrom).is_some_and(|r| r.residual_bp != 0) {
                    s = "partially_resolved";
                }
                (state, basis) = (s, pool_basis);
                pooled_with = format!("chr{m:02}");
            } else {
                (state, basis) = ("not_assessable", "none");
            }
        }
        let outlier = if state == "one_divergent_copy" {
            let (ga, gb): (Vec<&str>, Vec<&str>) = (l.group_a.split(',').collect(), l.group_b.split(',').collect());
            (if ga.len() == 1 { ga } else { gb })[0].split('_').next().unwrap().to_string()
        } else {
            String::new()
        };
        let rd = residual.get(chrom);
        let haps_here = chrom_haps.get(chrom);
        let vals: Vec<String> = vec![
            format!("chr{chrom:02}"),
            l.n_copies.to_string(),
            all_haps.iter().filter(|h| !haps_here.is_some_and(|s| s.contains(**h))).copied().collect::<Vec<_>>().join(","),
            fusion_desc,
            l.group_a.clone(),
            l.group_b.clone(),
            f_or_empty(l.dist_split, 2),
            f_or_empty(l.dist_split_ibd, 2),
            f_or_empty(l.te_contrast, 3),
            f_or_empty(l.te_contrast_ibd, 3),
            f_or_empty(l.window_split_frac, 2),
            l.extent.clone(),
            l.extent_raw.clone(),
            f_or_empty(l.covered, 2),
            f_or_empty(l.window_null, 2),
            l.segments.clone(),
            l.ibd_segments.clone(),
            f_or_empty(l.ibd_window_frac, 3),
            state.to_string(),
            basis.to_string(),
            pooled_with,
            outlier,
            partner_str,
            f_or_empty(ratio, 2),
            ancient_state.to_string(),
            rd.map_or(String::new(), |r| r.residual_bp.to_string()),
            rd.map_or(String::new(), |r| fmt_f(r.residual_frac, 3)),
            rd.map_or(String::new(), |r| r.terminal_bp.to_string()),
            rd.map_or(String::new(), |r| r.residual_support.clone()),
            rd.map_or(String::new(), |r| r.residual_segments.clone()),
            rd.map_or(String::new(), |r| r.controlled.clone()),
            rd.map_or(String::new(), |r| r.partners.clone()),
            rd.map_or(String::new(), |r| r.exchange_bp.to_string()),
            rd.map_or(String::new(), |r| r.exchange_support.clone()),
            rd.map_or(String::new(), |r| r.exchange_segments.clone()),
            block_partners.get(chrom).cloned().unwrap_or_default(),
            switches.get(chrom).cloned().unwrap_or_default(),
        ];
        rows.push(cols.iter().copied().zip(vals).collect());
    }

    let rdir = outdir.join("rediploidization");
    fs::create_dir_all(&rdir)?;
    write_rows(&rdir.join("fusions.tsv"), &FUSION_FIELDS, &fusions)?;
    if !profile_rows.is_empty() {
        let mut text = pycsv::row(&PROFILE_FIELDS);
        for (sc, s, e, c, du, df) in &profile_rows {
            text.push_str(&pycsv::row(&[sc.clone(), s.to_string(), e.to_string(), c.clone(), fmt_f(*du, 5), f_or_empty(*df, 5)]));
        }
        fs::write(rdir.join("fusion_profile.tsv"), text)?;
    }
    if rows.is_empty() {
        fs::write(rdir.join("rediploidization_by_chrom.tsv"), "\r\n")?;
    } else {
        write_rows(&rdir.join("rediploidization_by_chrom.tsv"), cols, &rows)?;
    }
    if !residual_rows.is_empty() {
        let mut text = pycsv::row(&residual::FIELDS);
        for r in &residual_rows {
            text.push_str(&pycsv::row(r));
        }
        fs::write(rdir.join("residual_tetrasomy.tsv"), text)?;
    }
    if ibd_cut.is_some_and(|c| c != 0.0) {
        let mut text = pycsv::row(&lin::IBD_FIELDS);
        for r in &tracts {
            text.push_str(&pycsv::row(r));
        }
        fs::write(rdir.join("ibd_tracts.tsv"), text)?;
    }
    let ibd_info = ibd.map(|(cut, _)| (cut, lin::ibd_copy_frac(&windowed, Some(cut)), tracts.len()));
    let summary = summarize(&rows, &fusions, partition_z, residual_null, &read_map_summary(outdir), ibd_info);
    let mut text = pycsv::row(&["metric", "value"]);
    for (k, v) in &summary {
        text.push_str(&pycsv::row(&[k.as_str(), v.as_str()]));
    }
    fs::write(rdir.join("rediploidization_summary.tsv"), text)?;
    log(&format!("wrote fusions.tsv, rediploidization_by_chrom.tsv, rediploidization_summary.tsv in {}", rdir.display()));
    Ok(())
}

/// containment_components with the orphan's own robust background.
fn lin_free_components(best: &OMap<i64, f64>, z_min: f64) -> Vec<(i64, f64, f64)> {
    let vals: Vec<f64> = best.values().copied().collect();
    containment_components(best, robust_background(&vals), z_min)
}

fn read_map_summary(outdir: &Path) -> HashMap<String, String> {
    fs::read_to_string(outdir.join("homeologs").join(crate::homeology_map::SUMMARY_TSV))
        .map(|t| pycsv::dict_rows(&t).into_iter().map(|r| (r["metric"].clone(), r["value"].clone())).collect())
        .unwrap_or_default()
}

fn summarize(rows: &[Row], fusions: &[Row], partition_z: Option<f64>, residual_null: Option<usize>, homeology: &HashMap<String, String>, ibd: Option<(f64, Option<f64>, usize)>) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = vec![("n_chromosome_numbers".into(), rows.len().to_string())];
    let count = |k: &str, v: &str| rows.iter().filter(|r| r[k] == v).count();
    for b in ["copies", "homeolog_pool", "partition_pool", "fusion", "none"] {
        out.push((format!("state_basis:{b}"), count("state_basis", b).to_string()));
    }
    for s in ["tetrasomic_like", "candidate", "partially_resolved", "resolved_lineages", "fusion_lineages", "one_divergent_copy", "not_assessable"] {
        out.push((format!("copy_state:{s}"), count("copy_state", s).to_string()));
    }
    let mut outliers: OMap<String, usize> = OMap::new();
    for r in rows.iter().filter(|r| !r["outlier_hap"].is_empty()) {
        *outliers.entry_or(r["outlier_hap"].clone(), || 0) += 1;
    }
    let mut top: Option<(&String, usize)> = None;
    for (h, n) in outliers.iter() {
        if top.is_none_or(|(_, m)| *n > m) {
            top = Some((h, *n));
        }
    }
    if let Some((h, n)) = top {
        out.push(("most_frequent_outlier_hap".into(), format!("{h} ({n} chromosomes)")));
    }
    let confirmed: Vec<&Row> = fusions.iter().filter(|f| f["status"] == "fusion").collect();
    out.push(("n_distinct_fusions".into(), confirmed.iter().map(|f| f["components"].as_str()).collect::<HashSet<_>>().len().to_string()));
    out.push(("n_fused_scaffolds".into(), confirmed.len().to_string()));
    out.push(("n_fusion_candidates_partner_present".into(), fusions.iter().filter(|f| f["status"] == "candidate_partner_present").count().to_string()));
    if let Some(z) = partition_z {
        out.push(("partition_pool_z".into(), fmt_f(z, 2)));
    }
    let paired: Vec<&Row> = rows.iter().filter(|r| r["ancient_state"] == "paired").collect();
    out.push(("ancient_paired_chromosomes".into(), paired.len().to_string()));
    let ratios: Vec<f64> = paired.iter().filter(|r| !r["distance_ratio"].is_empty()).map(|r| r["distance_ratio"].parse().unwrap()).collect();
    if !ratios.is_empty() {
        out.push(("ancient_distance_ratio_median".into(), fmt_f(pynum::median(&ratios), 2)));
        if ratios.len() >= 2 && pynum::mean(&ratios) > 0.0 {
            out.push(("ancient_distance_ratio_cv".into(), fmt_f(pynum::stdev(&ratios) / pynum::mean(&ratios), 2)));
        }
    }
    let tested: Vec<&Row> = rows.iter().filter(|r| !r["residual_bp"].is_empty()).collect();
    if !tested.is_empty() {
        let hit: Vec<&&Row> = tested.iter().filter(|r| r["residual_bp"] != "0").collect();
        let bp: i64 = hit.iter().map(|r| r["residual_bp"].parse::<i64>().unwrap()).sum();
        let term: i64 = hit.iter().map(|r| r["residual_terminal_bp"].parse::<i64>().unwrap()).sum();
        out.push(("residual_tested_chromosomes".into(), tested.len().to_string()));
        out.push(("residual_chromosomes".into(), hit.len().to_string()));
        out.push(("residual_bp".into(), bp.to_string()));
        out.push(("residual_terminal_frac".into(), if bp != 0 { fmt_f(term as f64 / bp as f64, 2) } else { String::new() }));
        out.push(("residual_null_run_windows".into(), residual_null.map_or(String::new(), |n| n.to_string())));
        out.push(("residual_controlled".into(), tested[0]["residual_controlled"].clone()));
        let ex: Vec<&&Row> = tested.iter().filter(|r| !r["exchange_bp"].is_empty() && r["exchange_bp"] != "0").collect();
        out.push(("exchange_chromosomes".into(), ex.len().to_string()));
        out.push(("exchange_bp".into(), ex.iter().map(|r| r["exchange_bp"].parse::<i64>().unwrap()).sum::<i64>().to_string()));
        out.push(("exchange_list".into(), ex.iter().map(|r| format!("{}({})", r["chrom"], r["exchange_support"])).collect::<Vec<_>>().join(";")));
    }
    if let Some((cut, copy_frac, n_tracts)) = ibd {
        let masked: Vec<&Row> = rows.iter().filter(|r| !r["split_segments_ibd"].is_empty()).collect();
        out.push(("ibd_cut".into(), fmt_f(cut, 5)));
        out.push(("ibd_copy_frac".into(), copy_frac.map_or(String::new(), |f| fmt_f(f, 3))));
        out.push(("ibd_tracts".into(), n_tracts.to_string()));
        out.push(("ibd_masked_split_chromosomes".into(), masked.len().to_string()));
        out.push(("ibd_masked_split_list".into(), masked.iter().map(|r| r["chrom"].as_str()).collect::<Vec<_>>().join(";")));
    }
    let sw: Vec<&Row> = rows.iter().filter(|r| !r["lineage_switches"].is_empty()).collect();
    out.push(("lineage_switch_chromosomes".into(), sw.len().to_string()));
    out.push(("lineage_switch_list".into(), sw.iter().map(|r| r["chrom"].as_str()).collect::<Vec<_>>().join(";")));
    for key in [
        "duplicated_frac", "n_blocks", "n_partner_pairs", "multi_partner_chromosomes", "multi_partner_list", "block_dist_median", "block_dist_cv",
        "n_lore_blocks", "lore_bp", "lore_frac", "lore_terminal_frac", "lore_pairs", "n_near_allelic_blocks",
    ] {
        if let Some(v) = homeology.get(key) {
            out.push((format!("map_{key}"), v.clone()));
        }
    }
    out
}

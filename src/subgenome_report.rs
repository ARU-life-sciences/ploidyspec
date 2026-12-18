//! `subgenome-report`: the auto<->allo index from the TE markers
//! (subgenomes/auto_allo_index.tsv), the TE-marker split by lineage
//! (te_marker_fraction_by_lineage.tsv) and the window-level summaries of the
//! painted tracks. A port of ploidyspec/subgenome_report.py: aggregation of
//! written files with Python's statistics and sum() reproduced (pynum).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::Result;

use crate::log;
use crate::pycsv;
use crate::pynum::{self, fmt_f, PyNum};

/// {(unit, unit): whole-chromosome distance} from whole_chrom_distance_matrix.csv.
pub fn load_whole_chrom_distances(outdir: &Path) -> HashMap<(String, String), f64> {
    let mut out = HashMap::new();
    let Ok(text) = fs::read_to_string(outdir.join("matrix").join("whole_chrom_distance_matrix.csv")) else { return out };
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.trim_end_matches('\r').split(',').collect()).collect();
    let header = &rows[0][1..];
    for row in &rows[1..] {
        for (j, v) in row[1..].iter().enumerate() {
            out.insert((row[0].to_string(), header[j].to_string()), v.parse().unwrap());
        }
    }
    out
}

/// Seeded 2-way split of >= 3 copies by whole-chromosome distance
/// (subgenome_report.bipartition_by_distance).
pub fn bipartition_by_distance(units: &[String], dist: &HashMap<(String, String), f64>) -> Option<(Vec<String>, Vec<String>)> {
    if units.len() < 3 {
        return None;
    }
    let mut best: Option<(f64, &String, &String)> = None;
    for (i, u) in units.iter().enumerate() {
        for v in &units[i + 1..] {
            let Some(&d) = dist.get(&(u.clone(), v.clone())) else { continue };
            if best.is_none_or(|b| d > b.0) {
                best = Some((d, u, v));
            }
        }
    }
    let (_, sa, sb) = best?;
    let (mut ga, mut gb) = (vec![sa.clone()], vec![sb.clone()]);
    for u in units {
        if u == sa || u == sb {
            continue;
        }
        let (Some(&da), Some(&db)) = (dist.get(&(u.clone(), sa.clone())), dist.get(&(u.clone(), sb.clone()))) else { continue };
        if da < db { &mut ga } else { &mut gb }.push(u.clone());
    }
    Some((ga, gb))
}

/// (cluster, median) of the largest set of units mutually within `tolerance`
/// (relative) of each other, when more than half agree.
fn majority_cluster(values: &[(String, f64)], tolerance: f64) -> Option<(HashSet<String>, f64)> {
    let items: Vec<&(String, f64)> = values.iter().filter(|x| x.1 > 0.0).collect();
    let mut best: Vec<&String> = Vec::new();
    for (_, v) in &items {
        let cluster: Vec<&String> = items.iter().filter(|(_, v2)| (v2 - v).abs() / v <= tolerance).map(|(u, _)| u).collect();
        if cluster.len() > best.len() {
            best = cluster;
        }
    }
    if best.is_empty() || (best.len() as f64) <= items.len() as f64 / 2.0 {
        return None;
    }
    let med = pynum::median(&best.iter().map(|u| values.iter().find(|x| &x.0 == *u).unwrap().1).collect::<Vec<_>>());
    Some((best.into_iter().cloned().collect(), med))
}

fn flag_low_content(units: &[String], lengths: &HashMap<String, i64>, highcopy: &HashMap<String, i64>) -> Vec<String> {
    let lens: Vec<(String, f64)> = units.iter().filter_map(|u| lengths.get(u).map(|l| (u.clone(), *l as f64))).collect();
    let hcs: Vec<(String, f64)> = units.iter().filter_map(|u| highcopy.get(u).map(|h| (u.clone(), *h as f64))).collect();
    if lens.len() < 3 || hcs.len() < 3 {
        return Vec::new();
    }
    let lc = majority_cluster(&lens, 0.15);
    let hc = majority_cluster(&hcs, 0.15);
    let get = |v: &[(String, f64)], u: &String| v.iter().find(|x| &x.0 == u).map(|x| x.1);
    units
        .iter()
        .filter(|u| {
            let low_len = matches!((&lc, get(&lens, u)), (Some((c, base)), Some(l)) if !c.contains(*u) && l / base < 0.75);
            let low_hc = matches!((&hc, get(&hcs, u)), (Some((c, base)), Some(h)) if !c.contains(*u) && h / base < 0.75);
            low_len || low_hc
        })
        .cloned()
        .collect()
}

fn flag_high_density(units: &[String], lengths: &HashMap<String, i64>, highcopy: &HashMap<String, i64>) -> Vec<String> {
    let dens: Vec<(String, f64)> = units
        .iter()
        .filter_map(|u| match (lengths.get(u), highcopy.get(u)) {
            (Some(&l), Some(&h)) if l > 0 => Some((u.clone(), h as f64 / l as f64)),
            _ => None,
        })
        .collect();
    if dens.len() < 3 {
        return Vec::new();
    }
    let Some((cluster, base)) = majority_cluster(&dens, 0.15) else { return Vec::new() };
    if base == 0.0 {
        return Vec::new();
    }
    units
        .iter()
        .filter(|u| dens.iter().find(|x| &x.0 == *u).is_some_and(|(_, d)| !cluster.contains(*u) && d / base > 1.75))
        .cloned()
        .collect()
}

/// Python's sum(floats) / len
fn py_mean_sum(v: &[f64]) -> f64 {
    let s = pynum::py_sum(&v.iter().map(|x| PyNum::Float(*x)).collect::<Vec<_>>());
    (match s {
        PyNum::Int(i) => i as f64,
        PyNum::Float(f) => f,
    }) / v.len() as f64
}

struct IndexRow {
    unit_a: String,
    unit_b: String,
    chrom: String,
    n_hc_a: i64,
    n_hc_b: i64,
    fraction: f64,
}

/// Added to the denominator of the TE contrast, so that two marker fractions both near 0
/// (a lineage split read from a few hundred k-mers) do not make a large contrast: on the
/// panel, chromosomes with within and cross fractions of 0.000-0.006 had plain contrasts
/// of 0.4-1.0 (dev/te_marker_rules/).
pub const TE_CONTRAST_PSEUDO: f64 = 0.02;

/// The TE-marker split of two lineages, (cross - within) / (cross + within + 0.02) of
/// their mean marker fractions: 0 no split, positive more markers across the lineages
/// than within them, at most cross / (cross + 0.02). With fractions well above 0.02 it is
/// the plain contrast, where 1/3 is twice the markers across as within.
pub fn te_contrast(within: f64, cross: f64) -> f64 {
    (cross - within) / (cross + within + TE_CONTRAST_PSEUDO)
}

/// The plain contrast (r - 1) / (r + 1) of a cross/within ratio r: how a TE threshold
/// given as a ratio (--te-split, before 0.5.0) is read.
pub fn ratio_to_contrast(r: f64) -> f64 {
    if r.is_infinite() {
        1.0
    } else {
        (r - 1.0) / (r + 1.0)
    }
}

/// (within, cross) mean marker fractions of a te_marker_fraction_by_lineage.tsv row
/// (every version writes them, so outputs from before 0.5.0 read the same way).
pub fn lineage_fractions(r: &HashMap<String, String>) -> Option<(f64, f64)> {
    let f = |k: &str| r.get(k).filter(|v| !v.is_empty()).and_then(|v| v.parse::<f64>().ok());
    Some((f("within_te_marker_fraction")?, f("cross_te_marker_fraction")?))
}

/// The TE contrast of a by-lineage row, from its fractions.
pub fn lineage_contrast(r: &HashMap<String, String>) -> Option<f64> {
    lineage_fractions(r).map(|(w, c)| te_contrast(w, c))
}

pub fn subgenome_report(outdir: &Path) -> Result<()> {
    let sdir = outdir.join("subgenomes");
    let summary = sdir.join("te_markers_summary.tsv");
    let Ok(text) = fs::read_to_string(&summary) else {
        log(&format!("no te_markers_summary.tsv in {} -- run `te-markers` first, skipping subgenome report", outdir.display()));
        return Ok(());
    };
    let rows = pycsv::dict_rows(&text);
    if rows.is_empty() {
        log("te_markers_summary.tsv has no pairs (species has <2 haplotype copies per chromosome number) -- nothing to report");
        return Ok(());
    }
    if !rows[0].contains_key("n_highcopy_a") {
        log("te_markers_summary.tsv predates the n_highcopy_a/b columns -- rerun `te-markers` to get the auto/allo index");
        return Ok(());
    }
    let mut index_text = pycsv::row(&[
        "unit_a", "unit_b", "chrom", "n_markers_a", "n_markers_b", "n_highcopy_a", "n_highcopy_b", "te_marker_fraction",
        "windowed_distance_cv",
    ]);
    let mut index = Vec::new();
    let (mut win_rows, mut anomalous): (Vec<Vec<String>>, Vec<Vec<String>>) = (Vec::new(), Vec::new());
    let mut win_cache: HashMap<String, Option<Vec<(HashMap<String, String>, f64)>>> = HashMap::new();
    for r in &rows {
        let (ua, ub, chrom) = (&r["unit_a"], &r["unit_b"], &r["chrom"]);
        let (na, nb): (i64, i64) = (r["n_markers_a"].parse()?, r["n_markers_b"].parse()?);
        let (ha, hb): (i64, i64) = (r["n_highcopy_a"].parse()?, r["n_highcopy_b"].parse()?);
        let denom = ha + hb;
        let fraction = if denom <= 0 { 0.0 } else { (na + nb) as f64 / denom as f64 };
        // windowed_distance_cv: unit_a's windows against unit_b in windowed_<chrom>.tsv
        let wrows = win_cache
            .entry(chrom.clone())
            .or_insert_with(|| fs::read_to_string(outdir.join("windowed").join(format!("windowed_{chrom}.tsv"))).ok().map(|t| crate::windowed::window_rows(&t)));
        let cv = wrows.as_ref().and_then(|w| {
            let vals: Vec<f64> = w.iter().filter(|(x, _)| &x["unit_a"] == ua && &x["unit_b"] == ub).map(|(_, d)| *d).collect();
            if vals.len() < 2 {
                return None;
            }
            let m = pynum::mean(&vals);
            (m != 0.0).then(|| pynum::pstdev(&vals) / m)
        });
        index_text.push_str(&pycsv::row(&[
            ua.clone(),
            ub.clone(),
            chrom.clone(),
            na.to_string(),
            nb.to_string(),
            ha.to_string(),
            hb.to_string(),
            fmt_f(fraction, 6),
            cv.map_or(String::new(), |v| fmt_f(v, 6)),
        ]));
        index.push(IndexRow { unit_a: ua.clone(), unit_b: ub.clone(), chrom: chrom.clone(), n_hc_a: ha, n_hc_b: hb, fraction });

        if let Ok(t) = fs::read_to_string(sdir.join(format!("te_markers_windowed_{ua}x{ub}.tsv"))) {
            let side = |u: &str| if u == ua { "a" } else { "b" };
            let mut counts: HashMap<&str, HashMap<String, usize>> = HashMap::new();
            for w in pycsv::dict_rows(&t) {
                let unit = w["unit"].clone();
                let own = side(&unit);
                let other = if own == "a" { "b" } else { "a" };
                *counts.entry(if unit == *ua { ua.as_str() } else { ub.as_str() }).or_default().entry(w["assigned"].clone()).or_default() += 1;
                if w["assigned"] == other {
                    anomalous.push(vec![unit, w["win_start"].clone(), w["win_end"].clone(), w["assigned"].clone()]);
                }
            }
            for unit in [ua.as_str(), ub.as_str()] {
                let c = counts.remove(unit).unwrap_or_default();
                let total: usize = c.values().sum();
                let own = side(unit);
                let other = if own == "a" { "b" } else { "a" };
                let g = |k: &str| *c.get(k).unwrap_or(&0);
                let pct = |n: usize| if total > 0 { n as f64 / total as f64 * 100.0 } else { 0.0 };
                win_rows.push(vec![
                    unit.to_string(),
                    total.to_string(),
                    g(own).to_string(),
                    g(other).to_string(),
                    g("ambiguous").to_string(),
                    g("none").to_string(),
                    fmt_f(pct(g(own)), 2),
                    fmt_f(pct(g(other)), 2),
                ]);
            }
        }
    }
    fs::write(sdir.join("auto_allo_index.tsv"), index_text)?;

    // TE-marker fraction by lineage
    let dist = load_whole_chrom_distances(outdir);
    let lengths: HashMap<String, i64> = fs::read_to_string(outdir.join("sequences.tsv"))
        .map(|t| pycsv::dict_rows(&t).into_iter().map(|r| (r["unit_id"].clone(), r["length"].trim().parse().unwrap())).collect())
        .unwrap_or_default();
    let mut highcopy: HashMap<String, i64> = HashMap::new();
    for r in &index {
        highcopy.entry(r.unit_a.clone()).or_insert(r.n_hc_a);
        highcopy.entry(r.unit_b.clone()).or_insert(r.n_hc_b);
    }
    let mut by_chrom: BTreeMap<&str, Vec<&IndexRow>> = BTreeMap::new();
    for r in &index {
        by_chrom.entry(r.chrom.as_str()).or_default().push(r);
    }
    let mut lineage_text = pycsv::row(&[
        "chrom", "group_a", "group_b", "n_within", "n_cross", "within_te_marker_fraction", "cross_te_marker_fraction",
        "split_contrast", "flagged_units", "high_density_units",
    ]);
    let mut n_lineage = 0;
    for (chrom, pairs) in &by_chrom {
        let units: Vec<String> = pairs.iter().flat_map(|p| [p.unit_a.clone(), p.unit_b.clone()]).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
        let Some((ga, gb)) = bipartition_by_distance(&units, &dist) else { continue };
        let set_a: HashSet<&String> = ga.iter().collect();
        let (mut within, mut cross) = (Vec::new(), Vec::new());
        for p in pairs {
            if set_a.contains(&p.unit_a) == set_a.contains(&p.unit_b) { &mut within } else { &mut cross }.push(p.fraction);
        }
        if within.is_empty() || cross.is_empty() {
            continue;
        }
        let (wm, cm) = (py_mean_sum(&within), py_mean_sum(&cross));
        n_lineage += 1;
        lineage_text.push_str(&pycsv::row(&[
            chrom.to_string(),
            ga.join(","),
            gb.join(","),
            within.len().to_string(),
            cross.len().to_string(),
            fmt_f(wm, 6),
            fmt_f(cm, 6),
            fmt_f(te_contrast(wm, cm), 4),
            flag_low_content(&units, &lengths, &highcopy).join(","),
            flag_high_density(&units, &lengths, &highcopy).join(","),
        ]));
    }
    if n_lineage > 0 {
        fs::write(sdir.join("te_marker_fraction_by_lineage.tsv"), lineage_text)?;
        log(&format!("wrote te_marker_fraction_by_lineage.tsv ({n_lineage} chromosomes with >=3 copies split into two lineages)"));
    }
    if win_rows.is_empty() {
        log(&format!(
            "wrote auto_allo_index.tsv ({} pairs) -- no te-markers-windowed output found, skipping window-level reports",
            index.len()
        ));
    } else {
        let mut t = pycsv::row(&["unit", "total_windows", "n_self", "n_other", "n_ambiguous", "n_none", "pct_self", "pct_other"]);
        for r in &win_rows {
            t.push_str(&pycsv::row(r));
        }
        fs::write(sdir.join("subgenome_windows_summary.tsv"), t)?;
        let mut t = pycsv::row(&["unit", "win_start", "win_end", "matched_side"]);
        for r in &anomalous {
            t.push_str(&pycsv::row(r));
        }
        fs::write(sdir.join("subgenome_anomalous_windows.tsv"), t)?;
        log(&format!(
            "wrote auto_allo_index.tsv ({} pairs), subgenome_windows_summary.tsv, subgenome_anomalous_windows.tsv ({} anomalous windows)",
            index.len(),
            anomalous.len()
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn te_contrast_shrinks_small_fractions() {
        // fractions well above 0.02: close to the plain contrast (1/3 at 2x)
        assert!((te_contrast(0.3, 0.6) - 0.3 / 0.92).abs() < 1e-12);
        // ddSalTria1 chr08 on the panel: 0.0000 within, 0.0015 cross (plain contrast 1.0)
        assert!(te_contrast(0.0, 0.0015) < 0.1);
        assert_eq!(te_contrast(0.0, 0.0), 0.0);
        assert!(te_contrast(0.2, 0.1) < 0.0);
        assert!((ratio_to_contrast(2.0) - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(ratio_to_contrast(f64::INFINITY), 1.0);
    }

    #[test]
    fn lineage_contrast_reads_old_and_new_tables() {
        let row = |w: &str, c: &str, extra: (&str, &str)| -> HashMap<String, String> {
            [("within_te_marker_fraction", w), ("cross_te_marker_fraction", c), extra].into_iter().map(|(k, v)| (k.to_string(), v.to_string())).collect()
        };
        // a 0.5.0 table and one from before it (split_ratio) read alike, from the fractions
        let new = lineage_contrast(&row("0.124824", "0.121162", ("split_contrast", "-0.0136"))).unwrap();
        let old = lineage_contrast(&row("0.124824", "0.121162", ("split_ratio", "0.97"))).unwrap();
        assert_eq!(new, old);
        assert!((new - te_contrast(0.124824, 0.121162)).abs() < 1e-15);
        // the within fraction 0, where the ratio had no value
        assert!(lineage_contrast(&row("0.000000", "0.059000", ("split_ratio", ""))).unwrap() > 0.7);
        assert_eq!(lineage_contrast(&row("", "", ("split_ratio", ""))), None);
    }
}

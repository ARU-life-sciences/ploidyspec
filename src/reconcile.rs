//! Cross-source-file chromosome-number reconciliation: a port of
//! ploidyspec/chrom_reconcile.py (see its module docstring for the reasoning and
//! the species behind each rule). Iteration orders, tie-breaks and float
//! operations follow the Python version so the corrections, the log and the
//! rewritten sequences.tsv match byte for byte:
//! - dicts keep insertion order: groups are Vec<(chrom, members)> in order of
//!   first appearance among the units;
//! - Python's sorts are stable: sort_by, never sort_unstable_by, on keys with ties;
//! - mean distances are summed left to right from 0 (numpy float64 elements, so
//!   no compensated summation in Python 3.12's sum()).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::Result;

use crate::kmers::UnitRow;
use crate::log;
use crate::mash::py_min;
use crate::prepare::AUTO_OFFSET;
use crate::pycsv;

pub const AMBIGUOUS_RATIO_FLOOR: f64 = 1.5;
pub const DEFAULT_RATIO_THRESHOLD: f64 = 3.0;
pub const SET_MATCH_RATIO: f64 = 1.3;
pub const SET_MIN_UNITS: usize = 3;
pub const MUTUAL_SWAP_RATIO: f64 = 2.0;
pub const SWAP_TOLERANCE: f64 = 1.05;
pub const SWAP_TOTAL_RATIO: f64 = 1.5;

/// One relabelling (a dict in the Python version).
#[derive(Clone, Debug, PartialEq)]
pub struct Move {
    pub index: usize,
    pub unit_id: String,
    pub old_chrom: String,
    pub new_chrom: String,
    pub own_dist: f64,
    pub alt_dist: f64,
    pub ratio: f64,
    pub displaced: bool,
    pub status: Option<&'static str>,
    pub new_hap: Option<String>,
}

impl Move {
    fn new(index: usize, unit_id: &str, old: &str, new: &str, own: f64, alt: f64, ratio: f64) -> Move {
        Move {
            index,
            unit_id: unit_id.to_string(),
            old_chrom: old.to_string(),
            new_chrom: new.to_string(),
            own_dist: own,
            alt_dist: alt,
            ratio,
            displaced: false,
            status: None,
            new_hap: None,
        }
    }
}

/// An insertion-ordered chrom -> members map (Python's defaultdict(list)).
#[derive(Default, Debug)]
pub struct Groups(Vec<(String, Vec<usize>)>);

impl Groups {
    fn push(&mut self, chrom: &str, i: usize) {
        match self.0.iter_mut().find(|(c, _)| c == chrom) {
            Some((_, m)) => m.push(i),
            None => self.0.push((chrom.to_string(), vec![i])),
        }
    }
    /// .get(chrom, [])
    fn get(&self, chrom: &str) -> &[usize] {
        self.0.iter().find(|(c, _)| c == chrom).map(|(_, m)| m.as_slice()).unwrap_or(&[])
    }
    fn iter(&self) -> impl Iterator<Item = (&str, &[usize])> {
        self.0.iter().map(|(c, m)| (c.as_str(), m.as_slice()))
    }
}

/// The n x n distance matrix, row-major.
pub struct Dist<'a> {
    pub d: &'a [f64],
    pub n: usize,
}

impl Dist<'_> {
    fn at(&self, i: usize, j: usize) -> f64 {
        self.d[i * self.n + j]
    }
    /// Mean distance from unit i to the group; None when the group is empty.
    fn mean(&self, i: usize, group: &[usize]) -> Option<f64> {
        if group.is_empty() {
            return None;
        }
        let mut s = 0.0;
        for &j in group {
            s += self.at(i, j);
        }
        Some(s / group.len() as f64)
    }
}

fn is_auto(u: &UnitRow) -> bool {
    u.get("numbering").map(String::as_str) == Some("auto")
}

fn chrom_int(u: &UnitRow) -> i64 {
    u["chrom"].trim().parse().unwrap_or(0)
}

/// Units relabelled together: one source file, or for automatically numbered
/// units one haplotype.
fn group_key(u: &UnitRow) -> String {
    if is_auto(u) {
        format!("{}|{}", u["source"], u["hap"])
    } else {
        u["source"].clone()
    }
}

/// The source contributing the most units (ties: first in manifest order); for
/// automatic numbering, the haplotype prepare numbered 1..n.
fn choose_reference_source(units: &[UnitRow]) -> String {
    // Python takes next(iter(set)); prepare numbers one haplotype 1..n, so the set
    // holds one key (with more, Python's choice would depend on string hashing)
    if let Some(u) = units.iter().find(|u| is_auto(u) && chrom_int(u) < AUTO_OFFSET) {
        return group_key(u);
    }
    let mut order: Vec<String> = Vec::new();
    let mut counts: HashMap<String, usize> = HashMap::new();
    for u in units {
        let k = group_key(u);
        if !counts.contains_key(&k) {
            order.push(k.clone());
        }
        *counts.entry(k).or_default() += 1;
    }
    // max(counts, key=(count, -first_seen)): the most units, earliest first
    let mut best = order[0].clone();
    for k in &order[1..] {
        if counts[k] > counts[&best] {
            best = k.clone();
        }
    }
    best
}

fn label_supported(dist: &Dist, i: usize, chrom: &str, ref_groups: &Groups) -> bool {
    let own = dist.mean(i, ref_groups.get(chrom));
    let others: Vec<f64> = ref_groups.iter().filter(|(c, _)| *c != chrom).filter_map(|(_, m)| dist.mean(i, m)).collect();
    match own {
        Some(own) if !others.is_empty() => {
            let min = others[1..].iter().fold(others[0], |a, &x| if x < a { x } else { a });
            min >= AMBIGUOUS_RATIO_FLOOR * own
        }
        _ => false,
    }
}

/// One-to-one assignment of units to reference groups, closest first, a unit's
/// own declared chrom winning ties. {unit index: chrom}.
fn match_to_reference(units: &[UnitRow], idxs: &[usize], ref_groups: &Groups, dist: &Dist) -> HashMap<usize, String> {
    let mut pairs: Vec<(f64, bool, usize, &str)> = Vec::new();
    for &i in idxs {
        for (chrom, members) in ref_groups.iter() {
            if let Some(d) = dist.mean(i, members) {
                pairs.push((d, chrom != units[i]["chrom"], i, chrom));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
    let mut assigned = HashMap::new();
    let mut taken: HashSet<&str> = HashSet::new();
    for (_, _, i, chrom) in pairs {
        if !assigned.contains_key(&i) && !taken.contains(chrom) {
            assigned.insert(i, chrom.to_string());
            taken.insert(chrom);
        }
    }
    assigned
}

fn ratio_of(own: f64, alt: f64) -> f64 {
    if alt > 0.0 {
        own / alt
    } else {
        f64::INFINITY
    }
}

/// detect_relabeling: (corrections, ambiguous).
pub fn detect_relabeling(units: &[UnitRow], dist: &Dist, ratio_threshold: f64) -> (Vec<Move>, Vec<Move>) {
    let ref_source = choose_reference_source(units);
    let mut ref_groups = Groups::default();
    for (i, u) in units.iter().enumerate() {
        if group_key(u) == ref_source {
            ref_groups.push(&u["chrom"], i);
        }
    }

    let mut flagged: HashMap<usize, Move> = HashMap::new();
    for (i, u) in units.iter().enumerate() {
        if group_key(u) == ref_source {
            continue;
        }
        let own_chrom = &u["chrom"];
        let Some(own_dist) = dist.mean(i, ref_groups.get(own_chrom)) else { continue };
        let mut best: Option<(&str, f64)> = None;
        for (chrom, idxs) in ref_groups.iter() {
            if chrom == own_chrom {
                continue;
            }
            let Some(d) = dist.mean(i, idxs) else { continue };
            if best.is_none_or(|(_, b)| d < b) {
                best = Some((chrom, d));
            }
        }
        let Some((alt_chrom, alt_dist)) = best else { continue };
        let ratio = ratio_of(own_dist, alt_dist);
        if ratio >= AMBIGUOUS_RATIO_FLOOR {
            flagged.insert(i, Move::new(i, &u["unit_id"], own_chrom, alt_chrom, own_dist, alt_dist, ratio));
        }
    }

    let mut by_source: Vec<(String, Vec<usize>)> = Vec::new();
    for (i, u) in units.iter().enumerate() {
        let k = group_key(u);
        if k == ref_source {
            continue;
        }
        match by_source.iter_mut().find(|(s, _)| *s == k) {
            Some((_, v)) => v.push(i),
            None => by_source.push((k, vec![i])),
        }
    }

    let (mut corrections, mut ambiguous) = (Vec::new(), Vec::new());
    for (_, idxs) in &by_source {
        let auto = idxs.iter().all(|&i| is_auto(&units[i]));
        if !auto && !idxs.iter().any(|i| flagged.contains_key(i)) {
            continue;
        }
        let assigned = match_to_reference(units, idxs, &ref_groups, dist);
        let (mut moves, mut held): (Vec<Move>, Vec<Move>) = (Vec::new(), Vec::new());
        for &i in idxs {
            let own = &units[i]["chrom"];
            let new = match assigned.get(&i) {
                Some(n) if n != own => n,
                _ => {
                    if let Some(f) = flagged.get(&i) {
                        held.push(f.clone());
                    }
                    continue;
                }
            };
            let new_dist = dist.mean(i, ref_groups.get(new)).unwrap();
            let (own_dist, ratio) = match dist.mean(i, ref_groups.get(own)) {
                None => (f64::NAN, f64::INFINITY), // provisional auto number: no reference group
                Some(o) => (o, ratio_of(o, new_dist)),
            };
            let m = Move::new(i, &units[i]["unit_id"], own, new, own_dist, new_dist, ratio);
            if auto || ratio >= ratio_threshold {
                moves.push(m);
            } else {
                held.push(m);
            }
        }

        // mutual swaps: by_old = {old_chrom: move} over moves + held, later wins
        let mut by_old: HashMap<String, Move> = HashMap::new();
        for c in moves.iter().chain(held.iter()) {
            if assigned.get(&c.index) == Some(&c.new_chrom) {
                by_old.insert(c.old_chrom.clone(), c.clone());
            }
        }
        for c in held.clone() {
            let Some(partner) = by_old.get(&c.new_chrom) else { continue };
            if assigned.get(&c.index) == Some(&c.new_chrom)
                && partner.index != c.index
                && partner.new_chrom == c.old_chrom
                && py_min(c.ratio, partner.ratio) >= MUTUAL_SWAP_RATIO
            {
                for x in [c.index, partner.index] {
                    if let Some(pos) = held.iter().position(|h| h.index == x) {
                        moves.push(held.remove(pos));
                    }
                }
            }
        }

        // an occupant that stays put would duplicate a unit_id: displace it when
        // its label has no support, or swap it into the vacated slot
        let mut changed = true;
        while changed {
            changed = false;
            let moving: HashSet<String> = moves.iter().map(|c| c.old_chrom.clone()).collect();
            for ci in 0..moves.len() {
                let c = moves[ci].clone();
                let occupants: Vec<usize> = idxs.iter().copied().filter(|&j| units[j]["chrom"] == c.new_chrom).collect();
                if moving.contains(&c.new_chrom) || occupants.len() != 1 {
                    continue;
                }
                let j = occupants[0];
                let Some(new) = assigned.get(&j) else { continue };
                let Some(own_dist) = dist.mean(j, ref_groups.get(&c.new_chrom)) else { continue };
                if *new == c.new_chrom {
                    continue;
                }
                let new_dist = dist.mean(j, ref_groups.get(new)).unwrap();
                let swap = *new == c.old_chrom
                    && new_dist <= SWAP_TOLERANCE * own_dist
                    && c.own_dist + own_dist >= SWAP_TOTAL_RATIO * (c.alt_dist + new_dist);
                let unsupported = !label_supported(dist, j, &c.new_chrom, &ref_groups);
                if own_dist < new_dist && !swap && !unsupported {
                    continue;
                }
                held.retain(|h| h.index != j);
                let mut m = Move::new(j, &units[j]["unit_id"], &c.new_chrom, new, own_dist, new_dist, ratio_of(own_dist, new_dist));
                m.displaced = own_dist >= new_dist || unsupported;
                m.status = if swap && own_dist < new_dist { Some("swapped") } else { None };
                moves.push(m);
                changed = true;
                break;
            }
        }
        // a held move below the floor is only the matching's leftover, not evidence
        held.retain(|c| c.ratio >= AMBIGUOUS_RATIO_FLOOR);
        let moving: HashSet<&str> = moves.iter().map(|c| c.old_chrom.as_str()).collect();
        let occupied: HashSet<&str> = idxs.iter().map(|&i| units[i]["chrom"].as_str()).collect();
        let closed = moves.iter().all(|c| moving.contains(c.new_chrom.as_str()) || !occupied.contains(c.new_chrom.as_str()));
        if closed {
            corrections.extend(moves);
            ambiguous.extend(held);
        } else {
            ambiguous.extend(moves);
            ambiguous.extend(held);
        }
    }
    (corrections, ambiguous)
}

/// detect_extra_sets: a haplotype's private numbers matched one-to-one to the
/// shared numbers, one set (HAP1B, HAP1C, ...) per round.
pub fn detect_extra_sets(units: &[UnitRow], dist: &Dist, ratio: f64, min_units: usize) -> Vec<Move> {
    let mut haps_of: HashMap<&str, HashSet<&str>> = HashMap::new();
    for u in units {
        haps_of.entry(u["chrom"].as_str()).or_default().insert(u["hap"].as_str());
    }
    let mut taken: HashSet<String> = units.iter().map(|u| u["hap"].clone()).collect();
    if taken.len() < 2 {
        return Vec::new();
    }
    let mut shared = Groups::default();
    let mut by_hap: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, u) in units.iter().enumerate() {
        if haps_of[u["chrom"].as_str()].len() > 1 {
            shared.push(&u["chrom"], i);
        } else {
            by_hap.entry(u["hap"].clone()).or_default().push(i);
        }
    }
    if shared.0.is_empty() {
        return Vec::new();
    }
    let n_shared = shared.0.len();
    let mut out = Vec::new();
    for (hap, mut private) in by_hap {
        while !private.is_empty() {
            let mut scored: Vec<(f64, usize, &str, f64)> = Vec::new();
            for &i in &private {
                let d: Vec<(&str, f64)> = shared.iter().map(|(c, idxs)| (c, dist.mean(i, idxs).unwrap())).collect();
                let mut vals: Vec<f64> = d.iter().map(|x| x.1).collect();
                vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let bg = vals[vals.len() / 2];
                for (c, dc) in d {
                    scored.push((dc, i, c, bg));
                }
            }
            scored.sort_by(|a, b| {
                a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)).then(a.2.cmp(b.2)).then(a.3.partial_cmp(&b.3).unwrap())
            });
            let mut matched: BTreeMap<usize, (&str, f64, f64)> = BTreeMap::new();
            let mut used: HashSet<&str> = HashSet::new();
            for (dc, i, c, bg) in scored {
                if matched.contains_key(&i) || used.contains(c) {
                    continue;
                }
                if dc > 0.0 && bg / dc >= ratio {
                    matched.insert(i, (c, dc, bg));
                    used.insert(c);
                }
            }
            if matched.len() < min_units || (matched.len() as f64) < private.len().min(n_shared) as f64 / 2.0 {
                break;
            }
            let new_hap = "BCDEFGHIJKLMNOPQRSTUVWXYZ"
                .chars()
                .map(|x| format!("{hap}{x}"))
                .find(|h| !taken.contains(h))
                .expect("a free haplotype letter");
            taken.insert(new_hap.clone());
            for (&i, &(c, dc, bg)) in &matched {
                let mut m = Move::new(i, &units[i]["unit_id"], &units[i]["chrom"], c, bg, dc, bg / dc);
                m.new_hap = Some(new_hap.clone());
                m.status = Some("extra_set");
                out.push(m);
            }
            private.retain(|i| !matched.contains_key(i));
        }
    }
    out
}

fn file_belongs_to_unit(fname: &str, unit_id: &str) -> bool {
    let stripped = fname.strip_prefix('.').unwrap_or(fname);
    stripped == unit_id || stripped.starts_with(&format!("{unit_id}."))
}

fn unit_dirs(outdir: &Path) -> Result<Vec<PathBuf>> {
    let mut dirs = vec![outdir.join("chroms")];
    if outdir.is_dir() {
        for e in fs::read_dir(outdir)? {
            let e = e?;
            if e.file_name().to_string_lossy().starts_with("ktabs_k") {
                dirs.push(e.path());
            }
        }
    }
    Ok(dirs.into_iter().filter(|d| d.is_dir()).collect())
}

/// Renames every built file of each (old, new) unit id, in two phases (old ->
/// temp -> new) so swaps don't clobber each other.
fn rename_unit_files_batch(outdir: &Path, renames: &[(String, String)]) -> Result<()> {
    let dirs = unit_dirs(outdir)?;
    let mut temp_moves = Vec::new();
    for (old, new) in renames {
        for d in &dirs {
            for e in fs::read_dir(d)? {
                let fname = e?.file_name().to_string_lossy().to_string();
                if file_belongs_to_unit(&fname, old) {
                    let old_path = d.join(&fname);
                    let tmp = PathBuf::from(format!("{}.reconcile_tmp", old_path.display()));
                    fs::rename(&old_path, &tmp)?;
                    temp_moves.push((tmp, d.join(fname.replacen(old.as_str(), new, 1))));
                }
            }
        }
    }
    for (tmp, fin) in temp_moves {
        fs::rename(tmp, fin)?;
    }
    Ok(())
}

pub const SEQUENCES_COLUMNS: [&str; 8] = ["unit_id", "hap", "chrom", "seq_id", "length", "source", "desc", "numbering"];

fn rewrite_sequences_tsv(seq_tsv: &Path, units: &[UnitRow]) -> Result<()> {
    let mut text = pycsv::row(&SEQUENCES_COLUMNS);
    for u in units {
        let row: Vec<&str> = SEQUENCES_COLUMNS.iter().map(|k| u.get(*k).map(String::as_str).unwrap_or("")).collect();
        text.push_str(&pycsv::row(&row));
    }
    let tmp = PathBuf::from(format!("{}.tmp", seq_tsv.display()));
    fs::write(&tmp, text)?;
    fs::rename(tmp, seq_tsv)?;
    Ok(())
}

/// f"{x:.{prec}f}" as Python writes it (inf, -inf, nan).
pub fn pyf(x: f64, prec: usize) -> String {
    if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x > 0.0 { "inf" } else { "-inf" }.to_string()
    } else {
        format!("{x:.prec$}")
    }
}

fn write_corrections_log(mdir: &Path, corrections: &[Move], ambiguous: &[Move]) -> Result<()> {
    let mut text = pycsv::row(&["status", "unit_id", "old_chrom", "new_chrom", "own_group_dist", "alt_group_dist", "ratio", "new_hap"]);
    let row = |status: &str, c: &Move| {
        pycsv::row(&[
            status.to_string(),
            c.unit_id.clone(),
            c.old_chrom.clone(),
            c.new_chrom.clone(),
            pyf(c.own_dist, 6),
            pyf(c.alt_dist, 6),
            pyf(c.ratio, 2),
            c.new_hap.clone().unwrap_or_default(),
        ])
    };
    let mut cs: Vec<&Move> = corrections.iter().collect();
    cs.sort_by(|a, b| a.unit_id.cmp(&b.unit_id));
    for c in cs {
        let status = c.status.unwrap_or(if c.displaced { "displaced" } else { "corrected" });
        text.push_str(&row(status, c));
    }
    let mut amb: Vec<&Move> = ambiguous.iter().collect();
    amb.sort_by(|a, b| a.unit_id.cmp(&b.unit_id));
    for c in amb {
        text.push_str(&row("ambiguous", c));
    }
    fs::write(mdir.join("chrom_label_corrections.tsv"), text)?;
    Ok(())
}

fn new_unit_id(hap: &str, chrom: &str) -> String {
    format!("{hap}_chr{:02}", chrom.trim().parse::<i64>().unwrap_or(0))
}

/// reconcile_chrom_labels: detects and applies corrections in place (units'
/// chrom/hap/unit_id, the built files, sequences.tsv); always writes
/// matrix/chrom_label_corrections.tsv.
pub fn reconcile_chrom_labels(outdir: &Path, mdir: &Path, seq_tsv: &Path, units: &mut [UnitRow], dist: &Dist) -> Result<(Vec<Move>, Vec<Move>)> {
    let (corrections, ambiguous) = detect_relabeling(units, dist, DEFAULT_RATIO_THRESHOLD);
    let (assigned, mut corrections): (Vec<Move>, Vec<Move>) = corrections.into_iter().partition(|c| is_auto(&units[c.index]));
    if !assigned.is_empty() {
        log(&format!(
            "automatic chromosome numbering: {} unit(s) given the number of their closest reference chromosome \
             (one-to-one k-mer matching)",
            assigned.len()
        ));
    }
    if !corrections.is_empty() {
        log(&format!(
            "chrom-label reconciliation: correcting {} mislabeled unit(s) (cross-source-file chromosome-numbering mismatch)",
            corrections.len()
        ));
        for c in &corrections {
            log(&format!(
                "  {}: declared chr{} -> chr{} (own-group dist={}, true-group dist={}, ratio={}x)",
                c.unit_id,
                c.old_chrom,
                c.new_chrom,
                pyf(c.own_dist, 4),
                pyf(c.alt_dist, 4),
                pyf(c.ratio, 1)
            ));
        }
    }
    if !ambiguous.is_empty() {
        log(&format!(
            "chrom-label reconciliation: {} ambiguous case(s) NOT auto-corrected (see matrix/chrom_label_corrections.tsv) \
             -- manual review recommended",
            ambiguous.len()
        ));
    }
    let moved: HashSet<usize> = assigned.iter().map(|c| c.index).collect();
    let unmatched: Vec<&str> = units
        .iter()
        .enumerate()
        .filter(|(i, u)| is_auto(u) && chrom_int(u) >= AUTO_OFFSET && !moved.contains(i))
        .map(|(_, u)| u["unit_id"].as_str())
        .collect();
    if !unmatched.is_empty() {
        log(&format!(
            "automatic chromosome numbering: {} sequence(s) matched no reference chromosome and keep provisional numbers \
             ({}{}): extra or fragmentary sequence, or a chromosome the reference haplotype lacks",
            unmatched.len(),
            unmatched[..unmatched.len().min(5)].join(", "),
            if unmatched.len() > 5 { ", ..." } else { "" }
        ));
    }
    corrections.extend(assigned);
    let mut renames = Vec::new();
    for c in &corrections {
        let u = &mut units[c.index];
        let new_id = new_unit_id(&u["hap"], &c.new_chrom);
        renames.push((u["unit_id"].clone(), new_id.clone()));
        u.insert("chrom".into(), c.new_chrom.clone());
        u.insert("unit_id".into(), new_id);
    }
    if !renames.is_empty() {
        rename_unit_files_batch(outdir, &renames)?;
    }

    let sets = detect_extra_sets(units, dist, SET_MATCH_RATIO, SET_MIN_UNITS);
    if !sets.is_empty() {
        let from: std::collections::BTreeSet<&str> = sets.iter().map(|c| units[c.index]["hap"].as_str()).collect();
        let to: std::collections::BTreeSet<&str> = sets.iter().filter_map(|c| c.new_hap.as_deref()).collect();
        log(&format!(
            "extra chromosome set(s): {} unit(s) of {} match the shared numbers one-to-one and become haplotype(s) {}",
            sets.len(),
            from.into_iter().collect::<Vec<_>>().join(", "),
            to.into_iter().collect::<Vec<_>>().join(", ")
        ));
        let mut renames = Vec::new();
        for c in &sets {
            let u = &mut units[c.index];
            let hap = c.new_hap.clone().unwrap();
            let new_id = new_unit_id(&hap, &c.new_chrom);
            log(&format!("  {} -> {new_id} ({} vs median {} to other numbers)", u["unit_id"], pyf(c.alt_dist, 4), pyf(c.own_dist, 4)));
            renames.push((u["unit_id"].clone(), new_id.clone()));
            u.insert("chrom".into(), c.new_chrom.clone());
            u.insert("hap".into(), hap);
            u.insert("unit_id".into(), new_id);
        }
        rename_unit_files_batch(outdir, &renames)?;
        corrections.extend(sets);
    }

    write_corrections_log(mdir, &corrections, &ambiguous)?;
    if !corrections.is_empty() {
        rewrite_sequences_tsv(seq_tsv, units)?;
    }
    Ok((corrections, ambiguous))
}

//! `summary`: plain-language answers to the four questions for one species
//! (summary.tsv, summary.md), read from the other stages' outputs. A port of
//! ploidyspec/summary.py; the sentences and their rules are the Python version's.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;

use anyhow::Result;

use crate::log;
use crate::omap::OMap;
use crate::panel::{copy_divergence, modal_copies, te_markers_row, TeRow};
use crate::pycsv;
use crate::pynum::{self, fmt_f};
use crate::te_subgenomes::panel_row as te_subgenomes_row;

pub const FIELDS: [&str; 5] = ["species", "question", "answer", "confidence", "evidence"];
const SPLIT_STATES: [&str; 3] = ["resolved_lineages", "fusion_lineages", "partially_resolved"];
const SET_PARTITION_Z: f64 = 10.0;
const PALEO_RATIO: f64 = 0.8;
const RESIDUAL_MIN_PAIRS: usize = 2;
const SEGMENTAL_MIN_FRAC: f64 = 0.3;
const BLOCK_ASYNC_CV: f64 = 0.15;
const LORE_MIN_BLOCKS: i64 = 2;
const LORE_MIN_BP: i64 = 4_000_000;
const RESIDUAL_TERMINAL_ONLY: f64 = 0.9;
const MIN_DUPLICATION_PAIRS: usize = 3;
const STRONG_PAIR_Z: f64 = 5.0;
/// A TE contrast this large is a strong TE split (about cross/within 2x).
const TE_CONTRAST: f64 = 1.0 / 3.0;

type Row = HashMap<String, String>;

/// Rows of a TSV, comment lines (#) left out; None when the file is missing.
pub fn read_rows(path: &Path) -> Option<Vec<Row>> {
    let text = fs::read_to_string(path).ok()?;
    let body: String = text.split_inclusive('\n').filter(|l| !l.starts_with('#')).collect();
    Some(pycsv::dict_rows(&body))
}

/// float(v), or None
pub fn num(v: Option<&String>) -> Option<f64> {
    v.and_then(|s| {
        let t = s.trim();
        match t.to_ascii_lowercase().as_str() {
            "nan" | "+nan" | "-nan" => Some(f64::NAN),
            "inf" | "+inf" | "infinity" => Some(f64::INFINITY),
            "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
            _ => t.parse().ok(),
        }
    })
}

/// format(x, ".{p}%")
fn pct(x: f64, p: usize) -> String {
    format!("{}%", fmt_f(x * 100.0, p))
}

/// Python's round(): halves to even
fn py_round(x: f64) -> i64 {
    x.round_ties_even() as i64
}

fn g_(r: &Row, k: &str) -> String {
    r.get(k).cloned().unwrap_or_default()
}

pub struct G {
    species: String,
    copies: i64,
    n_numbers: usize,
    cross: Option<f64>,
    n_pairs: usize,
    pair_chroms: Vec<(String, String)>,
    n_strong_pairs: usize,
    pair_depth: Option<f64>,
    pair_cv: Option<f64>,
    parts: Vec<Row>,
    summary: HashMap<String, String>,
    by_chrom: Vec<Row>,
    fusions: Vec<Row>,
    extra_sets: Vec<String>,
    subgenomes: HashMap<String, String>,
    te: Option<TeRow>,
    te_sub: Option<HashMap<&'static str, String>>,
    te_contrasts: Vec<f64>,
}

fn metric_map(path: &Path) -> HashMap<String, String> {
    read_rows(path).unwrap_or_default().into_iter().map(|r| (g_(&r, "metric"), g_(&r, "value"))).collect()
}

fn gather(outdir: &Path) -> G {
    let species = outdir.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    let (copies, n_numbers) = modal_copies(outdir);
    let (_, cross) = copy_divergence(outdir);
    let pairs = read_rows(&outdir.join("homeologs").join("homeolog_pairs.tsv")).unwrap_or_default();
    let depths: Vec<f64> = pairs.iter().filter(|r| !g_(r, "mean_distance").is_empty()).map(|r| g_(r, "mean_distance").parse().unwrap()).collect();
    let sync = read_rows(&outdir.join("structure").join("pair_synchrony.tsv")).and_then(|v| v.into_iter().next()).unwrap_or_default();
    let parts = read_rows(&outdir.join("structure").join("genome_partition.tsv")).unwrap_or_default();
    let summary = metric_map(&outdir.join("rediploidization").join("rediploidization_summary.tsv"));
    let by_chrom = read_rows(&outdir.join("rediploidization").join("rediploidization_by_chrom.tsv")).unwrap_or_default();
    let fusions: Vec<Row> = read_rows(&outdir.join("rediploidization").join("fusions.tsv")).unwrap_or_default().into_iter().filter(|r| g_(r, "status") == "fusion").collect();
    let fused: Vec<BTreeSet<String>> = fusions.iter().map(|f| g_(f, "components").split('+').map(String::from).collect()).collect();
    let independent: Vec<&Row> = pairs
        .iter()
        .filter(|r| {
            let p: BTreeSet<String> = [g_(r, "chrom_a"), g_(r, "chrom_b")].into_iter().collect();
            !fused.contains(&p)
        })
        .collect();
    let extra_sets: Vec<String> = read_rows(&outdir.join("matrix").join("chrom_label_corrections.tsv"))
        .unwrap_or_default()
        .iter()
        .filter(|r| g_(r, "status") == "extra_set")
        .map(|r| g_(r, "new_hap"))
        .filter(|h| !h.is_empty())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let te = te_markers_row(&species, outdir);
    let subgenomes = metric_map(&outdir.join("homeologs").join("subgenome_partition.tsv"));
    let lineage = read_rows(&outdir.join("subgenomes").join("te_marker_fraction_by_lineage.tsv")).unwrap_or_default();
    let n_strong_pairs = independent.iter().filter(|r| num(r.get("z_score")).filter(|z| *z != 0.0).map_or(0.0, |z| z.abs()) >= STRONG_PAIR_Z).count();
    G {
        species,
        copies: if !copies.is_empty() && copies.chars().all(|c| c.is_ascii_digit()) { copies.parse().unwrap() } else { 0 },
        n_numbers,
        cross,
        n_pairs: independent.len(),
        pair_chroms: independent.iter().map(|r| (g_(r, "chrom_a"), g_(r, "chrom_b"))).collect(),
        n_strong_pairs,
        pair_depth: (!depths.is_empty()).then(|| pynum::median(&depths)),
        pair_cv: num(sync.get("pair_depth_cv")),
        parts,
        summary,
        by_chrom,
        fusions,
        extra_sets,
        subgenomes,
        te,
        te_sub: te_subgenomes_row(outdir),
        te_contrasts: lineage.iter().filter_map(crate::subgenome_report::lineage_contrast).collect(),
    }
}

fn z_of(r: &Row) -> Option<f64> {
    num(r.get("z_score"))
}

/// truthy float: not None and not 0
fn truthy(x: Option<f64>) -> bool {
    x.is_some_and(|v| v != 0.0)
}

fn balanced_subgenomes(g: &G) -> Option<&Row> {
    let n = g.n_numbers as f64;
    let mut best: Option<&Row> = None;
    for r in &g.parts {
        let k: i64 = g_(r, "k").parse().unwrap();
        let z = z_of(r);
        let sizes: Vec<i64> = g_(r, "group_sizes").split(',').map(|s| s.parse().unwrap()).collect();
        let distinct: BTreeSet<i64> = sizes.iter().copied().collect();
        if !(3 <= k && (k as f64) < n / 4.0 && z.is_some_and(|z| z >= SET_PARTITION_Z) && distinct.len() == 1) {
            continue;
        }
        let mut group: HashMap<String, usize> = HashMap::new();
        for (gi, grp) in g_(r, "groups").split('|').enumerate() {
            for c in grp.split(',') {
                group.insert(c.trim().to_string(), gi);
            }
        }
        if g.pair_chroms.is_empty() || g.pair_chroms.iter().any(|(a, b)| group.get(a) == group.get(b)) {
            continue;
        }
        if best.is_none_or(|b| z.unwrap() > z_of(b).unwrap()) {
            best = Some(r);
        }
    }
    best
}

fn subgenome_repeats(g: &G) -> bool {
    let sg = &g.subgenomes;
    let (within, hom) = (num(sg.get("within_set_mean")), num(sg.get("cross_set_homeolog_mean")));
    sg.get("pair_test").map(String::as_str) == Some("cross_subgenome") && matches!((within, hom), (Some(w), Some(h)) if w < h)
}

struct Seg {
    frac: f64,
    pairs: i64,
    multi: i64,
    multi_list: String,
    cv: Option<f64>,
    blocks: i64,
    lore: i64,
    lore_bp: i64,
    lore_frac: f64,
    lore_terminal: Option<f64>,
    lore_pairs: String,
}

fn int_or0(s: Option<&String>) -> i64 {
    s.filter(|v| !v.is_empty()).map_or(0, |v| v.parse().unwrap())
}

fn segmental(g: &G) -> Option<Seg> {
    let s = &g.summary;
    if !s.contains_key("map_duplicated_frac") {
        return None;
    }
    Some(Seg {
        frac: num(s.get("map_duplicated_frac")).filter(|v| *v != 0.0).unwrap_or(0.0),
        pairs: int_or0(s.get("map_n_partner_pairs")),
        multi: int_or0(s.get("map_multi_partner_chromosomes")),
        multi_list: s.get("map_multi_partner_list").cloned().unwrap_or_default(),
        cv: num(s.get("map_block_dist_cv")),
        blocks: int_or0(s.get("map_n_blocks")),
        lore: int_or0(s.get("map_n_lore_blocks")),
        lore_bp: int_or0(s.get("map_lore_bp")),
        lore_frac: num(s.get("map_lore_frac")).filter(|v| *v != 0.0).unwrap_or(0.0),
        lore_terminal: num(s.get("map_lore_terminal_frac")),
        lore_pairs: s.get("map_lore_pairs").cloned().unwrap_or_default(),
    })
}

/// (sets per haplotype, base number x, basis, confidence)
fn duplicated_sets(g: &G) -> (i64, Option<i64>, String, &'static str) {
    let n = g.n_numbers as f64;
    if let Some(sub) = balanced_subgenomes(g) {
        let k: i64 = g_(sub, "k").parse().unwrap();
        let size: i64 = g_(sub, "group_sizes").split(',').next().unwrap().parse().unwrap();
        return (
            k,
            Some(size),
            format!("{k} subgenomes of {size} chromosome numbers each, crossed by every homeolog pair (genome partition z = {})", fmt_f(z_of(sub).unwrap(), 1)),
            "medium",
        );
    }
    let small: Vec<&Row> = g.parts.iter().filter(|r| g_(r, "k").parse::<i64>().unwrap() as f64 >= n / 4.0 && truthy(z_of(r)) && z_of(r).unwrap() >= SET_PARTITION_Z).collect();
    if !small.is_empty() {
        let mut best = small[0];
        for r in &small[1..] {
            if z_of(r).unwrap() > z_of(best).unwrap() {
                best = r;
            }
        }
        let sizes: Vec<i64> = g_(best, "group_sizes").split(',').map(|s| s.parse().unwrap()).collect();
        let mut counts: OMap<i64, usize> = OMap::new();
        for s in &sizes {
            *counts.entry_or(*s, || 0) += 1;
        }
        let (mut modal, mut count) = (0, 0);
        for (s, c) in counts.iter() {
            if *c > count {
                modal = *s;
                count = *c;
            }
        }
        if modal >= 2 {
            let uniform = count as f64 / sizes.len() as f64;
            let conf = if uniform >= 0.8 && z_of(best).unwrap() >= 15.0 { "high" } else { "medium" };
            return (
                modal,
                Some(g_(best, "k").parse().unwrap()),
                format!("{} groups of mostly {modal} chromosome numbers (genome partition z = {})", g_(best, "k"), fmt_f(z_of(best).unwrap(), 1)),
                conf,
            );
        }
    }
    if g.n_numbers > 0 && 2.0 * g.n_pairs as f64 / n >= 0.5 {
        let frac = 2.0 * g.n_pairs as f64 / n;
        return (2, Some(py_round(n / 2.0)), format!("{} homeolog pairs covering {} of numbers", g.n_pairs, pct(frac, 0)), if frac >= 0.8 { "high" } else { "medium" });
    }
    let k2: Vec<&Row> = g.parts.iter().filter(|r| g_(r, "k") == "2" && truthy(z_of(r)) && z_of(r).unwrap() >= SET_PARTITION_Z).collect();
    if let Some(r) = k2.first() {
        let sizes: Vec<i64> = g_(r, "group_sizes").split(',').map(|s| s.parse().unwrap()).collect();
        if *sizes.iter().min().unwrap() as f64 >= n / 4.0 {
            return (
                2,
                Some(py_round(n / 2.0)),
                format!("no accepted pairs, but a balanced two-group partition ({}, z = {})", g_(r, "group_sizes").replace(',', " vs "), fmt_f(z_of(r).unwrap(), 1)),
                "medium",
            );
        }
    }
    if let Some(seg) = segmental(g) {
        if seg.frac >= SEGMENTAL_MIN_FRAC && seg.pairs >= 2 {
            return (
                2,
                None,
                format!(
                    "segmental homeology: {} of the genome in homeolog blocks ({} chromosome pairs, {} chromosome(s) with blocks on two or more others)",
                    pct(seg.frac, 0),
                    seg.pairs,
                    seg.multi
                ),
                "medium",
            );
        }
    }
    (1, Some(g.n_numbers as i64), "no duplicated sets of chromosome numbers detected".into(), "medium")
}

fn further_signals(g: &G) -> (Vec<String>, Vec<String>) {
    let s = &g.summary;
    let (mut said, mut ev) = (Vec::new(), Vec::new());
    if let Some(seg) = segmental(g) {
        ev.push(format!(
            "homeology map: {} of the genome in {} homeolog blocks, {} chromosome pairs{}",
            pct(seg.frac, 0),
            seg.blocks,
            seg.pairs,
            seg.cv.map_or(String::new(), |cv| format!(", block-divergence CV {}", fmt_f(cv, 2)))
        ));
        if seg.multi != 0 && seg.pairs >= 2 {
            said.push(format!(
                "{} chromosome(s) carry blocks homeologous to two or more others ({}): fusions, fissions or translocations since the duplication",
                seg.multi,
                seg.multi_list.replace(';', ", ")
            ));
        }
        if seg.cv.is_some_and(|cv| cv >= BLOCK_ASYNC_CV) && seg.blocks >= 4 {
            said.push(format!("homeolog blocks diverged to different depths (CV {}), as when regions resolve at different times", fmt_f(seg.cv.unwrap(), 2)));
        }
        if seg.lore >= LORE_MIN_BLOCKS && seg.lore_bp >= LORE_MIN_BP {
            let where_ = if seg.lore_terminal.is_some_and(|t| t >= 0.5) { ", mostly at chromosome ends" } else { "" };
            said.push(format!(
                "{} low-divergence homeolog blocks ({} Mb, {} of the block span{where_}; {}): regions that stopped recombining later than the rest (delayed, LORe-like rediploidization), or a younger duplication",
                seg.lore,
                fmt_f(seg.lore_bp as f64 / 1e6, 0),
                pct(seg.lore_frac, 0),
                seg.lore_pairs.replace(';', ", ")
            ));
            ev.push(format!("LORe-like blocks: {}, {} Mb", seg.lore, fmt_f(seg.lore_bp as f64 / 1e6, 1)));
        }
    }
    let n_sw = int_or0(s.get("lineage_switch_chromosomes"));
    if n_sw != 0 {
        said.push(format!(
            "lineage switches on {n_sw} chromosome(s) ({}): a copy that is one lineage's sequence along part of its length and another's along the rest (homeologous exchange, or a phasing switch between copies)",
            s.get("lineage_switch_list").cloned().unwrap_or_default()
        ));
    }
    if let Some(f) = num(s.get("ibd_copy_frac")) {
        ev.push(format!(
            "identity by descent: {} of copy windows near-identical to another copy ({} tracts >= 1 Mb)",
            pct(f, 0),
            s.get("ibd_tracts").cloned().unwrap_or_else(|| "0".into())
        ));
        let n_masked = int_or0(s.get("ibd_masked_split_chromosomes"));
        if n_masked != 0 {
            said.push(format!(
                "split segments on {n_masked} chromosome(s) ({}) lie in near-identical copy pairs and are not counted: recent identity by descent (selfing or a bottleneck), not divergence between lineages",
                s.get("ibd_masked_split_list").cloned().unwrap_or_default().replace(';', ", ")
            ));
        }
    }
    let n_ex = int_or0(s.get("exchange_chromosomes"));
    if n_ex != 0 {
        said.push(format!(
            "homeologous-exchange candidates on {n_ex} chromosome(s), stretches closer to the homeolog than to the own homolog (exchange, or a contig placed on the wrong chromosome)"
        ));
        ev.push(format!("exchange: {}", s.get("exchange_list").cloned().unwrap_or_default()));
    }
    (said, ev)
}

fn also(said: &[String]) -> String {
    if said.is_empty() {
        String::new()
    } else {
        format!(" Also: {}.", said.join("; "))
    }
}

type Answer = (String, &'static str, String);

fn answer_ploidy(g: &G) -> Answer {
    let (c, n) = (g.copies, g.n_numbers);
    let (sets, x, basis, conf) = duplicated_sets(g);
    if c <= 1 {
        return (
            format!(
                "Not assessable from this assembly: only one usable haplotype ({n} chromosome numbers).{}",
                if sets > 1 { format!(" The numbers do form duplicated sets ({basis}).") } else { String::new() }
            ),
            "not assessable",
            basis,
        );
    }
    let mut text = format!("{c} haplotype copies of each of {n} chromosome numbers");
    let mut evidence = vec![format!("copies from the assembly ({c} per number)")];
    if !g.extra_sets.is_empty() {
        let mut files: BTreeMap<String, usize> = BTreeMap::new();
        for h in &g.extra_sets {
            *files.entry(h[..h.len() - 1].to_string()).or_default() += 1;
        }
        let held = files.iter().map(|(base, k)| format!("{base}'s file held {} chromosome sets", k + 1)).collect::<Vec<_>>().join("; ");
        text.push_str(&format!(" ({} split out: {held})", g.extra_sets.join(", ")));
        evidence.push("extra set(s) matched one-to-one to the shared numbers".into());
    }
    if c % 2 != 0 {
        text.push_str("; an odd copy number (triploid-like or higher odd ploidy)");
    }
    let head = basis.split(" (").next().unwrap().to_string();
    if sets > 1 && x.is_none() {
        text.push_str(&format!("; the genome is duplicated in blocks ({head}) reshuffled across chromosome numbers, so x is not read from the numbers"));
        evidence.push(basis.clone());
    } else if sets > 1 {
        text.push_str(&format!("; the numbers form sets of {sets} ({head}), so x ≈ {} and up to {}x relative to x", x.unwrap(), c * sets));
        evidence.push(basis.clone());
        if let (Some(pd), Some(cr)) = (g.pair_depth.filter(|v| *v != 0.0), g.cross.filter(|v| *v != 0.0)) {
            let ratio = pd / cr;
            evidence.push(format!("homeolog distance {} vs unrelated {}", fmt_f(pd, 3), fmt_f(cr, 3)));
            if ratio >= PALEO_RATIO && balanced_subgenomes(g).is_some() && subgenome_repeats(g) {
                text.push_str("; homeologs are nearly as diverged as unrelated chromosomes, but each subgenome carries its own repeats, so that distance need not mean an old duplication");
            } else if ratio >= PALEO_RATIO {
                text.push_str("; the sets are nearly as diverged as unrelated chromosomes, so they may be an old (paleo) duplication");
            }
        }
    } else if duplication_evidence(g) {
        let seg = segmental(g);
        let mut bits = Vec::new();
        if g.n_pairs > 0 {
            bits.push(format!("{} whole-chromosome homeolog pairs", g.n_pairs));
        }
        if let Some(s) = seg.as_ref().filter(|s| s.pairs != 0) {
            bits.push(format!("{} of the genome in homeolog blocks", pct(s.frac, 0)));
        }
        text.push_str(&format!("; an older duplication shows on part of the genome ({}), too little to read duplicated sets from", bits.join(", ")));
        evidence.push(bits.join(", "));
    } else {
        text.push_str("; no older duplicated sets detected");
    }
    text.push('.');
    (text, if sets > 1 { conf } else { "high" }, evidence.join("; "))
}

fn residual_pairs(g: &G) -> usize {
    let mut pairs: BTreeSet<BTreeSet<String>> = BTreeSet::new();
    for r in &g.by_chrom {
        if !truthy(num(r.get("residual_bp"))) {
            continue;
        }
        for item in g_(r, "residual_support").split(';').filter(|s| !s.is_empty()) {
            let (partner, vote) = match item.rfind(':') {
                Some(i) => (&item[..i], &item[i + 1..]),
                None => ("", item),
            };
            let (k, n) = vote.split_once('/').unwrap_or((vote, ""));
            let digits = |s: &str| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit());
            if !partner.is_empty() && digits(k) && digits(n) && k.parse::<f64>().unwrap() > n.parse::<f64>().unwrap() / 2.0 {
                pairs.insert([g_(r, "chrom"), partner.to_string()].into_iter().collect());
            }
        }
    }
    pairs.len()
}

/// (tested, hit, bp, terminal fraction, evidence, confidence)
fn residual(g: &G) -> Option<(i64, i64, i64, Option<f64>, String, &'static str)> {
    let s = &g.summary;
    if !s.contains_key("residual_tested_chromosomes") {
        return None;
    }
    let (tested, hit, bp): (i64, i64, i64) = (s["residual_tested_chromosomes"].parse().unwrap(), s["residual_chromosomes"].parse().unwrap(), s["residual_bp"].parse().unwrap());
    let term = num(s.get("residual_terminal_frac"));
    let controlled = s.get("residual_controlled").map(String::as_str) == Some("yes");
    let n_pairs = residual_pairs(g);
    let mut ev = format!("residual tetrasomy on {hit}/{tested} homeolog-paired chromosome numbers");
    if hit != 0 {
        ev.push_str(&format!(" ({n_pairs} pair(s)), {} Mb, {} of it terminal", fmt_f(bp as f64 / 1e6, 1), pct(term.unwrap(), 0)));
    }
    if !controlled {
        ev.push_str(" (no unrelated-chromosome control; shared repeats not excluded)");
    }
    let terminal_only = hit != 0 && term.is_some_and(|t| t >= RESIDUAL_TERMINAL_ONLY);
    if terminal_only {
        ev.push_str(" (all at chromosome ends: homeolog-specific subtelomeric repeats not excluded)");
    }
    Some((tested, hit, bp, term, ev, if controlled && !terminal_only { "medium" } else { "low" }))
}

fn state_counts(g: &G) -> (HashMap<String, usize>, HashMap<String, usize>) {
    let (mut s, mut b) = (HashMap::new(), HashMap::new());
    for r in &g.by_chrom {
        *s.entry(g_(r, "copy_state")).or_default() += 1;
        *b.entry(g_(r, "state_basis")).or_default() += 1;
    }
    (s, b)
}

fn odd_haplotype(g: &G, onediv: usize) -> Option<String> {
    let hap = g.summary.get("most_frequent_outlier_hap").cloned().unwrap_or_default();
    if !hap.contains('(') || onediv == 0 {
        return None;
    }
    let k: f64 = hap.split('(').nth(1).unwrap().split_whitespace().next().unwrap().parse().unwrap();
    (k >= 0.75 * onediv as f64).then_some(hap)
}

fn genome_formula(c: i64) -> String {
    format!("{}B", "A".repeat((c - 1) as usize))
}

fn one_copy_apart(g: &G, onediv: usize, ev: String) -> Answer {
    let hap = odd_haplotype(g, onediv);
    let formula = genome_formula(g.copies.max(3));
    if let Some(h) = &hap {
        let name = h.split(' ').next().unwrap();
        if g.extra_sets.iter().any(|e| e == name) {
            return (
                format!("{formula}-like: one divergent chromosome set ({name}, assembled as a second set in {}), the other copies as close as alleles.", &name[..name.len() - 1]),
                "high",
                ev,
            );
        }
        return (
            format!("One copy apart on most chromosomes, nearly always the same haplotype ({h}): most likely an assembly or phasing problem in that haplotype, unless the assembly was phased by subgenome."),
            "medium",
            ev,
        );
    }
    (format!("One copy apart on most chromosomes, changing haplotype between chromosomes: {formula}-like (one divergent genome copy)."), "medium", ev)
}

fn duplication_evidence(g: &G) -> bool {
    duplicated_sets(g).0 > 1 || g.n_strong_pairs >= MIN_DUPLICATION_PAIRS || segmental(g).is_some_and(|s| s.pairs >= MIN_DUPLICATION_PAIRS as i64)
}

fn fusion_only(g: &G) -> bool {
    g.copies < 3 && !g.fusions.is_empty() && g.n_pairs == 0
}

fn fusion_note(g: &G) -> String {
    let fus: BTreeSet<String> = g.fusions.iter().map(|f| format!("{} ({})", g_(f, "components"), f.get("hap").cloned().unwrap_or_else(|| "?".into()))).collect();
    format!(
        "{} fusion(s) on one haplotype only: {}; no homeolog pairs besides the fused components",
        fus.len(),
        fus.into_iter().collect::<Vec<_>>().join(", ")
    )
}

fn subgenome_note(g: &G) -> Option<(String, String)> {
    if let Some(sub) = balanced_subgenomes(g) {
        let k: i64 = g_(sub, "k").parse().unwrap();
        let groups = g_(sub, "groups");
        let size = groups.split('|').next().unwrap().matches(',').count() + 1;
        let mut text = format!(" The chromosome numbers form {k} subgenomes of {size} (z = {}) and every homeolog pair crosses them.", fmt_f(z_of(sub).unwrap(), 0));
        if subgenome_repeats(g) {
            text.push_str(" Non-homologous chromosomes within a subgenome are closer than homeologs across them: each subgenome carries its own repeats, as when diverged genomes merge.");
        }
        return Some((text, format!("subgenomes {groups} (z = {})", fmt_f(z_of(sub).unwrap(), 1))));
    }
    let sg = &g.subgenomes;
    if sg.get("pair_test").map(String::as_str) != Some("cross_subgenome") {
        return None;
    }
    let (within, hom) = (num(sg.get("within_set_mean")), num(sg.get("cross_set_homeolog_mean")));
    let a_bp = num(sg.get("set_a_bp")).filter(|v| *v != 0.0).unwrap_or(0.0);
    let b_bp = num(sg.get("set_b_bp")).filter(|v| *v != 0.0).unwrap_or(0.0);
    let n_of = |k: &str| sg.get(k).cloned().unwrap_or_default().split(',').count();
    let z = num(sg.get("z_score")).unwrap();
    let mut text = format!(
        " The chromosome numbers form two subgenomes ({} and {} numbers, size-independent z = {}) and every homeolog pair crosses them.",
        n_of("set_a"),
        n_of("set_b"),
        fmt_f(z, 0)
    );
    if let (Some(w), Some(h)) = (within, hom) {
        if w < h {
            text.push_str(&format!(
                " Non-homologous chromosomes within a subgenome are closer ({}) than homeologs across them ({}): each subgenome carries its own repeats, as when two diverged genomes merge.",
                fmt_f(w, 3),
                fmt_f(h, 3)
            ));
        }
    }
    if a_bp != 0.0 && b_bp != 0.0 {
        let (mx, mn) = (if b_bp > a_bp { b_bp } else { a_bp }, if b_bp < a_bp { b_bp } else { a_bp });
        if mx / mn >= 1.1 {
            text.push_str(&format!(" One subgenome is {}x the size of the other.", fmt_f(mx / mn, 2)));
        }
    }
    let ev = format!(
        "subgenomes {} | {} (z = {}); homeolog pairs tested across them",
        sg.get("set_a").cloned().unwrap_or_default(),
        sg.get("set_b").cloned().unwrap_or_default(),
        fmt_f(z, 1)
    );
    Some((text, ev))
}

fn answer_structure(g: &G) -> Answer {
    let (text, conf, ev) = answer_structure_core(g);
    match subgenome_note(g) {
        Some((t, e)) if !text.starts_with("Not assessable") => (text + &t, conf, format!("{ev}; {e}")),
        _ => (text, conf, ev),
    }
}

fn answer_structure_core(g: &G) -> Answer {
    let c = g.copies;
    let (states, bases) = state_counts(g);
    let st = |k: &str| *states.get(k).unwrap_or(&0);
    let bs = |k: &str| *bases.get(k).unwrap_or(&0);
    let n: usize = states.values().sum();
    let assessable = n - st("not_assessable");
    if c == 2 && fusion_only(g) {
        return (
            "Not assessable: two haplotypes and no duplicated sets to compare; the only homeolog-like pair comes from a fusion carried by one haplotype. Diploid-like as assembled.".into(),
            "not assessable",
            fusion_note(g),
        );
    }
    if c == 2 && !duplication_evidence(g) {
        return (
            "Not assessable: two haplotypes and no duplicated sets to compare. Diploid-like as assembled.".into(),
            "not assessable",
            format!("{} whole-chromosome homeolog pair(s); no duplicated sets", g.n_pairs),
        );
    }
    if c <= 1 || assessable == 0 {
        if let Some(seg) = segmental(g).filter(|s| c == 2 && s.pairs != 0) {
            return (
                "Not assessable: duplicated blocks are detected (homeology map), but no whole-chromosome homeolog pairs to read the copies across.".into(),
                "not assessable",
                format!("homeology map: {} of the genome in blocks, {} chromosome pairs; no whole-chromosome pairs", pct(seg.frac, 0), seg.pairs),
            );
        }
        if c == 2 && g.n_pairs == 0 && st("resolved_lineages") == 0 {
            return (
                "Not assessable: two haplotypes and no duplicated sets to compare. Diploid-like as assembled.".into(),
                "not assessable",
                "no homeolog pairs, no genome partition".into(),
            );
        }
        return ("Not assessable from this assembly.".into(), "not assessable", "fewer than three copies and nothing to pool".into());
    }
    let split: usize = SPLIT_STATES.iter().map(|s| st(s)).sum();
    let (tet, onediv) = (st("tetrasomic_like"), st("one_divergent_copy"));
    let frac = |k: usize| k as f64 / assessable as f64;
    let ev = format!(
        "{assessable} chromosome numbers assessed: {split} split into lineages, {tet} tetrasomic-like, {onediv} one divergent copy, {} candidate",
        st("candidate")
    );
    let pooled = bs("homeolog_pool") + bs("partition_pool");
    if c == 2 || pooled as f64 >= assessable as f64 / 2.0 {
        let via_partition = bs("partition_pool") > bs("homeolog_pool");
        if onediv as f64 >= assessable as f64 / 2.0 {
            return one_copy_apart(g, onediv, ev);
        }
        if frac(tet) >= 0.5 {
            return ("Auto-like: the duplicated sets are about as close as alleles, so the copies look interchangeable across chromosome numbers.".into(), "medium", ev);
        }
        if let Some(res) = residual(g).filter(|_| residual_pairs(g) >= RESIDUAL_MIN_PAIRS) {
            return (
                format!(
                    "Auto-like origin, mostly rediploidized: the duplicated sets have separated along most of their length, but {} of {} paired chromosome numbers keep stretches where the homeologs are as close as alleles (residual tetrasomy). That is expected after an autopolyploidization; recent homeologous exchanges in an allopolyploid can leave similar stretches.",
                    res.1, res.0
                ),
                res.5,
                format!("{ev}; {}", res.4),
            );
        }
        if frac(split) >= 0.6 {
            let cv1 = g.pair_cv.filter(|v| *v != 0.0).unwrap_or(1.0);
            let conf = if via_partition { "medium" } else if cv1 <= 0.06 { "high" } else { "medium" };
            let why = if via_partition {
                "a genome-wide partition (no accepted pairs)".to_string()
            } else if let Some(cv) = g.pair_cv {
                format!("homeolog pairs (pair-depth CV {})", fmt_f(cv, 2))
            } else {
                "homeolog pairs".to_string()
            };
            return (format!("Allo-like (disomic-like): the duplicated sets do not interchange, from {why}. This is also what a long-rediploidized autopolyploid looks like."), conf, ev);
        }
        return ("Mixed: some duplicated sets look interchangeable, others separate.".into(), "medium", ev);
    }
    if onediv as f64 >= assessable as f64 / 2.0 {
        return one_copy_apart(g, onediv, ev);
    }
    if frac(split) >= 0.6 {
        return (
            "Allo-like (disomic-like): most chromosomes split into two lineages. A long-rediploidized autopolyploid would look the same.".into(),
            if frac(split) >= 0.8 { "high" } else { "medium" },
            ev,
        );
    }
    if frac(tet) >= 0.6 && g.fusions.is_empty() {
        return ("Auto-like (tetrasomic-like): on most chromosomes all copies are about equally close.".into(), if frac(tet) >= 0.8 { "high" } else { "medium" }, ev);
    }
    ("Mixed: tetrasomic-like and split chromosomes in one genome (see rediploidization).".into(), "medium", ev)
}

fn agree(text: &str) -> (i64, i64) {
    let mut it = text.split('/');
    match (it.next().and_then(|a| a.trim().parse().ok()), it.next().and_then(|b| b.trim().parse().ok()), it.next()) {
        (Some(a), Some(b), None) => (a, b),
        _ => (0, 0),
    }
}

fn answer_te_subgenomes(t: &HashMap<&'static str, String>) -> Answer {
    let get = |k: &str| t.get(k).cloned().unwrap_or_default();
    let cf = num(Some(&get("consistent_frac"))).unwrap();
    let nm = num(Some(&get("null_max"))).unwrap();
    let (a, b) = agree(&get("sets_agreeing"));
    let blocks = get("blocks_call");
    let mut ev = format!(
        "subgenome-specific repeats: consistent fraction {} vs shuffled max {} (p = {}), k = {} clusters of {} copies, {a}/{b} sets agree with homeolog distance",
        fmt_f(cf, 2),
        fmt_f(nm, 3),
        get("p"),
        get("k"),
        get("cluster_sizes")
    );
    if !blocks.is_empty() && blocks != "n/a" {
        ev.push_str(&format!("; blocks-only run: {blocks} ({})", get("blocks_consistent_frac")));
    }
    match get("call").as_str() {
        "subgenome_specific_repeats" => {
            let conf = if cf >= 0.5 && b != 0 && a as f64 / b as f64 >= 0.9 { "high" } else { "medium" };
            (
                format!(
                    "Subgenome-specific repeats: the same repeat k-mers mark one group of copies across chromosome numbers ({}), as when progenitors with separate TE histories merged (allo-like). An autopolyploid's copies differ chromosome by chromosome instead.",
                    get("clusters")
                ),
                conf,
                ev,
            )
        }
        "none_disagrees_with_distance" => (
            format!("Repeat k-mers split the copies beyond the null, but the split agrees with homeolog distance on only {a}/{b} sets, so it is not read as subgenomes (an odd haplotype, or repeat turnover after the duplication)."),
            "low",
            ev,
        ),
        "none_too_few_sets" => (format!("Repeat k-mers split the copies beyond the null, but only {b} set(s) can be checked against homeolog distance; not called."), "low", ev),
        "none_length_confounded" => (
            "Repeat k-mers split the copies, but the split follows chromosome length (one cluster takes the shorter homeolog) and the blocks-only run does not hold up; not called.".into(),
            "low",
            ev,
        ),
        "none_within_null" => ("No subgenome-specific repeats: the repeat split is no stronger than with copies shuffled.".into(), "medium", ev),
        _ => (
            "No subgenome-specific repeats: copies differ in repeat content chromosome by chromosome, not as subgenomes. Expected for an autopolyploid, or for an allopolyploid whose progenitors shared their repeat landscape.".into(),
            "medium",
            ev,
        ),
    }
}

fn answer_te(g: &G) -> Answer {
    if let Some(t) = &g.te_sub {
        return answer_te_subgenomes(t);
    }
    let Some(te) = &g.te else { return ("TE markers not run for this species.".into(), "not assessable", String::new()) };
    let abs_frac = te.te_marker_fraction_mean.clone();
    if !g.te_contrasts.is_empty() {
        // a contrast of 1/3: markers across the lineages twice as frequent as within
        let strong = g.te_contrasts.iter().filter(|s| **s >= TE_CONTRAST).count();
        let med = pynum::median(&g.te_contrasts);
        let ev = format!(
            "TE contrast >= 0.33 (more markers across lineages than within) on {strong}/{} chromosomes (median {}); absolute te_marker_fraction {abs_frac} (reference only)",
            g.te_contrasts.len(),
            fmt_f(med, 2)
        );
        if strong >= 1.max(g.te_contrasts.len() / 4) {
            let onediv = g.by_chrom.iter().filter(|r| g_(r, "copy_state") == "one_divergent_copy").count();
            if odd_haplotype(g, onediv).is_some() {
                return (
                    "Repeat content differs between the split copies on several chromosomes, but the split isolates the same odd haplotype throughout, so this may reflect that haplotype's assembly rather than separate TE histories.".into(),
                    "low",
                    ev,
                );
            }
            return ("Repeat history tracks the lineages on several chromosomes: separate TE histories in the split copies.".into(), "medium", ev);
        }
        if strong != 0 {
            return (format!("Repeat history tracks the lineages on {strong} chromosome(s) only."), "low", ev);
        }
        return ("Repeat history does not track the copies' lineages (no within-genome TE contrast).".into(), "medium", ev);
    }
    (
        "Only the absolute marker fraction is available (two copies per number); it does not separate diploid, auto- and allopolyploid, so no reading is made from it.".into(),
        "not assessable",
        format!("te_marker_fraction mean {abs_frac}"),
    )
}

fn answer_rediploidization(g: &G) -> Answer {
    let (states, _) = state_counts(g);
    let st = |k: &str| *states.get(k).unwrap_or(&0);
    let c = g.copies;
    let fus: BTreeSet<String> = g.fusions.iter().map(|f| g_(f, "components")).collect();
    let split: usize = SPLIT_STATES.iter().map(|s| st(s)).sum();
    let tet = st("tetrasomic_like");
    let regional = g.by_chrom.iter().filter(|r| g_(r, "split_extent") == "regional" && matches!(g_(r, "copy_state").as_str(), "partially_resolved" | "candidate")).count();
    let mut ev = Vec::new();
    if !fus.is_empty() {
        ev.push(format!("{} fusion(s): {}", fus.len(), fus.iter().cloned().collect::<Vec<_>>().join(", ")));
    }
    if c >= 3 {
        ev.push(format!("{split} split / {tet} tetrasomic-like chromosomes; {regional} regional split(s)"));
    }
    let res = residual(g);
    if let Some(r) = &res {
        ev.push(r.4.clone());
    }
    if let Some(cv) = g.pair_cv {
        ev.push(format!("pair-depth CV {}", fmt_f(cv, 2)));
    }
    let (said, more) = further_signals(g);
    ev.extend(more);
    let ev = ev.join("; ");
    let also = also(&said);
    if !fus.is_empty() && fusion_only(g) {
        return (
            "Not read as rediploidization: a fusion carried by one haplotype, with no duplicated sets otherwise, is a fusion polymorphism or a scaffolding join.".into(),
            "medium",
            fusion_note(g),
        );
    }
    if !fus.is_empty() {
        return (format!("Yes: {} chromosome fusion(s) between copies, which separate fused and unfused lineages (the snow carp mechanism).{also}", fus.len()), "high", ev);
    }
    if c >= 3 && split != 0 && tet != 0 {
        let floor = (0.1 * (split + tet) as f64).max(2.0);
        if split as f64 >= floor {
            return (format!("Likely under way: some chromosomes have split into lineages while others stay tetrasomic-like.{also}"), "medium", ev);
        }
        return (format!("Little sign: {split} chromosome(s) partly split among tetrasomic-like ones.{also}"), "low", ev);
    }
    if c >= 3 && tet != 0 && split == 0 {
        return (format!("No sign yet: copies interchangeable throughout.{also}"), "medium", ev);
    }
    if c >= 3 && split != 0 && tet == 0 {
        return (format!("Split throughout: either rediploidization is complete or the genome was allo-like from the start; these data cannot tell which.{also}"), "medium", ev);
    }
    if c < 3 && !duplication_evidence(g) {
        return ("Not assessable: no duplicated sets to read rediploidization from.".into(), "not assessable", ev);
    }
    if let Some(r) = res.as_ref().filter(|r| c < 3 && r.1 != 0) {
        let where_ = r.3.map_or(String::new(), |t| format!(", {} of it at chromosome ends", pct(t, 0)));
        return (
            format!(
                "Partly: {} of {} homeolog-paired chromosome numbers keep stretches of residual tetrasomy ({} Mb{where_}) where the homeologs are still as close as alleles; elsewhere they have diverged.{also}",
                r.1,
                r.0,
                fmt_f(r.2 as f64 / 1e6, 1)
            ),
            r.5,
            ev,
        );
    }
    let seg = segmental(g);
    if c < 3 && res.is_some() && seg.as_ref().is_some_and(|s| s.multi != 0 && s.pairs >= 2) {
        return (format!("Advanced: no stretch where homeologs are as close as alleles, and the karyotype has been rearranged since the duplication.{also}"), "medium", ev);
    }
    if let Some(r) = res.as_ref().filter(|_| c < 3) {
        return (
            format!("Diverged throughout the paired chromosomes: no stretch where homeologs are as close as alleles. Rediploidization is complete, or the genome was allo-like from the start.{also}"),
            r.5,
            ev,
        );
    }
    if g.pair_cv.is_some_and(|cv| cv >= 0.15) {
        return ("Possibly: ancient pairs diverged to different depths (asynchronous resolution).".into(), "low", ev);
    }
    if c == 2 && g.n_pairs != 0 {
        return ("Not tested along the chromosomes (run --with-windowed-homeologs for the residual-tetrasomy test); ancient pairs are synchronous.".into(), "low", ev);
    }
    let onediv = st("one_divergent_copy");
    if c >= 3 && onediv != 0 && onediv as f64 >= states.values().sum::<usize>() as f64 / 2.0 {
        return (
            format!("Not assessable: the copies split as one divergent set ({}-like), not into lineages within a duplicated genome.{also}", genome_formula(c)),
            "not assessable",
            ev,
        );
    }
    ("Not assessable from this assembly.".into(), "not assessable", ev)
}

/// The four answers: (species, question, answer, confidence, evidence) rows.
pub fn summarize_species(outdir: &Path) -> Vec<[String; 5]> {
    let g = gather(outdir);
    let qs: [(&str, fn(&G) -> Answer); 4] = [
        ("ploidy", answer_ploidy),
        ("origin_like_structure", answer_structure),
        ("te_markers", answer_te),
        ("rediploidization", answer_rediploidization),
    ];
    qs.iter()
        .map(|(q, f)| {
            let (text, conf, ev) = f(&g);
            [g.species.clone(), q.to_string(), text, conf.to_string(), ev]
        })
        .collect()
}

fn to_markdown(rows: &[[String; 5]]) -> String {
    let species = rows.first().map_or(String::new(), |r| r[0].clone());
    let title = |q: &str| match q {
        "ploidy" => "Ploidy",
        "origin_like_structure" => "Auto-like or allo-like?",
        "te_markers" => "TE markers",
        _ => "Rediploidization",
    };
    let mut out = vec![format!("# {species}"), String::new()];
    for r in rows {
        out.push(format!("## {}", title(&r[1])));
        out.push(String::new());
        out.push(r[2].clone());
        out.push(String::new());
        out.push(format!("*Confidence:* {}{}", r[3], if r[4].is_empty() { String::new() } else { format!("  \n*Evidence:* {}", r[4]) }));
        out.push(String::new());
    }
    out.join("\n")
}

pub fn summary(outdir: &Path) -> Result<()> {
    let rows = summarize_species(outdir);
    let mut text = pycsv::row(&FIELDS);
    for r in &rows {
        text.push_str(&pycsv::row(r));
    }
    fs::write(outdir.join("summary.tsv"), text)?;
    fs::write(outdir.join("summary.md"), to_markdown(&rows) + "\n")?;
    log(&format!("wrote summary.tsv and summary.md in {}", outdir.display()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_formatting() {
        // format(x, ".0%") and round() as Python does them
        assert_eq!(pct(0.125, 0), "12%");
        assert_eq!(pct(0.5, 0), "50%");
        assert_eq!(py_round(3.5), 4);
        assert_eq!(py_round(4.5), 4);
        assert_eq!(py_round(5.0), 5);
    }
}

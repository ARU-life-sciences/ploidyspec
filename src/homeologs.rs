//! `homeologs`: ancient homeolog pairs between chromosome numbers, the two-way
//! subgenome partition, and K subgenomes from homeolog groups. A port of
//! ploidyspec/homeologs.py, subgenome_sets.py and structure.py's
//! agglomerative_merge_sequence; figures are drawn by the Python version.
//!
//! Exactness: statistics.mean/pstdev/median, builtin sum(), numpy's mean and
//! median, random.Random and '.6g' come from pynum and match Python bit for bit.
//! The size model's least squares (np.linalg.lstsq, LAPACK gelsd) and X @ beta
//! (BLAS) cannot be reproduced to the last bit; here a Jacobi SVD with gelsd's
//! cutoff gives the same minimum-norm solution up to rounding, which reaches the
//! outputs only through values printed to 2-6 digits (see dev/golden).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Result};

use crate::kmers::{load_sequences, UnitRow};
use crate::log;
use crate::pycsv;
use crate::pynum::{self, fmt_f, fmt_g, PyNum, PyRandom};

pub const DEFAULT_MIN_EFFECT: f64 = 0.02;
const LENGTH_ADJUST_MIN_PAIRS: usize = 10;
const SUBGENOME_Z: f64 = 10.0;
const SUBGENOME_MIN_FRAC: f64 = 0.25;
const SUBGENOME_PERMUTATIONS: usize = 200;
const SUBGENOME_SEED: u64 = 20261021;
// subgenome_sets.py
const SETS_Z: f64 = 6.0;
const RESTARTS: usize = 10;
const NULL_REPS: usize = 50;
const SETS_SEED: u64 = 20261111;
const MIN_GROUPS: usize = 3;

extern "C" {
    /// the C library's erf, which CPython's math.erf calls
    fn erf(x: f64) -> f64;
}

fn py_erf(x: f64) -> f64 {
    unsafe { erf(x) }
}

type Pair = (i64, i64);

/// An insertion-ordered {pair: value} (a Python dict keyed by (i, j)).
#[derive(Clone, Default)]
pub struct Pairs {
    items: Vec<(Pair, f64)>,
    idx: HashMap<Pair, usize>,
}

impl Pairs {
    fn insert(&mut self, k: Pair, v: f64) {
        match self.idx.get(&k) {
            Some(&i) => self.items[i].1 = v,
            None => {
                self.idx.insert(k, self.items.len());
                self.items.push((k, v));
            }
        }
    }
    fn get(&self, k: &Pair) -> Option<f64> {
        self.idx.get(k).map(|&i| self.items[i].1)
    }
    fn at(&self, k: &Pair) -> f64 {
        self.get(k).expect("pair present")
    }
    fn iter(&self) -> impl Iterator<Item = (Pair, f64)> + '_ {
        self.items.iter().copied()
    }
    fn values(&self) -> Vec<f64> {
        self.items.iter().map(|x| x.1).collect()
    }
    fn filter(&self, f: impl Fn(Pair) -> bool) -> Pairs {
        let mut out = Pairs::default();
        for (k, v) in self.iter() {
            if f(k) {
                out.insert(k, v);
            }
        }
        out
    }
}

pub fn homeologs_dir(outdir: &Path) -> Result<PathBuf> {
    let d = outdir.join("homeologs");
    fs::create_dir_all(&d)?;
    Ok(d)
}

fn chr(c: i64) -> String {
    format!("chr{c:02}")
}

fn py_bool(b: bool) -> &'static str {
    if b {
        "True"
    } else {
        "False"
    }
}

// ---------- inputs ----------

/// whole_chrom_distance_matrix.csv: {unit: {unit: distance}}
fn load_distance_matrix(outdir: &Path) -> Result<HashMap<String, HashMap<String, f64>>> {
    let text = fs::read_to_string(outdir.join("matrix").join("whole_chrom_distance_matrix.csv"))?;
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.trim_end_matches('\r').split(',').collect()).collect();
    let ids: Vec<&str> = rows[0][1..].to_vec();
    let mut mat = HashMap::new();
    for (i, row) in rows[1..].iter().enumerate() {
        let m: HashMap<String, f64> = row[1..].iter().enumerate().map(|(j, v)| (ids[j].to_string(), v.parse().unwrap())).collect();
        mat.insert(ids[i].to_string(), m);
    }
    Ok(mat)
}

fn chrom_groups(units: &[UnitRow]) -> BTreeMap<i64, Vec<String>> {
    let mut g: BTreeMap<i64, Vec<String>> = BTreeMap::new();
    for u in units {
        g.entry(u["chrom"].trim().parse().unwrap()).or_default().push(u["unit_id"].clone());
    }
    g
}

fn cross_chrom_distances(groups: &BTreeMap<i64, Vec<String>>, mat: &HashMap<String, HashMap<String, f64>>) -> Pairs {
    let nums: Vec<i64> = groups.keys().copied().collect();
    let mut out = Pairs::default();
    for (ii, &i) in nums.iter().enumerate() {
        for &j in &nums[ii + 1..] {
            let vals: Vec<f64> = groups[&i].iter().flat_map(|a| groups[&j].iter().map(move |b| mat[a][b])).collect();
            out.insert((i, j), pynum::mean(&vals));
        }
    }
    out
}

/// {chrom: mean length of its copies}: an int when exact, as statistics.mean.
fn chrom_lengths(units: &[UnitRow]) -> BTreeMap<i64, PyNum> {
    let mut by: BTreeMap<i64, Vec<i64>> = BTreeMap::new();
    for u in units {
        by.entry(u["chrom"].trim().parse().unwrap()).or_default().push(u["length"].trim().parse().unwrap());
    }
    by.into_iter()
        .map(|(c, v)| {
            let s: i128 = v.iter().map(|&x| x as i128).sum();
            let n = v.len() as i128;
            let m = if s % n == 0 { PyNum::Int((s / n) as i64) } else { PyNum::Float(pynum::mean_int(&v)) };
            (c, m)
        })
        .collect()
}

fn as_f64(x: PyNum) -> f64 {
    match x {
        PyNum::Int(i) => i as f64,
        PyNum::Float(f) => f,
    }
}

/// int(sum(...)): truncation toward zero, as Python's int(float).
fn py_int(x: PyNum) -> i64 {
    match x {
        PyNum::Int(i) => i,
        PyNum::Float(f) => f.trunc() as i64,
    }
}

// ---------- the size model ----------

/// Least squares, minimum norm, singular values below eps * max(n, p) * s_max
/// dropped (np.linalg.lstsq(rcond=None)), by one-sided Jacobi SVD.
pub fn lstsq(x: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let p = x.first().map_or(0, |r| r.len());
    let mut u: Vec<Vec<f64>> = (0..p).map(|j| (0..n).map(|i| x[i][j]).collect()).collect(); // columns
    let mut v: Vec<Vec<f64>> = (0..p).map(|j| (0..p).map(|i| if i == j { 1.0 } else { 0.0 }).collect()).collect();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    for _sweep in 0..60 {
        let mut rotated = false;
        for i in 0..p {
            for j in (i + 1)..p {
                let alpha = dot(&u[i], &u[i]);
                let beta = dot(&u[j], &u[j]);
                let gamma = dot(&u[i], &u[j]);
                if gamma == 0.0 || gamma.abs() <= f64::EPSILON * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for k in 0..n {
                    let (a, b) = (u[i][k], u[j][k]);
                    u[i][k] = c * a - s * b;
                    u[j][k] = s * a + c * b;
                }
                for k in 0..p {
                    let (a, b) = (v[i][k], v[j][k]);
                    v[i][k] = c * a - s * b;
                    v[j][k] = s * a + c * b;
                }
            }
        }
        if !rotated {
            break;
        }
    }
    let sig: Vec<f64> = u.iter().map(|c| dot(c, c).sqrt()).collect();
    let smax = sig.iter().cloned().fold(0.0, f64::max);
    let cutoff = f64::EPSILON * n.max(p) as f64 * smax;
    let mut b = vec![0.0; p];
    for k in 0..p {
        if sig[k] > cutoff && sig[k] > 0.0 {
            let coef = dot(&u[k], y) / (sig[k] * sig[k]);
            for (bi, vi) in b.iter_mut().zip(&v[k]) {
                *bi += coef * vi;
            }
        }
    }
    b
}

fn matvec(x: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    x.iter().map(|r| r.iter().zip(b).fold(0.0, |acc, (a, c)| acc + a * c)).collect()
}

/// Rows [1, log La + log Lb, |log La - log Lb|(, same set)].
fn size_design(keys: &[Pair], lengths: &BTreeMap<i64, PyNum>, sets: Option<&HashMap<i64, usize>>) -> Vec<Vec<f64>> {
    keys.iter()
        .map(|&(a, b)| {
            let (la, lb) = (as_f64(lengths[&a]).ln(), as_f64(lengths[&b]).ln());
            let mut row = vec![1.0, la + lb, (la - lb).abs()];
            if let Some(s) = sets {
                row.push(if s[&a] == s[&b] { 1.0 } else { 0.0 });
            }
            row
        })
        .collect()
}

/// Least squares twice reweighted to drop points beyond 3 robust SD: (beta, spread).
fn robust_fit(x: &[Vec<f64>], y: &[f64]) -> (Vec<f64>, f64) {
    let mut w = vec![1.0; y.len()];
    let mut beta = Vec::new();
    let mut spread = 0.0;
    for _ in 0..3 {
        let xw: Vec<Vec<f64>> = x.iter().zip(&w).map(|(r, wi)| r.iter().map(|v| v * wi).collect()).collect();
        let yw: Vec<f64> = y.iter().zip(&w).map(|(a, b)| a * b).collect();
        beta = lstsq(&xw, &yw);
        let fit = matvec(x, &beta);
        let r: Vec<f64> = y.iter().zip(&fit).map(|(a, b)| a - b).collect();
        let med = pynum::np_median(&r);
        let dev: Vec<f64> = r.iter().map(|v| (v - med).abs()).collect();
        spread = 1.4826 * pynum::np_median(&dev);
        if spread == 0.0 {
            spread = 1e-9;
        }
        w = r.iter().map(|v| if v.abs() < 3.0 * spread { 1.0 } else { 0.0 }).collect();
    }
    (beta, spread)
}

fn length_adjust(pair_dist: &Pairs, lengths: &BTreeMap<i64, PyNum>, sets: Option<&HashMap<i64, usize>>) -> Pairs {
    let keys: Vec<Pair> = pair_dist.iter().map(|x| x.0).filter(|(a, b)| lengths.contains_key(a) && lengths.contains_key(b)).collect();
    if keys.len() < LENGTH_ADJUST_MIN_PAIRS {
        return pair_dist.clone();
    }
    let x = size_design(&keys, lengths, sets);
    let y: Vec<f64> = keys.iter().map(|k| pair_dist.at(k)).collect();
    let (beta, _) = robust_fit(&x, &y);
    let mut out = pair_dist.clone();
    if sets.is_none() {
        let mean = pynum::np_mean(&y);
        let fit = matvec(&x, &beta);
        for (i, k) in keys.iter().enumerate() {
            out.insert(*k, mean + (y[i] - fit[i]));
        }
        return out;
    }
    let size: Vec<f64> = x.iter().map(|r| r[1] * beta[1] + r[2] * beta[2]).collect();
    let smean = pynum::np_mean(&size);
    for (i, k) in keys.iter().enumerate() {
        out.insert(*k, y[i] - size[i] + smean);
    }
    out
}

// ---------- clustering (structure.py) ----------

fn sym_of(pairs: &Pairs) -> HashMap<Pair, f64> {
    let mut s = HashMap::new();
    for ((a, b), d) in pairs.iter() {
        s.insert((a, b), d);
        s.insert((b, a), d);
    }
    s
}

fn cluster_mean_dist(dist: &HashMap<Pair, f64>, c1: &[i64], c2: &[i64]) -> Option<f64> {
    let vals: Vec<PyNum> = c1.iter().flat_map(|a| c2.iter().filter_map(move |b| dist.get(&(*a, *b)).map(|d| PyNum::Float(*d)))).collect();
    if vals.is_empty() {
        return None;
    }
    Some(as_f64(pynum::py_sum(&vals)) / vals.len() as f64)
}

/// (k, clusters) from k = len(chroms) down to 1, average linkage.
pub fn agglomerative_merge_sequence(dist: &HashMap<Pair, f64>, chroms: &[i64]) -> Vec<(usize, Vec<Vec<i64>>)> {
    let mut clusters: Vec<Vec<i64>> = chroms.iter().map(|&c| vec![c]).collect();
    let mut seq = vec![(clusters.len(), clusters.clone())];
    while clusters.len() > 1 {
        let mut best: Option<(f64, usize, usize)> = None;
        for i in 0..clusters.len() {
            for j in (i + 1)..clusters.len() {
                let Some(d) = cluster_mean_dist(dist, &clusters[i], &clusters[j]) else { continue };
                if best.is_none_or(|b| d < b.0) {
                    best = Some((d, i, j));
                }
            }
        }
        let Some((_, i, j)) = best else { break };
        let cj = clusters.remove(j);
        clusters[i].extend(cj);
        seq.push((clusters.len(), clusters.clone()));
    }
    seq
}

// ---------- subgenome partition ----------

struct Partition {
    sets: HashMap<i64, usize>,
    groups: Vec<Vec<i64>>, // sorted
    effect: f64,
    z: f64,
    accepted: bool,
}

fn subgenome_partition(pair_dist: &Pairs, lengths: &BTreeMap<i64, PyNum>) -> Option<Partition> {
    let nums: Vec<i64> = lengths.keys().copied().collect();
    let keys: Vec<Pair> = pair_dist.iter().map(|x| x.0).filter(|(a, b)| lengths.contains_key(a) && lengths.contains_key(b)).collect();
    if nums.len() < 6 || keys.len() < LENGTH_ADJUST_MIN_PAIRS {
        return None;
    }
    let sym = sym_of(pair_dist);
    let groups = agglomerative_merge_sequence(&sym, &nums).into_iter().find(|(k, _)| *k == 2).map(|x| x.1)?;
    let sets: HashMap<i64, usize> = groups.iter().enumerate().flat_map(|(gi, g)| g.iter().map(move |&c| (c, gi))).collect();
    let y: Vec<f64> = keys.iter().map(|k| pair_dist.at(k)).collect();
    let effect = |assign: &HashMap<i64, usize>| {
        let (beta, spread) = robust_fit(&size_design(&keys, lengths, Some(assign)), &y);
        -beta[3] / spread
    };
    let obs = effect(&sets);
    let mut rng = PyRandom::new(SUBGENOME_SEED);
    let n0 = groups[0].len();
    let mut null = Vec::with_capacity(SUBGENOME_PERMUTATIONS);
    for _ in 0..SUBGENOME_PERMUTATIONS {
        let mut pool = nums.clone();
        rng.shuffle(&mut pool);
        let assign: HashMap<i64, usize> = pool.iter().enumerate().map(|(i, &c)| (c, if i < n0 { 0 } else { 1 })).collect();
        null.push(effect(&assign));
    }
    let mut sd = pynum::pstdev(&null);
    if sd == 0.0 {
        sd = 1e-9;
    }
    let z = (obs - pynum::mean(&null)) / sd;
    let balanced = groups.iter().map(|g| g.len()).min().unwrap() as f64 >= SUBGENOME_MIN_FRAC * nums.len() as f64;
    let sorted_groups = groups
        .iter()
        .map(|g| {
            let mut g = g.clone();
            g.sort_unstable();
            g
        })
        .collect();
    Some(Partition { sets, groups: sorted_groups, effect: obs, z, accepted: balanced && z >= SUBGENOME_Z })
}

// ---------- pair tests ----------

fn fit_background(distances: &[f64]) -> (f64, f64) {
    let mut sample = distances.to_vec();
    let sd = |v: &[f64]| {
        let s = pynum::pstdev(v);
        if s == 0.0 {
            1e-9
        } else {
            s
        }
    };
    let mut mean = pynum::mean(&sample);
    let mut stdev = sd(&sample);
    for _ in 0..3 {
        let kept: Vec<f64> = distances.iter().copied().filter(|&d| d >= mean - 2.0 * stdev).collect();
        if kept.len() < 2 || kept.len() == sample.len() {
            break;
        }
        sample = kept;
        mean = pynum::mean(&sample);
        stdev = sd(&sample);
    }
    (mean, stdev)
}

struct Evidence {
    p: HashMap<Pair, f64>,
    q: HashMap<Pair, f64>,
    z: HashMap<Pair, f64>,
}

fn empirical_pvalues(pair_dist: &Pairs) -> (HashMap<Pair, f64>, HashMap<Pair, f64>) {
    let (mean, stdev) = fit_background(&pair_dist.values());
    let sqrt2 = 2.0f64.sqrt();
    let mut p = HashMap::new();
    let mut z = HashMap::new();
    for (k, d) in pair_dist.iter() {
        let zz = (d - mean) / stdev;
        z.insert(k, zz);
        p.insert(k, 0.5 * (1.0 + py_erf(zz / sqrt2)));
    }
    (p, z)
}

fn bh_qvalues(keys: &[Pair], p: &HashMap<Pair, f64>) -> HashMap<Pair, f64> {
    let n = keys.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| p[&keys[a]].partial_cmp(&p[&keys[b]]).unwrap());
    let mut q = vec![0.0; n];
    let mut running = 1.0f64;
    for rank in (1..=n).rev() {
        let idx = order[rank - 1];
        let v = p[&keys[idx]] * n as f64 / rank as f64;
        if v < running {
            running = v;
        }
        q[idx] = running;
    }
    keys.iter().enumerate().map(|(i, k)| (*k, q[i])).collect()
}

/// (i, j, distance, p, q, z)
type Accepted = (i64, i64, f64, f64, f64, f64);

struct Detection {
    accepted: Vec<Accepted>,
    unmatched: Vec<i64>,
    background: Vec<f64>,
    ev: Evidence,
}

fn detect_homeolog_pairs(pair_dist: &Pairs, chrom_nums: &[i64], fdr_alpha: f64, min_effect: f64) -> Detection {
    let (p, z) = empirical_pvalues(pair_dist);
    let keys: Vec<Pair> = pair_dist.iter().map(|x| x.0).collect();
    let q = bh_qvalues(&keys, &p);
    let max_distance = (1.0 - min_effect) * pynum::median(&pair_dist.values());
    let mut sorted: Vec<(Pair, f64)> = pair_dist.iter().collect();
    sorted.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let mut matched: HashSet<i64> = HashSet::new();
    let mut accepted = Vec::new();
    for ((i, j), d) in sorted {
        if q[&(i, j)] > fdr_alpha || d > max_distance {
            continue;
        }
        if matched.contains(&i) || matched.contains(&j) {
            continue;
        }
        matched.insert(i);
        matched.insert(j);
        accepted.push((i, j, d, p[&(i, j)], q[&(i, j)], z[&(i, j)]));
    }
    let unmatched = chrom_nums.iter().copied().filter(|c| !matched.contains(c)).collect();
    let acc: HashSet<Pair> = accepted.iter().map(|a| (a.0, a.1)).collect();
    let background = pair_dist.iter().filter(|(k, _)| !acc.contains(k)).map(|x| x.1).collect();
    Detection { accepted, unmatched, background, ev: Evidence { p, q, z } }
}

// ---------- subgenome sets (subgenome_sets.py) ----------

struct SubgenomeSets {
    k: usize,
    groups: Vec<Vec<i64>>,
    other: Vec<Vec<i64>>,
    sets: Vec<Vec<i64>>,
    within: f64,
    cross: f64,
    z: f64,
    accepted: bool,
}

fn homeolog_groups(pair_dist: &Pairs, nums: &[i64]) -> Option<(usize, Vec<Vec<i64>>, Vec<Vec<i64>>)> {
    let sym = sym_of(pair_dist);
    let mut best: Option<((usize, usize), usize, Vec<Vec<i64>>)> = None;
    for (m, clusters) in agglomerative_merge_sequence(&sym, nums) {
        if m < MIN_GROUPS || m as f64 > nums.len() as f64 / 2.0 {
            continue;
        }
        // Counter(len >= 2 sizes).most_common(1): the most frequent, first seen on ties
        let mut sizes: Vec<(usize, usize)> = Vec::new();
        for c in clusters.iter().filter(|c| c.len() >= 2) {
            match sizes.iter_mut().find(|s| s.0 == c.len()) {
                Some(s) => s.1 += 1,
                None => sizes.push((c.len(), 1)),
            }
        }
        let Some(&(k, n)) = sizes.iter().fold(None, |acc: Option<&(usize, usize)>, s| match acc {
            Some(a) if a.1 >= s.1 => Some(a),
            _ => Some(s),
        }) else {
            continue;
        };
        let key = (k * n, m);
        if n >= MIN_GROUPS && best.as_ref().is_none_or(|b| key > b.0) {
            let sorted: Vec<Vec<i64>> = clusters
                .iter()
                .map(|c| {
                    let mut c = c.clone();
                    c.sort_unstable();
                    c
                })
                .collect();
            best = Some((key, k, sorted));
        }
    }
    let (_, k, clusters) = best?;
    let (g, o): (Vec<_>, Vec<_>) = clusters.into_iter().partition(|c| c.len() == k);
    Some((k, g, o))
}

fn permutations(k: usize) -> Vec<Vec<usize>> {
    // itertools.permutations(range(k)): lexicographic
    let mut out = Vec::new();
    let mut cur: Vec<usize> = (0..k).collect();
    loop {
        out.push(cur.clone());
        let Some(i) = (0..k.saturating_sub(1)).rev().find(|&i| cur[i] < cur[i + 1]) else { break };
        let j = (i + 1..k).rev().find(|&j| cur[j] > cur[i]).unwrap();
        cur.swap(i, j);
        cur[i + 1..].reverse();
    }
    out
}

fn within(d: &HashMap<Pair, f64>, groups: &[Vec<i64>], lab: &[Vec<usize>], k: usize) -> f64 {
    let mut vals = Vec::new();
    for s in 0..k {
        let members: Vec<i64> = groups.iter().enumerate().map(|(i, g)| g[lab[i][s]]).collect();
        for a in 0..members.len() {
            for b in (a + 1)..members.len() {
                vals.push(d[&(members[a], members[b])]);
            }
        }
    }
    pynum::mean(&vals)
}

fn best_labels(d: &HashMap<Pair, f64>, groups: &[Vec<i64>], k: usize, rng: &mut PyRandom, restarts: usize) -> (f64, Vec<Vec<usize>>) {
    let perms = permutations(k);
    let mut best: Option<(f64, Vec<Vec<usize>>)> = None;
    for _ in 0..restarts {
        let mut lab: Vec<Vec<usize>> = groups.iter().map(|_| perms[rng.randbelow(perms.len() as u32) as usize].clone()).collect();
        let mut cur = within(d, groups, &lab, k);
        let mut improved = true;
        while improved {
            improved = false;
            for i in 0..groups.len() {
                let mut keep = lab[i].clone();
                for p in &perms {
                    lab[i] = p.clone();
                    let s = within(d, groups, &lab, k);
                    if s < cur - 1e-12 {
                        cur = s;
                        keep = lab[i].clone();
                        improved = true;
                    }
                }
                lab[i] = keep;
            }
        }
        if best.as_ref().is_none_or(|b| cur < b.0) {
            best = Some((cur, lab.clone()));
        }
    }
    best.unwrap()
}

fn subgenome_sets(adjusted: &Pairs, lengths: &BTreeMap<i64, PyNum>, pair_dist: &Pairs) -> Option<SubgenomeSets> {
    let nums: Vec<i64> = lengths.keys().copied().collect();
    let (k, groups, other) = homeolog_groups(&pair_dist.filter(|(a, b)| lengths.contains_key(&a) && lengths.contains_key(&b)), &nums)?;
    let d = sym_of(adjusted);
    let mut rng = PyRandom::new(SETS_SEED);
    let (obs, lab) = best_labels(&d, &groups, k, &mut rng, RESTARTS);
    let sets: Vec<Vec<i64>> = (0..k)
        .map(|s| {
            let mut v: Vec<i64> = groups.iter().enumerate().map(|(i, g)| g[lab[i][s]]).collect();
            v.sort_unstable();
            v
        })
        .collect();
    let gid: BTreeMap<i64, usize> = groups.iter().enumerate().flat_map(|(i, g)| g.iter().map(move |&c| (c, i))).collect();
    let grouped: Vec<i64> = gid.keys().copied().collect();
    let mut cross_keys = Vec::new();
    for (ai, &a) in grouped.iter().enumerate() {
        for &b in &grouped[ai + 1..] {
            if gid[&a] != gid[&b] {
                cross_keys.push((a, b));
            }
        }
    }
    let set_of: HashMap<i64, usize> = sets.iter().enumerate().flat_map(|(s, m)| m.iter().map(move |&c| (c, s))).collect();
    let cross_vals: Vec<f64> = cross_keys.iter().filter(|k| set_of[&k.0] != set_of[&k.1]).map(|k| d[k]).collect();
    let cross = pynum::mean(&cross_vals);
    let mut vals: Vec<f64> = cross_keys.iter().map(|k| d[k]).collect();
    let mut null = Vec::with_capacity(NULL_REPS);
    for _ in 0..NULL_REPS {
        rng.shuffle(&mut vals);
        let mut dn = d.clone();
        for (&(a, b), &v) in cross_keys.iter().zip(&vals) {
            dn.insert((a, b), v);
            dn.insert((b, a), v);
        }
        null.push(best_labels(&dn, &groups, k, &mut rng, 3).0);
    }
    let mut sd = pynum::pstdev(&null);
    if sd == 0.0 {
        sd = 1e-9;
    }
    let z = (pynum::mean(&null) - obs) / sd;
    Some(SubgenomeSets { k, groups, other, sets, within: obs, cross, z, accepted: z >= SETS_Z })
}

fn bp_of(lengths: &BTreeMap<i64, PyNum>, members: &[i64]) -> i64 {
    py_int(pynum::py_sum(&members.iter().map(|c| lengths[c]).collect::<Vec<_>>()))
}

fn write_metric_rows(path: &Path, rows: &[(String, String)]) -> Result<()> {
    let mut text = pycsv::row(&["metric", "value"]);
    for (k, v) in rows {
        text.push_str(&pycsv::row(&[k.as_str(), v.as_str()]));
    }
    fs::write(path, text)?;
    Ok(())
}

fn run_subgenome_sets(hdir: &Path, units: &[UnitRow], mat: &HashMap<String, HashMap<String, f64>>) -> Result<()> {
    let pair_dist = cross_chrom_distances(&chrom_groups(units), mat);
    let lengths = chrom_lengths(units);
    let res = subgenome_sets(&length_adjust(&pair_dist, &lengths, None), &lengths, &pair_dist);
    let mut rows: Vec<(String, String)> = Vec::new();
    if let Some(r) = &res {
        let join = |g: &[i64]| g.iter().map(|&c| chr(c)).collect::<Vec<_>>().join(",");
        rows.push(("K".into(), r.k.to_string()));
        rows.push(("n_groups".into(), r.groups.len().to_string()));
        rows.push(("groups_left_out".into(), r.other.iter().map(|g| join(g)).collect::<Vec<_>>().join(" | ")));
        rows.push(("accepted".into(), if r.accepted { "yes" } else { "no" }.into()));
        rows.push(("z_score".into(), fmt_f(r.z, 2)));
        rows.push(("within_set_mean".into(), fmt_f(r.within, 5)));
        rows.push(("cross_set_mean".into(), fmt_f(r.cross, 5)));
        for (s, members) in r.sets.iter().enumerate() {
            rows.push((format!("set_{}", s + 1), join(members)));
            rows.push((format!("set_{}_bp", s + 1), bp_of(&lengths, members).to_string()));
        }
    }
    write_metric_rows(&hdir.join("subgenome_sets.tsv"), &rows)?;
    match &res {
        None => log("subgenome sets: no homeolog groups of equal size"),
        Some(r) => log(&format!(
            "subgenome sets: {} sets from {} homeolog groups of {}, z = {} ({})",
            r.k,
            r.groups.len(),
            r.k,
            fmt_f(r.z, 1),
            if r.accepted { "accepted" } else { "not accepted" }
        )),
    }
    Ok(())
}

// ---------- the stage ----------

fn load_pair_resolution_flags(outdir: &Path) -> HashMap<(String, String), bool> {
    let mut flags = HashMap::new();
    let Ok(text) = fs::read_to_string(outdir.join("matrix").join("whole_chrom_pairs.tsv")) else { return flags };
    for r in pycsv::dict_rows(&text) {
        let Some(v) = r.get("resolution_limited") else { return HashMap::new() };
        let lim = matches!(v.as_str(), "True" | "true" | "1");
        let (a, b) = (r["unit_a"].clone(), r["unit_b"].clone());
        flags.insert(if a <= b { (a, b) } else { (b, a) }, lim);
    }
    flags
}

/// (any limited, n limited, n total), None when a combination has no flag.
fn chrom_pair_resolution_status(groups: &BTreeMap<i64, Vec<String>>, flags: &HashMap<(String, String), bool>, i: i64, j: i64) -> Option<(bool, usize, usize)> {
    let mut n_lim = 0;
    let mut n = 0;
    for a in &groups[&i] {
        for b in &groups[&j] {
            let key = if a <= b { (a.clone(), b.clone()) } else { (b.clone(), a.clone()) };
            let s = *flags.get(&key)?;
            n_lim += s as usize;
            n += 1;
        }
    }
    Some((n_lim > 0, n_lim, n))
}

pub fn homeologs(outdir: &Path, fdr_alpha: f64, min_effect: f64) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() || !outdir.join("matrix").join("whole_chrom_distance_matrix.csv").exists() {
        bail!("{} or its matrix/ outputs not found -- run the `matrix` stage first", seq_tsv.display());
    }
    let units = load_sequences(&seq_tsv)?;
    let mat = load_distance_matrix(outdir)?;
    let groups = chrom_groups(&units);
    let chrom_nums: Vec<i64> = groups.keys().copied().collect();
    if chrom_nums.len() < 4 {
        log(&format!("only {} chromosome numbers -- too few to search for a paleopolyploid pairing", chrom_nums.len()));
        return Ok(());
    }
    let pair_dist = cross_chrom_distances(&groups, &mat);
    let lengths = chrom_lengths(&units);
    let part = subgenome_partition(&pair_dist, &lengths);
    let sets = part.as_ref().filter(|p| p.accepted).map(|p| &p.sets);
    let mut adjusted = length_adjust(&pair_dist, &lengths, None);
    let mut det = detect_homeolog_pairs(&adjusted, &chrom_nums, fdr_alpha, min_effect);
    let mut pair_test = "genome";
    if let Some(sets) = sets {
        let set_adjusted = length_adjust(&pair_dist, &lengths, Some(sets));
        let cross_in = set_adjusted.filter(|(a, b)| sets.get(&a) != sets.get(&b));
        let cross = detect_homeolog_pairs(&cross_in, &chrom_nums, fdr_alpha, min_effect);
        if cross.accepted.len() > det.accepted.len() {
            pair_test = "cross_subgenome";
            adjusted = set_adjusted;
            // {**genome-wide, **cross-set} for p, q and z
            let mut ev = det.ev;
            ev.p.extend(cross.ev.p);
            ev.q.extend(cross.ev.q);
            ev.z.extend(cross.ev.z);
            det = Detection { accepted: cross.accepted, unmatched: cross.unmatched, background: cross.background, ev };
        }
    }
    if let Some(p) = &part {
        log(&format!(
            "subgenome partition: {} vs {} numbers, size-independent z = {} ({}); pair test: {pair_test}",
            p.groups[0].len(),
            p.groups[1].len(),
            fmt_f(p.z, 1),
            if sets.is_some() { "accepted" } else { "not accepted" }
        ));
    }
    let accepted: Vec<Accepted> = det.accepted.iter().map(|&(i, j, _, p, q, z)| (i, j, pair_dist.at(&(i, j)), p, q, z)).collect();
    let flags = load_pair_resolution_flags(outdir);
    let status: HashMap<Pair, Option<(bool, usize, usize)>> =
        accepted.iter().map(|a| ((a.0, a.1), chrom_pair_resolution_status(&groups, &flags, a.0, a.1))).collect();
    let hdir = homeologs_dir(outdir)?;

    let mut by_d = accepted.clone();
    by_d.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap());
    let mut text = pycsv::row(&[
        "chrom_a", "chrom_b", "mean_distance", "z_score", "p_value", "q_value", "n_haplotype_copy_pairs",
        "resolution_limited", "n_resolution_limited_of_total",
    ]);
    for &(i, j, d, p, q, z) in &by_d {
        let st = status[&(i, j)];
        text.push_str(&pycsv::row(&[
            chr(i),
            chr(j),
            fmt_f(d, 6),
            fmt_f(z, 3),
            fmt_g(p, 6),
            fmt_g(q, 6),
            (groups[&i].len() * groups[&j].len()).to_string(),
            st.map_or("NA".to_string(), |s| py_bool(s.0).to_string()),
            st.map_or("NA".to_string(), |s| format!("{}/{}", s.1, s.2)),
        ]));
    }
    fs::write(hdir.join("homeolog_pairs.tsv"), text)?;

    if det.background.is_empty() {
        log(&format!("candidate ancient homeolog pairs: {} pairs (no background)", accepted.len()));
    } else {
        let bg_min = det.background.iter().cloned().fold(f64::INFINITY, f64::min);
        log(&format!(
            "candidate ancient homeolog pairs: {} pairs across {} of {} chromosomes (FDR alpha={fdr_alpha}, background min={} mean={})",
            accepted.len(),
            2 * accepted.len(),
            chrom_nums.len(),
            fmt_f(bg_min, 4),
            fmt_f(pynum::mean(&det.background), 4)
        ));
    }
    if !det.unmatched.is_empty() {
        log(&format!(
            "  no significant ancestral partner found for: {}",
            det.unmatched.iter().map(|&c| chr(c)).collect::<Vec<_>>().join(", ")
        ));
    }

    // subgenome_partition.tsv
    let mut rows: Vec<(String, String)> = vec![("pair_test".into(), pair_test.into())];
    if let Some(p) = &part {
        let hom: HashSet<Pair> = accepted.iter().map(|a| (a.0, a.1)).collect();
        let s = &p.sets;
        let within: Vec<f64> = pair_dist.iter().filter(|((a, b), _)| s[a] == s[b]).map(|x| x.1).collect();
        let across: Vec<f64> = pair_dist.iter().filter(|(k, _)| s[&k.0] != s[&k.1] && !hom.contains(k)).map(|x| x.1).collect();
        let homd: Vec<f64> = hom.iter().filter(|k| s[&k.0] != s[&k.1]).map(|k| pair_dist.at(k)).collect();
        let m5 = |v: &[f64]| if v.is_empty() { String::new() } else { fmt_f(pynum::mean(v), 5) };
        let join = |g: &[i64]| g.iter().map(|&c| chr(c)).collect::<Vec<_>>().join(",");
        rows.push(("accepted".into(), if p.accepted { "yes" } else { "no" }.into()));
        rows.push(("z_score".into(), fmt_f(p.z, 2)));
        rows.push(("same_set_effect_sd".into(), fmt_f(p.effect, 2)));
        rows.push(("set_a".into(), join(&p.groups[0])));
        rows.push(("set_b".into(), join(&p.groups[1])));
        rows.push(("set_a_bp".into(), bp_of(&lengths, &p.groups[0]).to_string()));
        rows.push(("set_b_bp".into(), bp_of(&lengths, &p.groups[1]).to_string()));
        rows.push(("within_set_mean".into(), m5(&within)));
        rows.push(("cross_set_mean".into(), m5(&across)));
        rows.push(("cross_set_homeolog_mean".into(), m5(&homd)));
    }
    write_metric_rows(&hdir.join("subgenome_partition.tsv"), &rows)?;
    run_subgenome_sets(&hdir, &units, &mat)?;

    // homeolog_candidates_ranked.tsv: every pair by adjusted distance
    let acc_keys: HashSet<Pair> = accepted.iter().map(|a| (a.0, a.1)).collect();
    let mut ranked: Vec<(Pair, f64)> = pair_dist.iter().collect();
    ranked.sort_by(|a, b| adjusted.at(&a.0).partial_cmp(&adjusted.at(&b.0)).unwrap());
    let mut text = pycsv::row(&["chrom_a", "chrom_b", "distance", "adjusted_distance", "z_score", "p_value", "q_value", "accepted"]);
    for &((i, j), d) in &ranked {
        text.push_str(&pycsv::row(&[
            chr(i),
            chr(j),
            fmt_f(d, 6),
            fmt_f(adjusted.at(&(i, j)), 6),
            fmt_f(det.ev.z[&(i, j)], 3),
            fmt_g(det.ev.p[&(i, j)], 6),
            fmt_g(det.ev.q[&(i, j)], 6),
            py_bool(acc_keys.contains(&(i, j))).to_string(),
        ]));
    }
    fs::write(hdir.join("homeolog_candidates_ranked.tsv"), text)?;

    // ploidy_ancestry_summary.tsv
    let own: HashMap<i64, Option<f64>> = groups
        .iter()
        .map(|(&c, ids)| {
            if ids.len() < 2 {
                return (c, None);
            }
            let mut vals = Vec::new();
            for a in 0..ids.len() {
                for b in (a + 1)..ids.len() {
                    vals.push(mat[&ids[a]][&ids[b]]);
                }
            }
            (c, Some(pynum::mean(&vals)))
        })
        .collect();
    let mut partner: HashMap<i64, i64> = HashMap::new();
    for a in &accepted {
        partner.insert(a.0, a.1);
        partner.insert(a.1, a.0);
    }
    let mut text = pycsv::row(&[
        "chrom", "n_haplotype_copies", "own_mean_distance", "homeolog_partner", "homeolog_distance", "homeolog_z",
        "homeolog_q", "distance_ratio",
    ]);
    let mut n_with = 0;
    for (&c, ids) in &groups {
        let o = own[&c];
        let mut row = vec![chr(c), ids.len().to_string(), o.map_or(String::new(), |v| fmt_f(v, 6))];
        match partner.get(&c) {
            None => row.extend(std::iter::repeat_n(String::new(), 5)),
            Some(&pc) => {
                n_with += 1;
                let key = if c < pc { (c, pc) } else { (pc, c) };
                let hd = pair_dist.at(&key);
                let ratio = match (o, own[&pc]) {
                    (Some(a), Some(b)) if (a + b) / 2.0 > 0.0 => fmt_f(hd / ((a + b) / 2.0), 2),
                    _ => String::new(),
                };
                row.extend([chr(pc), fmt_f(hd, 6), fmt_f(det.ev.z[&key], 3), fmt_g(det.ev.q[&key], 6), ratio]);
            }
        }
        text.push_str(&pycsv::row(&row));
    }
    fs::write(hdir.join("ploidy_ancestry_summary.tsv"), text)?;
    log(&format!(
        "  wrote homeolog_candidates_ranked.tsv ({} pairs, including FDR-rejected) and ploidy_ancestry_summary.tsv \
         ({n_with}/{} chromosomes with an accepted ancient partner)",
        ranked.len(),
        chrom_nums.len()
    ));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn permutations_are_lexicographic() {
        assert_eq!(permutations(3), vec![vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2], vec![1, 2, 0], vec![2, 0, 1], vec![2, 1, 0]]);
        assert_eq!(permutations(1), vec![vec![0]]);
    }

    #[test]
    fn lstsq_solves_and_handles_rank_deficiency() {
        // y = 1 + 2x exactly
        let x: Vec<Vec<f64>> = (0..6).map(|i| vec![1.0, i as f64]).collect();
        let y: Vec<f64> = (0..6).map(|i| 1.0 + 2.0 * i as f64).collect();
        let b = lstsq(&x, &y);
        assert!((b[0] - 1.0).abs() < 1e-12 && (b[1] - 2.0).abs() < 1e-12);
        // two identical columns: the minimum-norm solution splits the coefficient
        let x: Vec<Vec<f64>> = (0..6).map(|_| vec![1.0, 1.0]).collect();
        let y = vec![3.0; 6];
        let b = lstsq(&x, &y);
        assert!((b[0] - 1.5).abs() < 1e-12 && (b[1] - 1.5).abs() < 1e-12, "{b:?}");
    }
}

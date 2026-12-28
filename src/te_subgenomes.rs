//! The `te` stage's subgenome-specific repeat k-mers, with a shuffle null,
//! homeologous sets across chromosome numbers and likelihood window painting
//! (te_subgenomes/, te_subgenomes_blocks/). A port of ploidyspec/te_subgenomes.py.
//!
//! Contract (see dev/golden/README.md): the deterministic parts reproduce the
//! Python version exactly -- k-mer codes and counts, the differential calls
//! (float32 densities as numpy computes them), the phi matrix (exact integer
//! counts, float32 arithmetic in numpy's order), average-linkage clusters
//! (hclust.rs, scipy 1.16.2's code), consistency, the distance and length
//! checks, the haplotype guard and the painting. The two random draws -- the
//! subsample above --max-kmers and the shuffle null -- use this port's own
//! seeded generator, not numpy's PCG64 stream, so null_mean, null_max and p
//! differ by sampling noise (and, above --max-kmers, the subsample); the call
//! should not. Painting log-likelihoods use the C library's log, numpy its own
//! SIMD log: llr may differ in its last bit.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Result};

use crate::hclust::{condensed, fcluster_maxclust, linkage_average};
use crate::kmers::{ensure_chrom_fasta, load_sequences, Sources};
use crate::log;
use crate::pycsv;
use crate::pynum::{self, fmt_f, fmt_g};

const SENTINEL: u32 = u32::MAX;
const DIRS: [&str; 2] = ["te_subgenomes", "te_subgenomes_blocks"];

#[derive(Clone, Debug)]
pub struct Opts {
    pub k: usize,
    pub min_high: u32,
    pub ratio: f64,
    pub max_kmers: usize,
    pub null: usize,
    pub max_k: usize,
    pub window: usize,
    pub llr: f64,
    pub min_run: usize,
    pub seed: u64,
    pub blocks: bool,
    pub no_paint: bool,
    pub k_tolerance: f64,
    pub min_consistent: f64,
    pub min_agree: f64,
    pub min_agree_sets: usize,
    pub confound_frac: f64,
    pub confound_ratio: f64,
    pub hap_split_max: f64,
    pub min_hap_pairs: usize,
    pub threads: usize,
}

// ---------- random numbers (this port's own; see the module docs) ----------

fn splitmix(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

/// xoshiro256** seeded by splitmix64 from one or more numbers.
struct Rng([u64; 4]);

impl Rng {
    fn new(seeds: &[u64]) -> Rng {
        let mut x = 0x5eed_u64;
        for &s in seeds {
            x ^= splitmix(&mut x.wrapping_add(s));
        }
        Rng([splitmix(&mut x), splitmix(&mut x), splitmix(&mut x), splitmix(&mut x)])
    }
    fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let r = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    /// uniform in 0..n (Lemire, unbiased)
    fn below(&mut self, n: usize) -> usize {
        let n = n as u64;
        loop {
            let m = (self.next() as u128) * (n as u128);
            if (m as u64) >= n.wrapping_neg() % n {
                return (m >> 64) as usize;
            }
        }
    }
}

// ---------- k-mers ----------

struct Unit {
    unit_id: String,
    hap: String,
    chrom: i64,
    seq_id: String,
    length: i64,
    fa: PathBuf,
    ivals: Option<Vec<(i64, i64)>>,
    block_bp: Option<i64>,
}

fn load_units(outdir: &Path, threads: usize) -> Result<Vec<Unit>> {
    let rows = load_sequences(&outdir.join("sequences.tsv"))?;
    let mut sources = Sources::default();
    let mut out = Vec::new();
    for r in rows {
        let r: HashMap<String, String> = r.into_iter().map(|(k, v)| (k, v.trim().to_string())).collect();
        let fa = ensure_chrom_fasta(&mut sources, &r, outdir, threads)?;
        out.push(Unit {
            unit_id: r["unit_id"].clone(),
            hap: r["hap"].clone(),
            chrom: r["chrom"].parse()?,
            seq_id: r["seq_id"].clone(),
            length: r["length"].parse()?,
            fa,
            ivals: None,
            block_bp: None,
        });
    }
    Ok(out)
}

/// Canonical k-mer code per position (A=0 C=1 G=2 T=3, first base in the high
/// bits; reverse complement likewise), SENTINEL where the k-mer has a non-ACGT base.
fn unit_codes(u: &Unit, k: usize) -> Result<Vec<u32>> {
    let raw = fs::read(&u.fa)?;
    let nl = raw.iter().position(|&b| b == b'\n').unwrap_or(raw.len());
    let header = std::str::from_utf8(&raw[1.min(nl)..nl])?.split_whitespace().next().unwrap_or("");
    if header != u.seq_id {
        bail!("{}: header {header} != {} (stale chroms cache?)", u.fa.display(), u.seq_id);
    }
    let lut = |c: u8| -> u8 {
        match c {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        }
    };
    let body: Vec<u8> = raw.get(nl + 1..).unwrap_or(&[]).iter().filter(|&&b| b != b'\n' && b != b'\r').map(|&b| lut(b)).collect();
    if body.len() < k {
        return Ok(Vec::new());
    }
    let mask: u64 = if k == 16 { u32::MAX as u64 } else { (1u64 << (2 * k)) - 1 };
    let (mut fw, mut rc) = (0u64, 0u64);
    let mut last_bad: isize = -1;
    let mut out = Vec::with_capacity(body.len() - k + 1);
    for (i, &x) in body.iter().enumerate() {
        if x > 3 {
            last_bad = i as isize;
        }
        let v = (x & 3) as u64;
        fw = ((fw << 2) | v) & mask;
        rc = (rc >> 2) | ((3 - v) << (2 * (k - 1)));
        if i + 1 >= k {
            let p = i + 1 - k;
            out.push(if last_bad >= p as isize { SENTINEL } else { fw.min(rc) as u32 });
        }
    }
    Ok(out)
}

/// (sorted distinct codes, their counts), SENTINEL left out.
fn sorted_counts(mut codes: Vec<u32>) -> (Vec<u32>, Vec<u32>) {
    codes.retain(|&c| c != SENTINEL);
    codes.sort_unstable();
    let (mut uniq, mut cnt) = (Vec::new(), Vec::new());
    for c in codes {
        if uniq.last() == Some(&c) {
            *cnt.last_mut().unwrap() += 1;
        } else {
            uniq.push(c);
            cnt.push(1u32);
        }
    }
    (uniq, cnt)
}

/// Run `f` on each item with up to `threads` at a time; results in order.
fn par_map<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(&T) -> Result<R> + Sync) -> Result<Vec<R>> {
    let slots: Vec<std::sync::Mutex<Option<Result<R>>>> = items.iter().map(|_| std::sync::Mutex::new(None)).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads.max(1).min(items.len().max(1)) {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= items.len() {
                    break;
                }
                *slots[i].lock().unwrap() = Some(f(&items[i]));
            });
        }
    });
    slots.into_iter().map(|s| s.into_inner().unwrap().expect("every item processed")).collect()
}

// ---------- sets, calls ----------

/// Homeologous sets: copies of a chromosome number joined with its homeolog
/// partners' (union-find over numbers, as homeologous_sets).
fn homeologous_sets(outdir: &Path, units: &[Unit]) -> (Vec<Vec<usize>>, usize) {
    let mut parent: HashMap<i64, i64> = HashMap::new();
    fn find(parent: &mut HashMap<i64, i64>, mut x: i64) -> i64 {
        loop {
            let p = *parent.entry(x).or_insert(x);
            if p == x {
                return x;
            }
            let gp = *parent.entry(p).or_insert(p);
            parent.insert(x, gp);
            x = gp;
        }
    }
    for u in units {
        find(&mut parent, u.chrom);
    }
    let mut n_pairs = 0;
    if let Ok(text) = fs::read_to_string(outdir.join("homeologs").join("homeolog_pairs.tsv")) {
        for r in pycsv::dict_rows(&text) {
            let a: i64 = r["chrom_a"].replace("chr", "").parse().unwrap();
            let b: i64 = r["chrom_b"].replace("chr", "").parse().unwrap();
            if parent.contains_key(&a) && parent.contains_key(&b) {
                let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
                parent.insert(ra, rb);
                n_pairs += 1;
            }
        }
    }
    let mut order: Vec<i64> = Vec::new();
    let mut groups: HashMap<i64, Vec<usize>> = HashMap::new();
    for (i, u) in units.iter().enumerate() {
        let r = find(&mut parent, u.chrom);
        if !groups.contains_key(&r) {
            order.push(r);
        }
        groups.entry(r).or_default().push(i);
    }
    let mut sets: Vec<Vec<usize>> = order.iter().map(|r| groups[r].clone()).filter(|v| v.len() >= 2).map(|mut v| {
        v.sort_unstable();
        v
    }).collect();
    sets.sort_by_key(|s| s.iter().map(|&i| units[i].chrom).min().unwrap());
    (sets, n_pairs)
}

/// int8 calls (units x k-mers, row-major): +1 high, -1 low, 0 not
/// differential in the unit's set; and the number of sets each k-mer is
/// differential in. float32 as numpy computes it.
fn differential(counts: &[Vec<u32>], lengths_mb: &[f64], sets: &[Vec<usize>], min_high: u32, ratio: f64) -> (Vec<Vec<i8>>, Vec<u16>) {
    let n = counts.len();
    let c = counts.first().map_or(0, |r| r.len());
    let mut x = vec![vec![0i8; c]; n];
    let mut nsets = vec![0u16; c];
    let ratio32 = ratio as f32;
    let min_high32 = min_high as f32;
    for s in sets {
        let l: Vec<f32> = s.iter().map(|&i| lengths_mb[i] as f32).collect();
        let mut dens: Vec<f32> = vec![0.0; s.len()];
        let mut sd: Vec<f32> = vec![0.0; s.len()];
        for col in 0..c {
            for (r, &i) in s.iter().enumerate() {
                dens[r] = (counts[i][col] as f32).max(1.0) / l[r];
            }
            sd.copy_from_slice(&dens);
            sd.sort_by(|a, b| a.partial_cmp(b).unwrap());
            // argmax of gaps sd[1:] / sd[:-1]: the first largest
            let (mut p, mut best) = (0usize, f32::NEG_INFINITY);
            for j in 0..sd.len() - 1 {
                let g = sd[j + 1] / sd[j];
                if g > best {
                    best = g;
                    p = j;
                }
            }
            let thresh = sd[p + 1];
            let ok = best >= ratio32 && s.iter().enumerate().all(|(r, &i)| dens[r] < thresh || counts[i][col] as f32 >= min_high32);
            for (r, &i) in s.iter().enumerate() {
                x[i][col] = if !ok {
                    0
                } else if dens[r] >= thresh {
                    1
                } else {
                    -1
                };
            }
            nsets[col] += ok as u16;
        }
    }
    (x, nsets)
}

/// Bitsets of the high (+1) and low (-1) calls of each row over the given columns.
struct Bits {
    a: Vec<Vec<u64>>,
    b: Vec<Vec<u64>>,
    m: usize,
}

impl Bits {
    fn new(rows: &[Vec<i8>]) -> Bits {
        let m = rows.first().map_or(0, |r| r.len());
        let w = m.div_ceil(64);
        let mut a = vec![vec![0u64; w]; rows.len()];
        let mut b = vec![vec![0u64; w]; rows.len()];
        for (r, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                if v == 1 {
                    a[r][j / 64] |= 1 << (j % 64);
                } else if v == -1 {
                    b[r][j / 64] |= 1 << (j % 64);
                }
            }
        }
        Bits { a, b, m }
    }
}

fn pop_and(x: &[u64], y: &[u64]) -> u32 {
    x.iter().zip(y).map(|(p, q)| (p & q).count_ones()).sum()
}

/// phi correlation of the rows' high/low calls, float32 in numpy's order.
fn phi_matrix(bits: &Bits) -> Vec<Vec<f32>> {
    let n = bits.a.len();
    let mut phi = vec![vec![0f32; n]; n];
    for i in 0..n {
        for j in i..n {
            let n11 = pop_and(&bits.a[i], &bits.a[j]) as f32;
            let n00 = pop_and(&bits.b[i], &bits.b[j]) as f32;
            let ab = pop_and(&bits.a[i], &bits.b[j]) as f32; // a_i . b_j
            let ba = pop_and(&bits.b[i], &bits.a[j]) as f32; // b_i . a_j
            let f = |n10: f32, n01: f32| -> f32 {
                let den = ((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00)).sqrt();
                let v = (n11 * n00 - n10 * n01) / den;
                if v.is_nan() {
                    0.0
                } else {
                    v
                }
            };
            phi[i][j] = f(ab, ba);
            phi[j][i] = f(ba, ab);
        }
    }
    phi
}

/// cluster(): average linkage on clip(1 - phi, 0, 2), symmetrised in float32; labels 0..
fn cluster(phi: &[Vec<f32>], k: usize) -> Vec<usize> {
    let n = phi.len();
    let mut d = vec![vec![0f32; n]; n];
    for i in 0..n {
        for j in 0..n {
            d[i][j] = if i == j { 0.0 } else { (1.0f32 - phi[i][j]).clamp(0.0, 2.0) };
        }
    }
    let sym: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| ((d[i][j] + d[j][i]) / 2.0) as f64).collect()).collect();
    let z = linkage_average(&condensed(&sym), n);
    fcluster_maxclust(&z, n, k).into_iter().map(|l| l - 1).collect()
}

/// consistent k-mers: all high copies in one cluster that holds none of the low
/// copies. (mask words, owner per column (-1 none)).
fn consistent_mask(bits: &Bits, labels: &[usize]) -> (Vec<u64>, Vec<i16>) {
    let w = bits.m.div_ceil(64);
    let mut out = vec![0u64; w];
    let mut owner = vec![-1i16; bits.m];
    let clusters: BTreeSet<usize> = labels.iter().copied().collect();
    for &c in &clusters {
        let (mut a_in, mut a_out, mut b_in) = (vec![0u64; w], vec![0u64; w], vec![0u64; w]);
        for (r, &l) in labels.iter().enumerate() {
            for x in 0..w {
                if l == c {
                    a_in[x] |= bits.a[r][x];
                    b_in[x] |= bits.b[r][x];
                } else {
                    a_out[x] |= bits.a[r][x];
                }
            }
        }
        for x in 0..w {
            let ok = a_in[x] & !a_out[x] & !b_in[x];
            let new = ok & !out[x];
            let mut bitsx = new;
            while bitsx != 0 {
                let t = bitsx.trailing_zeros() as usize;
                owner[x * 64 + t] = c as i16;
                bitsx &= bitsx - 1;
            }
            out[x] |= ok;
        }
    }
    (out, owner)
}

fn frac_of(mask: &[u64], m: usize) -> f64 {
    if m == 0 {
        0.0
    } else {
        mask.iter().map(|x| x.count_ones() as u64).sum::<u64>() as f64 / m as f64
    }
}

/// Per k-mer and set, the calls permuted among the set's copies.
fn shuffle_within_sets(x: &[Vec<i8>], sets_local: &[Vec<usize>], rng: &mut Rng) -> Vec<Vec<i8>> {
    let mut y = x.to_vec();
    let m = x.first().map_or(0, |r| r.len());
    for s in sets_local {
        for col in 0..m {
            for i in (1..s.len()).rev() {
                let j = rng.below(i + 1);
                let (ri, rj) = (s[i], s[j]);
                let t = y[ri][col];
                y[ri][col] = y[rj][col];
                y[rj][col] = t;
            }
        }
    }
    y
}

type Dist = HashMap<(String, String), f64>;

fn load_distance(outdir: &Path) -> Option<Dist> {
    let text = fs::read_to_string(outdir.join("matrix").join("whole_chrom_distance_matrix.csv")).ok()?;
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.trim_end_matches('\r').split(',').collect()).collect();
    let names = &rows[0][1..];
    let mut d = HashMap::new();
    for r in &rows[1..] {
        for (j, v) in r[1..].iter().enumerate() {
            if !v.is_empty() {
                d.insert((r[0].to_string(), names[j].to_string()), v.parse().unwrap());
            }
        }
    }
    Some(d)
}

/// (set label, agrees, te partition, distance partition) per informative set.
fn distance_agreement(sets: &[Vec<usize>], units: &[Unit], sub: &[usize], labels: &[usize], d: Option<&Dist>) -> Vec<(String, bool, String, String)> {
    let Some(d) = d else { return Vec::new() };
    let pos: HashMap<usize, usize> = sub.iter().enumerate().map(|(r, &i)| (i, r)).collect();
    let mut by_num: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
    for &i in sub {
        by_num.entry(units[i].chrom).or_default().push(i);
    }
    let mut groups: Vec<(String, Vec<usize>)> = by_num.iter().filter(|(_, s)| s.len() >= 3).map(|(n, s)| (format!("chr{n:02}"), s.clone())).collect();
    for s in sets {
        let nums: BTreeSet<i64> = s.iter().map(|&i| units[i].chrom).collect();
        if nums.len() >= 2 && nums.iter().all(|n| by_num.get(n).map_or(0, |v| v.len()) <= 2) {
            groups.push((nums.iter().map(|n| format!("chr{n:02}")).collect::<Vec<_>>().join("+"), s.clone()));
        }
    }
    let part = |ids: &[String], lab: &[usize]| -> Vec<Vec<String>> {
        let gs: BTreeSet<usize> = lab.iter().copied().collect();
        let mut out: Vec<Vec<String>> = gs
            .iter()
            .map(|g| {
                let mut v: Vec<String> = ids.iter().zip(lab).filter(|(_, l)| *l == g).map(|(x, _)| x.clone()).collect();
                v.sort();
                v
            })
            .collect();
        out.sort();
        out
    };
    let fmt = |p: &[Vec<String>]| p.iter().map(|g| g.join(",")).collect::<Vec<_>>().join(";");
    let mut out = Vec::new();
    for (si, s) in groups {
        let ids: Vec<String> = s.iter().map(|&i| units[i].unit_id.clone()).collect();
        let te: Vec<usize> = s.iter().map(|i| labels[pos[i]]).collect();
        let ng = te.iter().collect::<HashSet<_>>().len();
        if ng < 2 {
            continue;
        }
        let mut m = vec![vec![0f64; ids.len()]; ids.len()];
        let mut missing = false;
        for (ai, a) in ids.iter().enumerate() {
            for (bi, b) in ids.iter().enumerate() {
                if a != b {
                    match d.get(&(a.clone(), b.clone())) {
                        Some(&v) => m[ai][bi] = v,
                        None => missing = true,
                    }
                }
            }
        }
        if missing {
            continue;
        }
        let sym: Vec<Vec<f64>> = (0..ids.len()).map(|i| (0..ids.len()).map(|j| (m[i][j] + m[j][i]) / 2.0).collect()).collect();
        let dl = fcluster_maxclust(&linkage_average(&condensed(&sym), ids.len()), ids.len(), ng);
        let (pt, pd) = (part(&ids, &te), part(&ids, &dl));
        out.push((si, pt == pd, fmt(&pt), fmt(&pd)));
    }
    out
}

/// (n sets split by number, n where the majority cluster took the shorter
/// number, median length ratio, rows (short, long, ratio, c_short, c_long)).
#[allow(clippy::type_complexity)]
fn length_confound(sets: &[Vec<usize>], units: &[Unit], sub: &[usize], labels: &[usize]) -> (usize, usize, f64, Vec<(String, String, f64, usize, usize)>) {
    let pos: HashMap<usize, usize> = sub.iter().enumerate().map(|(r, &i)| (i, r)).collect();
    let mut rows = Vec::new();
    for s in sets {
        let mut by: Vec<(i64, Vec<usize>)> = Vec::new();
        for &i in s {
            match by.iter_mut().find(|x| x.0 == units[i].chrom) {
                Some(x) => x.1.push(i),
                None => by.push((units[i].chrom, vec![i])),
            }
        }
        if by.len() != 2 {
            continue;
        }
        let cl: Vec<BTreeSet<usize>> = by.iter().map(|(_, ii)| ii.iter().map(|i| labels[pos[i]]).collect()).collect();
        if cl.iter().any(|c| c.len() != 1) {
            continue;
        }
        let (c1, c2) = (*cl[0].iter().next().unwrap(), *cl[1].iter().next().unwrap());
        if c1 == c2 {
            continue;
        }
        let med: Vec<f64> = by.iter().map(|(_, ii)| pynum::np_median(&ii.iter().map(|&i| units[i].length as f64).collect::<Vec<_>>())).collect();
        // sorted(by, key=L): stable
        let (si, li) = if med[1] < med[0] { (1, 0) } else { (0, 1) };
        let cs = if si == 0 { c1 } else { c2 };
        let cll = if li == 0 { c1 } else { c2 };
        rows.push((format!("chr{:02}", by[si].0), format!("chr{:02}", by[li].0), med[li] / med[si], cs, cll));
    }
    if rows.is_empty() {
        return (0, 0, f64::NAN, rows);
    }
    let mut counts: HashMap<usize, usize> = HashMap::new();
    for r in &rows {
        *counts.entry(r.3).or_default() += 1;
    }
    let ratio = pynum::np_median(&rows.iter().map(|r| r.2).collect::<Vec<_>>());
    (rows.len(), *counts.values().max().unwrap(), ratio, rows)
}

/// 0-based intervals of each cross-number set copy's homeology-map blocks.
fn block_intervals(outdir: &Path, units: &mut [Unit], sets: &[Vec<usize>]) -> usize {
    let Ok(text) = fs::read_to_string(outdir.join("homeologs").join("homeolog_blocks.tsv")) else { return 0 };
    let len_of: HashMap<String, i64> = units.iter().map(|u| (u.unit_id.clone(), u.length)).collect();
    let mut blocks: HashMap<(i64, i64), Vec<(i64, i64, Option<i64>)>> = HashMap::new();
    for r in pycsv::dict_rows(&text) {
        let c: i64 = r["chrom"].replace("chr", "").parse().unwrap();
        let p: i64 = r["partner"].replace("chr", "").parse().unwrap();
        blocks.entry((c, p)).or_default().push((r["start"].parse::<i64>().unwrap() - 1, r["end"].parse().unwrap(), len_of.get(&r["anchor"]).copied()));
    }
    let mut n = 0;
    for st in sets {
        let nums: BTreeSet<i64> = st.iter().map(|&i| units[i].chrom).collect();
        if nums.len() < 2 {
            continue;
        }
        for &i in st {
            let (chrom, length) = (units[i].chrom, units[i].length);
            let mut iv: Vec<(i64, i64)> = Vec::new();
            for &p in nums.iter().filter(|&&p| p != chrom) {
                for &(a, b, al) in blocks.get(&(chrom, p)).map(|v| v.as_slice()).unwrap_or(&[]) {
                    let f = match al {
                        Some(al) if al != 0 => length as f64 / al as f64,
                        _ => 1.0,
                    };
                    iv.push(((a as f64 * f) as i64, length.min((b as f64 * f) as i64)));
                }
            }
            if iv.is_empty() {
                continue;
            }
            iv.sort();
            let mut merged = vec![iv[0]];
            for &(a, b) in &iv[1..] {
                let last = merged.last_mut().unwrap();
                if a <= last.1 {
                    last.1 = last.1.max(b);
                } else {
                    merged.push((a, b));
                }
            }
            units[i].block_bp = Some(merged.iter().map(|(a, b)| b - a).sum());
            units[i].ivals = Some(merged);
            n += 1;
        }
    }
    n
}

fn runs(seq: &[i32], home: i32, min_run: usize) -> Vec<(usize, usize, i32)> {
    let (mut out, mut i, n) = (Vec::new(), 0, seq.len());
    while i < n {
        let c = seq[i];
        if c >= 0 && c != home {
            let mut j = i;
            while j + 1 < n && (seq[j + 1] == c || seq[j + 1] == -2) {
                j += 1;
            }
            while seq[j] != c {
                j -= 1;
            }
            if seq[i..=j].iter().filter(|&&x| x == c).count() >= min_run {
                out.push((i, j, c));
            }
            i = j + 1;
        } else {
            i += 1;
        }
    }
    out
}

fn blocks_clear(outdir: &Path, o: &Opts) -> bool {
    let Ok(text) = fs::read_to_string(outdir.join(DIRS[1]).join("summary.tsv")) else { return false };
    for r in pycsv::dict_rows(&text) {
        if r["chosen"] == "yes" {
            let (obs, nmax): (f64, f64) = (r["consistent_frac"].parse().unwrap(), r["null_max"].parse().unwrap());
            return obs >= o.min_consistent && obs > nmax;
        }
    }
    false
}

fn is_confounded(n_ls: usize, n_short: usize, ratio: f64, o: &Opts) -> bool {
    n_ls >= 3 && n_short as f64 >= o.confound_frac * n_ls as f64 && ratio >= o.confound_ratio
}

/// Mutual nearest copies from different haplotype files.
fn haplotype_pairs(ids: &[String], hap_of: &HashMap<String, String>, d: &Dist) -> Vec<(String, String)> {
    let mut nn: HashMap<&String, &String> = HashMap::new();
    for u in ids {
        let mut best: Option<(f64, &String)> = None;
        for v in ids {
            if v == u {
                continue;
            }
            if let Some(&x) = d.get(&(u.clone(), v.clone())) {
                // min((distance, unit)): ties by name
                if best.is_none_or(|(bd, bv)| x < bd || (x == bd && v < bv)) {
                    best = Some((x, v));
                }
            }
        }
        if let Some((_, v)) = best {
            nn.insert(u, v);
        }
    }
    let mut out: BTreeSet<(String, String)> = BTreeSet::new();
    for (u, v) in &nn {
        if nn.get(v) == Some(u) && hap_of[*u] != hap_of[*v] {
            let (a, b) = if u < v { (u, v) } else { (v, u) };
            out.insert(((*a).clone(), (*b).clone()));
        }
    }
    out.into_iter().collect()
}

fn haplotype_coherence(cluster_of: &BTreeMap<String, usize>, hap_of: &HashMap<String, String>, chrom_of: &HashMap<String, i64>, id_sets: &[Vec<String>], d: Option<&Dist>) -> (usize, usize) {
    let Some(d) = d.filter(|d| !d.is_empty()) else { return (0, 0) };
    let multi: HashSet<&String> = id_sets
        .iter()
        .filter(|us| us.iter().map(|u| chrom_of[u]).collect::<HashSet<_>>().len() >= 2)
        .flatten()
        .collect();
    let ids: Vec<String> = cluster_of.keys().cloned().collect();
    let pairs: Vec<(String, String)> = haplotype_pairs(&ids, hap_of, d).into_iter().filter(|(a, b)| multi.contains(a) && multi.contains(b)).collect();
    (pairs.iter().filter(|(a, b)| cluster_of[a] != cluster_of[b]).count(), pairs.len())
}

fn call_rule(obs: f64, null_max: f64, agree: (usize, usize), confounded: bool, cleared: bool, o: &Opts, hap: Option<(usize, usize)>) -> &'static str {
    if obs < o.min_consistent {
        return "none";
    }
    if obs <= null_max {
        return "none_within_null";
    }
    if agree.1 < o.min_agree_sets {
        return "none_too_few_sets";
    }
    if (agree.0 as f64) < o.min_agree * agree.1 as f64 {
        return "none_disagrees_with_distance";
    }
    if let Some((split, pairs)) = hap {
        if pairs >= o.min_hap_pairs && split as f64 > o.hap_split_max * pairs as f64 {
            return "none_haplotype_incoherent";
        }
    }
    if confounded && !cleared {
        return "none_length_confounded";
    }
    "subgenome_specific_repeats"
}

fn py_bool(b: bool) -> &'static str {
    if b {
        "True"
    } else {
        "False"
    }
}

struct KResult {
    k: usize,
    labels: Vec<usize>,
    obs: f64,
    null_mean: f64,
    null_max: f64,
    p: f64,
    hap_pure: bool,
    sizes: Vec<usize>,
}

/// One run (o.blocks: whole chromosomes or homeology-map blocks); returns the
/// candidate k-mers for the blocks run to reuse.
fn run_one(outdir: &Path, o: &Opts, cand_in: Option<&[u32]>) -> Result<Option<Vec<u32>>> {
    if o.k > 16 {
        bail!("--k must be <= 16 (uint32 codes)");
    }
    let od = outdir.join(if o.blocks { DIRS[1] } else { DIRS[0] });
    fs::create_dir_all(&od)?;
    let mut units = load_units(outdir, o.threads)?;
    let (sets, n_pairs) = homeologous_sets(outdir, &units);
    if o.blocks {
        let nb = block_intervals(outdir, &mut units, &sets);
        log(&format!("block-restricted counting for {nb} copies in cross-number sets"));
    }
    let lengths_mb: Vec<f64> = units.iter().map(|u| u.block_bp.unwrap_or(u.length) as f64 / 1e6).collect();
    let mut sizes: Vec<usize> = sets.iter().map(|s| s.len()).collect();
    sizes.sort_unstable();
    log(&format!("{} units, {} homeologous sets (sizes {sizes:?}), {n_pairs} homeolog pairs used", units.len(), sets.len()));
    let mut t = String::from("set\tunits\n");
    for (si, s) in sets.iter().enumerate() {
        t.push_str(&format!("{si}\t{}\n", s.iter().map(|&i| units[i].unit_id.as_str()).collect::<Vec<_>>().join(",")));
    }
    fs::write(od.join("sets.tsv"), t)?;

    let in_set: Vec<usize> = sets.iter().flatten().copied().collect::<BTreeSet<_>>().into_iter().collect();
    let cand: Vec<u32> = match cand_in {
        Some(c) => {
            log("candidates from the whole-chromosome run");
            c.to_vec()
        }
        None => {
            log(&format!("pass 1: k-mers with >= {} occurrences per copy", o.min_high));
            let parts = par_map(&in_set, o.threads, |&i| {
                let (u, c) = sorted_counts(unit_codes(&units[i], o.k)?);
                Ok(u.into_iter().zip(c).filter(|(_, c)| *c >= o.min_high).map(|(u, _)| u).collect::<Vec<u32>>())
            })?;
            let mut all: Vec<u32> = parts.into_iter().flatten().collect();
            all.sort_unstable();
            all.dedup();
            all
        }
    };
    log(&format!("{} candidate k-mers; pass 2: their counts in every copy", cand.len()));
    let rows = par_map(&in_set, o.threads, |&i| {
        let u = &units[i];
        let mut codes = unit_codes(u, o.k)?;
        if let Some(iv) = &u.ivals {
            let mut keep = vec![false; codes.len()];
            for &(a, b) in iv {
                let (a, e) = (a as usize, (a.max(b - o.k as i64 + 1)) as usize);
                for x in keep.iter_mut().take(e.min(codes.len())).skip(a.min(codes.len())) {
                    *x = true;
                }
            }
            let mut kept = Vec::new();
            for (c, k) in codes.iter().zip(&keep) {
                if *k {
                    kept.push(*c);
                }
            }
            codes = kept;
        }
        let (uniq, cnt) = sorted_counts(codes);
        Ok(cand.iter().map(|c| uniq.binary_search(c).map_or(0, |p| cnt[p])).collect::<Vec<u32>>())
    })?;
    let mut counts = vec![vec![0u32; cand.len()]; units.len()];
    for (&i, r) in in_set.iter().zip(rows) {
        counts[i] = r;
    }

    let (x, nsets) = differential(&counts, &lengths_mb, &sets, o.min_high, o.ratio);
    drop(counts);
    let full_multi: Vec<usize> = (0..cand.len()).filter(|&j| nsets[j] >= 2).collect();
    log(&format!("differential in >= 1 set: {}, in >= 2 sets: {}", nsets.iter().filter(|&&n| n >= 1).count(), full_multi.len()));
    let mut rng = Rng::new(&[o.seed, o.blocks as u64]);
    let mut multi = full_multi.clone();
    if multi.len() > o.max_kmers {
        // partial Fisher-Yates, then sorted (as np.sort(rng.choice(..., replace=False)))
        for i in 0..o.max_kmers {
            let j = i + rng.below(multi.len() - i);
            multi.swap(i, j);
        }
        multi.truncate(o.max_kmers);
        multi.sort_unstable();
    }
    let mut t = String::from("set\tn_units\tn_differential\n");
    for (si, s) in sets.iter().enumerate() {
        t.push_str(&format!("{si}\t{}\t{}\n", s.len(), x[s[0]].iter().filter(|&&v| v != 0).count()));
    }
    fs::write(od.join("per_set.tsv"), t)?;

    let sub = &in_set;
    let xm: Vec<Vec<i8>> = sub.iter().map(|&i| multi.iter().map(|&j| x[i][j]).collect()).collect();
    let bits = Bits::new(&xm);
    let phi = phi_matrix(&bits);
    let mut t = format!("unit\t{}\n", sub.iter().map(|&i| units[i].unit_id.as_str()).collect::<Vec<_>>().join("\t"));
    for (r, &i) in sub.iter().enumerate() {
        t.push_str(&format!("{}\t{}\n", units[i].unit_id, phi[r].iter().map(|v| format!("{:.3}", *v as f64)).collect::<Vec<_>>().join("\t")));
    }
    fs::write(od.join("phi.tsv"), t)?;
    if sub.len() < 2 {
        log("no sets with >= 2 copies; nothing to cluster");
        return Ok(Some(cand));
    }

    let max_set = sets.iter().map(|s| s.len()).max().unwrap_or(0);
    let ks: Vec<usize> = (2..=2.max(o.max_k.min(max_set))).collect();
    let sets_local: Vec<Vec<usize>> = sets.iter().map(|s| s.iter().map(|i| sub.binary_search(i).unwrap()).collect()).collect();
    let mut results: Vec<KResult> = Vec::new();
    for &k in &ks {
        let labels = cluster(&phi, k);
        let (cons, _) = consistent_mask(&bits, &labels);
        let obs = frac_of(&cons, bits.m);
        // the null: each shuffle its own stream, so any thread count gives the same values
        let reps: Vec<usize> = (0..o.null).collect();
        let null = par_map(&reps, o.threads, |&rep| {
            let mut r = Rng::new(&[o.seed, o.blocks as u64, k as u64, rep as u64]);
            let y = shuffle_within_sets(&xm, &sets_local, &mut r);
            let yb = Bits::new(&y);
            let lab = cluster(&phi_matrix(&yb), k);
            Ok(frac_of(&consistent_mask(&yb, &lab).0, yb.m))
        })?;
        let null_mean = pynum::np_mean(&null);
        let null_max = null.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let p = (1 + null.iter().filter(|&&v| v >= obs).count()) as f64 / (1 + null.len()) as f64;
        let mut hap_groups: BTreeMap<usize, HashSet<&str>> = BTreeMap::new();
        for (r, &i) in sub.iter().enumerate() {
            hap_groups.entry(labels[r]).or_default().insert(units[i].hap.as_str());
        }
        let hap_pure = hap_groups.values().all(|v| v.len() == 1);
        let mut sizes = vec![0usize; k];
        for &l in &labels {
            sizes[l] += 1;
        }
        log(&format!(
            "k={k}: consistent {obs:.4} vs null {null_mean:.4} (max {null_max:.4}) p={} sizes={sizes:?} clusters_follow_hap_files={}",
            fmt_g(p, 3),
            py_bool(hap_pure)
        ));
        results.push(KResult { k, labels, obs, null_mean, null_max, p, hap_pure, sizes });
    }

    let top = results.iter().map(|r| r.obs).fold(f64::NEG_INFINITY, f64::max);
    let best = results.iter().position(|r| r.obs >= o.k_tolerance * top).unwrap();
    let d = load_distance(outdir);
    let cleared = o.blocks || blocks_clear(outdir, o);
    let ids: HashMap<usize, String> = sub.iter().map(|&i| (i, units[i].unit_id.clone())).collect();
    let hap_of: HashMap<String, String> = sub.iter().map(|&i| (ids[&i].clone(), units[i].hap.clone())).collect();
    let chrom_of: HashMap<String, i64> = sub.iter().map(|&i| (ids[&i].clone(), units[i].chrom)).collect();
    let id_sets: Vec<Vec<String>> = sets.iter().map(|s| s.iter().filter_map(|i| ids.get(i).cloned()).collect()).collect();
    let mut summary = String::from(
        "k\tchosen\tn_multiset_kmers\tconsistent_frac\tnull_mean\tnull_max\tp\tcluster_sizes\tclusters_follow_hap_files\t\
         chroms_agreeing_with_distance\tlength_split_sets\tshorter_in_one_cluster\tmedian_length_ratio\thaplotype_pairs_split\tcall\n",
    );
    let (mut best_agr, mut best_lrows) = (Vec::new(), Vec::new());
    let mut best_call = "";
    for (ri, r) in results.iter().enumerate() {
        let cluster_of: BTreeMap<String, usize> = sub.iter().enumerate().map(|(pos, i)| (ids[i].clone(), r.labels[pos])).collect();
        let hap = haplotype_coherence(&cluster_of, &hap_of, &chrom_of, &id_sets, d.as_ref());
        let agr = distance_agreement(&sets, &units, sub, &r.labels, d.as_ref());
        let agree = (agr.iter().filter(|a| a.1).count(), agr.len());
        let (n_ls, n_short, ratio, lrows) = length_confound(&sets, &units, sub, &r.labels);
        let conf = is_confounded(n_ls, n_short, ratio, o);
        let call = call_rule(r.obs, r.null_max, agree, conf, cleared, o, Some(hap));
        summary.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}/{}\t{n_ls}\t{n_short}\t{}\t{}/{}\t{call}\n",
            r.k,
            if ri == best { "yes" } else { "no" },
            multi.len(),
            fmt_f(r.obs, 4),
            fmt_f(r.null_mean, 4),
            fmt_f(r.null_max, 4),
            fmt_g(r.p, 3),
            r.sizes.iter().map(|s| s.to_string()).collect::<Vec<_>>().join(","),
            py_bool(r.hap_pure),
            agree.0,
            agree.1,
            fmt_f(ratio, 2),
            hap.0,
            hap.1
        ));
        if ri == best {
            best_agr = agr;
            best_lrows = lrows;
            best_call = call;
        }
    }
    fs::write(od.join("summary.tsv"), summary)?;
    let mut t = String::from("chrom\tagrees\tte_partition\tdistance_partition\n");
    for (si, ok, te, dl) in &best_agr {
        t.push_str(&format!("{si}\t{}\t{te}\t{dl}\n", py_bool(*ok)));
    }
    fs::write(od.join("distance_agreement.tsv"), t)?;
    let mut t = String::from("shorter\tlonger\tlength_ratio\tshorter_cluster\tlonger_cluster\n");
    for (a, b, rr, c1, c2) in &best_lrows {
        t.push_str(&format!("{a}\t{b}\t{}\tS{}\tS{}\n", fmt_f(*rr, 2), c1 + 1, c2 + 1));
    }
    fs::write(od.join("length_check.tsv"), t)?;
    let r = &results[best];
    log(&format!("call: {best_call}"));
    let set_of: HashMap<usize, usize> = sets.iter().enumerate().flat_map(|(si, s)| s.iter().map(move |&i| (i, si))).collect();
    let mut t = String::from("unit\thap\tchrom\tset\tcluster\n");
    for (pos, &i) in sub.iter().enumerate() {
        let u = &units[i];
        t.push_str(&format!("{}\t{}\tchr{:02}\t{}\tS{}\n", u.unit_id, u.hap, u.chrom, set_of[&i], r.labels[pos] + 1));
    }
    fs::write(od.join("clusters.tsv"), t)?;

    // markers: consistent k-mers among all multi-set k-mers
    let k = r.k;
    let xa: Vec<Vec<i8>> = sub.iter().map(|&i| full_multi.iter().map(|&j| x[i][j]).collect()).collect();
    let ab = Bits::new(&xa);
    let (cons_all, owner_all) = consistent_mask(&ab, &r.labels);
    let mut allm: Vec<u32> = Vec::new();
    let mut gid: Vec<usize> = Vec::new();
    for (pos, &j) in full_multi.iter().enumerate() {
        if cons_all[pos / 64] >> (pos % 64) & 1 == 1 {
            allm.push(cand[j]);
            gid.push(owner_all[pos] as usize);
        }
    }
    log(&format!(
        "subgenome markers (k={k}): {}",
        (0..k).map(|c| format!("S{}={}", c + 1, gid.iter().filter(|&&g| g == c).count())).collect::<Vec<_>>().join(", ")
    ));
    if allm.is_empty() || o.no_paint {
        return Ok(Some(cand));
    }
    // allm is sorted (cand is, and full_multi ascends)
    let w = o.window;
    let painted = par_map(sub, o.threads, |&i| {
        let codes = unit_codes(&units[i], o.k)?;
        let nwin = codes.len() / w + 1;
        let mut c = vec![vec![0u64; k]; nwin];
        for (p, &code) in codes.iter().enumerate() {
            if code != SENTINEL {
                if let Ok(q) = allm.binary_search(&code) {
                    c[p / w][gid[q]] += 1;
                }
            }
        }
        Ok(c)
    })?;
    let mut tot = vec![vec![0f64; k]; k];
    let mut bp = vec![0f64; k];
    for (pos, &i) in sub.iter().enumerate() {
        let h = r.labels[pos];
        for g in 0..k {
            tot[g][h] += painted[pos].iter().map(|row| row[g]).sum::<u64>() as f64;
        }
        bp[h] += units[i].length as f64;
    }
    let rates: Vec<Vec<f64>> = (0..k).map(|g| (0..k).map(|h| (tot[g][h] + 1.0) / bp[h]).collect()).collect();
    let mut t = format!("marker_set\t{}\n", (0..k).map(|h| format!("in_S{}_per_Mb", h + 1)).collect::<Vec<_>>().join("\t"));
    for g in 0..k {
        t.push_str(&format!("S{}\t{}\n", g + 1, (0..k).map(|h| fmt_f(rates[g][h] * 1e6, 2)).collect::<Vec<_>>().join("\t")));
    }
    fs::write(od.join("rates.tsv"), t)?;

    let mut wt = format!("unit\tstart\tend\t{}\tassigned\tllr\n", (0..k).map(|g| format!("n_S{}", g + 1)).collect::<Vec<_>>().join("\t"));
    let (mut seg_rows, mut copy_rows) = (String::new(), String::new());
    let mut n_segs = 0;
    for (pos, &i) in sub.iter().enumerate() {
        let u = &units[i];
        let home = r.labels[pos] as i32;
        let mut seq_labels: Vec<i32> = Vec::new();
        for (wi, cnt) in painted[pos].iter().enumerate() {
            let start = (wi * w) as i64;
            let end = u.length.min(start + w as i64);
            if end <= start {
                continue;
            }
            let span = (end - start) as f64;
            let ll: Vec<f64> = (0..k)
                .map(|h| {
                    let mut s = 0.0;
                    for g in 0..k {
                        let lam = rates[g][h] * span;
                        s += cnt[g] as f64 * lam.ln() - lam;
                    }
                    s
                })
                .collect();
            let mut o_idx: Vec<usize> = (0..k).collect();
            o_idx.sort_by(|a, b| ll[*a].partial_cmp(&ll[*b]).unwrap());
            o_idx.reverse();
            let llr = ll[o_idx[0]] - ll[o_idx[1]];
            let total: u64 = cnt.iter().sum();
            let (a, lab) = if total == 0 {
                ("none".to_string(), -2)
            } else if llr >= o.llr {
                (format!("S{}", o_idx[0] + 1), o_idx[0] as i32)
            } else {
                ("ambiguous".to_string(), -1)
            };
            seq_labels.push(lab);
            wt.push_str(&format!(
                "{}\t{}\t{end}\t{}\t{a}\t{}\n",
                u.unit_id,
                start + 1,
                cnt.iter().map(|c| c.to_string()).collect::<Vec<_>>().join("\t"),
                fmt_f(llr, 1)
            ));
        }
        let n = seq_labels.len();
        let nh = seq_labels.iter().filter(|&&x| x == home).count();
        let nf = seq_labels.iter().filter(|&&x| x >= 0 && x != home).count();
        let segs = runs(&seq_labels, home, o.min_run);
        for (s0, s1, c) in &segs {
            n_segs += 1;
            seg_rows.push_str(&format!("{}\tS{}\tS{}\t{}\t{}\n", u.unit_id, home + 1, c + 1, s0 * w, u.length.min(((s1 + 1) * w) as i64)));
        }
        let frac = |x: usize| if n > 0 { fmt_f(x as f64 / n as f64, 3) } else { "0".to_string() };
        copy_rows.push_str(&format!("{}\t{}\tchr{:02}\tS{}\t{n}\t{}\t{}\t{}\n", u.unit_id, u.hap, u.chrom, home + 1, frac(nh), frac(nf), segs.len()));
    }
    fs::write(od.join("windows.tsv"), wt)?;
    fs::write(od.join("copies.tsv"), format!("unit\thap\tchrom\tcluster\tn_windows\thome_frac\tforeign_frac\tn_foreign_runs\n{copy_rows}"))?;
    fs::write(od.join("foreign_segments.tsv"), format!("unit\thome\tforeign\tstart\tend\n{seg_rows}"))?;
    log(&format!("painting: {n_segs} foreign runs >= {} windows", o.min_run));
    Ok(Some(cand))
}

pub const PANEL_FIELDS: [&str; 19] = [
    "species", "call", "k", "consistent_frac", "null_mean", "null_max", "excess_over_null", "p", "cluster_sizes", "sets_agreeing", "blocks_call",
    "blocks_consistent_frac", "blocks_null_max", "blocks_sets_agreeing", "n_copies", "n_numbers", "split_numbers", "painted_foreign_frac", "clusters",
];

fn read_dict_rows(path: &Path) -> Option<Vec<HashMap<String, String>>> {
    fs::read_to_string(path).ok().map(|t| pycsv::dict_rows(&t))
}

/// The chosen-k row of <od>/summary.tsv.
fn chosen_row(od: &Path) -> Option<HashMap<String, String>> {
    read_dict_rows(&od.join("summary.tsv"))?.into_iter().find(|r| r.get("chosen").map(String::as_str) == Some("yes"))
}

/// (copies, numbers, numbers split across clusters, "S1: chr01,... | S2: ...") from clusters.tsv.
fn membership(od: &Path) -> (usize, usize, Vec<String>, String) {
    let rows = read_dict_rows(&od.join("clusters.tsv")).unwrap_or_default();
    let sets: Vec<Vec<String>> = read_dict_rows(&od.join("sets.tsv")).unwrap_or_default().iter().map(|r| r["units"].split(',').map(String::from).collect()).collect();
    let chrom_of: HashMap<&str, &str> = rows.iter().map(|r| (r["unit"].as_str(), r["chrom"].as_str())).collect();
    let mut bare: BTreeSet<String> = BTreeSet::new();
    for us in &sets {
        let nums: HashSet<Option<&&str>> = us.iter().map(|x| chrom_of.get(x.as_str())).collect();
        if us.len() <= 2 && nums.len() == 1 {
            for u in us {
                if let Some(c) = chrom_of.get(u.as_str()) {
                    bare.insert(c.to_string());
                }
            }
        }
    }
    let mut by_num: BTreeMap<String, crate::omap::OMap<String, Vec<String>>> = BTreeMap::new();
    for r in &rows {
        by_num.entry(r["chrom"].clone()).or_default().entry_or(r["cluster"].clone(), Vec::new).push(r["hap"].clone());
    }
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (num, cl) in &by_num {
        if bare.contains(num) {
            continue;
        }
        for (c, haps) in cl.iter() {
            let mut h = haps.clone();
            h.sort();
            out.entry(c.clone()).or_default().push(if cl.len() == 1 { num.clone() } else { format!("{num}[{}]", h.join("+")) });
        }
    }
    let split: Vec<String> = by_num.iter().filter(|(n, cl)| cl.len() > 1 && !bare.contains(*n)).map(|(n, _)| n.clone()).collect();
    let mut text = out.iter().map(|(c, v)| format!("{c}: {}", v.join(","))).collect::<Vec<_>>().join(" | ");
    if !bare.is_empty() {
        text.push_str(&format!(" | no homeolog in set: {}", bare.into_iter().collect::<Vec<_>>().join(",")));
    }
    (rows.len(), by_num.len(), split, text)
}

/// One species' row of te_subgenomes_panel.tsv, or None when the stage has not run.
pub fn panel_row(outdir: &Path) -> Option<HashMap<&'static str, String>> {
    let od = outdir.join(DIRS[0]);
    let w = chosen_row(&od)?;
    let mut b = chosen_row(&outdir.join(DIRS[1])).unwrap_or_default();
    if !b.is_empty() && b.get("n_multiset_kmers") == w.get("n_multiset_kmers") && b.get("consistent_frac") == w.get("consistent_frac") {
        b = [("call", "n/a"), ("consistent_frac", ""), ("null_max", ""), ("chroms_agreeing_with_distance", "")].iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
    }
    let f = |x: Option<&String>| x.and_then(|v| v.parse::<f64>().ok());
    let (cf, nm) = (f(w.get("consistent_frac")), f(w.get("null_max")));
    let (n_copies, n_numbers, split, text) = membership(&od);
    let ff: Vec<pynum::PyNum> = read_dict_rows(&od.join("copies.tsv")).unwrap_or_default().iter().filter_map(|r| f(r.get("foreign_frac"))).map(pynum::PyNum::Float).collect();
    let painted = if ff.is_empty() {
        String::new()
    } else {
        let s = match pynum::py_sum(&ff) {
            pynum::PyNum::Int(i) => i as f64,
            pynum::PyNum::Float(x) => x,
        };
        fmt_f(s / ff.len() as f64, 3)
    };
    let get = |m: &HashMap<String, String>, k: &str| m.get(k).cloned().unwrap_or_default();
    let species = outdir.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    Some(
        [
            ("species", species),
            ("call", get(&w, "call")),
            ("k", get(&w, "k")),
            ("consistent_frac", get(&w, "consistent_frac")),
            ("null_mean", get(&w, "null_mean")),
            ("null_max", get(&w, "null_max")),
            ("excess_over_null", match (cf, nm) {
                (Some(c), Some(n)) => fmt_f(c - n, 4),
                _ => String::new(),
            }),
            ("p", get(&w, "p")),
            ("cluster_sizes", get(&w, "cluster_sizes")),
            ("sets_agreeing", get(&w, "chroms_agreeing_with_distance")),
            ("blocks_call", get(&b, "call")),
            ("blocks_consistent_frac", get(&b, "consistent_frac")),
            ("blocks_null_max", get(&b, "null_max")),
            ("blocks_sets_agreeing", get(&b, "chroms_agreeing_with_distance")),
            ("n_copies", n_copies.to_string()),
            ("n_numbers", n_numbers.to_string()),
            ("split_numbers", split.join(",")),
            ("painted_foreign_frac", painted),
            ("clusters", text),
        ]
        .into_iter()
        .collect(),
    )
}

/// Re-apply call_rule to an existing summary.tsv.
fn recall(outdir: &Path, o: &Opts) -> Result<()> {
    let od = outdir.join(if o.blocks { DIRS[1] } else { DIRS[0] });
    let path = od.join("summary.tsv");
    let text = fs::read_to_string(&path)?;
    let mut lines = text.lines();
    let Some(header) = lines.next() else { return Ok(()) };
    let cols: Vec<&str> = header.split('\t').collect();
    let rows: Vec<HashMap<&str, String>> = lines.map(|l| cols.iter().copied().zip(l.split('\t').map(String::from)).collect()).collect();
    if rows.is_empty() {
        return Ok(());
    }
    let cleared = o.blocks || blocks_clear(outdir, o);
    let fields: Vec<&str> = cols.iter().copied().filter(|c| *c != "haplotype_pairs_split" && *c != "call").chain(["haplotype_pairs_split", "call"]).collect();
    let mut out = format!("{}\n", fields.join("\t"));
    for mut r in rows {
        let (n, d) = r["chroms_agreeing_with_distance"].split_once('/').map(|(a, b)| (a.parse().unwrap(), b.parse().unwrap())).unwrap();
        let conf = is_confounded(r["length_split_sets"].parse()?, r["shorter_in_one_cluster"].parse()?, r["median_length_ratio"].parse()?, o);
        let hap = r.get("haplotype_pairs_split").filter(|h| !h.is_empty()).and_then(|h| h.split_once('/')).map(|(a, b)| (a.parse().unwrap(), b.parse().unwrap()));
        let call = call_rule(r["consistent_frac"].parse()?, r["null_max"].parse()?, (n, d), conf, cleared, o, hap);
        r.insert("haplotype_pairs_split", hap.map_or(String::new(), |(a, b)| format!("{a}/{b}")));
        r.insert("call", call.to_string());
        out.push_str(&format!("{}\n", fields.iter().map(|f| r[f].as_str()).collect::<Vec<_>>().join("\t")));
    }
    fs::write(&path, out)?;
    Ok(())
}

/// compute_te_subgenomes: whole chromosomes (with painting), then the
/// homeology-map blocks (no painting, the whole run's candidates), then the
/// whole run's call again so that a blocks run that holds up clears the length check.
pub fn te_subgenomes(outdir: &Path, o: &Opts) -> Result<()> {
    if !outdir.join("sequences.tsv").exists() {
        bail!("{} not found -- run `prepare` (and `homeologs`) first", outdir.join("sequences.tsv").display());
    }
    let whole = Opts { blocks: false, ..o.clone() };
    let cand = run_one(outdir, &whole, None)?;
    if outdir.join("homeologs").join("homeolog_blocks.tsv").exists() {
        run_one(outdir, &Opts { blocks: true, no_paint: true, ..o.clone() }, cand.as_deref())?;
        if outdir.join(DIRS[0]).join("summary.tsv").exists() {
            recall(outdir, &whole)?;
        }
    } else {
        log("subgenome repeats: no homeologs/homeolog_blocks.tsv (run windowed-homeologs) -- no blocks run, so the length check cannot be cleared");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_like_python() {
        // te_subgenomes.runs: tolerates 'none' (-2) inside a run, trims to the last foreign window
        assert_eq!(runs(&[0, 1, 1, -2, 1, 0, 1], 0, 3), vec![(1, 4, 1)]);
        assert_eq!(runs(&[1, -2, -2, 0], 0, 1), vec![(0, 0, 1)]);
        assert!(runs(&[1, 1, 0], 0, 3).is_empty());
    }

    #[test]
    fn canonical_codes_match_reverse_complement() {
        // ACG (fw 0b000110=6) vs its reverse complement CGT (0b011011=27): canonical 6
        let dir = std::env::temp_dir().join(format!("tesub_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("u.fa");
        fs::write(&fa, ">s1 x\nACGNacgt\n").unwrap();
        let u = Unit { unit_id: "u".into(), hap: "H".into(), chrom: 1, seq_id: "s1".into(), length: 8, fa, ivals: None, block_bp: None };
        let c = unit_codes(&u, 3).unwrap();
        // ACG, CGN, GNa, Nac, acg, cgt
        assert_eq!(c, vec![6, SENTINEL, SENTINEL, SENTINEL, 6, 6]);
        fs::remove_dir_all(dir).unwrap();
    }
}

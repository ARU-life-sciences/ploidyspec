//! `simulate`: synthetic haplotype-resolved assemblies with a known answer, for the
//! end-to-end truth tests (tests/end_to_end.rs) and for trying the tool. A port of
//! the archived Python version's simulate.py: the same scenarios, parameters and
//! files, drawn from this crate's own seeded generator (xoshiro256**), so the
//! genomes differ from numpy's while every scenario's truth is the same.
//!
//! Every haplotype except HAP1 also carries a transposition (a block of 8-14% of the
//! chromosome, cut from 42-50% along it and reinserted at the start) and an inversion
//! (8%, at 65-85%), so copies are not collinear: coordinates are out of register from
//! the start of the chromosome, as between real independently assembled haplotypes.
//! Equal-coordinate window comparisons break on this; position-free ones must not.
//! Both keep sequence content unchanged.
//!
//! Each scenario writes one FASTA per haplotype (`chromosome: N` in placed sequences'
//! headers, the format `prepare` reads by default), a manifest, and `truth.tsv` listing
//! what the pipeline should recover. Sequence is random, with transposable-element-like
//! repeat families inserted at high copy number so the TE stages have repeat content.
//!
//! Scenarios:
//! - diploid: 2 haplotypes of one genome.
//! - autotetraploid: 4 haplotypes, all equally related; every chromosome tetrasomic_like.
//! - autotetraploid_2hap: the same four equivalent copies assembled as a two-haplotype
//!   curated assembly of a tetraploid is (each base chromosome numbered twice, i and
//!   i+n); homeologs pair (i, i+n), pooling reads the four copies as tetrasomic_like.
//! - allotetraploid: two progenitors diverged from a common ancestor, each with its own
//!   TE burst (one family across all its chromosomes), numbered 1..n (A) and n+1..2n (B)
//!   in 2 haplotypes; homeolog pairs (i, i+n), each pooled pair resolved_lineages.
//! - rediploidized: an autotetraploid where HAP3/HAP4 have partly split off as a second
//!   lineage, one mechanism per chromosome: chr1 whole-chromosome split
//!   (resolved_lineages), chr2 split over its first 40% (partially_resolved), chr3+chr4
//!   fused in HAP3/HAP4 and placed as chr3, chr5+chr6 fused on an unplaced scaffold
//!   (fusion_lineages), the rest tetrasomic_like.
//! - residual_tetrasomy: a salmonid-like two-haplotype assembly of an old
//!   autotetraploid; homeolog pairs diverged as the allotetraploid's except the last
//!   `residual_frac` of chr1/chr(1+n) and chr2/chr(2+n), still as close as alleles. Every
//!   chromosome starts with the same satellite array (a decoy near-identical between all
//!   chromosomes). Expected: chr1, chr2, chr(1+n), chr(2+n) partially_resolved, the other
//!   pooled pairs resolved_lineages, no residual tetrasomy in the satellites.
//! - allotriploid_one_file: an AAB triploid assembled as icStrMela3 is: HAP1's file
//!   holds its A set (chr1..n) and the B set (n+1..2n), HAP2 the other A set. The matrix
//!   stage must split B out as a third copy (HAP1B); every chromosome one_divergent_copy.
//! - segmental_homeology: an old duplication followed by karyotype change: P.a and P.b
//!   fused into chr1, Q.a (chr2) and Q.b (chr3) apart, c and d whole pairs (chr4/chr5,
//!   chr6/chr7); HAP1's chr4 carries Q.c over its first `exchange_frac` (a homeologous
//!   exchange). Each chromosome's TE burst is its own family.
//! - segmental_shared_te: segmental_homeology, but P and Q each carry one TE family
//!   across all their chromosomes; the homeology map must still find chr1's two
//!   partners (with repeat k-mers left out, the --map-max-count default).
//! - autotetraploid_ibd: the autotetraploid with recent identity by descent (HAP2 copies
//!   HAP1 over most of chr1, HAP4 copies HAP3 over an overlapping stretch, HAP2 copies
//!   HAP1 over half of chr2); every chromosome tetrasomic_like, the tracts in
//!   ibd_tracts.tsv.
//! - mislabelled: the autotetraploid, but HAP4's file numbers its chromosomes shifted by
//!   one and HAP3's swaps chr5 and chr6; the matrix stage must relabel them.

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Result};

use crate::log;

pub const SCENARIOS: [&str; 11] = [
    "diploid",
    "autotetraploid",
    "autotetraploid_2hap",
    "allotetraploid",
    "rediploidized",
    "mislabelled",
    "residual_tetrasomy",
    "allotriploid_one_file",
    "segmental_homeology",
    "segmental_shared_te",
    "autotetraploid_ibd",
];

/// The Python version's DEFAULTS.
#[derive(Clone, Debug)]
pub struct Params {
    pub n_chrom: usize,
    pub chrom_len: usize,
    /// per-haplotype substitution rate from its lineage
    pub het: f64,
    /// divergence of a rediploidized lineage
    pub lineage_div: f64,
    /// each progenitor's divergence from the common ancestor
    pub allo_div: f64,
    pub te_families: usize,
    pub te_len: usize,
    /// per chromosome per family: clears the TE markers' --min-count 100
    pub te_copies: usize,
    pub te_copy_div: f64,
    /// transposition + inversion in every haplotype but HAP1
    pub rearrange: bool,
    /// residual_tetrasomy: terminal share of chr1-2/chr(1-2+n) left undiverged
    pub residual_frac: f64,
    /// residual_tetrasomy: shared satellite array at every chromosome start
    pub satellite_frac: f64,
    pub satellite_unit: usize,
    /// segmental_homeology: share of HAP1 chr4 replaced by its homeolog
    pub exchange_frac: f64,
    /// autotetraploid_ibd: residual divergence inside an IBD tract (het / 50)
    pub ibd_div: f64,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            n_chrom: 8,
            chrom_len: 1_500_000,
            het: 0.002,
            lineage_div: 0.02,
            allo_div: 0.03,
            te_families: 2,
            te_len: 1000,
            te_copies: 120,
            te_copy_div: 0.01,
            rearrange: true,
            residual_frac: 0.6,
            satellite_frac: 0.3,
            satellite_unit: 2000,
            exchange_frac: 0.5,
            ibd_div: 0.00004,
        }
    }
}

// ---------- random numbers ----------

fn splitmix(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

/// xoshiro256** seeded by splitmix64.
struct Rng([u64; 4]);

impl Rng {
    fn new(seed: u64) -> Rng {
        let mut x = seed ^ 0x51a7_5eed;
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
    /// uniform in [0, 1)
    fn random(&mut self) -> f64 {
        (self.next() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    /// uniform in [0, n), n > 0
    fn below(&mut self, n: usize) -> usize {
        ((self.next() as u128 * n as u128) >> 64) as usize
    }
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.random()
    }
}

// ---------- the simulator ----------

/// A, C, G, T as 0..3.
pub type Seq = Vec<u8>;

pub struct Simulator {
    rng: Rng,
    pub p: Params,
}

fn concat(parts: &[&[u8]]) -> Seq {
    let mut out = Vec::with_capacity(parts.iter().map(|p| p.len()).sum());
    for p in parts {
        out.extend_from_slice(p);
    }
    out
}

impl Simulator {
    pub fn new(seed: u64, p: Params) -> Simulator {
        Simulator { rng: Rng::new(seed), p }
    }

    /// Random sequence, base frequencies A 0.3, C 0.2, G 0.2, T 0.3.
    pub fn random_seq(&mut self, n: usize) -> Seq {
        (0..n)
            .map(|_| {
                let u = self.rng.random();
                if u < 0.3 {
                    0
                } else if u < 0.5 {
                    1
                } else if u < 0.7 {
                    2
                } else {
                    3
                }
            })
            .collect()
    }

    /// Substitutions at `rate` within seq[start..end] (always to another base); a new sequence.
    pub fn mutate(&mut self, seq: &[u8], rate: f64, start: usize, end: usize) -> Seq {
        let mut out = seq.to_vec();
        for b in out.iter_mut().take(end).skip(start) {
            if self.rng.random() < rate {
                *b = (*b + 1 + self.rng.below(3) as u8) % 4;
            }
        }
        out
    }

    fn mutate_all(&mut self, seq: &[u8], rate: f64) -> Seq {
        self.mutate(seq, rate, 0, seq.len())
    }

    pub fn te_family(&mut self) -> Seq {
        self.random_seq(self.p.te_len)
    }

    /// `copies` slightly diverged copies of `family` inserted at random positions.
    pub fn insert_copies(&mut self, seq: &[u8], family: &[u8], copies: usize) -> Seq {
        let mut cuts: Vec<usize> = (0..copies).map(|_| self.rng.below(seq.len().max(1))).collect();
        cuts.sort_unstable();
        let mut out = Vec::with_capacity(seq.len() + copies * family.len());
        let mut prev = 0;
        for c in cuts {
            out.extend_from_slice(&seq[prev..c]);
            let copy = self.mutate_all(family, self.p.te_copy_div);
            out.extend_from_slice(&copy);
            prev = c;
        }
        out.extend_from_slice(&seq[prev..]);
        out
    }

    fn genome(&mut self, n_chrom: usize, families: &[Seq]) -> Vec<Seq> {
        (0..n_chrom)
            .map(|_| {
                let mut s = self.random_seq(self.p.chrom_len);
                for fam in families {
                    s = self.insert_copies(&s, fam, self.p.te_copies);
                }
                s
            })
            .collect()
    }

    /// Lineage-specific TE burst: `family` (a new one when None) at high copy number. A
    /// progenitor genome passes one family for all its chromosomes, as a TE expanding in
    /// it spreads genome-wide (what te-subgenomes looks for).
    fn burst(&mut self, seq: &[u8], family: Option<&Seq>) -> Seq {
        let fam = match family {
            Some(f) => f.clone(),
            None => self.te_family(),
        };
        self.insert_copies(seq, &fam, self.p.te_copies)
    }

    fn haplotypes(&mut self, chroms: &[Seq], n_hap: usize) -> Vec<Vec<Seq>> {
        let het = self.p.het;
        (0..n_hap).map(|_| chroms.iter().map(|c| self.mutate_all(c, het)).collect()).collect()
    }

    /// A tandem array of slightly diverged copies of one repeat unit.
    fn satellite(&mut self, unit: &[u8], length: usize) -> Seq {
        let n = (length / unit.len()).max(1);
        let mut out = Vec::with_capacity(n * unit.len());
        for _ in 0..n {
            let u = self.mutate_all(unit, self.p.te_copy_div);
            out.extend_from_slice(&u);
        }
        out
    }

    /// A transposition (a block of 8-14% of chrom_len cut from 42-50% along and
    /// reinserted at the start) and an inversion (8% of chrom_len, starting 65-85%
    /// along). Content and length are unchanged.
    pub fn rearrange(&mut self, seq: &[u8]) -> Seq {
        let l = self.p.chrom_len as f64;
        let n = seq.len();
        let t_start = ((self.rng.uniform(0.42, 0.50) * n as f64) as usize).min(n);
        let t_len = (self.rng.uniform(0.08, 0.14) * l) as usize;
        let t_end = (t_start + t_len).min(n);
        let mut s = concat(&[&seq[t_start..t_end], &seq[..t_start], &seq[t_end..]]);
        let i_start = ((self.rng.uniform(0.65, 0.85) * s.len() as f64) as usize).min(s.len());
        let i_end = s.len().min(i_start + (0.08 * l) as usize);
        s[i_start..i_end].reverse();
        for b in &mut s[i_start..i_end] {
            *b = 3 - *b;
        }
        s
    }
}

// ---------- scenarios ----------

/// One FASTA record: name, description (empty for unplaced), sequence.
#[derive(Clone, Debug)]
pub struct Record {
    pub name: String,
    pub desc: String,
    pub seq: Seq,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Truth {
    pub chrom: String,
    pub copy_state: String,
    pub fusion: String,
    pub homeolog: String,
}

fn truth(chrom: usize, copy_state: &str, fusion: &str, homeolog: &str) -> Truth {
    Truth { chrom: format!("chr{chrom:02}"), copy_state: copy_state.into(), fusion: fusion.into(), homeolog: homeolog.into() }
}

fn placed(hap: &str, chrom: usize, seq: Seq) -> Record {
    Record { name: format!("{hap}_chr{chrom}"), desc: format!("chromosome: {chrom}"), seq }
}

fn placed_all(hap: &str, chroms: Vec<Seq>) -> Vec<Record> {
    chroms.into_iter().enumerate().map(|(i, s)| placed(hap, i + 1, s)).collect()
}

/// Haplotypes in order (name, records) and the truth rows of one scenario.
pub type Built = (Vec<(String, Vec<Record>)>, Vec<Truth>);

pub fn build_scenario(name: &str, seed: u64, p: &Params) -> Result<Built> {
    let mut sim = Simulator::new(seed, p.clone());
    let n = p.n_chrom;
    let ancestral: Vec<Seq> = (0..p.te_families).map(|_| sim.te_family()).collect();
    let mut haps: Vec<(String, Vec<Record>)> = Vec::new();
    let mut rows: Vec<Truth> = Vec::new();
    let partner = |c: usize| if c <= n { c + n } else { c - n };
    match name {
        "diploid" | "autotetraploid" => {
            let n_hap = if name == "diploid" { 2 } else { 4 };
            let genome = sim.genome(n, &ancestral);
            for (i, chroms) in sim.haplotypes(&genome, n_hap).into_iter().enumerate() {
                let hap = format!("HAP{}", i + 1);
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            let state = if n_hap == 2 { "not_assessable" } else { "tetrasomic_like" };
            rows = (1..=n).map(|c| truth(c, state, "", "")).collect();
        }
        "autotetraploid_2hap" => {
            let genome = sim.genome(n, &ancestral);
            let copies = sim.haplotypes(&genome, 4);
            for i in 1..=2 {
                let hap = format!("HAP{i}");
                let chroms: Vec<Seq> = copies[i - 1].iter().chain(copies[i + 1].iter()).cloned().collect();
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            rows = (1..=2 * n).map(|c| truth(c, "tetrasomic_like", "", &format!("chr{:02}", partner(c)))).collect();
        }
        "allotetraploid" => {
            let ancestor = sim.genome(n, &ancestral);
            let mut genome = Vec::new();
            for _ in 0..2 {
                let fam = sim.te_family();
                for c in &ancestor {
                    let m = sim.mutate_all(c, p.allo_div);
                    genome.push(sim.burst(&m, Some(&fam)));
                }
            }
            for (i, chroms) in sim.haplotypes(&genome, 2).into_iter().enumerate() {
                let hap = format!("HAP{}", i + 1);
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            rows = (1..=2 * n).map(|c| truth(c, "resolved_lineages", "", &format!("chr{:02}", partner(c)))).collect();
        }
        "rediploidized" => {
            if n < 6 {
                bail!("the rediploidized scenario needs --n-chrom >= 6");
            }
            let genome = sim.genome(n, &ancestral);
            let (d, l) = (p.lineage_div, p.chrom_len);
            // lineage X (HAP1/HAP2) is the ancestral genome; lineage Y (HAP3/HAP4)
            // differs from it on chr1-chr6 only
            let m = sim.mutate_all(&genome[0], d);
            let y0 = sim.burst(&m, None);
            let y1 = sim.mutate(&genome[1], d, 0, (0.4 * l as f64) as usize);
            let m = sim.mutate_all(&concat(&[&genome[2][..], &genome[3][..]]), d);
            let fused_34 = sim.burst(&m, None);
            let m = sim.mutate_all(&concat(&[&genome[4][..], &genome[5][..]]), d);
            let fused_56 = sim.burst(&m, None);
            for i in 1..=2 {
                let hap = format!("HAP{i}");
                let chroms: Vec<Seq> = genome.iter().map(|c| sim.mutate_all(c, p.het)).collect();
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            for i in 3..=4 {
                let hap = format!("HAP{i}");
                let mut recs = vec![
                    placed(&hap, 1, sim.mutate_all(&y0, p.het)),
                    placed(&hap, 2, sim.mutate_all(&y1, p.het)),
                    placed(&hap, 3, sim.mutate_all(&fused_34, p.het)),
                    Record { name: format!("{hap}_fused_5_6"), desc: String::new(), seq: sim.mutate_all(&fused_56, p.het) },
                ];
                for c in 7..=n {
                    recs.push(placed(&hap, c, sim.mutate_all(&genome[c - 1], p.het)));
                }
                haps.push((hap, recs));
            }
            for c in 1..=n {
                let (state, partner) = match c {
                    1 => ("resolved_lineages", ""),
                    2 => ("partially_resolved", ""),
                    3 => ("fusion_lineages", "chr04"),
                    4 => ("fusion_lineages", "chr03"),
                    5 => ("fusion_lineages", "chr06"),
                    6 => ("fusion_lineages", "chr05"),
                    _ => ("tetrasomic_like", ""),
                };
                rows.push(truth(c, state, partner, ""));
            }
        }
        "residual_tetrasomy" => {
            let ancestor = sim.genome(n, &ancestral);
            let cut = ((1.0 - p.residual_frac) * ancestor[0].len() as f64) as usize;
            let mut progenitors: Vec<Seq> = Vec::new();
            for _ in 0..2 {
                // chr1's and chr2's tails kept pairing with their homeologs: no divergence
                // and no lineage-private TE burst there (exchange would share insertions)
                let fam = sim.te_family();
                for (i, c) in ancestor.iter().enumerate() {
                    if i < 2 {
                        let m = sim.mutate_all(&c[..cut], p.allo_div);
                        let b = sim.burst(&m, Some(&fam));
                        progenitors.push(concat(&[&b[..], &c[cut..]]));
                    } else {
                        let m = sim.mutate_all(c, p.allo_div);
                        progenitors.push(sim.burst(&m, Some(&fam)));
                    }
                }
            }
            let unit = sim.random_seq(p.satellite_unit);
            let sat_len = (p.satellite_frac * p.chrom_len as f64) as usize;
            let mut genome = Vec::new();
            for c in &progenitors {
                let sat = sim.satellite(&unit, sat_len);
                genome.push(concat(&[&sat[..], &c[..]]));
            }
            for (i, chroms) in sim.haplotypes(&genome, 2).into_iter().enumerate() {
                let hap = format!("HAP{}", i + 1);
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            for c in 1..=2 * n {
                let state = if [1, 2, 1 + n, 2 + n].contains(&c) { "partially_resolved" } else { "resolved_lineages" };
                rows.push(truth(c, state, "", &format!("chr{:02}", partner(c))));
            }
        }
        "allotriploid_one_file" => {
            let ancestor = sim.genome(n, &ancestral);
            let fams = [sim.te_family(), sim.te_family()];
            let mut sets: Vec<Vec<Seq>> = Vec::new();
            for fam in &fams {
                let mut set = Vec::new();
                for c in &ancestor {
                    let m = sim.mutate_all(c, p.allo_div);
                    set.push(sim.burst(&m, Some(fam)));
                }
                sets.push(set);
            }
            let (a, b) = (&sets[0], &sets[1]);
            let mut ah = sim.haplotypes(a, 2).into_iter();
            let (a1, a2) = (ah.next().unwrap(), ah.next().unwrap());
            let mut h1 = placed_all("HAP1", a1);
            h1.extend(b.iter().enumerate().map(|(i, s)| placed("HAP1", i + 1 + n, s.clone())));
            haps.push(("HAP1".into(), h1));
            haps.push(("HAP2".into(), placed_all("HAP2", a2)));
            rows = (1..=n).map(|c| truth(c, "one_divergent_copy", "", "")).collect();
        }
        "segmental_homeology" | "segmental_shared_te" => {
            let ancestor = sim.genome(4, &ancestral);
            let (pp, qq): (Vec<Seq>, Vec<Seq>) = if name == "segmental_homeology" {
                // a private family per chromosome
                let mut two = Vec::new();
                for _ in 0..2 {
                    let mut set = Vec::new();
                    for c in &ancestor {
                        let m = sim.mutate_all(c, p.allo_div);
                        set.push(sim.burst(&m, None));
                    }
                    two.push(set);
                }
                let q = two.pop().unwrap();
                (two.pop().unwrap(), q)
            } else {
                // one family across each progenitor, as a TE expanding in it spreads
                // genome-wide: the progenitor's other chromosomes share it, so they become
                // every window's second-best match unless repeat k-mers are left out
                // (homeology-map --map-max-count)
                let fams = [sim.te_family(), sim.te_family()];
                let mut two = Vec::new();
                for fam in &fams {
                    let mut set = Vec::new();
                    for c in &ancestor {
                        let m = sim.mutate_all(c, p.allo_div);
                        set.push(sim.burst(&m, Some(fam)));
                    }
                    two.push(set);
                }
                let q = two.pop().unwrap();
                (two.pop().unwrap(), q)
            };
            let genome = vec![concat(&[&pp[0][..], &pp[1][..]]), qq[0].clone(), qq[1].clone(), pp[2].clone(), qq[2].clone(), pp[3].clone(), qq[3].clone()];
            let mut hs = sim.haplotypes(&genome, 2).into_iter();
            let (mut h1, h2) = (hs.next().unwrap(), hs.next().unwrap());
            let cut = (p.exchange_frac * h1[3].len() as f64) as usize;
            let ex = sim.mutate_all(&qq[2], p.het);
            h1[3] = concat(&[&ex[..cut.min(ex.len())], &h1[3][cut..]]);
            haps.push(("HAP1".into(), placed_all("HAP1", h1)));
            haps.push(("HAP2".into(), placed_all("HAP2", h2)));
            let partners = ["chr02,chr03", "chr01", "chr01", "chr05", "chr04", "chr07", "chr06"];
            rows = (1..=7).map(|c| truth(c, "", "", partners[c - 1])).collect();
        }
        "autotetraploid_ibd" => {
            // recent identity by descent in a polysomic autotetraploid (selfing or a
            // bottleneck): on chr1 HAP2 copies HAP1 over 5-80% and HAP4 copies HAP3 over
            // 25-95%, overlapping like the ddLepDrab1 chr09 tracts; on chr2 only HAP2
            // copies HAP1 (40-90%). No lineages anywhere: every chromosome tetrasomic_like.
            let genome = sim.genome(n, &ancestral);
            let mut copies = sim.haplotypes(&genome, 4);
            for (src, dst, chrom, lo, hi) in [(0, 1, 0, 0.05, 0.80), (2, 3, 0, 0.25, 0.95), (0, 1, 1, 0.40, 0.90)] {
                let len = copies[src][chrom].len() as f64;
                let (a, b) = ((lo * len) as usize, (hi * len) as usize);
                let seg = sim.mutate_all(&copies[src][chrom][a..b], p.ibd_div);
                let d = &copies[dst][chrom];
                copies[dst][chrom] = concat(&[&d[..a], &seg[..], &d[b.min(d.len())..]]);
            }
            for (i, chroms) in copies.into_iter().enumerate() {
                let hap = format!("HAP{}", i + 1);
                haps.push((hap.clone(), placed_all(&hap, chroms)));
            }
            rows = (1..=n).map(|c| truth(c, "tetrasomic_like", "", "")).collect();
        }
        "mislabelled" => {
            let genome = sim.genome(n, &ancestral);
            for (i, chroms) in sim.haplotypes(&genome, 4).into_iter().enumerate() {
                let hap = format!("HAP{}", i + 1);
                let mut labels: Vec<usize> = (1..=n).collect();
                if i + 1 == 4 {
                    // the file numbers chromosomes shifted by one: its chr k is chr k+1
                    labels.rotate_right(1);
                }
                if i + 1 == 3 {
                    // chr5 and chr6 swapped
                    labels[4] = 6;
                    labels[5] = 5;
                }
                let mut recs: Vec<(usize, Seq)> = labels.into_iter().zip(chroms).collect();
                recs.sort_by_key(|r| r.0);
                haps.push((hap.clone(), recs.into_iter().map(|(lab, s)| placed(&hap, lab, s)).collect()));
            }
            rows = (1..=n).map(|c| truth(c, "tetrasomic_like", "", "")).collect();
        }
        _ => bail!("unknown scenario {name:?}; choose from {}", SCENARIOS.join(", ")),
    }
    if p.rearrange {
        for (_, recs) in haps.iter_mut().skip(1) {
            for r in recs.iter_mut() {
                r.seq = sim.rearrange(&r.seq);
            }
        }
    }
    Ok((haps, rows))
}

pub fn to_text(seq: &[u8]) -> String {
    seq.iter().map(|&b| b"ACGT"[b as usize] as char).collect()
}

/// FASTA, 80 bases per line; `>name desc`, or `>name` when desc is empty.
pub fn write_fasta(path: &Path, records: &[Record]) -> Result<()> {
    let mut out = String::new();
    for r in records {
        if r.desc.is_empty() {
            writeln!(out, ">{}", r.name)?;
        } else {
            writeln!(out, ">{} {}", r.name, r.desc)?;
        }
        let text = to_text(&r.seq);
        for chunk in text.as_bytes().chunks(80) {
            out.push_str(std::str::from_utf8(chunk)?);
            out.push('\n');
        }
    }
    fs::write(path, out)?;
    Ok(())
}

/// One directory per scenario under `outdir` (manifest.tsv, truth.tsv, one FASTA per
/// haplotype); scenario `all` runs every scenario, the i-th with seed + i.
pub fn simulate(scenario: &str, outdir: &Path, seed: u64, p: &Params) -> Result<Vec<PathBuf>> {
    let names: Vec<&str> = if scenario == "all" {
        SCENARIOS.to_vec()
    } else if SCENARIOS.contains(&scenario) {
        vec![scenario]
    } else {
        bail!("unknown scenario {scenario:?}; choose from {} or all", SCENARIOS.join(", "));
    };
    let mut dirs = Vec::new();
    for (i, name) in names.iter().enumerate() {
        let sdir = outdir.join(name);
        fs::create_dir_all(&sdir)?;
        let sdir = sdir.canonicalize()?;
        log(&format!("simulating {name} -> {}", sdir.display()));
        let (haps, rows) = build_scenario(name, seed + i as u64, p)?;
        let mut manifest = String::from("# fasta_path\thap_label\n");
        for (hap, records) in &haps {
            let file = format!("{name}.{hap}.fa");
            write_fasta(&sdir.join(&file), records)?;
            writeln!(manifest, "{file}\t{hap}")?;
        }
        fs::write(sdir.join("manifest.tsv"), manifest)?;
        let mut t = String::from("chrom\tcopy_state\tfusion\thomeolog\n");
        for r in &rows {
            writeln!(t, "{}\t{}\t{}\t{}", r.chrom, r.copy_state, r.fusion, r.homeolog)?;
        }
        fs::write(sdir.join("truth.tsv"), t)?;
        log(&format!("wrote {}/manifest.tsv, truth.tsv and one FASTA per haplotype", sdir.display()));
        dirs.push(sdir);
    }
    Ok(dirs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small() -> Params {
        Params { n_chrom: 7, chrom_len: 20_000, te_copies: 5, te_len: 200, ..Params::default() }
    }

    fn frac_diff(a: &[u8], b: &[u8]) -> f64 {
        a.iter().zip(b).filter(|(x, y)| x != y).count() as f64 / a.len() as f64
    }

    #[test]
    fn mutate_hits_requested_rate_and_always_changes_base() {
        let mut sim = Simulator::new(1, Params::default());
        let seq = sim.random_seq(200_000);
        let out = sim.mutate_all(&seq, 0.02);
        assert!((frac_diff(&out, &seq) - 0.02).abs() < 0.002, "{}", frac_diff(&out, &seq));
    }

    #[test]
    fn mutate_respects_region() {
        let mut sim = Simulator::new(1, Params::default());
        let seq = sim.random_seq(10_000);
        let out = sim.mutate(&seq, 0.5, 0, 4_000);
        assert_eq!(out[4_000..], seq[4_000..]);
        assert!(frac_diff(&out[..4_000], &seq[..4_000]) > 0.4);
    }

    #[test]
    fn te_insertion_adds_copies() {
        let mut sim = Simulator::new(1, Params { te_copy_div: 0.0, ..Params::default() });
        let fam = sim.te_family();
        let base = sim.random_seq(10_000);
        let seq = sim.insert_copies(&base, &fam, 7);
        assert_eq!(seq.len(), 10_000 + 7 * fam.len());
    }

    #[test]
    fn base_frequencies_are_at_rich() {
        let mut sim = Simulator::new(5, Params::default());
        let seq = sim.random_seq(100_000);
        let at = seq.iter().filter(|&&b| b == 0 || b == 3).count() as f64 / seq.len() as f64;
        assert!((at - 0.6).abs() < 0.01, "{at}");
    }

    #[test]
    fn diploid_and_autotetraploid_haplotype_counts() {
        for (name, n_hap) in [("diploid", 2), ("autotetraploid", 4)] {
            let (haps, truth) = build_scenario(name, 1, &small()).unwrap();
            assert_eq!(haps.len(), n_hap);
            assert_eq!(truth.len(), 7);
        }
    }

    #[test]
    fn allotetraploid_numbers_subgenomes_separately() {
        let (haps, truth) = build_scenario("allotetraploid", 1, &small()).unwrap();
        assert_eq!(haps[0].1.len(), 14);
        assert_eq!(truth.iter().find(|r| r.chrom == "chr01").unwrap().homeolog, "chr08");
    }

    #[test]
    fn autotetraploid_2hap_numbers_copies_twice() {
        let (haps, truth) = build_scenario("autotetraploid_2hap", 1, &small()).unwrap();
        assert_eq!(haps.len(), 2);
        assert_eq!(haps[0].1.len(), 14);
        assert!(truth.iter().all(|r| r.copy_state == "tetrasomic_like"));
    }

    #[test]
    fn rediploidized_layout() {
        let (haps, truth) = build_scenario("rediploidized", 1, &small()).unwrap();
        let hap3 = &haps.iter().find(|h| h.0 == "HAP3").unwrap().1;
        let names: Vec<&str> = hap3.iter().map(|r| r.name.as_str()).collect();
        assert!(names.contains(&"HAP3_fused_5_6"));
        assert!(!names.contains(&"HAP3_chr4"));
        let get = |n: &str| hap3.iter().find(|r| r.name == n).unwrap();
        assert_eq!(get("HAP3_fused_5_6").desc, ""); // unplaced: no chromosome tag
        assert!(get("HAP3_chr3").seq.len() as f64 > 1.8 * haps[0].1[2].seq.len() as f64);
        let state = |c: &str| truth.iter().find(|r| r.chrom == c).unwrap().copy_state.clone();
        assert_eq!(state("chr01"), "resolved_lineages");
        assert_eq!(state("chr07"), "tetrasomic_like");
        assert!(build_scenario("rediploidized", 1, &Params { n_chrom: 5, ..small() }).is_err());
    }

    #[test]
    fn mislabelled_hap4_is_shifted_and_hap3_swapped() {
        let p = Params { rearrange: false, ..small() };
        let (reference, _) = build_scenario("autotetraploid", 1, &p).unwrap(); // same seed -> same genome
        let (haps, truth) = build_scenario("mislabelled", 1, &p).unwrap();
        assert!(truth.iter().all(|r| r.copy_state == "tetrasomic_like"));
        let seq = |h: &[(String, Vec<Record>)], hap: usize, name: &str| h[hap].1.iter().find(|r| r.name == name).unwrap().seq.clone();
        // HAP4's file names chr2 as chr1, HAP3's holds chr6 under chr5 (and chr5 under chr6)
        assert_eq!(seq(&haps, 3, "HAP4_chr1"), reference[3].1[1].seq);
        assert_eq!(seq(&haps, 3, "HAP4_chr7"), reference[3].1[0].seq);
        assert_eq!(seq(&haps, 2, "HAP3_chr5"), reference[2].1[5].seq);
        assert_eq!(seq(&haps, 2, "HAP3_chr6"), reference[2].1[4].seq);
        assert_eq!(seq(&haps, 0, "HAP1_chr1"), reference[0].1[0].seq);
    }

    #[test]
    fn rearranged_copies_keep_content_but_not_coordinates() {
        let mut sim = Simulator::new(2, Params { chrom_len: 20_000, ..Params::default() });
        let seq = sim.random_seq(20_000);
        let out = sim.rearrange(&seq);
        assert_eq!(out.len(), seq.len());
        // an inversion complements bases (A<->T, C<->G), so only A+T and C+G totals are kept
        let at = |s: &[u8]| s.iter().filter(|&&b| b == 0 || b == 3).count();
        assert_eq!(at(&out), at(&seq));
        // out of register from the start: the first part no longer matches in place
        assert!(1.0 - frac_diff(&out[1000..2000], &seq[1000..2000]) < 0.5);
    }

    #[test]
    fn hap1_is_never_rearranged() {
        let (a, _) = build_scenario("diploid", 3, &small()).unwrap();
        let (b, _) = build_scenario("diploid", 3, &Params { rearrange: false, ..small() }).unwrap();
        assert_eq!(a[0].1[0].seq, b[0].1[0].seq);
        assert_ne!(a[1].1[0].seq, b[1].1[0].seq);
    }

    #[test]
    fn same_seed_same_genome_other_seed_other() {
        let (a, _) = build_scenario("diploid", 3, &small()).unwrap();
        let (b, _) = build_scenario("diploid", 3, &small()).unwrap();
        let (c, _) = build_scenario("diploid", 4, &small()).unwrap();
        assert_eq!(a[0].1[0].seq, b[0].1[0].seq);
        assert_ne!(a[0].1[0].seq, c[0].1[0].seq);
    }

    #[test]
    fn every_scenario_builds_with_truth_for_each_number() {
        for name in SCENARIOS {
            let (haps, truth) = build_scenario(name, 1, &small()).unwrap();
            assert!(haps.len() >= 2, "{name}");
            assert!(!truth.is_empty(), "{name}");
            assert!(haps.iter().all(|(_, recs)| recs.iter().all(|r| r.seq.iter().all(|&b| b < 4))), "{name}");
        }
        assert!(build_scenario("nonesuch", 1, &small()).is_err());
    }

    #[test]
    fn files_written_per_scenario() {
        let dir = std::env::temp_dir().join(format!("ploidyspec-sim-{}", std::process::id()));
        let p = Params { n_chrom: 2, chrom_len: 5_000, te_copies: 2, te_len: 100, ..Params::default() };
        simulate("diploid", &dir, 1, &p).unwrap();
        let d = dir.join("diploid");
        let manifest = fs::read_to_string(d.join("manifest.tsv")).unwrap();
        assert_eq!(manifest, "# fasta_path\thap_label\ndiploid.HAP1.fa\tHAP1\ndiploid.HAP2.fa\tHAP2\n");
        let fa = fs::read_to_string(d.join("diploid.HAP1.fa")).unwrap();
        assert!(fa.starts_with(">HAP1_chr1 chromosome: 1\n"));
        assert!(fa.lines().filter(|l| !l.starts_with('>')).all(|l| l.len() <= 80));
        let truth = fs::read_to_string(d.join("truth.tsv")).unwrap();
        assert_eq!(truth, "chrom\tcopy_state\tfusion\thomeolog\nchr01\tnot_assessable\t\t\nchr02\tnot_assessable\t\t\n");
        fs::remove_dir_all(&dir).unwrap();
        assert!(simulate("nonesuch", &dir, 1, &p).is_err());
    }
}

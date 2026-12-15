//! `kmers`: each unit's sequence as chroms/<unit>.fa (with a .src signature) and
//! its FastK-layout k-mer table and histogram at every k, ktabs_k<k>/<unit>.
//! A port of ploidyspec/kmer_tables.py on mmft (extraction, in place of samtools
//! faidx) and mmkt (counting, in place of FastK -t1): the same files, the
//! same k-mers and counts (dev/golden/).

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};

use crate::log;
use crate::pycsv;

pub fn chrom_fasta_path(outdir: &Path, unit_id: &str) -> PathBuf {
    outdir.join("chroms").join(format!("{unit_id}.fa"))
}

pub fn ktab_prefix_path(outdir: &Path, unit_id: &str, k: usize) -> PathBuf {
    outdir.join(format!("ktabs_k{k}")).join(unit_id)
}

pub type UnitRow = HashMap<String, String>;

pub fn load_sequences(seq_tsv: &Path) -> Result<Vec<UnitRow>> {
    let text = fs::read_to_string(seq_tsv).with_context(|| format!("reading {}", seq_tsv.display()))?;
    Ok(pycsv::dict_rows(&text))
}

/// The Python version's parse_k_list: sorted unique ints.
pub fn parse_k_list(s: &str) -> Result<Vec<usize>> {
    let mut v = s
        .split(',')
        .map(|x| x.trim().parse::<usize>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| anyhow!("--k must be a comma-separated list of ints, got {s:?}"))?;
    v.sort_unstable();
    v.dedup();
    if v.is_empty() {
        bail!("--k must contain at least one value");
    }
    Ok(v)
}

/// Where a cached FASTA came from: source (size, mtime in ns), name, length.
fn unit_signature(u: &UnitRow) -> String {
    let stamp = match fs::metadata(&u["source"]) {
        Ok(m) => {
            let ns = m
                .modified()
                .ok()
                .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
                .map(|d| d.as_nanos())
                .unwrap_or(0);
            format!("{}\t{ns}", m.len())
        }
        Err(_) => "missing".to_string(),
    };
    let len: u64 = u["length"].parse().unwrap_or(0);
    format!("{}\t{stamp}\t{}\t{len}\n", u["source"], u["seq_id"])
}

/// Whether the cached FASTA is this unit's sequence (kmer_tables.cached_fasta_matches).
fn cached_fasta_matches(chrom_fa: &Path, u: &UnitRow) -> Result<bool> {
    let sig = PathBuf::from(format!("{}.src", chrom_fa.display()));
    if sig.exists() {
        return Ok(fs::read_to_string(sig)? == unit_signature(u));
    }
    let text = fs::read(chrom_fa)?;
    let mut lines = text.split(|&b| b == b'\n');
    let header = lines.next().unwrap_or_default();
    let width = lines.next().unwrap_or_default().len() as u64;
    let name = std::str::from_utf8(header.get(1..).unwrap_or_default())
        .unwrap_or("")
        .split_whitespace()
        .next()
        .unwrap_or("");
    if !header.starts_with(b">") || name != u["seq_id"] || width == 0 {
        return Ok(false);
    }
    let length: u64 = u["length"].parse()?;
    let header_len = header.len() as u64 + 1;
    Ok(fs::metadata(chrom_fa)?.len() == header_len + length + (length + width - 1) / width)
}

fn remove_unit_cache(outdir: &Path, unit_id: &str) -> Result<()> {
    let fa = chrom_fasta_path(outdir, unit_id);
    for p in [fa.clone(), PathBuf::from(format!("{}.fai", fa.display())), PathBuf::from(format!("{}.src", fa.display()))] {
        if p.exists() {
            fs::remove_file(p)?;
        }
    }
    for entry in fs::read_dir(outdir)? {
        let dir = entry?.path();
        let is_ktab_dir = dir.is_dir() && dir.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("ktabs_k"));
        if !is_ktab_dir {
            continue;
        }
        for f in fs::read_dir(&dir)? {
            let f = f?;
            let name = f.file_name().to_string_lossy().to_string();
            if name.starts_with(&format!("{unit_id}.")) || name.starts_with(&format!(".{unit_id}.")) {
                fs::remove_file(f.path())?;
            }
        }
    }
    Ok(())
}

/// Open indexes, one per source FASTA.
#[derive(Default)]
pub struct Sources(HashMap<String, mmft::Indexed>);

impl Sources {
    /// The sequence's bases and its line width in the source (`samtools faidx`
    /// writes regions at the source's own width, the .fai's line_bases).
    pub(crate) fn fetch(&mut self, source: &str, seq_id: &str, threads: usize) -> Result<(Vec<u8>, usize)> {
        if !self.0.contains_key(source) {
            let idx = mmft::Indexed::open_or_build(source, threads)?
                .ok_or_else(|| anyhow!("{source} cannot be read at random (plain gzip?); run `prepare` again"))?;
            self.0.insert(source.to_string(), idx);
        }
        let idx = &self.0[source];
        let e = idx
            .entry(seq_id.as_bytes())
            .ok_or_else(|| anyhow!("{seq_id} not found in {source}"))?;
        let mut out = Vec::with_capacity(e.len as usize);
        idx.fetcher()?.fetch(e, 0, e.len, &mut out)?;
        Ok((out, e.line_bases as usize))
    }
}

/// The unit's per-chromosome FASTA, as `samtools faidx SOURCE NAME` writes it
/// (header >NAME, at the source's line width), extracted when missing or when the
/// cached one is not this unit's sequence.
pub fn ensure_chrom_fasta(sources: &mut Sources, u: &UnitRow, outdir: &Path, threads: usize) -> Result<PathBuf> {
    let unit_id = &u["unit_id"];
    let fa = chrom_fasta_path(outdir, unit_id);
    fs::create_dir_all(fa.parent().unwrap())?;
    if fa.exists() && !cached_fasta_matches(&fa, u)? {
        let base = u["source"].rsplit('/').next().unwrap_or(&u["source"]);
        log(&format!(
            "  {unit_id}: cached sequence is not {} from {base} -- rebuilding its FASTA and k-mer tables; \
             re-run the stages after `kmers` for this output directory",
            u["seq_id"]
        ));
        remove_unit_cache(outdir, unit_id)?;
    }
    if !fa.exists() {
        let (seq, width) = sources.fetch(&u["source"], &u["seq_id"], threads)?;
        let tmp = PathBuf::from(format!("{}.tmp", fa.display()));
        let mut out = mmft::Out::open(&tmp, 1)?;
        out.fasta(u["seq_id"].as_bytes(), &seq, width)?;
        out.finish()?;
        fs::rename(&tmp, &fa)?;
        fs::write(format!("{}.src", fa.display()), unit_signature(u))?;
    }
    Ok(fa)
}

/// The unit's k-mer table and histogram at k (FastK -k<k> -t1), unless present.
pub fn build_one(sources: &mut Sources, u: &UnitRow, k: usize, outdir: &Path, threads: usize) -> Result<()> {
    let fa = ensure_chrom_fasta(sources, u, outdir, threads)?;
    let prefix = ktab_prefix_path(outdir, &u["unit_id"], k);
    fs::create_dir_all(prefix.parent().unwrap())?;
    if !PathBuf::from(format!("{}.ktab", prefix.display())).exists() {
        let table = mmkt::TableOptions { min_count: 1, parts: 1, threads };
        mmkt::Counter::new(k)?.threads(threads).count_files_to(&[&fa], &prefix, Some(&table))?;
    }
    Ok(())
}

pub fn kmers(outdir: &Path, ks: &[usize], threads: usize) -> Result<()> {
    let seq_tsv = outdir.join("sequences.tsv");
    if !seq_tsv.exists() {
        bail!("{} not found -- run the `prepare` stage first", seq_tsv.display());
    }
    let units = load_sequences(&seq_tsv)?;
    let mut sources = Sources::default();
    for &k in ks {
        log(&format!("building k={k} k-mer tables for {} chromosome-scale units ({threads} threads)", units.len()));
        for (i, u) in units.iter().enumerate() {
            build_one(&mut sources, u, k, outdir, threads)?;
            log(&format!("  [{}/{}] {}", i + 1, units.len(), u["unit_id"]));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn k_lists_like_python() {
        assert_eq!(parse_k_list("23,15, 15").unwrap(), vec![15, 23]);
        assert!(parse_k_list("15,x").is_err());
    }
}

//! ploidyspec, Rust port (in progress). Stages are ported one at a time and must
//! reproduce the Python version's outputs byte for byte (dev/golden/, `rust` arm).

mod kmers;
mod prepare;
mod pycsv;

use std::path::PathBuf;

use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand};

/// `[HH:MM:SS] msg` on stderr, as the Python version's common.log.
pub fn log(msg: &str) {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let local = secs as i64 + local_offset_secs();
    let (h, m, s) = ((local / 3600).rem_euclid(24), (local / 60).rem_euclid(60), local.rem_euclid(60));
    eprintln!("[{h:02}:{m:02}:{s:02}] {msg}");
}

fn local_offset_secs() -> i64 {
    // the farm runs on UTC; honour TZ=UTC-like offsets only when set as +HH
    0
}

#[derive(Parser)]
#[command(name = "ploidyspec", version, about = "Polyploid origin and rediploidization from haplotype assemblies (Rust port)")]
struct Cli {
    #[command(subcommand)]
    stage: Stage,
}

#[derive(Subcommand)]
enum Stage {
    /// build sequences.tsv from a manifest of haplotype assemblies
    Prepare(Common),
    /// build per-chromosome k-mer tables (FastK layout, counted with mmkt)
    Kmers(Common),
}

/// The Python version's add_common_args: the same flags, so command lines carry over.
#[derive(Args)]
struct Common {
    /// TSV: <fasta_path>\t<hap_label|AUTO> per line (or use --fasta)
    #[arg(long)]
    manifest: Option<PathBuf>,
    /// the haplotype assemblies, one file per haplotype copy, labelled HAP1, HAP2, ...
    #[arg(long, num_args = 1..)]
    fasta: Option<Vec<PathBuf>>,
    /// output directory (created if missing)
    #[arg(long)]
    outdir: PathBuf,
    /// k-mer size(s), comma-separated
    #[arg(long, default_value = "15,23")]
    k: String,
    /// minimum sequence length to treat as chromosome-scale
    #[arg(long, default_value_t = 1_000_000)]
    min_len: u64,
    /// how chromosomes are numbered: detect, names or auto
    #[arg(long, default_value = "detect")]
    chrom_naming: prepare::Naming,
    /// regex with one capture group for the chromosome number; may repeat
    #[arg(long = "chrom-regex")]
    chrom_regex: Vec<String>,
    /// regex for the haplotype number in headers of files marked AUTO
    #[arg(long)]
    hap_regex: Option<String>,
    /// parallel workers (default: all cores)
    #[arg(long)]
    threads: Option<usize>,
    /// accepted for compatibility; the Rust port reads sequences itself
    #[arg(long)]
    samtools: Option<PathBuf>,
    /// accepted for compatibility; the Rust port counts k-mers with mmkt
    #[arg(long)]
    fastk_dir: Option<PathBuf>,
}

/// <outdir>/manifest.tsv from --fasta, as the Python version writes it.
fn write_fasta_manifest(fastas: &[PathBuf], outdir: &std::path::Path) -> Result<PathBuf> {
    std::fs::create_dir_all(outdir)?;
    let path = outdir.join("manifest.tsv");
    let mut text = String::from("# fasta_path\thap_label\n");
    for (i, fa) in fastas.iter().enumerate() {
        if !fa.exists() {
            bail!("--fasta: no such file {}", fa.display());
        }
        text.push_str(&format!("{}\tHAP{}\n", prepare::absolute(fa)?.display(), i + 1));
    }
    std::fs::write(&path, text)?;
    Ok(path)
}

fn threads(n: Option<usize>) -> usize {
    n.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4))
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.stage {
        Stage::Prepare(c) => {
            std::fs::create_dir_all(&c.outdir)?;
            let manifest = match (&c.manifest, &c.fasta) {
                (Some(_), Some(_)) => bail!("pass --fasta or --manifest, not both"),
                (Some(m), None) => m.clone(),
                (None, Some(f)) => write_fasta_manifest(f, &c.outdir)?,
                (None, None) => bail!("prepare needs --manifest (or --fasta)"),
            };
            prepare::prepare(&prepare::Options {
                manifest: &manifest,
                outdir: &c.outdir,
                min_len: c.min_len,
                chrom_regexes: c.chrom_regex,
                hap_regex: c.hap_regex,
                naming: c.chrom_naming,
                threads: threads(c.threads),
            })?;
        }
        Stage::Kmers(c) => kmers::kmers(&c.outdir, &kmers::parse_k_list(&c.k)?, threads(c.threads))?,
    }
    Ok(())
}

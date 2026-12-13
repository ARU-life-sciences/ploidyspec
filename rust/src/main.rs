//! ploidyspec, Rust port (in progress). Stages are ported one at a time and must
//! reproduce the Python version's outputs byte for byte (dev/golden/, `rust` arm).

mod homeologs;
mod kmers;
mod mash;
mod matrix;
mod prepare;
mod pycsv;
#[allow(dead_code)] // random() is for later stages
mod pynum;
mod reconcile;
mod structure;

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
    /// all-vs-all whole-chromosome distance matrix (multi-k Mash consensus)
    Matrix(Common),
    /// candidate ancestral (paleopolyploid) chromosome pairs from the matrix
    Homeologs(Common),
    /// genome partitions and homeolog pair synchrony from the homeologs outputs
    Structure {
        /// species results directory
        #[arg(long)]
        outdir: PathBuf,
    },
    /// (testing) chrom-label reconciliation alone: OUTDIR/sequences.tsv against a
    /// distance matrix (one row per line, tab-separated, full precision)
    #[command(hide = true)]
    Reconcile {
        #[arg(long)]
        outdir: PathBuf,
        #[arg(long)]
        distance: PathBuf,
    },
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
    /// homeologs: Benjamini-Hochberg FDR threshold for a candidate pair
    #[arg(long, default_value_t = 0.05)]
    fdr_alpha: f64,
    /// homeologs: a pair must be at least this fraction closer than the median
    #[arg(long, default_value_t = homeologs::DEFAULT_MIN_EFFECT)]
    min_effect: f64,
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
        Stage::Matrix(c) => matrix::matrix(&c.outdir, &kmers::parse_k_list(&c.k)?, threads(c.threads))?,
        Stage::Homeologs(c) => homeologs::homeologs(&c.outdir, c.fdr_alpha, c.min_effect)?,
        Stage::Structure { outdir } => structure::structure(&outdir)?,
        Stage::Reconcile { outdir, distance } => {
            let seq_tsv = outdir.join("sequences.tsv");
            let mut units = kmers::load_sequences(&seq_tsv)?;
            let d: Vec<f64> = std::fs::read_to_string(&distance)?
                .split_whitespace()
                .map(|x| x.parse::<f64>())
                .collect::<Result<_, _>>()?;
            let n = units.len();
            if d.len() != n * n {
                bail!("{}: {} values for {n} units", distance.display(), d.len());
            }
            let mdir = matrix::matrix_dir(&outdir)?;
            reconcile::reconcile_chrom_labels(&outdir, &mdir, &seq_tsv, &mut units, &reconcile::Dist { d: &d, n })?;
        }
    }
    Ok(())
}

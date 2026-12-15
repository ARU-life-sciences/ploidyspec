//! ploidyspec, Rust port (in progress). Stages are ported one at a time and must
//! reproduce the Python version's outputs byte for byte (dev/golden/, `rust` arm).

mod homeologs;
mod homeology_map;
mod kmers;
mod mash;
mod matrix;
mod prepare;
mod pycsv;
#[allow(dead_code)] // random() is for later stages
mod pynum;
mod reconcile;
mod structure;
mod subgenome_report;
mod te_markers;
mod windowed;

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
    /// windowed k-mer divergence between haplotype copies of each chromosome
    Windowed(Common),
    /// the homeology map, then windowed tracks along each homeolog pair and controls
    WindowedHomeologs(Common),
    /// differential high-copy (TE-like) k-mer markers between haplotype copies
    TeMarkers(Common),
    /// paint each copy's windows by the te-markers markers
    TeMarkersWindowed(Common),
    /// auto/allo index and TE-marker split by lineage from the te-markers outputs
    SubgenomeReport(Common),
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
    /// k-mer size for the windowed tracks
    #[arg(long, default_value_t = 15)]
    window_k: usize,
    /// window size in bp
    #[arg(long, default_value_t = 250_000)]
    window: usize,
    /// step size in bp (default: the window, i.e. tumbling windows)
    #[arg(long)]
    step: Option<usize>,
    /// minimum length of a contiguous split region or homeolog block to count
    #[arg(long, default_value_t = 2_000_000)]
    min_segment_bp: i64,
    /// homeology map: leave out k-mers occurring more than this many times in a chromosome (0 = keep all)
    #[arg(long, default_value_t = homeology_map::DEFAULT_MAP_MAX_COUNT)]
    map_max_count: u16,
    /// windowed-homeologs: only the residual-tetrasomy controls
    #[arg(long)]
    controls_only: bool,
    /// windowed-homeologs: skip the homeology map
    #[arg(long)]
    no_homeology_map: bool,
    /// windowed-homeologs: analyse an existing raw map window table instead of recomputing it
    #[arg(long)]
    reuse_map_windows: bool,
    /// windowed-homeologs: stop after the homeology map
    #[arg(long)]
    map_only: bool,
    /// te-markers: k-mer size for the markers
    #[arg(long, default_value_t = te_markers::DEFAULT_MARKER_K)]
    marker_k: usize,
    /// te-markers: a k-mer is high-copy at this count or more
    #[arg(long, default_value_t = te_markers::DEFAULT_MIN_COUNT)]
    min_count: u16,
    /// te-markers: a marker's count is at least this times the other copy's
    #[arg(long, default_value_t = te_markers::DEFAULT_MIN_RATIO)]
    min_ratio: f64,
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
        Stage::Windowed(c) => windowed::windowed(&c.outdir, c.window_k, c.window, c.step, threads(c.threads))?,
        Stage::SubgenomeReport(c) => subgenome_report::subgenome_report(&c.outdir)?,
        Stage::TeMarkers(c) => te_markers::te_markers(&c.outdir, c.marker_k, c.min_count, c.min_ratio, threads(c.threads))?,
        Stage::TeMarkersWindowed(c) => {
            te_markers::te_markers_windowed(&c.outdir, c.marker_k, c.min_ratio, c.window, c.step, threads(c.threads))?
        }
        Stage::WindowedHomeologs(c) => windowed::windowed_homeologs(
            &c.outdir,
            &windowed::HomeologOptions {
                window_k: c.window_k,
                window: c.window,
                step: c.step,
                threads: threads(c.threads),
                min_segment_bp: c.min_segment_bp,
                map_max_count: c.map_max_count,
                controls_only: c.controls_only,
                no_homeology_map: c.no_homeology_map,
                map_only: c.map_only,
                reuse_map_windows: c.reuse_map_windows,
            },
        )?,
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

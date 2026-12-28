//! ploidyspec: polyploid origin and rediploidization from haplotype assemblies. Up to
//! 0.4.0 every stage reproduced the Python version's outputs byte for byte
//! (dev/golden/); 0.5.0 changed the TE markers on purpose (CHANGELOG). The figures are
//! drawn by the Python package `ploidyspec-plots` (plots/) from the tables.

mod hclust;
mod homeologs;
mod homeology_map;
mod kmers;
mod mash;
mod matrix;
mod omap;
mod panel;
mod prepare;
mod pycsv;
#[allow(dead_code)] // random() is for later stages
mod pynum;
mod reconcile;
mod report;
mod redip_lineages;
mod rediploidization;
mod residual;
mod simulate;
mod structure;
mod summary;
mod subgenome_report;
mod te_markers;
mod te_subgenomes;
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
#[command(name = "ploidyspec", version, about = "Polyploid origin and rediploidization from haplotype assemblies")]
struct Cli {
    #[command(subcommand)]
    stage: Stage,
}

#[derive(Subcommand)]
enum Stage {
    /// run prepare -> kmers -> matrix -> homeologs -> windowed -> structure -> rediploidization
    /// -> summary -> plots -> report (--with-windowed-homeologs, --with-te and --full add stages)
    All(AllArgs),
    /// what the run needs, and whether the figures can be drawn (ploidyspec-plots)
    Check {
        /// accepted for compatibility with the Python version; nothing is shelled out to
        #[arg(long, hide = true)]
        samtools: Option<PathBuf>,
        /// accepted for compatibility with the Python version; nothing is shelled out to
        #[arg(long, hide = true)]
        fastk_dir: Option<PathBuf>,
    },
    /// delete a species' k-mer tables, per-chromosome FASTAs and temp dirs (the bulk of its
    /// disk use), keeping all outputs
    Cleanup {
        /// species results directory
        #[arg(long)]
        outdir: PathBuf,
    },
    /// build sequences.tsv from a manifest of haplotype assemblies
    Prepare(Common),
    /// build per-chromosome k-mer tables (FastK layout, counted with mmkt)
    Kmers(Common),
    /// all-vs-all whole-chromosome distance matrix (Mash distance at the largest k above the chance floor)
    Matrix(Common),
    /// candidate ancestral (paleopolyploid) chromosome pairs from the matrix
    Homeologs(Common),
    /// windowed k-mer divergence between haplotype copies of each chromosome
    Windowed(Common),
    /// the homeology map, then windowed tracks along each homeolog pair and controls
    WindowedHomeologs(Common),
    /// repeat (TE-like) k-mers: markers between the haplotype copies of each chromosome (the
    /// TE contrast by lineage, the auto/allo index), then subgenome-specific repeat k-mers
    /// across homeologous sets, with a shuffle null and window painting
    Te(TeArgs),
    /// fusions, lineages, ancient pairing and residual tetrasomy per chromosome
    Rediploidization(Common),
    /// plain-language answers to the four questions (summary.tsv, summary.md)
    Summary {
        /// species results directory
        #[arg(long)]
        outdir: PathBuf,
    },
    /// self-contained HTML report for one species, from whatever stages have run
    Report {
        /// species results directory
        #[arg(long)]
        outdir: PathBuf,
    },
    /// cross-species tables from a results directory
    Panel {
        /// directory with one subdirectory per species
        #[arg(long)]
        results: PathBuf,
        /// where to write the panel tables
        #[arg(long)]
        outdir: PathBuf,
        /// not used here: give it to ploidyspec-plots --panel, which draws the PCA and colours it by category
        #[arg(long)]
        categories: Option<PathBuf>,
    },
    /// genome partitions and homeolog pair synchrony from the homeologs outputs
    Structure {
        /// species results directory
        #[arg(long)]
        outdir: PathBuf,
    },
    /// simulated genomes with a known answer (one FASTA per haplotype, manifest.tsv and
    /// truth.tsv per scenario), for the end-to-end tests and for trying the tool
    Simulate {
        /// a scenario (diploid, autotetraploid, autotetraploid_2hap, allotetraploid,
        /// rediploidized, mislabelled, residual_tetrasomy, allotriploid_one_file,
        /// segmental_homeology, segmental_shared_te, autotetraploid_ibd) or all
        #[arg(long, default_value = "all")]
        scenario: String,
        /// one subdirectory per scenario
        #[arg(long)]
        outdir: PathBuf,
        /// seed of the generator (scenario i of `all` uses seed + i)
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// chromosomes per genome (allotetraploid and the two-haplotype scenarios have 2x this)
        #[arg(long, default_value_t = 8)]
        n_chrom: usize,
        /// chromosome length in bp, before the inserted repeats
        #[arg(long, default_value_t = 1_500_000)]
        chrom_len: usize,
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

/// `all`: the shared flags and the opt-in stages.
#[derive(Args)]
struct AllArgs {
    #[command(flatten)]
    common: Common,
    /// also run windowed-homeologs after homeologs (moderate cost, scales with how many
    /// ancestral pairs are found)
    #[arg(long)]
    with_windowed_homeologs: bool,
    /// also run the te stage (the TE contrast and auto/allo index, the subgenome-specific
    /// repeat test)
    #[arg(long, alias = "with-te-markers")]
    with_te: bool,
    /// also paint each copy's windows by its pairs' TE markers (implies --with-te; the most
    /// expensive step)
    #[arg(long, alias = "with-te-markers-windowed")]
    with_te_paint: bool,
    /// every stage that adds a reading: --with-windowed-homeologs (residual tetrasomy,
    /// exchange, the homeology map) and --with-te. Not --with-te-paint, the most expensive
    #[arg(long)]
    full: bool,
    /// delete k-mer tables, per-chromosome FASTAs and temp dirs after the run (keeps every
    /// table and plot; re-running a stage later rebuilds what it needs)
    #[arg(long)]
    cleanup: bool,
}

/// `te`: the shared flags and the painting switch.
#[derive(Args)]
struct TeArgs {
    #[command(flatten)]
    common: Common,
    /// also paint each copy's windows (--window, --step) by its pairs' markers
    /// (subgenomes/te_markers_windowed_*.tsv; the most expensive step)
    #[arg(long)]
    paint: bool,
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
    /// te: k-mer size for the TE markers (at most 14)
    #[arg(long, default_value_t = te_markers::DEFAULT_MARKER_K)]
    marker_k: usize,
    /// te: a k-mer is high-copy at this count or more
    #[arg(long, default_value_t = te_markers::DEFAULT_MIN_COUNT)]
    min_count: u16,
    /// te: a marker is enriched at least this many times over the other copy (log2 score)
    #[arg(long, default_value_t = te_markers::DEFAULT_MIN_RATIO)]
    min_ratio: f64,
    /// te: enrich = the length-normalised score on the true counts; floor = the
    /// Python version's rule (counts below --min-count read as 0), for its outputs
    #[arg(long, value_enum, default_value = "enrich")]
    marker_rule: te_markers::MarkerRule,
    /// te (subgenome repeats): k-mer size for the repeat k-mers (<= 16)
    #[arg(long, default_value_t = 15)]
    te_k: usize,
    /// te (subgenome repeats): occurrences a copy needs to count as high for a k-mer
    #[arg(long, default_value_t = 20)]
    min_high: u32,
    /// te (subgenome repeats): density ratio between high and low copies
    #[arg(long, default_value_t = 10.0)]
    ratio: f64,
    /// te (subgenome repeats): multi-set k-mers kept for clustering and the null
    #[arg(long, default_value_t = 300_000)]
    max_kmers: usize,
    /// te (subgenome repeats): shuffles in the null (the call needs the consistent fraction above
    /// their maximum; 1000, up from the Python version's 200, so a value in the null's
    /// tail is less at the mercy of the seed)
    #[arg(long, default_value_t = 1000)]
    null: usize,
    /// te (subgenome repeats): most clusters tried
    #[arg(long, default_value_t = 4)]
    max_k: usize,
    /// te (subgenome repeats): painting window in bp
    #[arg(long, default_value_t = 500_000)]
    te_window: usize,
    /// te (subgenome repeats): nats between best and second cluster
    #[arg(long, default_value_t = 5.0)]
    llr: f64,
    /// te (subgenome repeats): windows in a foreign run reported in foreign_segments.tsv
    #[arg(long, default_value_t = 3)]
    min_run: usize,
    /// te (subgenome repeats): seed of this port's own generator (subsample and null)
    #[arg(long, default_value_t = 1)]
    seed: u64,
    /// te (subgenome repeats): no painting
    #[arg(long)]
    no_paint: bool,
    /// te (subgenome repeats): k = the smallest k whose consistent fraction is >= this times the best
    #[arg(long, default_value_t = 0.9)]
    k_tolerance: f64,
    /// te (subgenome repeats): call threshold on the consistent fraction
    #[arg(long, default_value_t = 0.15)]
    min_consistent: f64,
    /// te (subgenome repeats): fraction of informative chromosomes whose TE split must match the distance split
    #[arg(long, default_value_t = 2.0 / 3.0)]
    min_agree: f64,
    /// te (subgenome repeats): informative chromosomes/sets needed for the distance check
    #[arg(long, default_value_t = 5)]
    min_agree_sets: usize,
    /// te (subgenome repeats): length-confound share of split cross-number sets
    #[arg(long, default_value_t = 0.8)]
    confound_frac: f64,
    /// te (subgenome repeats): length-confound median length ratio
    #[arg(long, default_value_t = 1.5)]
    confound_ratio: f64,
    /// te (subgenome repeats): haplotype guard, largest share of haplotype pairs split
    #[arg(long, default_value_t = 0.25)]
    hap_split_max: f64,
    /// te (subgenome repeats): haplotype pairs needed before the guard applies
    #[arg(long, default_value_t = 5)]
    min_hap_pairs: usize,
    /// rediploidization: a placed copy this many times its siblings' median length is tested for a fusion
    #[arg(long, default_value_t = 1.4)]
    long_ratio: f64,
    /// rediploidization: unplaced scaffolds at least this fraction of the median chromosome are tested
    #[arg(long, default_value_t = 0.5)]
    orphan_min_frac: f64,
    /// rediploidization: robust z a fusion component must reach
    #[arg(long, default_value_t = 10.0)]
    containment_z: f64,
    /// rediploidization: a fusion partner's enrichment over the copy's siblings
    #[arg(long, default_value_t = 2.5)]
    sibling_excess: f64,
    /// rediploidization: genome partition z for pooling by reciprocal match
    #[arg(long, default_value_t = 10.0)]
    partition_z: f64,
    /// rediploidization: whole-chromosome distance split threshold
    #[arg(long, default_value_t = 1.25)]
    dist_split: f64,
    /// rediploidization: TE contrast a lineage split needs, (cross - within) / (cross + within
    /// + 0.02) of the TE-marker fractions [default: 1/3, about twice the markers across
    /// lineages as within]
    #[arg(long)]
    te_contrast: Option<f64>,
    /// the TE threshold as a cross/within ratio (before 0.5.0), read as the plain contrast of that ratio
    #[arg(long, hide = true)]
    te_split: Option<f64>,
    /// rediploidization: windowed split threshold
    #[arg(long, default_value_t = 1.25)]
    window_split: f64,
    /// rediploidization: identity-by-descent cut as a multiple of the allelic level (0 = off)
    #[arg(long, default_value_t = 0.25)]
    ibd_ratio: f64,
    /// rediploidization: near-allelic ratio to the copy's allelic distance
    #[arg(long, default_value_t = 3.0)]
    residual_ratio: f64,
    /// rediploidization: near-allelic windows also below this fraction of the median homeolog distance
    #[arg(long, default_value_t = 0.25)]
    residual_homeolog_frac: f64,
    /// rediploidization: floor, in windows, on the shuffled null for residual-tetrasomy runs
    #[arg(long, default_value_t = 8)]
    residual_min_run: usize,
    /// homeologs: Benjamini-Hochberg FDR threshold for a candidate pair
    #[arg(long, default_value_t = 0.05)]
    fdr_alpha: f64,
    /// homeologs: a pair must be at least this fraction closer than the median
    #[arg(long, default_value_t = homeologs::DEFAULT_MIN_EFFECT)]
    min_effect: f64,
}

impl Common {
    /// --te-contrast, or --te-split (a ratio) converted, or 1/3
    fn te_contrast(&self) -> f64 {
        self.te_contrast.unwrap_or_else(|| self.te_split.map_or(1.0 / 3.0, subgenome_report::ratio_to_contrast))
    }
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

fn prepare_stage(c: &Common) -> Result<()> {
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
        chrom_regexes: c.chrom_regex.clone(),
        hap_regex: c.hap_regex.clone(),
        naming: c.chrom_naming.clone(),
        threads: threads(c.threads),
    })?;
    Ok(())
}

fn rediploidization_stage(c: &Common) -> Result<()> {
    rediploidization::rediploidization(
        &c.outdir,
        &kmers::parse_k_list(&c.k)?,
        c.min_len as i64,
        &redip_lineages::Thresholds {
            long_ratio: c.long_ratio,
            orphan_min_frac: c.orphan_min_frac,
            containment_z: c.containment_z,
            sibling_excess: c.sibling_excess,
            partition_z: c.partition_z,
            dist_split: c.dist_split,
            te_contrast: c.te_contrast(),
            window_split: c.window_split,
            ibd_ratio: c.ibd_ratio,
            min_segment_bp: c.min_segment_bp,
            residual_ratio: c.residual_ratio,
            residual_homeolog_frac: c.residual_homeolog_frac,
            residual_min_run: c.residual_min_run,
            residual_permutations: 200,
            window: c.window,
            window_k: c.window_k,
        },
        threads(c.threads),
    )
}

/// The te stage: the markers, (--paint) their windows, the TE contrast by lineage and the
/// auto/allo index (subgenome_report), then the subgenome-specific repeat test.
fn te_stage(c: &Common, paint: bool) -> Result<()> {
    let t = threads(c.threads);
    te_markers::te_markers(&c.outdir, c.marker_k, c.min_count, c.min_ratio, c.marker_rule, t)?;
    if paint {
        te_markers::te_markers_windowed(&c.outdir, c.marker_k, c.min_ratio, c.window, c.step, t)?;
    }
    subgenome_report::subgenome_report(&c.outdir)?;
    te_subgenomes_stage(c)
}

fn te_subgenomes_stage(c: &Common) -> Result<()> {
    te_subgenomes::te_subgenomes(
        &c.outdir,
        &te_subgenomes::Opts {
            k: c.te_k,
            min_high: c.min_high,
            ratio: c.ratio,
            max_kmers: c.max_kmers,
            null: c.null,
            max_k: c.max_k,
            window: c.te_window,
            llr: c.llr,
            min_run: c.min_run,
            seed: c.seed,
            blocks: false,
            no_paint: c.no_paint,
            k_tolerance: c.k_tolerance,
            min_consistent: c.min_consistent,
            min_agree: c.min_agree,
            min_agree_sets: c.min_agree_sets,
            confound_frac: c.confound_frac,
            confound_ratio: c.confound_ratio,
            hap_split_max: c.hap_split_max,
            min_hap_pairs: c.min_hap_pairs,
            threads: threads(c.threads),
        },
    )
}

fn windowed_homeologs_stage(c: &Common) -> Result<()> {
    windowed::windowed_homeologs(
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
    )
}

/// The figures: the Python package's `ploidyspec-plots` (PLOIDYSPEC_PLOTS names
/// another command), or None when it is not installed.
fn plots_command() -> Option<PathBuf> {
    let name = std::env::var_os("PLOIDYSPEC_PLOTS").unwrap_or_else(|| "ploidyspec-plots".into());
    let p = PathBuf::from(&name);
    if p.components().count() > 1 {
        return p.is_file().then_some(p);
    }
    std::env::var_os("PATH").and_then(|path| std::env::split_paths(&path).map(|d| d.join(&p)).find(|c| c.is_file()))
}

fn plots_stage(outdir: &std::path::Path) -> Result<()> {
    match plots_command() {
        Some(cmd) => {
            let status = std::process::Command::new(&cmd).arg("--outdir").arg(outdir).status()?;
            if !status.success() {
                bail!("{} --outdir {} failed ({status})", cmd.display(), outdir.display());
            }
        }
        None => log(&format!(
            "figures not drawn: ploidyspec-plots (pip install ./plots in the repository) is not on PATH; \
             run `ploidyspec-plots --outdir {0}` then `ploidyspec report --outdir {0}` to add them",
            outdir.display()
        )),
    }
    Ok(())
}

/// Python's cleanup_intermediates: k-mer tables, per-chromosome FASTAs and temp dirs.
fn cleanup_stage(outdir: &std::path::Path) -> Result<()> {
    let mut removed = Vec::new();
    let mut names: Vec<String> = std::fs::read_dir(outdir)?.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().to_string()).collect();
    names.sort();
    let mut paths: Vec<PathBuf> = names.iter().filter(|n| n.starts_with("ktabs_k")).map(|n| outdir.join(n)).collect();
    for p in ["chroms", "tmp_matrix", "tmp_windowed", "tmp_rediploidization", "windowed/tmp_windowed", "homeologs/tmp_windowed"] {
        paths.push(outdir.join(p));
    }
    for p in paths {
        if p.is_dir() {
            std::fs::remove_dir_all(&p)?;
            removed.push(p);
        }
    }
    log(&format!(
        "removed {} intermediate dir(s) from {}{}",
        removed.len(),
        outdir.display(),
        removed.iter().map(|p| format!("\n  {}", p.display())).collect::<String>()
    ));
    Ok(())
}

/// The Python version's cmd_all, stage for stage.
fn all_stages(a: &AllArgs) -> Result<()> {
    let c = &a.common;
    let (with_wh, with_te) = (a.with_windowed_homeologs || a.full, a.with_te || a.with_te_paint || a.full);
    let t = threads(c.threads);
    prepare_stage(c)?;
    let ks = kmers::parse_k_list(&c.k)?;
    kmers::kmers(&c.outdir, &ks, t)?;
    matrix::matrix(&c.outdir, &ks, t)?;
    homeologs::homeologs(&c.outdir, c.fdr_alpha, c.min_effect)?;
    windowed::windowed(&c.outdir, c.window_k, c.window, c.step, t)?;
    if with_wh {
        windowed_homeologs_stage(c)?;
    }
    structure::structure(&c.outdir)?;
    if with_te {
        te_stage(c, a.with_te_paint)?;
    }
    rediploidization_stage(c)?;
    summary::summary(&c.outdir)?;
    plots_stage(&c.outdir)?;
    report::report(&c.outdir)?;
    if a.cleanup {
        cleanup_stage(&c.outdir)?;
    }
    Ok(())
}

/// What the Rust version needs (nothing outside the binary) and whether the figures can be drawn.
fn check() -> Result<()> {
    println!("ploidyspec {} (Rust; k-mers counted with mmkt, sequences read in process)", env!("CARGO_PKG_VERSION"));
    match plots_command() {
        Some(p) => println!("  ok       figures: {}", p.display()),
        None => println!(
            "  missing  figures: ploidyspec-plots not on PATH. Install the Python package \
             (`pip install ./plots` in the repository, Python >= 3.9 with numpy and matplotlib) to draw them; \
             every table is written without it"
        ),
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.stage {
        Stage::All(a) => all_stages(&a)?,
        Stage::Check { .. } => check()?,
        Stage::Cleanup { outdir } => cleanup_stage(&outdir)?,
        Stage::Prepare(c) => prepare_stage(&c)?,
        Stage::Kmers(c) => kmers::kmers(&c.outdir, &kmers::parse_k_list(&c.k)?, threads(c.threads))?,
        Stage::Matrix(c) => matrix::matrix(&c.outdir, &kmers::parse_k_list(&c.k)?, threads(c.threads))?,
        Stage::Homeologs(c) => homeologs::homeologs(&c.outdir, c.fdr_alpha, c.min_effect)?,
        Stage::Windowed(c) => windowed::windowed(&c.outdir, c.window_k, c.window, c.step, threads(c.threads))?,
        Stage::Summary { outdir } => summary::summary(&outdir)?,
        Stage::Report { outdir } => report::report(&outdir)?,
        Stage::Panel { results, outdir, categories: _ } => panel::panel(&results, &outdir)?,
        Stage::Rediploidization(c) => rediploidization_stage(&c)?,
        Stage::Te(a) => te_stage(&a.common, a.paint)?,
        Stage::WindowedHomeologs(c) => windowed_homeologs_stage(&c)?,
        Stage::Structure { outdir } => structure::structure(&outdir)?,
        Stage::Simulate { scenario, outdir, seed, n_chrom, chrom_len } => {
            let p = simulate::Params { n_chrom, chrom_len, ..simulate::Params::default() };
            simulate::simulate(&scenario, &outdir, seed, &p)?;
        }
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

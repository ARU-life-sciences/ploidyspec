//! End-to-end truth tests: `ploidyspec simulate` writes genomes with a known answer,
//! `ploidyspec all` runs on each, and the checks below ask whether the pipeline
//! recovers that answer. A port of the archived Python version's
//! tests/test_end_to_end.py, every assertion kept.
//!
//! They take minutes in a release build (far longer in debug), so they are ignored by
//! default:
//!
//!     cargo test --release --test end_to_end -- --ignored
//!
//! Each group of tests shares one run (simulate, then the pipeline), made by whichever
//! test of the group comes first, in target/tmp/, and removed when the group's last test
//! has finished (PLOIDYSPEC_E2E_KEEP=1 keeps it). Figures are not drawn: PLOIDYSPEC_PLOTS
//! names no command, so `all` writes every table without ploidyspec-plots. With
//! PLOIDYSPEC_E2E_PLOTS=1 the installed ploidyspec-plots draws them and the painting
//! figure is checked too.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

const BIN: &str = env!("CARGO_BIN_EXE_ploidyspec");
const N_CHROM: usize = 7;
const SCENARIOS: [&str; 11] = [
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
/// The pipeline's settings for the 1.1 Mb simulated chromosomes (800 kb plus repeats):
/// segment floors scaled down (a 6-window residual stretch). The first 10 are the
/// settings without the opt-in stages and threads.
const RUN_ARGS: [&str; 14] = [
    "--k",
    "15,23",
    "--min-len",
    "400000",
    "--window",
    "100000",
    "--min-segment-bp",
    "200000",
    "--residual-min-run",
    "3",
    "--with-te-markers",
    "--with-windowed-homeologs",
    "--threads",
    "4",
];

// ---------- helpers ----------

fn keep() -> bool {
    std::env::var("PLOIDYSPEC_E2E_KEEP").as_deref() == Ok("1")
}

fn plots() -> bool {
    std::env::var("PLOIDYSPEC_E2E_PLOTS").as_deref() == Ok("1")
}

fn run_dir(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

fn s(p: &Path) -> &str {
    p.to_str().expect("UTF-8 path")
}

/// One ploidyspec command line; panics if it fails.
fn run(args: &[&str]) {
    let mut cmd = Command::new(BIN);
    cmd.args(args);
    if !plots() {
        cmd.env("PLOIDYSPEC_PLOTS", "/nonexistent/ploidyspec-plots");
    }
    let status = cmd.status().expect("run ploidyspec");
    assert!(status.success(), "ploidyspec {} failed ({status})", args.join(" "));
}

fn run_with(args: &[&str], extra: &[&str]) {
    let all: Vec<&str> = args.iter().chain(extra).copied().collect();
    run(&all);
}

/// Rows of a tab-delimited file as Python's csv reader parses them (quoted fields may
/// hold tabs, doubled quotes and line breaks).
fn parse(text: &str) -> Vec<Vec<String>> {
    let (mut rows, mut row, mut cur) = (Vec::new(), Vec::new(), String::new());
    let (mut in_quotes, mut started) = (false, false);
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
            continue;
        }
        match c {
            '"' if !started => {
                in_quotes = true;
                started = true;
            }
            '\t' => {
                row.push(std::mem::take(&mut cur));
                started = false;
            }
            '\r' | '\n' => {
                if c == '\r' && chars.peek() == Some(&'\n') {
                    chars.next();
                }
                if started || !cur.is_empty() || !row.is_empty() {
                    row.push(std::mem::take(&mut cur));
                    rows.push(std::mem::take(&mut row));
                }
                started = false;
            }
            _ => {
                cur.push(c);
                started = true;
            }
        }
    }
    if started || !cur.is_empty() || !row.is_empty() {
        row.push(cur);
        rows.push(row);
    }
    rows
}

type Row = HashMap<String, String>;

fn read_tsv(path: &Path) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut rows = parse(&text).into_iter();
    let Some(header) = rows.next() else { return Vec::new() };
    rows.map(|r| header.iter().cloned().zip(r).collect()).collect()
}

fn get<'a>(r: &'a Row, col: &str) -> &'a str {
    r.get(col).map(String::as_str).unwrap_or("")
}

fn int(v: &str) -> i64 {
    if v.is_empty() {
        0
    } else {
        v.parse().unwrap_or_else(|e| panic!("{v:?}: {e}"))
    }
}

fn float(v: &str) -> f64 {
    v.parse().unwrap_or_else(|e| panic!("{v:?}: {e}"))
}

/// shutil.copytree(src, dst, symlinks=True)
fn copy_tree(src: &Path, dst: &Path) {
    fs::create_dir_all(dst).unwrap();
    for e in fs::read_dir(src).unwrap() {
        let e = e.unwrap();
        let (from, to) = (e.path(), dst.join(e.file_name()));
        let ft = e.file_type().unwrap();
        if ft.is_symlink() {
            std::os::unix::fs::symlink(fs::read_link(&from).unwrap(), &to).unwrap();
        } else if ft.is_dir() {
            copy_tree(&from, &to);
        } else {
            fs::copy(&from, &to).unwrap();
        }
    }
}

/// (header line without '>', sequence) per FASTA record.
fn read_fasta(path: &Path) -> Vec<(String, String)> {
    let text = fs::read_to_string(path).unwrap();
    text.split('>')
        .skip(1)
        .map(|rec| {
            let (header, body) = rec.split_once('\n').unwrap_or((rec, ""));
            (header.to_string(), body.split_whitespace().collect())
        })
        .collect()
}

fn write_fasta(path: &Path, records: &[(String, String)]) {
    let mut out = String::new();
    for (header, seq) in records {
        out.push('>');
        out.push_str(header);
        out.push('\n');
        for chunk in seq.as_bytes().chunks(80) {
            out.push_str(std::str::from_utf8(chunk).unwrap());
            out.push('\n');
        }
    }
    fs::write(path, out).unwrap();
}

/// xorshift64* for the shuffles in the auto-numbering test.
struct Xs(u64);

impl Xs {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) as usize % n
    }
}

// ---------- shared runs ----------

/// A run made once per group and removed once all `total` tests of the group finished.
struct Shared<T> {
    cell: OnceLock<Result<T, String>>,
    done: AtomicUsize,
    total: usize,
    dir: &'static str,
}

/// Counts a finished test (passed or failed) when dropped; the last one removes the run.
struct Finished<T: 'static>(&'static Shared<T>);

impl<T: 'static> Drop for Finished<T> {
    fn drop(&mut self) {
        if self.0.done.fetch_add(1, Ordering::SeqCst) + 1 == self.0.total && !keep() {
            let _ = fs::remove_dir_all(run_dir(self.0.dir));
        }
    }
}

impl<T: Send + Sync + 'static> Shared<T> {
    const fn new(dir: &'static str, total: usize) -> Shared<T> {
        Shared { cell: OnceLock::new(), done: AtomicUsize::new(0), total, dir }
    }

    /// The run, made by `setup` on first use; a failed setup fails every test of the group
    /// once, without being retried.
    fn get(&'static self, setup: fn(&Path) -> T) -> (&'static T, Finished<T>) {
        let guard = Finished(self);
        let r = self.cell.get_or_init(|| {
            let dir = run_dir(self.dir);
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            std::panic::catch_unwind(|| setup(&dir)).map_err(|e| {
                e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default()
            })
        });
        match r {
            Ok(t) => (t, guard),
            Err(e) => panic!("setup of {} failed: {e}", self.dir),
        }
    }
}

// ---------- the simulated panel ----------

const MAIN_TESTS: usize = 23;
static MAIN: Shared<PathBuf> = Shared::new("ploidyspec_e2e", MAIN_TESTS);

fn main_setup(tmp: &Path) -> PathBuf {
    run(&["simulate", "--scenario", "all", "--outdir", s(tmp), "--seed", "7", "--n-chrom", "7", "--chrom-len", "800000"]);
    for name in SCENARIOS {
        let manifest = tmp.join(name).join("manifest.tsv");
        let out = tmp.join("results").join(name);
        run_with(&["all", "--manifest", s(&manifest), "--outdir", s(&out)], &RUN_ARGS);
    }
    // segmental_shared_te: the default (repeat-capped) map, against one with every k-mer kept
    let shared = tmp.join("results").join("segmental_shared_te");
    let every = tmp.join("shared_te_all_kmers");
    copy_tree(&shared, &every);
    run(&[
        "windowed-homeologs",
        "--outdir",
        s(&every),
        "--map-only",
        "--window",
        "100000",
        "--min-segment-bp",
        "200000",
        "--threads",
        "4",
        "--map-max-count",
        "0",
    ]);
    fs::copy(every.join("homeologs/homeology_map_summary.tsv"), shared.join("homeologs/homeology_map_summary.all_kmers.tsv")).unwrap();
    fs::remove_dir_all(&every).unwrap();
    run(&["panel", "--results", s(&tmp.join("results")), "--outdir", s(&tmp.join("panel"))]);
    tmp.to_path_buf()
}

fn main_run() -> (&'static Path, Finished<PathBuf>) {
    let (p, g) = MAIN.get(main_setup);
    (p.as_path(), g)
}

fn out(tmp: &Path, scenario: &str, parts: &str) -> PathBuf {
    tmp.join("results").join(scenario).join(parts)
}

fn states(tmp: &Path, scenario: &str) -> BTreeMap<String, String> {
    read_tsv(&out(tmp, scenario, "rediploidization/rediploidization_by_chrom.tsv"))
        .into_iter()
        .map(|r| (get(&r, "chrom").to_string(), get(&r, "copy_state").to_string()))
        .collect()
}

fn expected_states(tmp: &Path, scenario: &str) -> BTreeMap<String, String> {
    read_tsv(&tmp.join(scenario).join("truth.tsv")).into_iter().map(|r| (get(&r, "chrom").to_string(), get(&r, "copy_state").to_string())).collect()
}

fn by_key(rows: Vec<Row>, key: &str) -> HashMap<String, Row> {
    rows.into_iter().map(|r| (get(&r, key).to_string(), r)).collect()
}

fn chrom(c: usize) -> String {
    format!("chr{c:02}")
}

#[test]
#[ignore]
fn copy_counts() {
    let (t, _g) = main_run();
    for (scenario, copies) in [("diploid", "2"), ("autotetraploid", "4"), ("mislabelled", "4")] {
        let rows = read_tsv(&out(t, scenario, "matrix/ploidy_summary.tsv"));
        let got: BTreeSet<&str> = rows.iter().map(|r| get(r, "n_haplotype_copies")).collect();
        assert_eq!(got, BTreeSet::from([copies]), "{scenario}");
    }
}

#[test]
#[ignore]
fn states_match_truth() {
    let (t, _g) = main_run();
    for scenario in [
        "diploid",
        "autotetraploid",
        "autotetraploid_2hap",
        "allotetraploid",
        "mislabelled",
        "residual_tetrasomy",
        "allotriploid_one_file",
        "autotetraploid_ibd",
    ] {
        assert_eq!(states(t, scenario), expected_states(t, scenario), "{scenario}");
    }
}

#[test]
#[ignore]
fn second_set_in_one_file_becomes_a_third_copy() {
    let (t, _g) = main_run();
    let seqs = read_tsv(&out(t, "allotriploid_one_file", "sequences.tsv"));
    let haps: BTreeSet<&str> = seqs.iter().map(|r| get(r, "hap")).collect();
    assert_eq!(haps, BTreeSet::from(["HAP1", "HAP1B", "HAP2"]));
    let chroms: BTreeSet<String> = seqs.iter().map(|r| get(r, "chrom").to_string()).collect();
    assert_eq!(chroms, (1..=N_CHROM).map(|c| c.to_string()).collect::<BTreeSet<String>>());
    let rows = by_key(read_tsv(&out(t, "allotriploid_one_file", "summary.tsv")), "question");
    assert!(get(&rows["origin_like_structure"], "answer").starts_with("AAB-like"), "{:?}", rows["origin_like_structure"]);
    assert!(get(&rows["ploidy"], "answer").contains("odd copy number"), "{:?}", rows["ploidy"]);
}

fn metric_values(path: &Path) -> HashMap<String, String> {
    read_tsv(path).into_iter().map(|r| (get(&r, "metric").to_string(), get(&r, "value").to_string())).collect()
}

#[test]
#[ignore]
fn homeology_map_finds_arm_level_partners() {
    let (t, _g) = main_run();
    let summary = metric_values(&out(t, "segmental_homeology", "homeologs/homeology_map_summary.tsv"));
    assert!(summary["multi_partner_list"].contains("chr01:chr02+chr03"), "{}", summary["multi_partner_list"]);
    for scenario in ["diploid", "autotetraploid"] {
        let blocks = read_tsv(&out(t, scenario, "homeologs/homeolog_blocks.tsv"));
        assert!(blocks.is_empty(), "{scenario}: {blocks:?}");
    }
}

#[test]
#[ignore]
fn homeology_map_sees_through_shared_progenitor_repeats() {
    let (t, _g) = main_run();
    let d = out(t, "segmental_shared_te", "homeologs");
    let every = metric_values(&d.join("homeology_map_summary.all_kmers.tsv"));
    let capped = metric_values(&d.join("homeology_map_summary.tsv"));
    // the scenario bites: one TE family per progenitor makes the progenitor's other
    // chromosomes every window's runner-up, and chr01's arm-level partners are lost
    assert!(!every["multi_partner_list"].contains("chr01:chr02+chr03"), "{}", every["multi_partner_list"]);
    // leaving out repeat k-mers recovers them, and every whole-chromosome pair
    assert!(capped["multi_partner_list"].contains("chr01:chr02+chr03"), "{}", capped["multi_partner_list"]);
    let pairs: BTreeSet<&str> = capped["partner_pairs"].split(';').collect();
    assert_eq!(pairs, BTreeSet::from(["chr01xchr02", "chr01xchr03", "chr04xchr05", "chr06xchr07"]));
}

#[test]
#[ignore]
fn homeologous_exchange_found_in_one_copy() {
    let (t, _g) = main_run();
    let rows = by_key(read_tsv(&out(t, "segmental_homeology", "rediploidization/rediploidization_by_chrom.tsv")), "chrom");
    let c4 = &rows["chr04"];
    assert!(int(get(c4, "exchange_bp")) > 0, "{c4:?}");
    assert!(get(c4, "exchange_segments").contains("HAP1:"), "{c4:?}");
    assert!(get(c4, "exchange_segments").contains("~chr05"), "{c4:?}");
    for c in ["chr02", "chr03", "chr06", "chr07"] {
        assert_eq!(int(get(&rows[c], "exchange_bp")), 0, "{c}");
    }
}

#[test]
#[ignore]
fn fusion_profiles_find_the_junction() {
    let (t, _g) = main_run();
    let fusions: Vec<Row> = read_tsv(&out(t, "rediploidized", "rediploidization/fusions.tsv")).into_iter().filter(|r| get(r, "status") == "fusion").collect();
    assert!(!fusions.is_empty());
    for f in &fusions {
        // the simulated fusions join two equal-length chromosomes
        let frac = float(get(f, "junction_mb")) * 1e6 / float(get(f, "length"));
        assert!((0.35..=0.65).contains(&frac), "{} {frac}", get(f, "scaffold"));
        assert!(float(get(f, "junction_agreement")) >= 0.8, "{}", get(f, "scaffold"));
    }
    assert!(out(t, "rediploidized", "rediploidization/fusion_profile.tsv").exists());
}

#[test]
#[ignore]
fn rediploidized_states() {
    let (t, _g) = main_run();
    assert_eq!(states(t, "rediploidized"), expected_states(t, "rediploidized"));
}

#[test]
#[ignore]
fn rediploidized_fusions() {
    let (t, _g) = main_run();
    let rows = read_tsv(&out(t, "rediploidized", "rediploidization/fusions.tsv"));
    let found: BTreeSet<(String, String)> =
        rows.iter().filter(|r| get(r, "status") == "fusion").map(|r| (get(r, "hap").to_string(), get(r, "components").to_string())).collect();
    let expected: BTreeSet<(String, String)> =
        ["HAP3", "HAP4"].into_iter().flat_map(|h| ["chr03+chr04", "chr05+chr06"].into_iter().map(move |c| (h.to_string(), c.to_string()))).collect();
    assert_eq!(found, expected);
}

#[test]
#[ignore]
fn homeolog_pairs_in_two_haplotype_tetraploids() {
    let (t, _g) = main_run();
    let expected: BTreeSet<(String, String)> = (1..=N_CHROM).map(|i| (chrom(i), chrom(i + N_CHROM))).collect();
    for scenario in ["allotetraploid", "autotetraploid_2hap"] {
        let rows = read_tsv(&out(t, scenario, "homeologs/homeolog_pairs.tsv"));
        let got: BTreeSet<(String, String)> = rows.iter().map(|r| (get(r, "chrom_a").to_string(), get(r, "chrom_b").to_string())).collect();
        assert_eq!(got, expected, "{scenario}");
    }
}

#[test]
#[ignore]
fn mislabelled_chromosomes_are_relabelled() {
    let (t, _g) = main_run();
    let rows = read_tsv(&out(t, "mislabelled", "matrix/chrom_label_corrections.tsv"));
    let fixed: BTreeSet<(String, String)> =
        rows.iter().filter(|r| get(r, "status") == "corrected").map(|r| (get(r, "unit_id").to_string(), get(r, "new_chrom").to_string())).collect();
    let mut expected: BTreeSet<(String, String)> = (1..=N_CHROM).map(|c| (format!("HAP4_chr{c:02}"), (c % N_CHROM + 1).to_string())).collect();
    expected.insert(("HAP3_chr05".into(), "6".into()));
    expected.insert(("HAP3_chr06".into(), "5".into()));
    assert_eq!(fixed, expected);
}

#[test]
#[ignore]
fn window_tracks_follow_whole_chromosome_distance() {
    // every copy but HAP1 carries a transposition and an inversion, so equal-coordinate
    // windows would fall out of register; the closest pair's windows must stay close
    // all along the chromosome
    let (t, _g) = main_run();
    let rows = read_tsv(&out(t, "autotetraploid", "windowed/windowed_all.tsv"));
    assert!(!rows.is_empty());
    let far = rows.iter().filter(|r| float(get(r, "distance")) > 0.05).count();
    assert!((far as f64 / rows.len() as f64) < 0.05, "{far} of {} windows far", rows.len());
}

#[test]
#[ignore]
fn no_fusions_without_rediploidization() {
    let (t, _g) = main_run();
    for scenario in ["diploid", "autotetraploid", "autotetraploid_2hap", "allotetraploid"] {
        let rows = read_tsv(&out(t, scenario, "rediploidization/fusions.tsv"));
        let fusions: Vec<&Row> = rows.iter().filter(|r| get(r, "status") == "fusion").collect();
        assert!(fusions.is_empty(), "{scenario}: {fusions:?}");
    }
}

#[test]
#[ignore]
fn panel_tables() {
    let (t, _g) = main_run();
    let panel = t.join("panel");
    let summary = by_key(read_tsv(&panel.join("panel_summary.tsv")), "species");
    assert_eq!(summary.keys().map(String::as_str).collect::<BTreeSet<_>>(), SCENARIOS.iter().copied().collect::<BTreeSet<_>>());
    assert_eq!(get(&summary["autotetraploid"], "copies_per_chromosome"), "4");
    assert_eq!(get(&summary["allotetraploid"], "n_resolved_lineages"), (2 * N_CHROM).to_string());
    assert!(panel.join("supplementary/te_markers_panel.tsv").exists());
    let te = by_key(read_tsv(&panel.join("te_subgenomes_panel.tsv")), "species");
    assert_eq!(get(&te["allotetraploid"], "call"), "subgenome_specific_repeats");
    let redip = by_key(read_tsv(&panel.join("rediploidization_panel.tsv")), "species");
    assert_eq!(get(&redip["rediploidized"], "n_distinct_fusions"), "2");
}

/// Rows with a residual-tetrasomy reading, by chromosome.
fn residual(tmp: &Path, scenario: &str) -> HashMap<String, Row> {
    read_tsv(&out(tmp, scenario, "rediploidization/rediploidization_by_chrom.tsv"))
        .into_iter()
        .filter(|r| !get(r, "residual_bp").is_empty())
        .map(|r| (get(&r, "chrom").to_string(), r))
        .collect()
}

#[test]
#[ignore]
fn ibd_tracts_found_where_simulated() {
    let (t, _g) = main_run();
    let tracts = read_tsv(&out(t, "autotetraploid_ibd", "rediploidization/ibd_tracts.tsv"));
    let hap = |u: &str| u.split('_').next().unwrap().to_string();
    let pairs: BTreeSet<(String, String, String)> =
        tracts.iter().map(|r| (get(r, "chrom").to_string(), hap(get(r, "unit_a")), hap(get(r, "unit_b")))).collect();
    for (c, a, b) in [("chr01", "HAP1", "HAP2"), ("chr01", "HAP3", "HAP4"), ("chr02", "HAP1", "HAP2")] {
        assert!(pairs.contains(&(c.to_string(), a.to_string(), b.to_string())), "{c} {a} {b} not in {pairs:?}");
    }
    // no IBD simulated elsewhere: nothing on the other chromosomes
    let elsewhere: Vec<_> = pairs.iter().filter(|p| p.0 != "chr01" && p.0 != "chr02").collect();
    assert!(elsewhere.is_empty(), "{elsewhere:?}");
    for scenario in ["autotetraploid", "allotetraploid"] {
        let path = out(t, scenario, "rediploidization/ibd_tracts.tsv");
        let rows = if path.exists() { read_tsv(&path) } else { Vec::new() };
        assert!(rows.is_empty(), "{scenario}: {rows:?}");
    }
}

#[test]
#[ignore]
fn without_the_ibd_mask_identity_by_descent_fakes_a_split() {
    let (t, _g) = main_run();
    let o = out(t, "autotetraploid_ibd", "");
    let rows = by_key(read_tsv(&o.join("rediploidization/rediploidization_by_chrom.tsv")), "chrom");
    let c1 = &rows["chr01"];
    assert!(!get(c1, "split_segments_ibd").is_empty() || !get(c1, "dist_split_ibd").is_empty(), "{c1:?}");
    let unmasked = t.join("ibd_unmasked");
    let _ = fs::remove_dir_all(&unmasked);
    copy_tree(&o, &unmasked);
    let manifest = t.join("autotetraploid_ibd/manifest.tsv");
    run_with(
        &["rediploidization", "--manifest", s(&manifest), "--outdir", s(&unmasked), "--ibd-ratio", "0"],
        &[&RUN_ARGS[..10], &["--threads", "4"][..]].concat(),
    );
    let states: HashMap<String, String> = read_tsv(&unmasked.join("rediploidization/rediploidization_by_chrom.tsv"))
        .into_iter()
        .map(|r| (get(&r, "chrom").to_string(), get(&r, "copy_state").to_string()))
        .collect();
    let _ = fs::remove_dir_all(&unmasked);
    assert_ne!(states["chr01"], "tetrasomic_like");
}

#[test]
#[ignore]
fn residual_tetrasomy_found_where_simulated() {
    let (t, _g) = main_run();
    let res = residual(t, "residual_tetrasomy");
    assert_eq!(res.len(), 2 * N_CHROM); // every pooled pair tested
    let hit: BTreeSet<String> = res.iter().filter(|(_, r)| int(get(r, "residual_bp")) != 0).map(|(c, _)| c.clone()).collect();
    assert_eq!(hit, BTreeSet::from([chrom(1), chrom(2), chrom(1 + N_CHROM), chrom(2 + N_CHROM)]));
    // the undiverged stretch is the chromosome's last 60%, not the satellite at its start
    for c in &hit {
        assert!(!get(&res[c], "residual_segments").contains("(start)"), "{c}: {:?}", res[c]);
        assert_eq!(get(&res[c], "residual_controlled"), "yes", "{c}");
    }
}

#[test]
#[ignore]
fn shared_satellite_is_excluded_by_the_control() {
    let (t, _g) = main_run();
    let rows = read_tsv(&out(t, "residual_tetrasomy", "rediploidization/residual_tetrasomy.tsv"));
    assert!(rows.iter().all(|r| int(get(r, "n_shared_with_control")) >= 1), "{rows:?}");
}

#[test]
#[ignore]
fn no_residual_tetrasomy_in_diverged_pairs() {
    let (t, _g) = main_run();
    let res = residual(t, "allotetraploid");
    assert_eq!(res.len(), 2 * N_CHROM);
    let hit: Vec<&String> = res.iter().filter(|(_, r)| int(get(r, "residual_bp")) != 0).map(|(c, _)| c).collect();
    assert!(hit.is_empty(), "{hit:?}");
}

#[test]
#[ignore]
fn residual_tetrasomy_summary() {
    let (t, _g) = main_run();
    let rows = by_key(read_tsv(&out(t, "residual_tetrasomy", "summary.tsv")), "question");
    assert!(get(&rows["rediploidization"], "answer").starts_with("Partly"), "{:?}", rows["rediploidization"]);
    assert!(get(&rows["origin_like_structure"], "answer").starts_with("Auto-like origin"), "{:?}", rows["origin_like_structure"]);
}

fn te_call(tmp: &Path, scenario: &str) -> Row {
    read_tsv(&out(tmp, scenario, "te_subgenomes/summary.tsv")).into_iter().find(|r| get(r, "chosen") == "yes").expect("a chosen row")
}

#[test]
#[ignore]
fn te_subgenomes_find_allo_subgenomes() {
    // each progenitor's own TE family on all its chromosomes
    let (t, _g) = main_run();
    let r = te_call(t, "allotetraploid");
    assert_eq!(get(&r, "call"), "subgenome_specific_repeats", "{r:?}");
    // the painting's table (the Python test checked its figure, painting.png, which
    // ploidyspec-plots draws from this table)
    let windows = read_tsv(&out(t, "allotetraploid", "te_subgenomes/windows.tsv"));
    assert!(!windows.is_empty());
    if plots() {
        assert!(out(t, "allotetraploid", "te_subgenomes/painting.png").exists());
    }
    let summary = by_key(read_tsv(&out(t, "allotetraploid", "summary.tsv")), "question");
    assert!(get(&summary["te_markers"], "answer").contains("Subgenome-specific repeats"), "{:?}", summary["te_markers"]);
}

#[test]
#[ignore]
fn te_subgenomes_none_without_subgenomes() {
    let (t, _g) = main_run();
    for scenario in ["diploid", "autotetraploid"] {
        assert_ne!(get(&te_call(t, scenario), "call"), "subgenome_specific_repeats", "{scenario}");
    }
}

#[test]
#[ignore]
fn structure_outputs() {
    let (t, _g) = main_run();
    for scenario in SCENARIOS {
        assert!(out(t, scenario, "structure/pair_synchrony.tsv").exists(), "{scenario}");
    }
    let rows = read_tsv(&out(t, "allotetraploid", "structure/genome_partition.tsv"));
    // 7 homeolog pairs: the chromosome numbers factor into pairs
    assert!(rows.iter().any(|r| get(r, "k") == N_CHROM.to_string()), "{rows:?}");
}

// ---------- a re-run on a changed assembly ----------

/// A re-run on a changed assembly in the same output directory must rebuild the cached
/// per-unit FASTA, not reuse it by name (drLytSali1, 2026-09).
#[test]
#[ignore]
fn changed_sequence_is_re_extracted() {
    let tmp = run_dir("ploidyspec_e2e_rerun");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();
    let sim = tmp.join("sim");
    run(&["simulate", "--scenario", "diploid", "--outdir", s(&sim), "--seed", "1", "--n-chrom", "2", "--chrom-len", "60000"]);
    let manifest = tmp.join("manifest.tsv");
    let mut m = String::new();
    for hap in ["HAP1", "HAP2"] {
        let path = tmp.join(format!("{hap}.fa"));
        fs::copy(sim.join("diploid").join(format!("diploid.{hap}.fa")), &path).unwrap();
        m.push_str(&format!("{}\t{hap}\n", s(&path)));
    }
    fs::write(&manifest, m).unwrap();
    let outdir = tmp.join("out");
    let stage = ["--manifest", s(&manifest), "--outdir", s(&outdir), "--min-len", "10000", "--k", "15"];
    run_with(&["prepare"], &stage);
    run_with(&["kmers"], &stage);
    // a new assembly: HAP2's chr1 and chr2 sequences exchanged under the same names
    let recs = read_fasta(&tmp.join("HAP2.fa"));
    assert_eq!(recs.len(), 2);
    write_fasta(&tmp.join("HAP2.fa"), &[(recs[0].0.clone(), recs[1].1.clone()), (recs[1].0.clone(), recs[0].1.clone())]);
    for e in fs::read_dir(&tmp).unwrap() {
        let e = e.unwrap();
        if e.file_name().to_string_lossy().starts_with("HAP2.fa.") {
            fs::remove_file(e.path()).unwrap();
        }
    }
    run_with(&["prepare"], &stage);
    run_with(&["kmers"], &stage);
    let cached = read_fasta(&outdir.join("chroms/HAP2_chr01.fa"));
    if !keep() {
        let _ = fs::remove_dir_all(&tmp);
    }
    assert_eq!(cached.len(), 1);
    assert!(cached[0].1 == recs[1].1, "the cached HAP2_chr01.fa still holds the old sequence");
}

// ---------- assemblies without chromosome names ----------

/// Headers replaced by arbitrary contig names and the sequences shuffled: ploidyspec must
/// find the chromosome-scale sequences, number them consistently across haplotypes, and
/// reach the same states as with names (ROADMAP 1.7).
struct Auto {
    dir: PathBuf,
    /// (scenario, hap, contig name) -> the original chromosome number
    truth: HashMap<(String, String, String), usize>,
}

const AUTO_SCENARIOS: [&str; 2] = ["allotetraploid", "autotetraploid"];
const AUTO_N: usize = 5;
static AUTO: Shared<Auto> = Shared::new("ploidyspec_e2e_auto", 3);

fn auto_setup(tmp: &Path) -> Auto {
    let named = tmp.join("named");
    let n = AUTO_N.to_string();
    for name in AUTO_SCENARIOS {
        run(&["simulate", "--scenario", name, "--outdir", s(&named), "--seed", "11", "--n-chrom", n.as_str(), "--chrom-len", "800000"]);
    }
    let mut truth = HashMap::new();
    let mut rng = Xs(3);
    for name in AUTO_SCENARIOS {
        let (src, dst) = (named.join(name), tmp.join("unnamed").join(name));
        fs::create_dir_all(&dst).unwrap();
        let mut manifest = String::new();
        for line in fs::read_to_string(src.join("manifest.tsv")).unwrap().lines() {
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let (fasta, hap) = line.split_once('\t').unwrap();
            let mut recs = read_fasta(&src.join(fasta));
            for i in (1..recs.len()).rev() {
                recs.swap(i, rng.below(i + 1));
            }
            let mut renamed = Vec::new();
            for (i, (header, seq)) in recs.into_iter().enumerate() {
                let new = format!("ctg{:06}_{i}", rng.below(1_000_000));
                let orig: usize = header.split("chromosome: ").nth(1).expect("a chromosome tag").trim().parse().unwrap();
                truth.insert((name.to_string(), hap.to_string(), new.clone()), orig);
                renamed.push((new, seq));
            }
            let path = dst.join(format!("{hap}.fa"));
            write_fasta(&path, &renamed);
            manifest.push_str(&format!("{}\t{hap}\n", s(&path)));
        }
        fs::write(dst.join("manifest.tsv"), manifest).unwrap();
        run_with(&["all", "--manifest", s(&dst.join("manifest.tsv")), "--outdir", s(&dst.join("out"))], &RUN_ARGS);
    }
    Auto { dir: tmp.to_path_buf(), truth }
}

fn auto_units(a: &Auto, name: &str) -> Vec<Row> {
    read_tsv(&a.dir.join("unnamed").join(name).join("out/sequences.tsv"))
}

#[test]
#[ignore]
fn auto_numbering_each_number_holds_one_original_chromosome() {
    let (a, _g) = AUTO.get(auto_setup);
    for name in AUTO_SCENARIOS {
        let mut groups: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
        for u in auto_units(a, name) {
            let orig = a.truth[&(name.to_string(), get(&u, "hap").to_string(), get(&u, "seq_id").to_string())];
            // in the allotetraploid, i and i+n are homeologs from different progenitors:
            // they must stay distinct numbers
            groups.entry(get(&u, "chrom").to_string()).or_default().insert(orig);
        }
        assert!(groups.values().all(|g| g.len() == 1), "{name}: {groups:?}");
        assert_eq!(groups.len(), if name == "allotetraploid" { 2 * AUTO_N } else { AUTO_N }, "{name}");
    }
}

#[test]
#[ignore]
fn auto_numbering_every_copy_was_matched() {
    let (a, _g) = AUTO.get(auto_setup);
    for name in AUTO_SCENARIOS {
        assert!(auto_units(a, name).iter().all(|u| int(get(u, "chrom")) < 1000), "{name}");
    }
}

#[test]
#[ignore]
fn auto_numbering_states_match_named_run() {
    let (a, _g) = AUTO.get(auto_setup);
    for (name, expected) in [("allotetraploid", "resolved_lineages"), ("autotetraploid", "tetrasomic_like")] {
        let rows = read_tsv(&a.dir.join("unnamed").join(name).join("out/rediploidization/rediploidization_by_chrom.tsv"));
        let got: BTreeSet<&str> = rows.iter().map(|r| get(r, "copy_state")).collect();
        assert_eq!(got, BTreeSet::from([expected]), "{name}");
    }
}

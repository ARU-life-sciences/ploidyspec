"""Run the Rust port's stages on golden cases: python3 run_rust.py [--python] [--keep] STAGES [CASE ...]

--python runs the same stages with the oracle's Python code instead (into
$GOLDEN/runs/pystage/CASE/): the stage-by-stage reference, since later stages
rewrite earlier stages' files (the matrix stage relabels sequences.tsv), so the
oracle's final outputs are not what a single stage writes.

STAGES is a comma-separated list of the ported stages to run in order (for now:
prepare). Each case's output goes to $GOLDEN/runs/rust/CASE/ (removed first),
with the case's flags filtered to those the stages take. Compare with
`compare.py oracle rust --files <the stages' files> CASE ...`.

The binary is $GOLDEN/bin/ploidyspec-rs (rust/build.sh)."""
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, cases  # noqa: E402

BIN = os.environ.get("PLOIDYSPEC_RS", os.path.join(GOLDEN, "bin", "ploidyspec-rs"))  # override: a build under test
# flags each ported stage takes (value-taking flags; the Python version's names)
TAKES = {"prepare": {"--min-len", "--chrom-regex", "--hap-regex", "--chrom-naming", "--threads"},
         "kmers": {"--k", "--threads"},
         "matrix": {"--k", "--threads"},
         "homeologs": {"--fdr-alpha", "--min-effect"},
         "structure": set(),
         "windowed": {"--window-k", "--window", "--step", "--threads"},
         "windowed-homeologs": {"--window-k", "--window", "--step", "--threads", "--min-segment-bp",
                                "--map-max-count"},
         "te-markers": {"--marker-k", "--min-count", "--min-ratio", "--threads"},
         "te-markers-windowed": {"--marker-k", "--min-ratio", "--window", "--step", "--threads"},
         "subgenome-report": set(),
         "te-subgenomes": {"--te-k", "--min-high", "--ratio", "--max-kmers", "--null", "--max-k", "--te-window",
                           "--llr", "--min-run", "--seed", "--k-tolerance", "--min-consistent", "--min-agree",
                           "--min-agree-sets", "--confound-frac", "--confound-ratio", "--hap-split-max",
                           "--min-hap-pairs", "--threads"},
         "summary": set(),
         "report": set(),
         "rediploidization": {"--k", "--min-len", "--threads", "--long-ratio", "--orphan-min-frac", "--containment-z",
                              "--sibling-excess", "--partition-z", "--dist-split", "--te-split", "--window-split",
                              "--ibd-ratio", "--min-segment-bp", "--residual-ratio", "--residual-homeolog-frac",
                              "--residual-min-run", "--window", "--window-k"}}
# stages whose command line is only --outdir (no manifest, no common flags)
OUTDIR_ONLY = {"structure", "summary", "report"}
# files each stage writes, for compare.py --files (matrix's figures are drawn by
# the Python version for now, so they are not compared)
WRITES = {"prepare": ["sequences.tsv", "unplaced.tsv"],
          "kmers": [],  # tables, compared by content (compare_tables.py)
          "matrix": ["sequences.tsv"] + [f"matrix/{f}" for f in (
              "whole_chrom_distance_matrix.csv", "whole_chrom_pairs.tsv", "whole_chrom_multi_k.tsv",
              "ploidy_summary.tsv", "homologous_chromosomes.tsv", "chrom_label_corrections.tsv")],
          "homeologs": [f"homeologs/{f}" for f in (
              "homeolog_pairs.tsv", "subgenome_partition.tsv", "subgenome_sets.tsv",
              "homeolog_candidates_ranked.tsv", "ploidy_ancestry_summary.tsv")],
          "structure": ["structure/pair_synchrony.tsv", "structure/genome_partition.tsv"],
          "windowed": ["windowed/*.tsv"],  # patterns allowed (compare.py --files)
          "windowed-homeologs": ["homeologs/windowed_*.tsv", "homeologs/homeology_map.tsv",
                                 "homeologs/homeolog_blocks.tsv", "homeologs/homeology_map_summary.tsv"],
          "te-markers": ["subgenomes/te_markers_HAP*x*.tsv", "subgenomes/te_markers_summary.tsv"],
          "te-markers-windowed": ["subgenomes/te_markers_windowed_*.tsv"],
          "subgenome-report": [f"subgenomes/{f}.tsv" for f in (
              "auto_allo_index", "te_marker_fraction_by_lineage", "subgenome_windows_summary",
              "subgenome_anomalous_windows")],
          "te-subgenomes": ["te_subgenomes/*.tsv", "te_subgenomes_blocks/*.tsv"],
          "rediploidization": ["rediploidization/*.tsv", "windowed/window_complexity.tsv"],
          "summary": ["summary.tsv", "summary.md"],
          "report": ["report.html"]}


def stage_args(args, stage):
    """The case's flags that `stage` takes; $THREADS replaces --threads (a job's slots)."""
    out, i = [], 0
    while i < len(args):
        if args[i] in TAKES[stage] and i + 1 < len(args):
            val = os.environ.get("THREADS", args[i + 1]) if args[i] == "--threads" else args[i + 1]
            out += [args[i], val]
            i += 2
        else:
            i += 1
    return out


def main(stages, names, python=False, keep=False):
    allc = cases()
    bad = 0
    # PY_ARM / RUST_ARM: another run dir
    arm = os.environ.get("PY_ARM", "pystage") if python else os.environ.get("RUST_ARM", "rust")
    os.makedirs(os.path.join(GOLDEN, "runs", arm), exist_ok=True)
    for case in names or list(allc):
        manifest, args, _, _, _ = allc[case]
        out = os.path.join(GOLDEN, "runs", arm, case)
        if not keep:  # --keep: run on what earlier stages left in the case dir
            shutil.rmtree(out, ignore_errors=True)
        os.makedirs(out, exist_ok=True)
        for stage in stages:
            prog = [sys.executable, "-m", "ploidyspec.cli"] if python else [BIN]
            if stage in OUTDIR_ONLY:
                cmd = prog + [stage, "--outdir", out]
            else:
                cmd = prog + [stage, "--manifest", manifest, "--outdir", out] + stage_args(args, stage)
            if not python and os.environ.get("RUST_EXTRA"):  # extra flags for the Rust stage, e.g. --seed 2
                cmd += os.environ["RUST_EXTRA"].split()
            if python and stage not in OUTDIR_ONLY:  # the Python version resolves FastK even for stages that do not use it
                cmd += ["--fastk-dir", os.path.join(GOLDEN, "bin", "mmkt020_compat")]
            with open(os.path.join(GOLDEN, "runs", arm, f"{case}.{stage}.log"), "w") as log:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT,
                                    cwd=os.path.join(GOLDEN, "code", "oracle") if python else None).returncode
            print(f"{case}\t{stage}\texit {rc}")
            bad += rc != 0
    print("files to compare:", ",".join(f for s in stages for f in WRITES[s]))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    a = sys.argv[1:]
    py, keep = "--python" in a, "--keep" in a
    a = [x for x in a if x not in ("--python", "--keep")]
    main(a[0].split(","), a[1:], py, keep)

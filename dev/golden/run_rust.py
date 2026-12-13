"""Run the Rust port's stages on golden cases: python3 run_rust.py [--python] STAGES [CASE ...]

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

BIN = os.path.join(GOLDEN, "bin", "ploidyspec-rs")
# flags each ported stage takes (value-taking flags; the Python version's names)
TAKES = {"prepare": {"--min-len", "--chrom-regex", "--hap-regex", "--chrom-naming", "--threads"},
         "kmers": {"--k", "--threads"}}
# files each stage writes, for compare.py --files
WRITES = {"prepare": ["sequences.tsv", "unplaced.tsv"], "kmers": []}  # kmers: tables, compared by content


def stage_args(args, stage):
    out, i = [], 0
    while i < len(args):
        if args[i] in TAKES[stage] and i + 1 < len(args):
            out += args[i:i + 2]
            i += 2
        else:
            i += 1
    return out


def main(stages, names, python=False):
    allc = cases()
    bad = 0
    arm = "pystage" if python else "rust"
    os.makedirs(os.path.join(GOLDEN, "runs", arm), exist_ok=True)
    for case in names or list(allc):
        manifest, args, _, _, _ = allc[case]
        out = os.path.join(GOLDEN, "runs", arm, case)
        shutil.rmtree(out, ignore_errors=True)
        os.makedirs(out)
        for stage in stages:
            prog = [sys.executable, "-m", "ploidyspec.cli"] if python else [BIN]
            cmd = prog + [stage, "--manifest", manifest, "--outdir", out] + stage_args(args, stage)
            if python:  # the Python version resolves FastK even for stages that do not use it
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
    py = "--python" in a
    a = [x for x in a if x != "--python"]
    main(a[0].split(","), a[1:], py)

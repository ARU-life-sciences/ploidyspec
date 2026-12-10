"""Same-node benchmark of the k-mer engine: python3 bench.py SPECIES ORDER

ORDER is a string of F (FastK: PLOIDYSPEC_MMKT=0, FastK 1.2) and M (mmkt: the frozen
binary, `mmkt compat` wrappers for the remaining FastK calls), e.g. FMMF, run in that
order in one job so both arms see the same node. Both arms run the same code (the
frozen engine snapshot, $GOLDEN/code/engine), so only the engine differs.

Each repetition starts from the golden reference run's prepared inputs (sequences.tsv
and chroms/, linked) and times, with /usr/bin/time, the stages the engine touches:
kmers, matrix, homeologs, windowed, windowed-homeologs (the homeology map and the
homeolog tracks). te-subgenomes is not timed: its code does not use the engine.

Outputs: $GOLDEN/runs/bench_<arm><rep>/<SPECIES>/ (comparable with compare.py) and
$GOLDEN/bench/<SPECIES>.<ORDER>.tsv (rep, arm, stage, wall s, peak RSS KB, exit)."""
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, SPECIES, _panel_args  # noqa: E402
from run_case import FASTK_MODULE_BIN  # noqa: E402

STAGES = [
    ("kmers", ["--k", "11,13,15,17,19,23", "--min-len", "1000000"]),
    ("matrix", ["--k", "11,13,15,17,19,23", "--min-len", "1000000"]),
    ("homeologs", ["--k", "11,13,15,17,19,23", "--min-len", "1000000"]),
    ("windowed", ["--window-k", "15", "--window", "250000"]),
    ("windowed-homeologs", ["--window-k", "15", "--window", "250000"]),
]
# inputs: the golden reference run if there is one, else the panel's results
PANEL = "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results"


def prepared(sp):
    ref = os.path.join(GOLDEN, "runs", "ref", sp)
    return ref if os.path.exists(os.path.join(ref, "sequences.tsv")) else os.path.join(PANEL, sp)


def main(sp, order):
    manifest, naming = _panel_args(sp)
    threads = os.environ.get("LSB_DJOB_NUMPROC", "8")
    src = prepared(sp)
    os.makedirs(os.path.join(GOLDEN, "bench"), exist_ok=True)
    table = os.path.join(GOLDEN, "bench", f"{sp}.{order}.tsv")
    seen = {}
    with open(table, "w") as tsv:
        tsv.write(f"# {os.uname().nodename}\trep\tarm\tstage\twall_s\tpeak_rss_kb\texit\n")
        for arm in order:
            seen[arm] = seen.get(arm, 0) + 1
            out = os.path.join(GOLDEN, "runs", f"bench_{arm}{seen[arm]}", sp)
            shutil.rmtree(out, ignore_errors=True)
            os.makedirs(out)
            shutil.copy(os.path.join(src, "sequences.tsv"), out)
            os.symlink(os.path.join(src, "chroms"), os.path.join(out, "chroms"))
            env = dict(os.environ, MPLCONFIGDIR=os.path.join(os.environ.get("TMPDIR", "/tmp"), "mpl_bench"))
            if arm == "F":
                env["PLOIDYSPEC_MMKT"], fastk_dir = "0", FASTK_MODULE_BIN
            else:
                env["PLOIDYSPEC_MMKT"], fastk_dir = os.path.join(GOLDEN, "bin", "mmkt"), os.path.join(
                    GOLDEN, "bin", "mmkt_compat")
            logs = os.path.join(GOLDEN, "bench", sp)
            os.makedirs(logs, exist_ok=True)
            for stage, args in STAGES:
                stem = os.path.join(logs, f"{arm}{seen[arm]}.{stage}")
                cmd = ["/usr/bin/time", "-f", "%e\t%M", "-o", stem + ".time",
                       sys.executable, "-m", "ploidyspec.cli", stage, "--manifest", manifest, "--outdir", out,
                       "--fastk-dir", fastk_dir, "--threads", threads] + naming + args
                with open(stem + ".log", "w") as log:
                    rc = subprocess.run(cmd, cwd=os.path.join(GOLDEN, "code", "engine"), env=env,
                                        stdout=log, stderr=subprocess.STDOUT).returncode
                wall, rss = open(stem + ".time").read().split("\n")[-2].split("\t")
                tsv.write(f"\t{seen[arm]}\t{arm}\t{stage}\t{wall}\t{rss}\t{rc}\n")
                tsv.flush()
                if rc:
                    sys.exit(f"{arm}{seen[arm]} {stage} failed (exit {rc}); see {stem}.log")


if __name__ == "__main__":
    if sys.argv[1] not in SPECIES and not os.path.isdir(os.path.join(PANEL, sys.argv[1])):
        sys.exit(f"unknown species {sys.argv[1]}")
    main(sys.argv[1], sys.argv[2])

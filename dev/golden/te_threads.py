"""Controlled test of te-subgenomes' run time against BLAS threads: python3 te_threads.py SPECIES ORDER

ORDER is a string of D (default: OpenBLAS starts one thread per allocated core in each
of the stage's worker processes) and C (capped: OPENBLAS/OMP/MKL_NUM_THREADS=1), run in
that order in one job so every run sees the same node. Each run recounts te-subgenomes
(whole-chromosome and blocks runs, painting) from the golden reference run's inputs
with the reference code, into $GOLDEN/runs/tethreads_<arm><rep>/SPECIES, timed with
/usr/bin/time (wall, user+system CPU, peak RSS) -> $GOLDEN/bench/te_threads.SPECIES.ORDER.tsv.
Outputs of the runs are compared with compare.py (they must be identical)."""
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, _panel_args  # noqa: E402

LINK = ("chroms", "matrix", "homeologs", "windowed", "structure", "subgenomes", "sequences.tsv", "unplaced.tsv")


def main(sp, order):
    manifest, naming = _panel_args(sp)
    threads = os.environ.get("LSB_DJOB_NUMPROC", "8")
    src = os.path.join(GOLDEN, "runs", "ref", sp)
    table = os.path.join(GOLDEN, "bench", f"te_threads.{sp}.{order}.tsv")
    os.makedirs(os.path.dirname(table), exist_ok=True)
    seen = {}
    with open(table, "w") as tsv:
        tsv.write(f"# {os.uname().nodename}\trep\tarm\twall_s\tcpu_s\tpeak_rss_kb\texit\n")
        for arm in order:
            seen[arm] = seen.get(arm, 0) + 1
            out = os.path.join(GOLDEN, "runs", f"tethreads_{arm}{seen[arm]}", sp)
            shutil.rmtree(out, ignore_errors=True)
            os.makedirs(out)
            for name in LINK:
                if os.path.exists(os.path.join(src, name)):
                    os.symlink(os.path.join(src, name), os.path.join(out, name))
            env = dict(os.environ, MPLCONFIGDIR=os.path.join(os.environ.get("TMPDIR", "/tmp"), "mpl_te"))
            if arm == "C":
                env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
            stem = os.path.join(GOLDEN, "bench", f"te_threads.{sp}.{arm}{seen[arm]}")
            cmd = ["/usr/bin/time", "-f", "%e\t%U\t%S\t%M", "-o", stem + ".time", sys.executable, "-m",
                   "ploidyspec.cli", "te-subgenomes", "--manifest", manifest, "--outdir", out,
                   "--threads", threads] + naming
            with open(stem + ".log", "w") as log:
                rc = subprocess.run(cmd, cwd=os.path.join(GOLDEN, "code", "ref020"), env=env,
                                    stdout=log, stderr=subprocess.STDOUT).returncode
            wall, usr, sysc, rss = open(stem + ".time").read().split("\n")[-2].split("\t")
            tsv.write(f"\t{seen[arm]}\t{arm}\t{wall}\t{float(usr) + float(sysc):.1f}\t{rss}\t{rc}\n")
            tsv.flush()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

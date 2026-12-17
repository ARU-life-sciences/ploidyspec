"""`ploidyspec plots` against the figures the oracle's Python stages drew.

python3 plots_compare.py CODE [CASE ...]: for each oracle case, a node-local copy of
its tables (TSV, CSV; no figures) gets `python3 -m ploidyspec_plots` from the
checkout CODE (CODE/plots), and every figure is compared with the oracle's: byte-identical, or
else the share of pixels that differ and the largest channel difference. Figures
only one side has are listed. Then the panel: `plots --panel` on a copy of the
Rust panel's tables (runs/panel/rs_results) against the Python panel's
poly_space_loadings.tsv and poly_space_pca.png (runs/panel/py_results).
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict

import matplotlib.image as mpimg
import numpy as np

G = os.environ.get("GOLDEN", "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden")


def pngs(d):
    out = set()
    for root, _, files in os.walk(d):
        out |= {os.path.relpath(os.path.join(root, f), d) for f in files if f.endswith(".png")}
    return out


def kind(path):
    """Figure type: per-chromosome names collapsed."""
    return re.sub(r"(chr\d+|HAP\w+?_chr\d+|[A-Za-z0-9]+_chr\d+)", "*", path)


def compare_png(a, b):
    """(identical bytes, share of differing pixels, max channel difference)"""
    with open(a, "rb") as f, open(b, "rb") as g:
        if f.read() == g.read():
            return True, 0.0, 0.0
    x, y = mpimg.imread(a), mpimg.imread(b)
    if x.shape != y.shape:
        return False, 1.0, float("inf")
    diff = np.abs(x.astype(float) - y.astype(float))
    px = diff.max(axis=-1) if diff.ndim == 3 else diff
    return False, float((px > 0).mean()), float(diff.max())


def run_plots(code, args, log):
    r = subprocess.run([sys.executable, "-m", "ploidyspec_plots", *args], cwd=os.path.join(code, "plots"),
                       capture_output=True, text=True)
    with open(log, "a") as f:
        f.write(r.stderr)
    if r.returncode:
        print(f"  plots failed ({' '.join(args)}): {r.stderr.strip().splitlines()[-1:]}")
    return r.returncode == 0


def main(code, cases):
    cases = cases or sorted(d for d in os.listdir(f"{G}/runs/oracle") if os.path.isdir(f"{G}/runs/oracle/{d}"))
    tmp = tempfile.mkdtemp(prefix="plots_compare.")
    log = os.path.join(G, "runs", "plots_compare.log")
    open(log, "w").close()
    by_kind = defaultdict(lambda: [0, 0, 0.0, 0.0])  # n, identical, worst pixel share, worst channel diff
    status = 0
    try:
        for c in cases:
            src, dst = f"{G}/runs/oracle/{c}", os.path.join(tmp, c)
            subprocess.run(["rsync", "-a", "--prune-empty-dirs", "--exclude", "ktabs_k*/", "--exclude", "chroms/",
                            "--include", "*/", "--include", "*.tsv", "--include", "*.csv", "--exclude", "*",
                            f"{src}/", f"{dst}/"], check=True)
            if not run_plots(code, ["--outdir", dst], log):
                status = 1
                continue
            want, got = pngs(src), pngs(dst)
            for p in sorted(want - got):
                print(f"  {c}: {p} only in the oracle")
                status = 1
            for p in sorted(got - want):
                print(f"  {c}: {p} only from plots")
            for p in sorted(want & got):
                same, share, mx = compare_png(os.path.join(src, p), os.path.join(dst, p))
                k = by_kind[kind(p)]
                k[0] += 1
                k[1] += same
                k[2], k[3] = max(k[2], share), max(k[3], mx)
                if not same and share > 0.01:
                    print(f"  {c}: {p} {100 * share:.2f}% of pixels differ (max {mx:.3f})")
            shutil.rmtree(dst)
        print(f"{'figure':<55} {'n':>4} {'identical':>9} {'worst % pixels':>15} {'worst channel':>13}")
        for k, (n, same, share, mx) in sorted(by_kind.items()):
            print(f"{k:<55} {n:>4} {same:>9} {100 * share:>15.3f} {mx:>13.3f}")
        tot = sum(v[0] for v in by_kind.values())
        print(f"TOTAL {tot} figures, {sum(v[1] for v in by_kind.values())} byte-identical")

        py, rs = f"{G}/runs/panel/py_results", f"{G}/runs/panel/rs_results"
        if os.path.isdir(py) and os.path.isdir(rs):
            dst = os.path.join(tmp, "panel")
            shutil.copytree(rs, dst)
            for f in ("poly_space_loadings.tsv", "poly_space_pca.png"):
                p = os.path.join(dst, "supplementary", f)
                if os.path.exists(p):
                    os.remove(p)
            if run_plots(code, ["--panel", dst], log):
                for f in ("poly_space_loadings.tsv", "poly_space_pca.png", "poly_space_features.tsv"):
                    a, b = os.path.join(py, "supplementary", f), os.path.join(dst, "supplementary", f)
                    if not os.path.exists(b):
                        print(f"panel: {f} not written")
                        status = 1
                        continue
                    same, share, mx = compare_png(a, b) if f.endswith(".png") else (
                        open(a, "rb").read() == open(b, "rb").read(), None, None)
                    print(f"panel: {f} {'identical' if same else f'DIFFERS ({share})'}")
                    status |= not same
            else:
                status = 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))

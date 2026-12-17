"""The maintained plots package against the plotting code it was copied from, file for
file: python3 plots_same.py OLD NEW [CASE ...]

OLD is a checkout of the Python package with `ploidyspec.cli plots` (the frozen
$GOLDEN/code/plots), NEW a directory holding the ploidyspec_plots package (plots/).
For each oracle case both draw every figure on their own node-local copy of the
case's tables, and every figure must be the same bytes; then the panel's PCA from
the Rust panel's tables (runs/panel/rs_results). Exit 0 only if all are identical."""

import filecmp
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plots_compare import G, pngs  # noqa: E402


def draw(cmd, cwd, args):
    r = subprocess.run([sys.executable, "-m", *cmd, *args], cwd=cwd, capture_output=True, text=True)
    if r.returncode:
        print(f"  failed: {' '.join(cmd + args)}: {r.stderr.strip().splitlines()[-1:]}")
    return r.returncode == 0


def main(old, new, cases):
    cases = cases or sorted(d for d in os.listdir(f"{G}/runs/oracle") if os.path.isdir(f"{G}/runs/oracle/{d}"))
    old_cmd, new_cmd = (["ploidyspec.cli", "plots"], old), (["ploidyspec_plots"], new)
    tmp = tempfile.mkdtemp(prefix="plots_same.")
    n = same = bad = 0
    try:
        for c in cases:
            dirs = []
            for side in ("old", "new"):
                d = os.path.join(tmp, side, c)
                os.makedirs(d)
                subprocess.run(["rsync", "-a", "--prune-empty-dirs", "--exclude", "ktabs_k*/", "--exclude", "chroms/",
                                "--include", "*/", "--include", "*.tsv", "--include", "*.csv", "--exclude", "*",
                                f"{G}/runs/oracle/{c}/", f"{d}/"], check=True)
                dirs.append(d)
            ok = draw(*old_cmd, ["--outdir", dirs[0]]) and draw(*new_cmd, ["--outdir", dirs[1]])
            a, b = pngs(dirs[0]), pngs(dirs[1])
            for p in sorted(a ^ b):
                print(f"  {c}: {p} drawn by {'old' if p in a else 'new'} only")
            diff = [p for p in sorted(a & b) if not filecmp.cmp(os.path.join(dirs[0], p), os.path.join(dirs[1], p),
                                                                 shallow=False)]
            for p in diff:
                print(f"  {c}: {p} DIFFERS")
            n += len(a & b)
            same += len(a & b) - len(diff)
            bad += (not ok) + len(a ^ b) + len(diff)
            for d in dirs:
                shutil.rmtree(d)
        print(f"species figures: {n} drawn by both, {same} identical")
        src = f"{G}/runs/panel/rs_results"
        if os.path.isdir(src):
            dirs = []
            for side, (cmd, cwd) in (("old", old_cmd), ("new", new_cmd)):
                d = os.path.join(tmp, side, "panel")
                shutil.copytree(src, d)
                for f in ("poly_space_loadings.tsv", "poly_space_pca.png"):
                    p = os.path.join(d, "supplementary", f)
                    if os.path.exists(p):
                        os.remove(p)
                bad += not draw(cmd, cwd, ["--panel", d])
                dirs.append(d)
            for f in ("poly_space_loadings.tsv", "poly_space_pca.png", "poly_space_features.tsv"):
                a, b = (os.path.join(d, "supplementary", f) for d in dirs)
                ok = os.path.exists(a) and os.path.exists(b) and filecmp.cmp(a, b, shallow=False)
                print(f"panel: {f} {'identical' if ok else 'DIFFERS'}")
                bad += not ok
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL IDENTICAL" if not bad else f"{bad} problem(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3:]))

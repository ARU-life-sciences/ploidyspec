"""Run one golden case under one arm: python3 run_case.py ARM CASE

Arms (code checkout, k-mer engine):
  ref     the frozen reference: ploidyspec v0.2.0, FastK 1.2 (module fastk/1.2-c1)
  ref2    the same again, to show the pipeline is deterministic
  compat  ploidyspec v0.2.0, FastK's programs replaced by `mmkt compat` wrappers
          (bin/mmkt_compat/{FastK,Logex,Histex,Tabex,Profex}); phase 1a
  engine  the engine-mmkt branch (phase 1b), code snapshot in $GOLDEN/code/engine
  release a release candidate (code snapshot in $GOLDEN/code/release) on mmkt 0.2.0
          from crates.io (bin/mmkt020, bin/mmkt020_compat)
  oracle  the Python version the Rust port must reproduce (code snapshot in
          $GOLDEN/code/oracle), on mmkt 0.2.0 like release
  mixed   the Rust port's stages (bin/ploidyspec-rs; RUST_STAGES, default
          prepare,kmers) first, then the oracle's Python `all` on top: Python reuses
          the Rust files it finds (cached FASTAs, tables), so every final output
          must equal the oracle's

Writes $GOLDEN/runs/ARM/CASE/ (removed first) and CASE.time (wall s, peak RSS KB)."""
import os
import resource
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import GOLDEN, cases  # noqa: E402

FASTK_MODULE_BIN = "/software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastk/1.2-c1/bin"
BIN = os.path.join(GOLDEN, "bin")
# arm: (code snapshot, --fastk-dir, PLOIDYSPEC_MMKT)
ARMS = {
    "ref": (os.path.join(GOLDEN, "code", "ref020"), FASTK_MODULE_BIN, "0"),
    "ref2": (os.path.join(GOLDEN, "code", "ref020"), FASTK_MODULE_BIN, "0"),
    "compat": (os.path.join(GOLDEN, "code", "ref020"), os.path.join(BIN, "mmkt_compat"), "0"),
    "engine": (os.path.join(GOLDEN, "code", "engine"), os.path.join(BIN, "mmkt_compat"), os.path.join(BIN, "mmkt")),
    "release": (os.path.join(GOLDEN, "code", "release"), os.path.join(BIN, "mmkt020_compat"),
                os.path.join(BIN, "mmkt020")),
    "oracle": (os.path.join(GOLDEN, "code", "oracle"), os.path.join(BIN, "mmkt020_compat"),
               os.path.join(BIN, "mmkt020")),
    # the Rust `all` (RUST, default bin/ploidyspec-rs), figures by bin/ploidyspec-plots
    # (the plots code frozen in code/plots)
    "rust_all": (os.path.join(GOLDEN, "code", "plots"), None, None),
    "mixed": (os.path.join(GOLDEN, "code", "oracle"), os.path.join(BIN, "mmkt020_compat"),
              os.path.join(BIN, "mmkt020")),
}


def main(arm, case):
    # rust_all_<tag>: another run of the Rust `all`, e.g. a build with new dependencies
    code, fastk_dir, mmkt = ARMS["rust_all" if arm.startswith("rust_all") else arm]
    manifest, args, _, _, _ = cases()[case]
    out = os.path.join(GOLDEN, "runs", arm, case)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    env = dict(os.environ, MPLCONFIGDIR=os.path.join(os.environ.get("TMPDIR", "/tmp"), f"mpl_{arm}_{case}"),
               PLOIDYSPEC_MMKT=mmkt or "0")
    cmd = [sys.executable, "-m", "ploidyspec.cli", "all", "--manifest", manifest, "--outdir", out,
           "--fastk-dir", fastk_dir] + args
    if arm.startswith("rust_all"):
        from run_rust import BIN as RUST
        env["PLOIDYSPEC_PLOTS"] = os.path.join(BIN, "ploidyspec-plots")
        # RUST_ALL_EXTRA: more flags for the Rust all, e.g. "--marker-rule floor"
        cmd = [RUST, "all", "--manifest", manifest, "--outdir", out] + args + os.environ.get("RUST_ALL_EXTRA", "").split()
    with open(os.path.join(out, "golden_cmd.txt"), "w") as f:
        f.write(" ".join(repr(c) for c in cmd) + "\n")
    t0 = time.time()
    with open(os.path.join(GOLDEN, "runs", arm, f"{case}.log"), "w") as log:
        if arm == "mixed":
            from run_rust import BIN as RUST, stage_args
            for stage in os.environ.get("RUST_STAGES", "prepare,kmers").split(","):
                rc = subprocess.run([RUST, stage, "--manifest", manifest, "--outdir", out] + stage_args(args, stage),
                                    stdout=log, stderr=subprocess.STDOUT).returncode
                if rc:
                    sys.exit(f"rust {stage} failed")
        rc = subprocess.run(cmd, cwd=code, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    wall = time.time() - t0
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    with open(os.path.join(GOLDEN, "runs", arm, f"{case}.time"), "w") as f:
        f.write(f"{wall:.1f}\t{rss}\t{rc}\n")
    sys.exit(rc)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

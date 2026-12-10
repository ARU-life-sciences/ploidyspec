import csv
import glob
import itertools
import os
import shutil
import subprocess
import sys
import tempfile
import time


def log(msg):
    ts = time.strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", file=sys.stderr, flush=True)


def repo_root():
    # this file lives at <repo_root>/ploidyspec/common.py
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _output_subdir(outdir, name):
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    return d


def matrix_dir(outdir):
    """Whole-chromosome distance matrix, ploidy/homology reports, heatmaps."""
    return _output_subdir(outdir, "matrix")


def window_rows(path):
    """Rows of a windowed TSV as (row, distance). Current files carry a directional
    `distance` (-ln containment / k, positions along unit_a). Files from before
    the position-free rewrite carry a symmetric `jaccard_distance` at equal
    coordinates; each such row is yielded once per direction so readers see one
    format."""
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if "distance" in r:
                yield r, float(r["distance"])
            else:
                d = float(r["jaccard_distance"])
                yield r, d
                yield dict(r, unit_a=r["unit_b"], unit_b=r["unit_a"],
                           hap_a=r.get("hap_b"), hap_b=r.get("hap_a")), d


def windowed_dir(outdir):
    """Sliding-window divergence between haplotype copies of the same chromosome."""
    return _output_subdir(outdir, "windowed")


def homeologs_dir(outdir):
    """Ancient (paleopolyploid) homeolog pairs and their windowed tracks."""
    return _output_subdir(outdir, "homeologs")


def subgenomes_dir(outdir):
    """Fossil-TE marker output, windowed subgenome painting, auto/allo index."""
    return _output_subdir(outdir, "subgenomes")


def rediploidization_dir(outdir):
    """Fusion detection, per-chromosome lineage structure, rediploidization state."""
    return _output_subdir(outdir, "rediploidization")


INTERMEDIATE_GLOBS = (
    "ktabs_k*",
    "chroms",
    "tmp_matrix",
    "tmp_windowed",
    "tmp_rediploidization",
    os.path.join("windowed", "tmp_windowed"),
    os.path.join("homeologs", "tmp_windowed"),
)


def cleanup_intermediates(outdir):
    """Delete per-unit FASTAs, FastK k-mer tables and temp dirs -- the bulk of a
    run's disk use (the panel's results/ is ~1.6 TB, almost all of it these).
    Every output table and plot is kept. Stages that need the tables rebuild
    them on demand, so a stage re-run after cleanup costs k-mer counting time
    again but nothing else. Returns the removed paths."""
    removed = []
    for pattern in INTERMEDIATE_GLOBS:
        for path in sorted(glob.glob(os.path.join(outdir, pattern))):
            if os.path.isdir(path):
                shutil.rmtree(path, ignore_errors=True)
                removed.append(path)
    return removed


def find_tool(explicit, dir_glob, binary_name):
    """Locate a binary: explicit path/dir > sibling dir matching dir_glob > PATH."""
    if explicit:
        cand = (
            explicit
            if os.path.basename(explicit) == binary_name
            else os.path.join(explicit, binary_name)
        )
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return os.path.abspath(cand)
        raise SystemExit(f"{binary_name} not found at {explicit!r}")
    for d in sorted(glob.glob(os.path.join(repo_root(), dir_glob))):
        cand = os.path.join(d, binary_name)
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return os.path.abspath(cand)
    which = shutil.which(binary_name)
    if which:
        return which
    raise SystemExit(
        f"could not locate {binary_name} (looked in {dir_glob}/ and $PATH); "
        f"pass an explicit path via the CLI flags"
    )


def run(cmd, stdout=None, check=True):
    """Run a command with no shell involved. Returns CompletedProcess (stdout captured as text unless redirected)."""
    kwargs = dict(stderr=subprocess.PIPE, text=True)
    if stdout is not None:
        kwargs["stdout"] = stdout
    else:
        kwargs["stdout"] = subprocess.PIPE
    result = subprocess.run(cmd, **kwargs)
    if check and result.returncode != 0:
        raise RuntimeError(f"command failed: {' '.join(cmd)}\n{result.stderr}")
    return result


def sum_hist_distinct(histex_bin, hist_prefix):
    """Sum column 2 of `Histex -A <prefix>` = total distinct k-mers represented by a .hist file."""
    result = run([histex_bin, "-A", hist_prefix])
    total = 0
    for line in result.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2:
            total += int(parts[1])
    return total


def group_pair_batches(n, letter_cap=8):
    """
    Partition all C(n,2) unordered pairs among n items into Logex-sized batches.

    Each batch is (global_indices, local_pairs): global_indices is the ordered list of
    item indices to pass as Logex sources (mapped positionally to letters A,B,C...),
    local_pairs is a list of (local_i, local_j) index pairs *within that source list*
    to intersect. If n <= letter_cap, a single batch covering every pair is returned
    (one Logex process computes the whole group at once). Otherwise the pairs are
    chunked so each batch uses at most letter_cap source tables.
    """
    if n <= letter_cap:
        return [(list(range(n)), list(itertools.combinations(range(n), 2)))]
    batches = []
    chunk_size = letter_cap - 1
    for i in range(n):
        targets = list(range(i + 1, n))
        for k in range(0, len(targets), chunk_size):
            chunk = targets[k : k + chunk_size]
            if not chunk:
                continue
            idxs = [i] + chunk
            local_pairs = [(0, pos + 1) for pos in range(len(chunk))]
            batches.append((idxs, local_pairs))
    return batches


def mmkt_bin():
    """The mmkt binary for shared k-mers and windowed presence: $PLOIDYSPEC_MMKT,
    else `mmkt` on PATH. None (FastK's Logex and Profex route) when there is
    neither, or when PLOIDYSPEC_MMKT=0. mmkt reads FastK's tables and gives the
    same numbers (checked byte for byte on the golden set, dev/golden/)."""
    env = os.environ.get("PLOIDYSPEC_MMKT")
    if env == "0":
        return None
    path = env or shutil.which("mmkt")
    return path if path and os.path.isfile(path) and os.access(path, os.X_OK) else None


def _mmkt_tables_file(prefixes):
    """A temporary --tables TSV naming each table by its index (names must be unique)."""
    f = tempfile.NamedTemporaryFile("w", suffix=".tables.tsv", delete=False)
    with f:
        for i, prefix in enumerate(prefixes):
            f.write(f"{i}\t{prefix}\n")
    return f.name


def mmkt_shared(mmkt, prefixes, threads=1):
    """(distinct k-mers of each table, {(i, j): k-mers shared by tables i < j}) for
    tables given as prefixes, in one `mmkt shared` pass: the numbers the sum of
    `Histex -A` and Logex 'A &. B' give, without one Logex call per eight tables."""
    tables = _mmkt_tables_file(prefixes)
    try:
        out = subprocess.run([mmkt, "shared", "-T", str(max(1, threads)), "--tables", tables],
                             capture_output=True, text=True, check=True).stdout
    finally:
        os.remove(tables)
    totals, shared = [0] * len(prefixes), {}
    for r in csv.DictReader(out.splitlines(), delimiter="\t"):
        i, j = int(r["a"]), int(r["b"])
        totals[i], totals[j] = int(r["kmers_a"]), int(r["kmers_b"])
        shared[(min(i, j), max(i, j))] = int(r["shared"])
    if len(prefixes) == 1:  # no pairs, so no totals line: `mmkt hist -A` prints what Histex -A does
        hist = run([mmkt, "hist", "-A", prefixes[0]]).stdout.splitlines()
        totals[0] = sum(int(p[1]) for p in (h.split() for h in hist) if len(p) >= 2)
    return totals, shared


def mmkt_windows(mmkt, fasta, prefixes, window, step, max_count=0, threads=1):
    """{(start, end): [positions present in each table]} for the windows of the
    single sequence in `fasta`, start/end 1-based inclusive over k-mer positions
    (as make_windows gives them), from one `mmkt windows` pass over all tables:
    per table, what FastK -p:TABLE, Profex -z and summing into windows give.
    max_count > 0 counts a position only when its k-mer occurs at most
    max_count times in that table (the homeology map's repeat cap)."""
    tables = _mmkt_tables_file(prefixes)
    cmd = [mmkt, "windows", "-T", str(max(1, threads)), "--tables", tables, "-w", str(window), "-s", str(step)]
    if max_count:
        cmd += ["--max-count", str(int(max_count))]
    try:
        out = subprocess.run(cmd + [fasta], capture_output=True, text=True, check=True).stdout
    finally:
        os.remove(tables)
    lines = out.splitlines()
    cols = lines[0].lstrip("#").split("\t")
    idx = [cols.index(str(i)) for i in range(len(prefixes))]
    res = {}
    for line in lines[1:]:
        f = line.split("\t")
        res[(int(f[1]) + 1, int(f[2]))] = [int(f[j]) for j in idx]
    return res


def run_logex_batch(logex_bin, histex_bin, source_prefixes, local_pairs, tmp_dir):
    """Run one Logex call computing several pairwise intersections at once, return {(a,b): shared_count}.
    With mmkt available, one `mmkt shared` pass instead (the same counts)."""
    mmkt = mmkt_bin()
    if mmkt:
        _, shared = mmkt_shared(mmkt, source_prefixes)
        return {(a, b): shared[(min(a, b), max(a, b))] for a, b in local_pairs}
    os.makedirs(tmp_dir, exist_ok=True)
    letters = [chr(ord("A") + k) for k in range(len(source_prefixes))]
    exprs = []
    names = []
    for a, b in local_pairs:
        name = os.path.join(tmp_dir, f"{a}_{b}")
        exprs.append(f"{name}={letters[a]} &. {letters[b]}")
        names.append(name)
    cmd = [logex_bin, "-H"] + exprs + source_prefixes
    run(cmd)
    shared = {}
    for (a, b), name in zip(local_pairs, names):
        shared[(a, b)] = sum_hist_distinct(histex_bin, name)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    return shared

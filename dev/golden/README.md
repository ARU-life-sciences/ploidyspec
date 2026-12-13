# Golden harness: FastK -> mmkt engine swap

Phase 0 and phase 1 of the Rust rewrite scope (`reports/rust_rewrite_scope.pdf`): a
golden set from the frozen Python version, against which every engine change is checked
byte for byte.

## Arms

| arm | code | k-mer engine |
|---|---|---|
| `ref` | v0.2.0 (`b0c9d8d`) | FastK 1.2 (module `fastk/1.2-c1`) |
| `ref2` | the same | the same, run again: the pipeline must be deterministic |
| `compat` | v0.2.0 | FastK's five programs replaced by `mmkt compat` wrappers (phase 1a) |
| `engine` | branch `engine-mmkt` | `mmkt shared` / `mmkt windows` for the matrix, windowed, map and fusion stages, `mmkt compat` for the rest (phase 1b) |
| `release` | a release candidate | mmkt 0.2.0 from crates.io |
| `oracle` | the Python version the Rust port reproduces (`main` 6df4c65) | mmkt 0.2.0 |
| `rust` | the Rust port's stages only (`run_rust.py`, `bin/ploidyspec-rs` from `rust/build.sh`) | mmkt 0.2 library |
| `pystage` | the oracle's Python, one stage at a time (`run_rust.py --python`): the reference for a single stage, since later stages rewrite earlier stages' files | mmkt 0.2.0 |
| `mixed` | the Rust stages (`RUST_STAGES`), then the oracle's Python `all` on top: every final file must equal the oracle's | both |

Exact versions of everything are in `$GOLDEN/VERSIONS.txt`
(`/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden`).

## Cases (`cases.py`)

The 11 simulated scenarios of the end-to-end tests (seed 7, 7 chromosomes of 800 kb, the
end-to-end settings) and six panel species with the panel's settings (`--full`, k
11..23): drRosCani1 (5x, several sets per file), ddLepDrab1 (IBD), ddEmpNigr1
(allo-like), ddHesMatr1 (875 Mb chromosomes, FastK -T > 1), OncMaso1 (two haplotypes,
homeolog pooling, residual tetrasomy), SchCurv1 (fusions, 98 copies). Not covered:
genomes the size of bread wheat or Adonis.

## Running

```
dev/golden/freeze.sh ref engine      # copy harness + code snapshots to $GOLDEN (no jobs of those arms running)
bash $GOLDEN/harness/submit.sh ARM [CASE ...]
python3 $GOLDEN/harness/compare.py ref ARM [CASE ...]   # exit 0 = every file identical
python3 $GOLDEN/harness/run_rust.py [--python] prepare,kmers [CASE ...]   # Rust (or Python) stages
python3 $GOLDEN/harness/compare.py pystage rust --files sequences.tsv,unplaced.tsv [CASE ...]
python3 $GOLDEN/harness/compare_tables.py pystage rust [CASE ...]   # kmers: FASTAs, histograms, table content
bq -q yesterday -n 2 -m 16G -t 24h -- "bash $GOLDEN/harness/matrix_species.sh CASE"   # matrix on a species, shared inputs
bq -q yesterday -m 2G -t 2h -a 1-6 -- 'python3 $GOLDEN/harness/fuzz_reconcile.py --seed $((1000 + LSB_JOBINDEX)) --iters 2000'
```

`fuzz_reconcile.py` is differential fuzzing of chrom-label reconciliation (the
oracle's `chrom_reconcile.reconcile_chrom_labels` against `ploidyspec-rs
reconcile`, a hidden testing subcommand): random panels with swaps, renumbering
cycles, missing and allele-less chromosomes, automatic numbering, extra sets and
rounded (tied) distances; sequences.tsv, the corrections table and every renamed
file must match. 12,000 panels, 0 differences (2026-12-13); against an oracle with
MUTUAL_SWAP_RATIO changed to 2.5 it reports 5 of 400, so it can fail.
`run_rust.py --keep` runs stages on an existing case dir; `THREADS` overrides the
case's `--threads`; `PLOIDYSPEC_RS` picks a build under test; `RUST_ARM` another
run dir. `STAGE=homeologs stage_shared.sh CASE ...` tests one stage on shared
inputs: Python runs it in runs/pystage/CASE, Rust in a plain copy of that dir
taken just before (runs/rust_s/CASE), so a stage is never judged on an earlier
stage's last-digit differences.

Status of the Rust port (rust/, 2026-12-13), stage by stage against the oracle:

| stage | simulated cases (11) | species (6) |
|---|---|---|
| prepare | identical (12/12 files) | identical (12/12) |
| kmers | identical (1,265 checks: FASTAs, histograms, table content) | built by Rust for the matrix check |
| matrix (incl. label reconciliation) | identical (77/77); fuzzer 12,000 panels, 0 differences | see hub |
| homeologs (incl. subgenome_sets) | 54/55 identical, 1 last-digit cell (LAST_DIGIT in compare.py) | see hub |
| structure | identical (22/22) | see hub |

`compare.py` compares every output file byte for byte; what it leaves out (k-mer tables,
extracted FASTAs, temporary dirs, run bookkeeping) and the one normalisation (the arm's
own output path) are listed, with reasons, at the top of the file. It was checked on a
known-equal pair (79/79 identical) and on a planted difference (one changed byte and one
removed file, both reported, exit 1).

Run data is large (k-mer tables): delete `$GOLDEN/runs/` when the comparison is done and
keep the result tables.

## Results (2026-12-10; mmkt 0.1.0 built from 136853b)

| comparison | 11 simulated genomes | 6 panel species |
|---|---|---|
| ref vs ref2 (FastK, run twice) | 1,253 / 1,253 identical | 381 / 381 (drRosCani1, ddLepDrab1) |
| ref vs compat (phase 1a) | 1,253 / 1,253 identical | 1,237 / 1,237 identical |
| ref vs engine (phase 1b) | 1,253 / 1,253 identical | 1,237 / 1,237 identical |

Two outputs are row-order nondeterministic even between two FastK runs (named in
`compare.py`) and are compared as sorted rows; the code now sorts them (te_markers.py,
fusions.py), so later runs are byte-identical there too.

`bench.py` (same node, FastK vs mmkt, engine stages; medians of 2 alternated runs for the
first two): ddEmpNigr1 5,663 -> 457 s, SchCurv1 15,899 -> 2,908 s, dmAdoAnnu1 (one run each)
102,207 -> 9,992 s with its outputs identical (97/97 files). Not covered: bread wheat and
other genomes of that size.

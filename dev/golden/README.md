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
| `rust` | the Rust port's stages only (`run_rust.py`, `bin/ploidyspec-rs` from `dev/build.sh`) | mmkt 0.2 library |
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

Status of the Rust port (2026-12-16; now the crate at the repository root; the
Python version was archived in archive/python/ at tag v0.4.0 and removed after it, and
the harness runs the frozen copies in $GOLDEN/code and $GOLDEN/bin). Stage by stage on shared
inputs (stage_shared.sh, matrix_species.sh), then end to end from scratch
(e2e_compare.sh: RUST_ARM=rust_e2e vs the oracle, PY_ARM=pyslice for the species):

| stage | simulated cases (11) | species (6) |
|---|---|---|
| prepare | identical | identical |
| kmers | identical (tables, FASTAs, histograms) | identical, byte for byte |
| matrix (incl. label reconciliation) | identical; fuzzer 12,000 panels, 0 differences | identical |
| homeologs (incl. subgenome_sets) | identical but 1 last-digit cell (LAST_DIGIT) | identical |
| structure | identical | identical |
| windowed | 109/109 identical | 106/106 identical |
| windowed-homeologs | 87/87 identical | 67/67 identical |
| te-markers (mmkt enrich) | 248/248 identical | 464/464 identical |
| te-markers-windowed | 236/236 identical | ddLepDrab1 96/96, OncMaso1 33/33 identical |
| subgenome-report | 27/27 identical | (same run) |
| te-subgenomes | chosen calls 34/34 runs identical; every file but the null columns of summary.tsv identical (te_compare.py: the Rust null has its own RNG and 1,000 shuffles) | |
| rediploidization | 58/58 identical | 31/31 identical |
| summary, report | 33/33 identical | 18/18 identical; 88 panel species (results repo) 264/264 identical |
| panel | the 17 cases: 7/7 tables identical | 88 panel species: 7/7 tables identical (352 answers) |

The later stages were tested on a copy of the oracle's full run with the stage's own
outputs deleted (`STAGE=X stage_oracle.sh CASE ...`), so each reads the oracle's earlier
outputs. `late_stages.sh` checks summary, report and panel, which only read tables and
plots: on the oracle's cases, on node-local copies of the 88 panel species in
ploidyspec-results (Python and Rust each run summary and report on their own copy),
and the panel over both. The Rust panel writes every panel table but
poly_space_loadings.tsv, which comes from the PCA behind the figure and stays in the
Python version with the figures.

Figures: `plots_compare.py CODE` draws every figure of the 17 oracle cases with
`ploidyspec-plots` (CODE/plots) on a copy of the tables alone and compares each with the
figure the oracle's stage drew: 702 of 702 drawn, none missing; 122 byte-identical; the
rest differ by up to 7.8% of pixels, from the tables' rounding (5-6 decimals): in the
ones inspected, heatmap cells one colour step away (max channel difference 3/255),
line antialiasing, a colourbar tick label, and (sim_autotetraploid_2hap's matrix
heatmap) two copies at the same rounded distance swapped along the clustered axis;
6 of 17 matrix heatmaps and 7 of 17 reordered homeolog heatmaps differ from the
oracle's. The panel PCA from the Rust panel's
tables: poly_space_loadings.tsv, poly_space_features.tsv and poly_space_pca.png
identical to the Python panel's.

The Rust `all` (`run_case.py rust_all CASE`, figures by `bin/ploidyspec-plots` from the
frozen `code/plots`; `all_compare.sh`), 11 sims against the oracle's Python `all`
(2026-12-16): tables 820/821 identical + the 1 LAST_DIGIT cell; te-subgenomes the same
calls, only the null's columns differ; summary.tsv/.md differ only where the
te-subgenomes evidence quotes the null (p, shuffled max); 366/366 figures drawn (87
byte-identical, the rest as above). Left out: the Python version's te-subgenomes count
cache (counts_*.npz). Per sim, the Rust stages took 6-33 s and the figures 9-22 s
(Python `all` 24-72 s; two runs that overlapped in time took about 100 s longer, in a
stage and in the figures respectively).

From 0.5.0 the Rust version calls TE markers by enrich's score on the true counts and
reports the TE split as a contrast (CHANGELOG), on purpose: its te-markers,
subgenome-report, rediploidization, summary, report and panel outputs no longer equal
the oracle's. `--marker-rule floor` (RUST_EXTRA for run_rust.py, RUST_ALL_EXTRA for
run_case.py rust_all*) gives the oracle's te-markers files byte for byte, and with it
the copy states are the oracle's (the contrast threshold 1/3 is the old ratio 2);
`rust_all_v05` is the 0.5.0 baseline for everything else.

0.5.0 also merged te-markers, te-markers-windowed, subgenome-report and te-subgenomes
into one `te` stage (`te --paint` for the windows), with each copy's marker k-mers
counted in memory instead of from k=13 tables: the scripts here that call the old
stage names run binaries up to 0.4.0. The merged stage's TE files equal the 0.5.0
te-markers' byte for byte (src/te_markers.rs tests; dev/te_marker_rules/merge_check.sh
on 12 panel species).

End to end against the oracle's full pipeline: sims 154/155 files identical + that
1 cell; species 90/90 identical (also 90/90 against the oracle's Python run of just
these five stages, which leaves the same files as the full pipeline: sims 155/155,
species 90/90); k-mer tables, FASTAs and histograms 5,672/5,672 checks identical.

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

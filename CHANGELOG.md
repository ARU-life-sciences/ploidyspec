# Changelog

## Unreleased

- **The guide (`docs/guide/ploidyspec_guide.pdf`) rebuilt for 0.5.0 and linked from the
  README.** It describes the Rust binary and mmkt instead of FastK and samtools, and adds the
  identity-by-descent mask, the homeology map's repeat cap and the subgenome-repeat test with
  its haplotype guard. Its figures are drawn from simulated genomes with a known answer
  (`docs/guide/make_figures.sh`). It covers the method, the outputs and the plots; the
  species chapter, walkthroughs and literature chapter are no longer part of it.
- **ploidyspec-plots no longer stops at an old windowed table.** A homeolog track table from
  before 2026-10-07 (`jaccard_distance`, equal coordinates) raised KeyError 'containment', so
  no figure after it was drawn (fusion profiles, TE paintings). Such a table is now skipped with
  a log line and the other figures are drawn.
- **Documentation matches the code.** OUTPUTS.md, docs/stages.md and two help strings
  described some stages as they used to work. Corrected: the whole-chromosome distance
  is taken at one k (the largest above the chance floor), not a consensus over k; the
  homeolog test runs on size-adjusted distances, clips only the low side, needs a 2%
  minimum effect, and `homeolog_pairs.tsv` reports the raw distance; windowed distances
  are plain containment, from mmkt (not FastK profiles); the subgenome-repeat null is
  1,000 shuffles and writes no count cache; a length-confounded call can only be cleared
  with the homeology map (`--full`); the orphan-scaffold length floor includes
  `--min-len`; `panel --categories` is not used by `ploidyspec panel`; the homeology map
  needs more than 3 chromosomes; and the two TE paintings are told apart.

## 0.5.0 (Tetramolopium), 2026-12-28

- **TE markers from the true counts (method change; outputs change).** te-markers
  read every count below `--min-count` (100) as 0 before asking for 2x, so a k-mer
  at 150 copies in one haplotype and 99 in the other was a marker; 13-92% of a
  species' markers were such floor artefacts (41% in the diploid ddMalSylv1). Markers
  are now called by mmkt enrich's score on the true counts, normalised by each copy's
  k-mer total: `|E| >= log2(--min-ratio)`, with `--min-count` on the larger count
  (`--marker-rule enrich`, the default; `--marker-rule floor` reproduces the old
  markers byte for byte). On 28 panel species (`dev/te_marker_rules/`) the marker
  fraction between homologous copies falls by about 40% (diploid 0.135 -> 0.079),
  between wheat's A and B homeologs it keeps most of its value (0.418 -> 0.312), and
  the lineage split of the six species te-subgenomes calls allo-like moves further
  from the auto and "none" species' (smallest 1.69 -> 2.16 against largest 1.22 ->
  1.17, as cross/within ratios). Rerun on 81 panel species, 21 of 1,818 chromosomes
  change copy state (13 species), each on a cross-lineage marker fraction of at least
  2.5% (`dev/te_marker_rules/README.md`).
- **The TE split is a contrast.** `te_marker_fraction_by_lineage.tsv` reports
  `split_contrast` = (cross - within) / (cross + within + 0.02) of the TE-marker
  fractions in place of `split_ratio` = cross / within: bounded, 0 for no split, and
  with fractions well above 0.02 the threshold 1/3 is twice as many markers across as
  within. It has a value when the within fraction is 0, which the new rule often gives
  in the clearest allo-like lineages and where the ratio had none, and the 0.02 keeps
  two near-zero fractions (a split read from a few hundred k-mers) from making a large
  contrast: on the panel, chromosomes at 0.000-0.006 had plain contrasts of 0.4-1.0.
  The identity-by-descent correction now scales the within fraction. rediploidization's columns are `te_contrast` and
  `te_contrast_ibd` (were `te_split`, `te_split_ibd`) and its threshold
  `--te-contrast` (default 1/3, the old ratio threshold of 2; `--te-split RATIO` is
  still accepted, as the plain contrast of that ratio); the panel's
  `te_contrast_median` replaces `te_split_median`. Outputs from before 0.5.0 are read
  from their within and cross fractions, which every version writes.
- **One TE stage, `te` (command line changes).** `te-markers`, `te-markers-windowed`,
  `subgenome-report` and `te-subgenomes` are now one stage, `ploidyspec te`: the TE
  markers between the copies of each chromosome, the TE contrast by lineage and the
  auto/allo index, then the subgenome-specific repeat test; `te --paint` also paints
  each copy's windows by its pairs' markers. In `all`, `--with-te` and
  `--with-te-paint` replace `--with-te-markers` and `--with-te-markers-windowed`
  (still accepted). The marker k-mers of each copy are counted in memory, capped at
  32,767 as in a k-mer table, instead of from k=13 tables on disk, so the stage
  writes no `ktabs_k13/` (one table per copy before); `--marker-k` is at most 14.
  The output files are the same: the markers equal mmkt enrich's on the tables for
  both rules (unit tests), and on 12 panel species the TE summaries, auto/allo
  indices and by-lineage fractions are byte for byte those of the 0.5.0 te-markers
  run (`dev/te_marker_rules/merge_check.sh`). The hidden `te-marker-rules` research
  command is gone (it ran the rule comparison in `dev/te_marker_rules/`; commit
  30bb21f has it).
- **The archived Python version is removed from the tree.** It is in git at tag v0.4.0
  (`archive/python/`). `ploidyspec simulate` replaces its `simulate`, and the
  end-to-end truth tests are Rust (`tests/end_to_end.rs`), so nothing in the
  repository or CI needs Python apart from the figures (`plots/`).
- **Windowed tables from before the position-free rewrite are read again.** Tables with
  a symmetric `jaccard_distance` (no `distance`), as some panel species still have
  (ddHypPerf1, lpTriTurg1_B, ddAraThal4, drIngLaur1, drUrtDioi1), made rediploidization
  and subgenome-report panic; they are read as the Python version read them, each row
  once per direction.
- mmkt 0.6.0, which moves to mmft 0.9.0 (the build no longer carries two copies of
  mmft) and mmst 0.3.1. Outputs unchanged: the 11 simulated genomes give the same
  1,242 files, byte for byte.

## 0.4.0 (Cercocarpus), 2026-12-17

- **ploidyspec is now a Rust program.** The repository is the crate (`cargo install
  --path .`, `cargo install ploidyspec`, or the release binaries for macOS and Linux).
  Every stage of the Python version is ported, with the same subcommands, flags and output
  files, and k-mers are counted in process with mmkt: no samtools, FastK or Python is
  needed to run it. `ploidyspec check` reports what is available.
- **The same results.** A golden harness (`dev/golden/`) checks the Rust version's
  outputs against the Python version's (main 6df4c65) byte for byte, stage by stage, on
  the 11 simulated genomes of the end-to-end tests and 6 panel species, and summary,
  report and panel on the 88 panel species. Two named exceptions: one cell of the
  homeologs size model can differ in its last printed digit (a least-squares fit on a
  rounding boundary), and te-subgenomes draws its shuffle null from its own generator,
  with 1,000 shuffles by default to the Python version's 200 (chosen calls identical in
  34 of 34 runs; the null's own columns differ).
- **Figures stay in Python.** `ploidyspec-plots` (`plots/`, `pip install ./plots`) draws
  every figure from the tables a run wrote, and `ploidyspec all` runs it before the
  report when it is on `$PATH`. The figures match the Python stages' own up to the
  tables' rounding (702 figures of the 17 golden cases: 122 byte-identical, the others
  differing by up to 8% of pixels, where inspected a colour step, a line's antialiasing
  or a colourbar tick; two copies at the same rounded distance can swap places along a
  clustered heatmap's axis).
  `ploidyspec-plots --panel DIR` draws the panel's PCA (its loadings are identical to
  the Python panel's).
- **Built on mmkt 0.5.0 and mmft 0.9.0** (the golden checks ran on mmkt 0.2.0 and
  mmft 0.7.1; with the new versions the 11 simulated genomes' outputs are the same,
  1,242 of 1,242 files byte for byte, and the truth tests pass). Building needs Rust
  1.91 or later and a C compiler.
- **The end-to-end truth tests run on the Rust binary** (`PLOIDYSPEC_BIN`; 27 of 27
  pass), and CI runs them, with the Rust unit tests on Linux and macOS and the
  plots' tests.
- **The Python version is archived and no longer maintained** (`archive/python/`). It
  is kept, still runnable, as the reference the Rust version was validated against
  and for `ploidyspec-py simulate` (its command, was `ploidyspec`), but gets no fixes
  or features. Its last change: te-subgenomes forks its worker processes explicitly, so
  it runs on Python 3.14 and later and on macOS (it failed with `KeyError: 'k'` under
  the newer default start methods).

## 0.3.0 (Waitzia), 2026-12-12

- **mmkt as the k-mer engine (optional, recommended).** With [mmkt](https://crates.io/crates/mmkt)
  on `$PATH` (or named by `$PLOIDYSPEC_MMKT`; `=0` turns it off), the whole-chromosome
  matrix runs one `mmkt shared` pass per k over all tables instead of batched Logex and
  Histex calls, and the windowed, windowed-homeolog, homeology-map and fusion-profile
  stages run one `mmkt windows` pass per copy against all its targets' tables instead of
  FastK `-p:TABLE` + Profex per pair, with no temporary files. Without mmkt, FastK is
  used as before. `mmkt compat` can also stand in for FastK's programs altogether (see
  `dev/golden/`), which avoids FastK's known failure modes (an all-N input, empty
  tables, table parts over 2 GB losing data).
- **The same results, file for file.** A golden harness (`dev/golden/`) ran v0.2.0 with
  FastK against v0.2.0 with `mmkt compat` and against this version on mmkt, on the 11
  simulated genomes of the end-to-end tests and 6 panel species (drRosCani1, ddLepDrab1,
  ddEmpNigr1, ddHesMatr1, OncMaso1, SchCurv1): 2,490 of 2,490 output files identical
  with mmkt 0.1.0. This release on mmkt 0.2.0 (crates.io) differs from v0.2.0 only by
  the haplotype guard below (no call changes).
- **Faster.** Engine stages (kmers, matrix, homeologs, windowed, windowed-homeologs),
  same code and node, FastK vs mmkt 0.1.0, 8 threads, medians of 2 alternated runs:

  | species | FastK | mmkt | speed-up |
  |---|---|---|---|
  | ddEmpNigr1 (52 copies) | 5,663 s | 457 s | 12x (matrix 24x) |
  | SchCurv1 (98 copies) | 15,899 s | 2,908 s | 5.5x |
  | dmAdoAnnu1 (31 copies, 1 run each) | 102,207 s (28.4 h) | 9,992 s (2.8 h) | 10.2x (homeology map + tracks 18.7 h -> 1.6 h) |

  The windowed stages also need less memory (dmAdoAnnu1: 19 GB -> 4.5 GB peak);
  `mmkt shared` holds more than Logex in the matrix stage (up to 4.7 GB vs 2 GB).
  dmAdoAnnu1's engine-stage outputs are identical between the two engines (97/97 files).
- **te-subgenomes: haplotype guard.** The two haplotypes of a chromosome come from one
  progenitor, so subgenome-specific repeats put them in one cluster. Haplotype pairs
  (mutual nearest copies by whole-chromosome distance, from different haplotype files,
  inside sets of >= 2 chromosome numbers) are checked; with >= 5 pairs and > 25% in
  different clusters the call is `none_haplotype_incoherent` (`--hap-split-max`,
  `--min-hap-pairs`). New `summary.tsv` column `haplotype_pairs_split`. Copies in sets
  with no homeolog are listed as `no homeolog in set` instead of under a cluster. On the
  panel no whole-chromosome call changed; the blocks-only runs of drSorDevo1, laPotNata1
  and laPotPerf1 became `none_haplotype_incoherent`.
- Deterministic row order in `te_markers_<a>x<b>.tsv` (ties by k-mer) and
  `orphan_containment.tsv` (sorted); these were the only outputs that differed between
  two FastK runs of v0.2.0.
- One BLAS thread per process by default (`OPENBLAS_NUM_THREADS`/`MKL_NUM_THREADS=1`
  unless set): ploidyspec runs its own worker processes, and OpenBLAS otherwise starts
  a thread per core in each. Same outputs, ~30% less CPU in te-subgenomes.

## 0.2.0 (2026-11-15)

Changes that alter results:

- **Homeology map: repeat cap on by default** (`--map-max-count 3`). k-mers occurring more
  than 3 times in a chromosome are left out of the map, so a repeat family spread through
  one progenitor no longer hides arm-level homeolog partners. On the panel: OncMaso1
  duplicated fraction 0.17 -> 0.38; lpTriAest6 reciprocal blocks 2/53 -> 182/219.
  `--map-max-count 0` restores the old map. Windows with < 10% countable k-mers (satellite
  arrays) are left out rather than scored as near-identical partners.
- **Rediploidization: identity-by-descent mask** (`--ibd-ratio 0.25`, 0 = off). Copy pairs
  near-identical by recent descent no longer read as lineage splits. New outputs:
  `ibd_tracts.tsv`; columns `split_segments_ibd`, `ibd_window_frac`, `dist_split_ibd`,
  `te_split_ibd`; summary metrics `ibd_cut`, `ibd_copy_frac`, `ibd_tracts`,
  `ibd_masked_split_chromosomes`. Calibrated on 9 panel species with no real lineage lost.
- **New stage `te-subgenomes`**: the subgenome-specific repeat test (the same repeat k-mers
  mark one group of copies across chromosome numbers, against a shuffle null), with window
  painting and a blocks run over the homeology map. Run by `all --with-te-markers`; read by
  summary, report and panel.
- Summary reads k >= 3 equal subgenomes as the set size (bread wheat).
- Auto numbering handles several chromosome sets in one file (Rosa canina, Betula pubescens).

Simulations and tests: scenarios `segmental_shared_te` (one TE family per progenitor) and
`autotetraploid_ibd`; 27 end-to-end tests over 11 simulated genomes.

Code: the species panel moved to its own repository (ploidyspec-results), so this one holds
code only. rediploidization.py is split into fusions.py, lineages.py and ibd.py; CLI
defaults have one source; ruff runs in CI.

## 0.1.1 (2026-11-10)

- k-mer tables of chromosomes over ~650 Mb are split for Logex (no segfault); scan fixes.

## 0.1.0 (2026-11-09)

- First release: Bioconda recipe, `--fasta`, `check`, `--version`, `--full`; MIT licence.

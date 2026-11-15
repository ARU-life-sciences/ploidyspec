# Changelog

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

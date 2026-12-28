# Stages

`ploidyspec all` runs the stages below in order. Each is also a subcommand with the same
flags (`ploidyspec <stage> --manifest ... --outdir ...`). A stage reads only files written
by earlier stages and skips work already done, so a run that stopped, or one given more
`--with-*` flags later, carries on where it left off. [`OUTPUTS.md`](../OUTPUTS.md)
describes every file and column.

## Always run by `all`

1. **prepare**: per-chromosome units (`sequences.tsv`) from the haplotype files, by the
   naming rules in [input.md](input.md), keeping sequences of at least `--min-len`
   (default 1 Mb).
2. **kmers**: a canonical k-mer table per unit (FastK's table format, counted with mmkt).
3. **matrix**: the all-against-all whole-chromosome k-mer distance (Mash-corrected, from
   the largest k in `--k` that clears the chance-collision floor), the ploidy summary,
   homologous pairs and heatmaps. It checks for chromosome numbers mislabelled across
   files and relabels them (`src/reconcile.rs`). A haplotype file holding two
   chromosome sets under different numbers (an AAB triploid assembled as A+B in one file)
   is split into an extra copy, so odd ploidy reads as three copies.
4. **homeologs**: an FDR-controlled search for retained ancestral (paleopolyploid) pairs
   among different chromosome numbers, with the full ranked evidence.
5. **windowed**: divergence along each chromosome. Every copy's windows are looked up in
   each other copy's whole chromosome, so the assemblies need not be collinear.
6. **structure**: genome-wide chromosome partitions, and how uniform divergence is
   across the accepted homeolog pairs. No new k-mer work.
7. **rediploidization**: fusions between haplotype copies (k-mer containment), lineage
   structure along each chromosome, and a rediploidization state per chromosome
   (`fusion_lineages`, `partially_resolved`, `tetrasomic_like`, ...) with ancient
   pairing. It uses the `te` stage's TE contrast when present. Copies near-identical by
   recent descent (selfing, bottlenecks) are masked so they do not read as lineage splits
   (`--ibd-ratio`; tracts in `ibd_tracts.tsv`).
8. **summary**: plain-language answers to four questions (ploidy, auto- or allo-like
   structure, TE markers, rediploidization), each with a confidence and its evidence
   (`summary.tsv`, `summary.md`, and the top of the report).
9. **plots**: the figures, drawn by `ploidyspec-plots` from the tables when it is
   installed.
10. **report**: a self-contained HTML page (`report.html`) of whatever stages ran.

## Opt-in

- **windowed-homeologs** (`--with-windowed-homeologs`): a genome-wide homeology map first
  (every window of every chromosome of one haplotype against every other chromosome at
  k = 23, so homeology that runs per arm is found), then windowed divergence along the
  pairs `homeologs` and the map found. These tracks feed the residual-tetrasomy and
  homeologous-exchange readings of `rediploidization`. The map's cost grows with the
  square of the chromosome count (about 2 h on 8 threads for 40 chromosomes of ~100 Mb).
  It leaves out k-mers occurring more than 3 times in a chromosome (`--map-max-count`,
  0 keeps all).
- **te** (`--with-te`): repeat (TE-like) k-mers. First the markers between the copies of
  each chromosome: k-mers with at least 100 copies (`--min-count`) in one copy and at least
  twice as frequent there as in the other after normalising by each copy's k-mer total.
  Their fraction, within and across the two lineages of a chromosome, gives the TE
  contrast that `rediploidization` uses and the auto/allo index. Then the
  subgenome-specific repeat test: do the same repeat k-mers mark one group of copies
  across chromosome numbers, beyond a shuffle null? It gives the summary's TE answer and
  a painting of each copy (500 kb windows assigned to a cluster by the Poisson likelihood
  of its markers; `--no-paint` skips it), and works with two copies per chromosome
  number. The method
  follows Jaron and Cerca's k-mer approach to separating subgenomes (link in the README).
- **te --paint** (`--with-te-paint`; not part of `--full`): a second, pairwise painting.
  Each copy's 250 kb windows are labelled by which side of its pair's markers they hold
  (twofold rule), the most expensive step (about 8 h for
  wheat's large chromosomes). It separates subgenomes window by window only where their
  repeats differ strongly (durum wheat A against B: 87% of windows on their own side,
  0.3% on the other). Elsewhere the labels mostly follow which copy has more repeat
  k-mers, so it does not confirm or rule out homeologous exchange.

`--full` turns on `--with-windowed-homeologs` and `--with-te`.

## Defaults

The defaults are the settings the development panel used: chromosome-scale = at least
1 Mb, 250 kb windows, window k = 15, marker k = 13. The one difference is the k-mer sweep
(`--k`, default `15,23`). The panel ran `11,13,15,17,19,23`, but the distance is taken from
the largest k that clears the chance-collision floor, which was k = 23 for all 53,309
chromosome pairs in the panel; the default gives the same distances for about a third of
the k-mer counting.

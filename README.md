# ploidyspec

ploidyspec is a command-line tool that reads the haplotype-resolved assemblies of one
individual (FASTA) and reports its polyploid origin, from auto- to allo-like, and how far
it has rediploidized. It needs no reference, alignment or reads: everything comes from
k-mers shared between chromosome copies.

- Per chromosome: copy divergence, ancestral pairs, lineage splits, fusions, residual
  tetrasomy and repeats that mark subgenomes.
- Tested on simulated genomes with known answers; calibrated on about 80 Tree of Life
  species, including known auto- and allopolyploids.

## Install

```sh
cargo install ploidyspec          # or a binary for Linux or macOS: GitHub releases page
pip install ./plots               # ploidyspec-plots, the figures (from a clone of this repository)
ploidyspec check                  # can the figures be drawn?
```

Building needs Rust 1.91 or later and a C compiler. Release binaries cover Linux (x86_64,
aarch64) and macOS (arm64, x86_64). `ploidyspec` reads the FASTAs and counts k-mers itself
(with [mmkt](https://crates.io/crates/mmkt)) and needs nothing else at run time.
`ploidyspec-plots` needs Python 3.9 or later with numpy and matplotlib.

## Usage

```sh
ploidyspec simulate --scenario allotetraploid --outdir demo           # a genome with a known answer
ploidyspec all --manifest demo/allotetraploid/manifest.tsv --outdir demo/out --threads 4
cat demo/out/summary.md                                               # compare with demo/allotetraploid/truth.tsv
ploidyspec all --fasta hap1.fa.gz hap2.fa.gz --outdir results/sp --threads 8   # your own assembly
ploidyspec all --fasta hap*.fa.gz --outdir results/sp --threads 8 --full       # every reading
ploidyspec panel --results results --outdir panel                     # tables across species
```

Pass one FASTA per haplotype copy (plain, gzip or BGZF), or a manifest when one file holds
several copies. Chromosome numbers are read from headers such as `chromosome: 3` or
`SUPER_3`, or worked out from shared k-mers when there are none: see
[docs/input.md](docs/input.md). Open `report.html` in the output directory.

| Command | What it does |
|---|---|
| `all` | every stage below in order; `--with-windowed-homeologs`, `--with-te`, `--with-te-paint` and `--full` add the opt-in ones |
| `prepare`, `kmers`, `matrix` | per-chromosome units, k-mer tables, the whole-chromosome distance matrix and ploidy summary |
| `homeologs`, `windowed`, `structure` | ancestral pairs, divergence along each chromosome, genome partitions |
| `windowed-homeologs` | (opt-in) the homeology map and tracks along homeolog pairs: residual tetrasomy, exchange |
| `te` | (opt-in) repeat k-mers: the TE contrast between lineages and the subgenome-specific repeat test |
| `rediploidization` | fusions, lineage states, ancient pairing and residual tetrasomy per chromosome |
| `summary`, `report` | plain-language answers with their evidence; the HTML report |
| `panel` | cross-species tables from a directory of species results |
| `simulate` | simulated assemblies with a known answer (11 scenarios) |
| `check`, `cleanup` | what a run needs; delete a species' k-mer tables and other intermediates |

Every stage can be run on its own with the same flags, and skips work it has already done.
[docs/stages.md](docs/stages.md) says what each one does and costs, and the defaults.

## Output

Each species' directory holds one folder per stage, plus `summary.tsv`, `summary.md` and
`report.html`. The summary answers four questions, each with a confidence and the
evidence behind it:

| Question | Main evidence (files) |
|---|---|
| How many copies of each chromosome? | `matrix/ploidy_summary.tsv` |
| Auto- or allo-like? | copy divergence, ancestral pairs, partitions (`matrix/`, `homeologs/`, `structure/`) |
| Do repeats mark subgenomes? | `te_subgenomes/summary.tsv`, `subgenomes/te_marker_fraction_by_lineage.tsv` |
| Has rediploidization begun? | `rediploidization/rediploidization_by_chrom.tsv` |

Tables are TSV with a header line (the distance matrix is CSV); window coordinates are
1-based and inclusive.
[OUTPUTS.md](OUTPUTS.md) describes every file and column, with worked examples.

## Performance

| Species | k-mer stages on FastK | on mmkt | Speed-up |
|---|---|---|---|
| ddEmpNigr1 (crowberry, 4 copies) | 5,663 s | 457 s | 12x |
| SchCurv1 (a snow carp, 4 copies) | 15,899 s | 2,908 s | 5.5x |
| dmAdoAnnu1 | 102,207 s | 9,992 s | 10.2x |

These are the k-mer stages of the Python version (0.3.0) on FastK and on mmkt, the
counter the Rust version uses, run on one node with identical outputs. On one core the
Rust version's whole run took about as long as the Python version's on mmkt. Memory
scales with the longest chromosome, not the genome: in the Python version's panel runs
(8 threads), 13.7 GB for a 359 Mb chromosome, 26.5 GB for 875 Mb and 32.6 GB for
durum wheat's 842 Mb. Up to 0.4.0 the Rust version's outputs equalled the Python
version's file for file on 11 simulated genomes and six panel species
([dev/golden/](dev/golden/README.md)). The k-mer tables dominate disk use; `all --cleanup`
(or `ploidyspec cleanup`) deletes them and keeps every table and figure.

## Limitations

- Needs at least two haplotype-resolved, chromosome-scale assemblies of one individual.
- Two-copy genomes need duplicated chromosome sets or at least three homeolog pairs before
  structure and rediploidization are read.
- Exact k-mers see homeology only up to about 8-10% divergence, so old duplications (the
  salmonid one, for example) are mostly invisible to the homeology map.
- The TE readings need repeat content that differs between copies; many genomes have too
  little.
- Recent identity by descent between copies can mimic lineage splits; it is masked, but
  read regional splits with care.
- The figures need Python (`ploidyspec-plots`); every table is written without it.
- No Windows binaries.

## More

- **The guide:** [docs/guide/ploidyspec_guide.pdf](docs/guide/ploidyspec_guide.pdf) explains
  the background, every stage's algorithm, every output file and every diagnostic plot
  (drawn from simulated genomes). [docs/stages.md](docs/stages.md) and
  [OUTPUTS.md](OUTPUTS.md) are the short versions.
- **Tests:** `cargo test` runs the unit tests in seconds.
  `cargo test --release --test end_to_end -- --ignored --test-threads 1` simulates every
  scenario, runs the whole pipeline on each and checks it recovers the truth (about 3
  minutes on 4 cores).
- **Figures later:** `ploidyspec-plots --outdir DIR`, then `ploidyspec report --outdir DIR`.
  `PLOIDYSPEC_PLOTS` names another plotting command.
- **The panel PCA:** `ploidyspec-plots --panel DIR` after `ploidyspec panel`.

## Citation and related tools

- [mmkt](https://crates.io/crates/mmkt) counts the k-mers (FastK's table format) and
  scores repeat-k-mer enrichment; [mmft](https://crates.io/crates/mmft) reads the FASTAs.
- [FastK](https://github.com/thegenemyers/FASTK): the k-mer counter the first versions ran,
  whose table format ploidyspec keeps.
- [Mash](https://doi.org/10.1186/s13059-016-0997-x) (Ondov et al. 2016): the k-mer distance
  correction.
- Jaron and Cerca's [k-mer approach to separating subgenomes](https://github.com/KamilSJaron/k-mer-approaches-for-biodiversity-genomics/wiki/Separate-sub-genomes-of-an-allopolyploid):
  the method behind the TE markers.

## Licence

MIT; see [LICENSE](LICENSE).

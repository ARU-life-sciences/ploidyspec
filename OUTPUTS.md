# ploidyspec output reference

What every file means, how to read the numbers, and worked examples using
real output already on disk (`daGleHede1` — *Glechoma hederacea*, a known
allopolyploid — and the `lpTriTurg1_AB` durum wheat validation run, whose
A/B subgenomes are independently known ground truth). **Both of these are
confirmed allopolyploids**, not an auto/allo pair — `daGleHede1`'s
haplotype-copy distance (0.0099) is used below purely as a within-individual
heterozygosity reference point, not as an autopolyploid-like baseline. The
autopolyploid anchors are the snow carps (`SchCurv1`, `SchYoun1`; Xie et al.
2026) and `drLytSali1` (*Lythrum salicaria*), and the diploid anchor is
`ddMalSylv1` (*Malus sylvestris*). The worked numbers are from the
development panel; the TE-marker counts and fractions in the `subgenomes/`
section were measured with the pre-0.5.0 marker rule (see the note there).

## Directory layout

```
results/<species>/
  sequences.tsv, unplaced.tsv     prepare's output -- every stage below reads sequences.tsv
  matrix/                         whole-chromosome distance, ploidy, homologous-chromosome reports
  windowed/                       divergence along each copy against the other copies of the same chromosome
  homeologs/                      ancient (paleopolyploid) homeolog pairs and their windowed tracks
  subgenomes/                     fossil-TE marker output, windowed subgenome painting, auto/allo index
  te_subgenomes/                  subgenome-specific repeat test: call, clusters, painting
  te_subgenomes_blocks/           the same counted over homeology-map blocks only
  structure/                      diffuse genome-wide chromosome partitions, homeolog-pair synchrony
  rediploidization/               chromosome fusions, per-chromosome lineage structure and rediploidization state
```

Every stage reads `sequences.tsv` (and `unplaced.tsv` for the fusion test).
`matrix` needs the k-mer tables; `homeologs` needs `matrix`; `windowed` needs only
the k-mer tables; `structure` reads `homeologs/`; the `te` stage counts from
`chroms/` and reads `windowed/` for the `windowed_distance_cv` column and
`homeologs/` for the subgenome-repeat test; `rediploidization` reads all of these.

## `sequences.tsv` / `unplaced.tsv` (from `prepare`)

`sequences.tsv`: one row per chromosome-scale unit that made it into the
analysis — `unit_id` (e.g. `HAP1_chr01`), `hap`, `chrom`, `seq_id`, `length`,
`source`, `desc`, `numbering`. This is the master list every other stage
groups by `chrom` (to find haplotype copies of the same chromosome) or reads
directly. `numbering` is `names` when the chromosome number came from the
header, `auto` when ploidyspec assigned it (see README, "Naming your
chromosome-scale sequences"). With automatic numbering, one haplotype is
numbered by length and the others are matched to it in the matrix stage; a
sequence that matched nothing keeps a provisional number from 1001
(`HAP2_chr1001`).

`unplaced.tsv`: every sequence that got *excluded*, with why (`reason`:
`below-min-len`, `no-hap-match`, `no-chrom-match`, or with automatic numbering
`auto-not-chromosome-scale`: shorter than a tenth of the median length of the
haplotype's larger sequences). Read this first whenever
a species produces fewer units than you expected — it's almost always a
header-format/regex mismatch, not a bug.

## `matrix/` — whole-chromosome divergence, ploidy, homologous chromosomes

**`whole_chrom_distance_matrix.csv`**: the square all-vs-all distance
matrix, values are Mash-corrected divergence (see below), not raw k-mer
Jaccard. Feeds the heatmaps and `homeologs/`.

**`whole_chrom_pairs.tsv`**: long-form version, one row per pair, with the
full detail: `k_sweep`, `chosen_k` (the largest swept k that cleared the
noise floor for that pair — see `resolution_limited`), `jaccard_at_chosen_k`,
`containment_at_chosen_k`, `distance` (the Mash-corrected value, what's in
the matrix), `containment_p` (a secondary containment-based divergence
estimate, cross-check), `resolution_limited`, `k_consistency_spread`.

**How to read `distance`**: it's an estimated per-site substitution rate
(Mash correction, Ondov et al. 2016), *not* a bounded fraction — a bulk
`1-Jaccard` distance conflates k-mer-level and base-level divergence (one
substitution knocks out up to *k* neighboring k-mers), so raw Jaccard
overstates true divergence non-linearly. Real anchors from `daGleHede1`:

| Comparison | `distance` |
|---|---|
| True homolog pair (`HAP1_chr01` vs `HAP2_chr01`, same individual) | **0.0099** (~1%) |
| Ancient homeolog pair (`chr02` vs `chr03`, retained WGD duplicates) | **0.047** (~5%) |
| Unrelated chromosome pair (`HAP1_chr01` vs `HAP1_chr02`) | **0.11–0.13** (~11–13%) |

**`resolution_limited`**: `True` means no k in the sweep cleared the
chance-collision noise floor for that pair (see `src/mash.rs`) — the distance
value exists but is closer to noise than signal, treat it as a lower bound /
"beyond what this k-mer sweep can resolve," not a trustworthy number.

**`whole_chrom_multi_k.tsv`**: the full per-(pair, k) sweep behind
`distance` (taken from one k, `chosen_k`, not averaged over k) — every k's raw
jaccard/containment/distance and
whether *that specific k* was resolution-limited. This is what
`k_resolution_diagnostic.png` plots.

**`whole_chrom_distance_heatmap.png`**: clustered heatmap, color scale
calibrated to the matrix's own max value (not a fixed 0–1 — most real
comparisons land under 0.2, so a fixed scale looks washed out).
**`whole_chrom_distance_heatmap_contrast.png`**: the diagonal-masked,
2nd–98th-percentile-stretched variant (the Hi-C-style trick) — use this one
specifically to look for subgenome block structure in the *background*,
since the standard heatmap's dynamic range is dominated by the near-zero
true-homolog cells.

**`ploidy_summary.tsv`**: one row per chromosome number — `n_haplotype_copies`
(the ploidy level *for that chromosome*, e.g. 4 for a tetraploid) and
`haplotype_labels`. Worth checking even when you already "know" the
species' ploidy: `daGalBore1`'s manifest nominally listed 2 files, but
AUTO-detection recovered 4 real haplotype copies per chromosome from header
tags, matching *Galium boreale*'s known tetraploid cytology (2n=4x=44) —
this file is where that shows up per-chromosome.

**`chrom_label_corrections.tsv`**: every change the matrix stage made to
chromosome numbering, from the all-vs-all distances. `status`:
`corrected` (a unit decisively closer to another number of the reference
haplotype; swaps and longer cycles are applied together), `swapped` (the other side of a two-way swap whose evidence sits on one side:
moved when that costs it ≤ 5% and the pair's summed distance improves ≥ 1.5×,
as for `lpElePalu1` HAP2 chr11/chr12), `displaced` (a unit
with no allele under its own number, moved into the slot a cycle left free),
`extra_set` (see below), or `ambiguous` (not applied). `own_group_dist` /
`alt_group_dist` / `ratio` give the evidence; `new_hap` is set for
`extra_set` rows.

**Odd ploidy and haplotypes holding two sets.** A haplotype file can hold
more than one chromosome set under different numbers: `icStrMela3` (an AAB
triploid weevil) has A as chr1–10 and B as chr11–20 in HAP1, the other A in
HAP2. Numbers present in one haplotype only are taken as an extra set when at
least 3 of them, and at least half, match one shared number each (one-to-one,
1.3x closer than their median distance to the other numbers). They become a
new haplotype (`HAP1` → `HAP1B`) carrying the matched numbers, so every
chromosome has three copies. The summary reads a consistently odd extra set as
AAB-like rather than as a phasing problem, and flags odd copy numbers.

**`homologous_chromosomes.tsv`**: the same-chromosome-number subset of
`whole_chrom_pairs.tsv` — i.e. only the *true* haplotype/homologous pairs
(as opposed to `homeologs/homeolog_pairs.tsv`'s cross-chromosome-number
*ancestral* pairs), pulled into its own view so you don't have to filter the
full all-vs-all table to answer "what are chr01's copies and how different
are they."

**`k_resolution_diagnostic.png`**: per-pair distance-vs-k, red where a pair
falls below the noise floor at that k — the empirical answer to "how far
back can this k-mer sweep actually see."

## `windowed/` — divergence along the chromosome

For the panel in `results/`, git holds `windowed_all.tsv` and
`window_complexity.tsv` for each species. The per-chromosome
`windowed_chrNN.tsv` files repeat `windowed_all.tsv`'s rows and stay out of git,
as do the much larger windowed homeolog tables (`homeologs/windowed_*.tsv`).

**`windowed_chrNN.tsv`** (one per chromosome number) and **`windowed_all.tsv`**:
one row per window of one copy (`unit_a`, positions along *its own*
coordinates) against another copy (`unit_b`). Each window's k-mers are looked
up anywhere in `unit_b`'s whole chromosome (mmkt windows against `unit_b`'s
k-mer table, `--window-k`), so no alignment or shared coordinates are needed:
- `kmers_a`: valid k-mer positions in the window (assembly gaps excluded).
- `shared`: how many of them occur anywhere in `unit_b`.
- `containment` = `shared`/`kmers_a`; `distance` = -ln(`containment`)/k
  (plain containment distance, not the Mash correction of `matrix/`; 1.0 when
  nothing is shared).

Rows are directional: A→B and B→A are separate tracks along each copy.
Window distances run lower than `matrix/`'s whole-chromosome `distance`
(about 0.6x on `ddEmpNigr1`, because a window is matched against the whole
other copy), with the same ordering of pairs. Use them for shape along the
chromosome, and `matrix/` for calibrated divergence.

Before 2026-10-07 this stage compared windows at *equal coordinates* in every
copy (column `jaccard_distance`). That assumed collinear assemblies and fell
out of register after the first indel or gap larger than a window: a pair
0.004 apart over the whole chromosome read ~0.99 Jaccard distance in most
windows. Outputs with a `jaccard_distance` column are from that version and
should be re-run.

Memory: each thread holds the other copy's k-mer table (the stage logs an
estimated peak of about 14 bytes per bp of the longest chromosome per thread).

**`windowed_genome_overview.png`**: small-multiples of every chromosome's
track on one page, x-axis normalized to % of chromosome length so different
lengths are comparable.

**`windowed_chrNN_heatmap.png`** (one per chromosome) and
**`windowed_genome_overview_heatmap.png`**: the same per-window
`distance` data as a heatmap instead of a line plot — one row per
haplotype-copy pair, one column per window, color = distance (viridis,
2nd–98th percentile contrast-stretched, matching `matrix/`'s heatmaps). More
readable than the line-plot version once a chromosome has more than two or
three haplotype copies (line plots overlap into noise; a mosaic of
lighter/darker patches along one row is still legible) — the overview
version uses one shared color scale across every chromosome so patches are
comparable genome-wide, not just within one chromosome. A patchy row (short
stretches that break from an otherwise-uniform distance) is a candidate
partial-rediploidization or homeologous-exchange region for that pair.

## `homeologs/` — ancient (paleopolyploid) chromosome pairs

**Chromosome size.** Whole-chromosome k-mer distance depends on the two
chromosomes' sizes as well as their relatedness (correlation 0.8 with the size
difference in `dcCerAlpi1` and the diploid `ddMalSylv1`), so clustering sorted
chromosomes by size: `dcCerAlpi1`'s "two subgenomes" were large against small
chromosomes. Pairs are therefore tested on
`adjusted_distance`: the distance regressed on log(L_a) + log(L_b) and
|log L_a − log L_b| (reweighted to ignore outlying pairs), kept as residual
around the mean. The genome partition and pooling read the adjusted distances
too; `distance`, `mean_distance` and pair depths stay raw. After adjustment
`dcCerAlpi1` resolves into 18 pairs; the anchors keep theirs.

**Subgenomes.** The size regression alone also removed real subgenomes of
different size, and within-subgenome pairs that share their progenitor's
repeats can be closer than homeologs (`dmRanRepe1`: 0.064–0.068 within,
0.070–0.073 homeologs). The stage therefore cuts the raw number-to-number
distances into two groups and refits the size model with a same-set term;
if that term is ≥ 10 SD above 200 random splits of the same sizes (and the
smaller set holds ≥ 25% of the numbers), the cross-set pairs are tested on
distances with only the size terms removed. That result replaces the
genome-wide test when it finds more pairs. `dmRanRepe1`, `lpTriTurg1` and
`daInuConz1` go from 0 pairs to 8, 7 and 8.

**`subgenome_partition.tsv`**: `metric`/`value` rows. `pair_test` is
`cross_subgenome` or `genome` (which test produced `homeolog_pairs.tsv`);
`accepted` (yes/no), `z_score` (same-set effect against random splits),
`same_set_effect_sd`, `set_a`/`set_b` (comma-separated numbers),
`set_a_bp`/`set_b_bp`, `within_set_mean`, `cross_set_mean` and
`cross_set_homeolog_mean` (raw distances). In `cross_subgenome` mode the
homeology map scores each window only against the other set.

**`homeolog_pairs.tsv`**: candidate retained-duplicate chromosome pairs from
an ancestral whole-genome duplication. Every cross-chromosome-number pair's
*size-adjusted* distance is tested against the background of all such
distances: mean and SD, re-estimated up to three times after dropping pairs
more than 2 SD *below* the mean (only the low side is clipped), give a
one-sided lower-tail `z_score`; Benjamini-Hochberg FDR correction gives
`q_value` (threshold 0.05, `--fdr-alpha`). Pairs are then matched greedily 1:1
by distance (each chromosome gets at most one ancestral partner), and a pair is
accepted when q ≤ 0.05 and its distance is at least `--min-effect` (2%) below
the median pair distance. With an accepted subgenome partition
(`pair_test = cross_subgenome` in `subgenome_partition.tsv`), the cross-set
pairs are tested on set-adjusted distances and that result is kept when it
accepts more pairs. `mean_distance` is the *raw* distance (mean over all copy
combinations), not the adjusted value that was tested; that is in
`homeolog_candidates_ranked.tsv`.

**Read `z_score` alongside `p_value`/`q_value`, not instead of them**: once
`|z|` gets much past ~9, `p`/`q` underflow to exactly `0.0` in float64 and
stop conveying *how much* evidence there is — `z` stays finite. Real
example, `daGleHede1` (all 9 pairs land far past that point):

```
chrom_a  chrom_b  mean_distance  z_score   p_value  q_value
chr02    chr03    0.047344       -20.686   0        0
chr14    chr17    0.054208       -18.610   0        0
```

Both are "p≈0, definitely significant," but `-20.7` vs `-18.6` still tells
you `chr02`↔`chr03` sits further from the background than `chr14`↔`chr17` —
information the p/q columns alone can no longer show at this depth.

`n_haplotype_copy_pairs`, `resolution_limited`, `n_resolution_limited_of_total`:
same meaning as in `matrix/`, aggregated across every haplotype-copy
combination between the two chromosome numbers. If `resolution_limited` is
`True` here, the pairing's acceptance is resting on a distance estimate that
was itself below the noise floor — treat it as lower-confidence even if `q`
looks small.

**`homeolog_candidates_ranked.tsv`**: every cross-chromosome-number pair
tested, not just the FDR-accepted subset in `homeolog_pairs.tsv` — ranked by
ascending distance, each row carrying its own `z_score`/`p_value`/`q_value`
and an `accepted` flag. Exists because FDR correction gets more conservative
as chromosome count grows (more simultaneous tests), so a real, moderate
effect size can fail significance on a many-chromosome species for the same
reason a weak one would on a small species — check this file, not just
`homeolog_pairs.tsv`, before concluding "no ancient signal" for a species
with many chromosomes.

**`ploidy_ancestry_summary.tsv`**: one row per chromosome number, combining
the contemporary haplotype-copy count (from `matrix/ploidy_summary.tsv`)
with its accepted ancient partner (if any) — the two signals that otherwise
require cross-referencing `matrix/ploidy_summary.tsv` and
`homeolog_pairs.tsv` by hand. `distance_ratio` (homeolog-pair distance
divided by the mean of both chromosomes' own within-chromosome distance) is
a diagnostic, **not a classifier**: a ratio near 1 means the "ancient"
partner is actually about as close as a chromosome's own contemporary copy
— worth checking by hand whether that reflects a real biological signal
(e.g. a genuinely young/tetrasomic-like duplication, or genus-specific
chromosome fission/fusion biology) rather than assuming it means the same
thing a ratio in the hundreds does (deep, clearly-ancient divergence, as
seen in some species in this project's own panel).

**Fused-chromosome homeolog pairs — a real category, not automatically an
artifact**: a homeolog pair can come out significant because one
haplotype's copy of a chromosome isn't a clean single unit — it's a scaffold
containing another chromosome's sequence too, usually visible as roughly
double the length of that chromosome's other haplotype copies, paired with
that other chromosome being entirely *absent* from the same haplotype(s).
**This can be a genuine, biologically real chromosome fusion, not a
mislabeling bug — check before concluding either way.** Case in point,
`SchCurv1` (`chr19`↔`chr22`): `HAP3_chr19`/`HAP4_chr19` are ~69.5Mb versus
`HAP1_chr19`/`HAP2_chr19`'s ~38–40Mb (close to `chr19`+`chr22` combined),
`chr22` is missing entirely from `HAP3`/`HAP4`, and the windowed heatmap
shows the match to `chr22` confined to specific blocks within `HAP3`/`HAP4`
only. An earlier version of this note called this an assembly artifact to
be discarded — that was wrong. `Xie et al. 2026, Nature`
(doi:10.1038/s41586-026-10439-1) independently confirms, via synteny to an
outgroup, Hi-C, and meiotic FISH, that `chr19`+`chr22` is a real ancestral
**unbalanced chromosome fusion** shared across all snow carp genera:
only 2 of the 4 ancestral chromosome copies fuse, the fused pair then
pairs preferentially with itself at meiosis (bivalent) instead of the
original 4-way (tetravalent) pairing, and *that* is what triggers disomic
inheritance and ohnologue divergence at that locus — this is literally the
mechanism the paper's title describes. Under that model, a match **confined
to a block** rather than spread genome-wide is the *correct* signature for a
physically fused ohnologue pair, not evidence against it — only the
fused-in segment should match, and it should only match in the haplotype
copies that carry the fusion. Don't read "localized, not genome-wide" as an
automatic artifact flag; read the length/absence pattern first, and treat
"confined to a block" as consistent with a real fusion rather than
disqualifying one.

Before trusting *any* `homeolog_pairs.tsv` hit, still check whether either
chromosome's `n_haplotype_copies` is lower than its partner's (visible in
this same file) and whether the short haplotype(s) are anomalously long
relative to their siblings — that tells you whether you're looking at a
straightforward retained duplicate or a fusion-derived one, which changes
how you read `distance_ratio` (it now describes resolution *at the fused
locus specifically*, not the whole chromosome) but doesn't by itself mean
discard the pair. `ploidy_ancestry_summary.tsv` may carry a manually-added
`notes` column (present for `SchCurv1`) recording this kind of
investigated, per-pair verdict — it's not part of the automated schema, so
its absence elsewhere in the panel means "not yet checked," not "confirmed
clean."

**`windowed_chrAAxBB.tsv/.png`, `windowed_chrAAxBB_heatmap.png`,
`windowed_homeologs_all.tsv`, `windowed_homeologs_overview.png`,
`windowed_homeologs_overview_heatmap.png`**: same shape as `windowed/`'s
files (including the heatmap variants), but tracking divergence along the
*ancestral* pairing instead of true haplotype copies (each copy's windows
against the other chromosome number's copies).

**`windowed_homeolog_controls.tsv`**: the same comparison against an
*unrelated* chromosome (chromosome a of pair i against b of pair i+1; with
one pair, the first other number), tables only. The residual-tetrasomy test
uses it to discard windows that are close to every chromosome carrying a
shared repeat. Runs made before it existed can add it with
`windowed-homeologs --controls-only`. With several partners per chromosome
(from the homeology map) the control is a chromosome that is none of them.

### Homeology map — segmental homeology genome-wide

`windowed-homeologs` first maps homeology along every chromosome (skip with
`--no-homeology-map`; `--map-only` computes just the map). The map leaves out
k-mers occurring more than 3 times in a chromosome (`--map-max-count N`; 0 keeps
every k-mer): otherwise a repeat family spread through one progenitor makes that
progenitor's other chromosomes every window's runner-up and hides arm-level
partners -- the simulated `segmental_shared_te` scenario. On the panel the cap
took OncMaso1's duplicated fraction from 0.17 to 0.38, llColAutu1's from 0.46 to
0.79, and lpTriAest6 from 2 reciprocal blocks of 53 (176 Mb) to 182 of 219
(976 Mb); repeats stay in for every other stage, where they are signal. With the cap, a
window where fewer than 10% of k-mer positions are countable (a satellite or TE
array) is left out of the map rather than scored: such an array on two
chromosomes would otherwise read as a near-identical, LORe-like partner
(llColAutu1 chr29 x chr43). Whole-chromosome
pairs miss homeology that runs per arm or per block: after an old duplication
fusions and fissions reshuffle the karyotype, and a chromosome's arms can have
different homeologs (masu and Arctic charr pass only 5–6 whole-chromosome
pairs). Every window of every chromosome of one haplotype (the one with the
most chromosomes) is compared with every other chromosome of that haplotype,
position-free, at k=23 (at k=15 chance hits swamp old homeology: salmonid
homeolog windows 0.049 vs 0.057 unrelated). Distances are first corrected for
target size: a larger chromosome contains more of any window's k-mers, so in
the repeat-rich `ddHesMatr1` every window's "closest" chromosome was the
largest one, and in Arctic charr unmatched blocks pointed at its largest
chromosome. One slope of distance on log(target length), fitted genome-wide,
is removed (a per-target baseline would also absorb real homeology where many
chromosomes are related, as in _Lathraea_). Per window: the closest
chromosome, the median distance to all others, and z = (median − closest) /
(1.4826 MAD); homeolog-like when z ≥ 3. A **block** is a run of windows with
the same closest chromosome (gaps of up to 2 windows bridged), longer than the
95th percentile of the longest such run with the labels shuffled over the
genome, at least 6 windows and `--min-segment-bp`. Chromosome pairs whose
blocks add up to ≥ 2 Mb join the whole-chromosome pairs for the windowed
tracks, so residual tetrasomy and homeologous exchange are tested per block
pair.

The map runs only when the mapped haplotype has more than 3 chromosomes, and it
is the only stage that leaves out repeat k-mers (those occurring more than
`--map-max-count`, 3, times in a chromosome); every other stage keeps them.

Sensitivity: exact k-mer matching sees homeology up to roughly 8–10%
divergence. Glechoma (homeologs 0.042) has 78% of its genome in blocks; the
~90-My-old salmonid duplication only 6–10% (its least-diverged regions; 1 Mb
windows do no better). Unmapped means "no homeolog detected".

**`homeology_map.tsv`**: one row per window of the mapped haplotype —
`anchor`, `chrom`, `win_start`, `win_end`, `best`/`best_dist`,
`second`/`second_dist`, `median_dist`, `z`, `homeolog_like`.
(`windowed_homeology_map.tsv`, the raw all-against-all rows, is not tracked.)

**`homeolog_blocks.tsv`**: one row per block — `anchor`, `chrom`, `partner`,
`start`, `end`, `length`, `n_windows`, `median_dist`, `median_z`,
`position` (`whole`/`start`/`end`/`interior`), `reciprocal` (the partner has
a block back on this chromosome), `low_divergence`: `yes` for a LORe-like block (reciprocal,
0.25-0.6x the median reciprocal block distance, low in both directions of the pair,
at least six blocks), `near_allelic` below 0.25x (the residual-tetrasomy test's
territory: real residual tetrasomy, or repeats), else `no`. Only reciprocal blocks are read: homeology
runs both ways, repeats need not. In `daGleHede1` this leaves exactly its nine
known homeolog pairs (two short unmatched blocks onto chr16 at a third of the
homeolog distance drop out); in the diploid `ddMalSylv1` all seven blocks are
unmatched and the duplicated fraction is 0.

**`homeology_map_summary.tsv`**: `duplicated_frac` / `duplicated_bp` (share
of the genome in reciprocal blocks), `n_blocks`, `n_blocks_unmatched`,
`n_partner_pairs` / `partner_pairs`,
`multi_partner_chromosomes` / `multi_partner_list` (chromosomes with blocks on
two or more others: fusions, fissions or translocations since the
duplication), `block_dist_median`, `block_dist_cv` (length-weighted spread of
block divergence: blocks resolved at different times differ),
`n_lore_blocks` / `lore_bp` / `lore_frac` (share of the block span) /
`lore_terminal_frac` / `lore_pairs`, `n_near_allelic_blocks`: low-divergence (LORe-like) blocks,
regions that stopped recombining later than the rest. Salmonid delayed
rediploidization (Lien et al. 2016) is of this kind: less diverged than the other
homeologs but not near-allelic, so the residual-tetrasomy test does not call
it. A younger second duplication looks the same.
`null_run_windows`, `min_block_windows`.

**`homeology_map.png`**: each chromosome painted by the chromosome its blocks
lie on (grey: no homeolog detected).

## `subgenomes/` — differential fossil-TE markers (the resolver/phaser)

Written by the `te` stage (`ploidyspec te`, or `all --with-te`/`--full`; not run by
plain `all`). The painted windows need `te --paint` (`all --with-te-paint`), the most
expensive step, ~8 h for wheat's large chromosomes. Up to 0.4.0 these were the
`te-markers`, `te-markers-windowed` and `subgenome-report` stages, which read each
copy's k-mer counts from tables on disk (`ktabs_k13/`); since 0.5.0 the `te` stage
counts each copy in memory, capped at 32,767 as those tables were, and writes the
same files without the tables. Implements
the Jaron/Cerca method
(github.com/KamilSJaron/k-mer-approaches-for-biodiversity-genomics, linked
in `README.md`): isolates k-mers that are both **high-copy**
(repetitive/TE-like, count ≥ `--min-count`, default 100, in at least one copy) and
**differentially represented** (≥ `--min-ratio`, default 2x) between two
haplotype copies of the same chromosome — independent repeat-family
expansion in each parental lineage is a much more targeted allopolyploidy
signal than bulk divergence. Since 0.5.0 the difference is mmkt enrich's score on
the true counts, normalised by each copy's k-mer total: a marker has `|E| ≥
log2(--min-ratio)` with `E = log2((a+1)/N_a) - log2((b+1)/N_b)`
(`--marker-rule enrich`). Before 0.5.0 every count below `--min-count` read as 0
before the 2x test (`--marker-rule floor`, kept to reproduce those outputs), so a
k-mer at 150 in one copy and 99 in the other was a marker; 13-92% of a species'
markers were such floor artefacts, and dropping them cut the marker fraction between
homologous copies by about 40% while keeping most of it between homeologs
(`dev/te_marker_rules/`). The worked counts and fractions below were measured
with the floor rule, so under the default rule the values between homologous
copies run lower.

**`te_markers_<a>x<b>.tsv`**: every differential marker k-mer for that pair
— `kmer, count_a, count_b, assigned` (`a` or `b`, whichever side it's
enriched in).

**`te_markers_summary.tsv`**: per-pair counts — `n_markers_a`/`n_markers_b`
(differential markers favoring each side) and `n_highcopy_a`/`n_highcopy_b`
(*total* high-copy k-mers per side, markers included). This is where the
scale of the signal first becomes visible:

| | `n_markers_a` + `n_markers_b` (per chromosome) |
|---|---|
| `daGleHede1` haplotype copies (confirmed allopolyploid) | ~600–5,700 |
| Wheat's known A vs B subgenomes | ~330,000–605,000 |

That 100–1000x gap in raw counts is driven mostly by genome/repeat-content
size (wheat's genome and total repeat load dwarf `daGleHede1`'s), not
directly comparable across species — see `te_marker_fraction` below for the
size-normalized version, which tells a different story.

**`te_markers_windowed_<a>x<b>.tsv/.png`** (the phaser's output): each
haplotype copy's own windows, tiled and checked against *both* marker sets.
`assigned` is `a`/`b`/`ambiguous`/`none`. A haplotype's windows should mostly
match its *own* side (`HAP1`'s windows matching the `a`-side markers that
were themselves derived by comparing `HAP1` against `HAP2`) — a window that
instead matches the *other* side is a candidate homeologous-exchange or
introgression site, not noise. On wheat's known subgenomes this recovers
88–95% self-matching with near-zero cross-matching, visually a near-solid
two-color split across the whole chromosome — the strongest validation this
method has. On `daGleHede1` most windows are correctly `ambiguous` (most of
a genome isn't repeat-dense enough to carry a strong signal either way),
with real signal concentrated in specific repeat-rich regions.

**`auto_allo_index.tsv`**: `te_marker_fraction` =
`(n_markers_a + n_markers_b) / (n_highcopy_a + n_highcopy_b)`, bounded [0,1]
by construction (markers are a subset of high-copy k-mers) — "what fraction
of each haplotype's high-copy repeat content is subgenome-differential."
Near 0: nearly identical repeat content (autopolyploid-like). Near 1:
almost entirely non-overlapping (allopolyploid-like). Report and compare the
continuous value; don't treat any specific number as a verdict.

`daGleHede1`'s range (0.11–0.42 across its 18 chromosomes, mean ~0.22) and
wheat's (0.40–0.44) overlap on their high ends — consistent evidence the
metric picks up real allopolyploid signal in both, at different intensities
(plausibly different subgenome divergence times/degrees). The panel's first
confirmed autopolyploids, `SchCurv1`/`SchYoun1` (snow carp, Xie et al. 2026),
sit at genome-wide means of 0.209/0.223 — indistinguishable from
`daGleHede1` at that resolution. **This isn't a failure of the metric; it's
the wrong resolution to read it at.** See
`te_marker_fraction_by_lineage.tsv` below.

**`te_marker_fraction_by_lineage.tsv`**: for every chromosome with ≥3
haplotype copies, an automatic 2-way split of the copies by whole-chromosome
distance (`matrix/whole_chrom_distance_matrix.csv`, reused — no new k-mer
work), then `te_marker_fraction` averaged separately **within** each group
versus **across** them, and their contrast `split_contrast` = (cross − within) ÷
(cross + within + 0.02): 0 is no structure, and with fractions well above 0.02, 1/3 is
twice the markers across as within. The 0.02 keeps two fractions near 0, a split read
from a few hundred k-mers, from making a large contrast (on the panel, chromosomes at
0.000-0.006 had plain contrasts of 0.4-1.0). Before 0.5.0 the column was `split_ratio`
= cross ÷ within, which has no value when the within fraction is 0; the numbers in this
paragraph are those ratios, from the floor marker rule. Exists because a
flat, unweighted genome-wide mean can hide real structure in a genome that's
only *partly* resolved into two lineages — confirmed case: `SchCurv1`'s
`chr19` (the one confirmed ancestral chromosome fusion in that species) has
within-lineage fraction 0.11 but cross-lineage 0.59 (`split_ratio` 5.6),
buried inside a flat per-chromosome mean around 0.35 and invisible in the
genome-wide mean entirely. Every other chromosome in `SchCurv1` sits at
`split_ratio` 0.8–2.2, i.e. no comparable structure — except `chr17`
(`split_ratio` 3.2, and 1.9 independently in `SchYoun1`), which is *not*
one of the five known chromosome fusions. The paper documents a **second,
separate rediploidization mechanism** at exactly this chromosome — a
centromeric inversion producing a partial, short-arm-only disomic pattern
— which plausibly explains a real but weaker split_ratio than a full
fusion like `chr19`'s. Not independently confirmed here (would need the
same length/windowed-heatmap check as any homeolog hit — see the fused-
scaffold caveat above), but a strong, unprompted candidate worth checking
before assuming it's noise. The grouping (`group_a`/`group_b` columns) is a
simple farthest-pair-seeded 2-way split, not a rigorous clustering method —
treat `split_contrast` as a diagnostic, same as `distance_ratio` in
`homeologs/`, not a classifier: most chromosomes in most species will show
`split_contrast` near 0 (no real structure), and that's the expected, correct
result, not a bug.

**`flagged_units` column**: automatically marks units that look like an
incomplete/fragmented assembly rather than a real second lineage — a unit
whose sequence length *or* total high-copy k-mer count sits below 75% of a
*majority-agreed* baseline among its same-chromosome siblings (median of
whichever units mutually agree with each other; requires that agreeing set
to be a strict majority, not just the largest cluster — see `flag_low_content_units`
in `src/subgenome_report.rs`). The majority requirement matters: a real 2-vs-2
chromosome fusion also produces a length/high-copy outlier by a naive
median comparison (the group median gets pulled toward the longer, fused
side), but splits the group evenly — neither side is a majority — so it's
never mistaken for this. A real fusion or subgenome split doesn't reduce a
unit's own length or repeat content, only how much of it is shared with
specific other copies, so this is a genuinely different check from the
bipartition itself, computed independently and reported alongside it.
Confirmed case: `daBudDavi1`'s `chr05` split at 6.13× —
comparable in size to `SchCurv1`'s real `chr19` fusion signal — but as a
lopsided **1-vs-3** split (`HAP2` alone), not a clean 2-vs-2. `HAP2_chr05`
is 32% short (25.5Mb vs. siblings' 37–38Mb) and has a third of their
high-copy k-mer count, tracking its siblings normally (within 3–5%) on
every *other* chromosome — chromosome-specific, not a systemic assembly
problem with that haplotype. Every pair involving it is lopsided (~10,000+
markers favoring the other side, `HAP2` contributing 8–18 of its own),
exactly the `ddHypMacu1` pattern below. `flagged_units` catches this
automatically now: `chr05`'s row carries `HAP2_chr05` in that column. A
clean 2-vs-2 split with no flagged units (`SchCurv1`'s `chr19`, `chr17` in
both snow carps) is the shape a real signal takes; a lopsided split with a
flagged unit is the shape this specific artifact takes — but `flagged_units`
being empty doesn't guarantee the split is real, only that this one known
failure mode has been ruled out.

**`high_density_units` column**: a separate, more cautious check for a
different failure mode — a unit with *normal* length but anomalously high
repeat **density** (high-copy k-mers per bp, not raw count) relative to a
majority-agreed baseline among its siblings (>1.75× the baseline; see
`flag_high_density_units`). Density, not raw high-copy count, matters here:
a real chromosome fusion also elevates a unit's raw high-copy count (a
longer, fused sequence simply contains more total repeat content), which a
raw-count version of this check would wrongly flag — confirmed against
`SchCurv1`'s real `chr19` fusion, whose fused lineage has ~2.3–2.6× the raw
high-copy count of the unfused lineage but only ~1.35–1.4× the *density*,
roughly proportional to the length increase rather than a density anomaly,
and correctly unflagged. `chr17` (candidate, associated with a documented
centromeric-inversion rediploidization mechanism per Xie et al. 2026) sits
at ~1.4–1.6× density, also unflagged — deliberately: unlike missing
content, which is never real, elevated density *can* be genuine biology
(independent TE activity in a real second lineage is exactly what
`te_marker_fraction` exists to detect), so this column is a caution to go
check further, not a verdict the way `flagged_units` is closer to being.
Confirmed case: `ddHypMacu1`'s `chr06` (split_ratio 4.73 before 0.5.0, initially read as
a clean candidate since `flagged_units` — a length/raw-count check — didn't
catch it) has normal length but ~2× the density of its three
mutually-agreeing siblings, clearing the threshold. Corroborating evidence:
the same haplotype (`HAP1`) shows 1.9–5.1× elevated density on 3 other
chromosomes and 0.43× (deflated) on a fourth — scattered in both
directions, consistent with `HAP1` being independently confirmed as the
lower-quality assembly for this species (570 excluded scaffold fragments
below) rather than four coincidental real biological signals.

**Assembly-quality confound, now checked automatically (`flagged_units`
above), confirmed in two species**: a haplotype file that's more
fragmented/incomplete than its siblings can inflate `te_marker_fraction`
for every pair it's in, independent of any real biology — missing content
trivially looks like spurious "differential" content by construction.

**Why this specifically hits `HAP1`/`HAP2` and not `HAP3`/`HAP4`+ — a
curation-pipeline artifact, not necessarily a sequencing/assembly-quality
difference.** For any species with more than 2 haplotype copies (an
auto-tetraploid-style curated assembly), ToL's curation process only runs
the unlocalized-sequence placement step on the primary `HAP1`/`HAP2` pair.
Any additional haplotype file (`HAP3`, `HAP4`, …) is built only from
already-placed `SUPER` (chromosome-scale) scaffolds plus whatever
unlocalized sequences trivially came with them — it never goes through that
placement step. So `HAP3`/`HAP4`+ will *structurally* show near-zero
`unplaced.tsv` entries for any such species, by construction, not because
their underlying assembly is more complete or higher quality. Expect the
`HAP1`/`HAP2` vs. `HAP3`/`HAP4`+ asymmetry in `unplaced.tsv` fragment counts
as the *default* for every >2-haplotype species in the panel — it is not on
its own evidence of a problem, and shouldn't be read as one without checking
whether it actually correlates with an inflated `te_marker_fraction` (below).

Confirmed for `ddHypMacu1`: `unplaced.tsv` shows its `HAP1` file has 570
excluded scaffold fragments vs. 2-3 for `HAP3`/`HAP4`, and `HAP1`-involving
pairs average `te_marker_fraction` 0.598 vs. 0.291 for `HAP2`/`HAP3`/`HAP4`-only
pairs — almost double, so in this case the asymmetry *does* correlate with
real inflation (plausibly because content that never got placed into
`HAP1`'s chromosome-scale scaffolds is genuinely absent from what
the TE markers compare, not just an unplaced-file bookkeeping difference).
**Use 0.291, not the raw panel mean (0.445, which is `HAP1`-inflated), as
`ddHypMacu1`'s trustworthy value.** Confirmed a second time for
`daBudDavi1`'s `chr05`/`HAP2` (above, a 2-haplotype species — same failure
mode, different cause, since the HAP1/HAP2-curation explanation above
doesn't apply there). Checked panel-wide (comparing `unplaced.tsv` counts
across each species' source files) for the same correlation: `drAriEdul1`
also has a lopsided assembly (`HAP1`/`HAP2` far more fragmented than
`HAP3`/`HAP4`) but its `HAP1`/`HAP2`-involving pairs average *lower* (0.209)
than `HAP3`/`HAP4`-only pairs (0.270) — the structural asymmetry is present
(as expected for any >2-haplotype species) but doesn't correlate with
inflation here, so its reported value stands as-is. **The lesson: don't
skip the check just because the asymmetry itself is expected — always
verify whether it correlates with an actual `te_marker_fraction` difference
before deciding whether to correct for it.** Before trusting any
single-species `te_marker_fraction` headline number, check `unplaced.tsv`
for this asymmetry and, if present, verify (as done here) whether it
actually correlates with elevated fraction values before assuming
inflation.

`windowed_distance_cv` (coefficient of variation of the
`windowed/` track of `unit_a`'s windows against `unit_b`) is a secondary, corroborating
column — higher means more patchy/heterogeneous divergence along the
chromosome, consistent with (but not proof of) mosaic subgenome structure.

**`subgenome_windows_summary.tsv`**: per-unit window-assignment counts —
`n_self`/`n_other`/`n_ambiguous`/`n_none` and their percentages. The
directly readable version of "how much of this haplotype copy phases
cleanly as itself."

**`subgenome_anomalous_windows.tsv`**: every window where a haplotype's own
sequence matched the *other* side's markers — candidate
homeologous-exchange/introgression coordinates, ready to cross-reference
against `windowed/`'s divergence track or an assembly viewer.

## `te_subgenomes/` — subgenome-specific repeats (the TE call)

Written by the `te` stage after `subgenomes/` (`ploidyspec te`, `all --with-te`/`--full`;
`te-subgenomes` up to 0.4.0).
Asks whether the same repeat k-mers mark one group of copies across
chromosome numbers, as when progenitors with separate TE histories merged
(allo-like), rather than differing copy by copy (auto-like). Where it has run,
the summary's TE answer and the report read it instead of the pairwise
`subgenomes/` index; `rediploidization` still uses `subgenomes/` for its
`te_contrast` column.

Method: homeologous sets are all copies of a number joined with the copies of
its homeolog partners (`homeologs/homeolog_pairs.tsv`). A k-mer (k = 15) is
differential in a set when its copies split at the largest gap in density into
high (each >= 20 occurrences) and low (>= 10x lower: near-absence). Copies are
clustered (average linkage on phi over k-mers differential in >= 2 sets); a
k-mer is **consistent** when, in every set it splits, its high copies fall in
one cluster that holds none of its low copies. The null shuffles each k-mer's
calls among each set's copies, which keeps every per-set split and breaks the
linkage across sets. Windows are then painted by Poisson likelihood of their
marker counts under each cluster's rates. `te_subgenomes_blocks/` repeats the
count over homeology-map blocks only (no painting), which removes most of the
length difference between homeologs.

**`summary.tsv`**: one row per number of clusters tried (k = 2..4); `chosen`
marks the smallest k whose consistent fraction is >= 0.9 of the best.
`consistent_frac`, `null_mean`/`null_max`/`p` (`--null`, 1,000 shuffles; 200 in
the Python version, whose random numbers differ),
`cluster_sizes`, `clusters_follow_hap_files` (each cluster one haplotype file:
a phasing artefact warning), `chroms_agreeing_with_distance` (sets whose TE
split matches the split by whole-chromosome distance), the length check,
`haplotype_pairs_split` (haplotype pairs in different clusters / haplotype pairs;
see below), and `call`, decided in this order:

| call | when |
|---|---|
| `none` | consistent fraction < 0.15 (provisional: panel allo >= 0.17, auto <= 0.08) |
| `none_within_null` | not above the null maximum |
| `none_too_few_sets` | fewer than 5 sets can be checked against distance |
| `none_disagrees_with_distance` | the TE split matches distance on < 2/3 of them |
| `none_haplotype_incoherent` | > 25% of haplotype pairs (>= 5 pairs) in different clusters (`--hap-split-max`, `--min-hap-pairs`) |
| `none_length_confounded` | one cluster takes the shorter homeolog in >= 80% of split sets (median ratio >= 1.5), and the blocks-only run does not hold up (the blocks run needs the homeology map, `--with-windowed-homeologs` or `--full`; with `--with-te` alone a length-confounded call stays) |
| `subgenome_specific_repeats` | otherwise |

The haplotype guard: the two haplotypes of a chromosome come from one progenitor, so
real subgenome-specific repeats put them in the same cluster. A haplotype pair is two
copies from different haplotype files that are each other's nearest copy by
whole-chromosome distance. This does not depend on chromosome labels (bread wheat
numbers each haplotype by size); in an AAB genome it leaves the B copy out; in a
one-haplotype assembly there are no pairs. Only pairs inside sets of >= 2 chromosome
numbers count. A set holding one number and its two haplotypes has no homeolog to
compare with, so its copies' clusters carry no subgenome information (bread wheat's
seven unpaired chromosomes: 7/7 split, 0/14 in homeolog sets). On the panel the
whole-chromosome positives read 0-17% (17 species 0/n) and no whole-chromosome call
changes. Three blocks-only runs, where the signal is thinner, become
`none_haplotype_incoherent` (drSorDevo1 14/34, laPotNata1 9/24, laPotPerf1 8/26);
the whole-chromosome call reads the blocks run's score, not its call, so these do
not move it. In the panel
table and summary these bare pairs are listed as `no homeolog in set` and not counted
in `split_numbers`.

**`clusters.tsv`**: each copy's set and cluster (S1, S2, ...). **`windows.tsv`**:
500 kb windows per copy: marker counts per cluster, assigned cluster
(`ambiguous` under 5 nats, `none` without markers) and the log-likelihood
ratio. **`painting.png`**: those windows as one row per copy.
**`copies.tsv`**: per copy, the fraction of windows painted home and foreign.
**`foreign_segments.tsv`**: runs of >= 3 windows painted as another cluster
(candidate exchanges, or phasing/scaffolding switches; markers are learned
from the copies they paint, so this is not leave-one-out). **`rates.tsv`**:
marker density of each cluster's markers inside each cluster's copies (per Mb).
**`phi.tsv`**: the copy-by-copy correlation the clusters come from.
**`distance_agreement.tsv`**, **`length_check.tsv`**, **`per_set.tsv`**,
**`sets.tsv`**: diagnostics. (The Python version also cached the k-mer counts
in `counts_k15_h20.npz`; the Rust version writes no cache.)

## `rediploidization/` — fusions, lineage structure, rediploidization state

Pulls together the rediploidization evidence the other stages compute, plus one
new test (fusion detection), into one per-chromosome table. Run after `matrix`,
`homeologs` and `windowed`; uses the `te` stage's output when present. Only the
unplaced-scaffold fusion test does new k-mer work, and only for the handful of
unplaced sequences long enough to be whole chromosomes.

**`fusions.tsv`**: one row per scaffold with a fusion signal. Two kinds of
scaffold are tested:
- `placed_long_copy`: a placed copy at >= `--long-ratio` (1.4) x the median
  length of its same-chromosome siblings (e.g. `SchCurv1`'s 69.5 Mb `HAP3_chr19`
  vs 38-40 Mb siblings). Uses the matrix stage's shared-k-mer counts.
- `unplaced_scaffold`: a sequence in `unplaced.tsv` that matched no chromosome
  number but is at least the larger of `--orphan-min-frac` (0.5) x the median
  chromosome length and `--min-len`
  (e.g. `SchYoun1`'s `Sy_Chr04_15_M2`). New k-mer table, intersected with
  every placed copy. Results are cached in `orphan_containment.tsv`.

Confirmed fusions are profiled along the fused sequence (`fusion_profile.tsv`,
`fusion_profile_<scaffold>.png`): each window's distance to the closest unfused
copy of either component (`d_unfused`, labelled with that `component`) and to
the other fused copy of the same fusion (`d_fused`). `junction_mb` is the
boundary that best separates the components' windows (`junction_agreement` =
share of windows on the right side); `near_junction_div` and `arm_end_div` are
the median `d_unfused` in the inner and outer 20% of each arm, and
`junction_gradient` their ratio: above 1 means divergence is highest at the
fusion site (Xie et al. 2026); `fused_within_div` is the fused lineage's own
spread.

`containment` = fraction of a chromosome copy's k-mers found in the scaffold
(best copy per chromosome number). A chromosome counts as a component when its
containment is >= `--containment-z` (10) robust z-scores above the species'
background and >= 2x the background median. `SchCurv1`: chr22 in the fused chr19
copies = 0.44-0.45, background median 0.063, z ~ 48.

`sibling_excess` (placed long copies only): for each component, the share of the
long copy's own k-mers found in that chromosome, divided by the same share in its
least-enriched sibling copy. A component is kept only at >= `--sibling-excess`
(2.5). Normalising by each copy's own k-mer count means a fragmentary sibling
reads the same per-k-mer rate as a complete one. A fused copy carries the
partner and its unfused sibling doesn't: `SchCurv1` chr22 in `HAP3_chr19` =
3.4x. Ancient homeology is shared by every copy: `drMyrSpic1` `HAP1_chr13`,
"long" only because its sibling is a 15 Mb fragment, has its homeologs chr03 and
chr09 at 0.9x. `daPilAura1`'s long `HAP1_chr01` has chr06/chr07/chr14 at
0.6-1.9x. All of these were `candidate_partner_present` before this check.
Hits that fail it still appear in `sibling_excess` but not in `components`.

`lineage_divergence` = -ln(containment)/k: a Mash-style divergence between the
fused lineage and the unfused copies of each component. Use it to rank fusions
by age. `SchYoun1` gives chr19+22 ~0.053, chr04+15 / chr08+16 / chr20+23
~0.026-0.028, and chr11+14 ~0.015. That is the three-wave grouping and order of
Xie et al. 2026, oldest first, recovered without prior knowledge.

`status`:
- `fusion`: >= 2 component chromosomes, and every partner is missing from that
  haplotype (it was absorbed into this scaffold, not duplicated).
- `candidate_partner_present`: >= 2 components but the partner chromosome is
  still present in the same haplotype. This can be a translocation, a
  duplication, or (often, in two-haplotype assemblies where one haplotype is
  fragmented) a long copy that shares repeats or ancient homeology with several
  chromosomes. Not used as fusion evidence downstream.

**`rediploidization_by_chrom.tsv`**: one row per chromosome number.
- `n_copies`, `haps_missing`: copies placed under this number, and which
  haplotypes lack one. In a fusion these are the haplotypes carrying it.
- `fusion`: confirmed fusions involving this chromosome (`with chr22 in HAP3,HAP4`).
- `group_a`/`group_b`: the 2-way split of copies by whole-chromosome distance
  (same method as `te_marker_fraction_by_lineage.tsv`; >= 3 copies needed).
- `dist_split`: mean cross-group / mean within-group whole-chromosome distance.
  ~1 = no lineage structure. `SchCurv1` chr19 = 8.1, chr17 = 1.2, most
  chromosomes 1.0-1.1.
- `te_contrast`: the TE-marker `split_contrast` for the same chromosome, if the `te`
  stage ran (`te_split`, a ratio, before 0.5.0).
- `window_split_frac`, `split_extent`, `split_segments`: where along the
  chromosome the split holds. Read along each copy that has another copy in its
  own group: per window, mean distance to the other group's copies over mean
  distance to its own group's (from `windowed/`). Windows >= `--window-split`
  (1.25) count as split. Runs of split windows (one-window gaps bridged, >=
  `--min-segment-bp` 2 Mb) are segments; `split_extent` is `whole` (segments
  cover >= half the chromosome), `regional`, or `none`. A real lineage split is
  seen from every copy, so the reported reading is the median copy's
  (`window_split_frac` is the median over copies), and `split_segments` are on
  that copy's coordinates, prefixed with its haplotype (`HAP2:0.0-17.8Mb`).
  `ddEmpNigr1` chr03: `whole`, 92% of windows split.
- `split_extent_raw`, `window_covered`, `window_null_q95`: the windowed split is
  tested against a null before it counts. Window distances carry real noise, so
  a run of split windows at the 2 Mb minimum can appear by chance
  (`daBudDavi1`: single 2-3 Mb segments on chromosomes with a whole-chromosome
  split of ~1.0). The same scan is run for groupings of the copies that cut
  across the observed one (a balanced split against the other balanced splits;
  a one-copy split against the splits isolating each other copy). Their covered
  fractions, pooled over the genome, give the species' noise level.
  `split_extent` is `whole`/`regional` only when `window_covered` (fraction of
  the chromosome in split segments, median copy) exceeds both
  `window_null_q95` (that null's 95th percentile) and every crossing grouping of
  the same chromosome. Otherwise it is `none`; `split_extent_raw` keeps the
  untested reading. On the panel this removed 26 split calls in six species,
  all on short segments, and kept `SchCurv1` chr19 (0.89 vs null 0.07) and
  chr17 (0.24).
- `split_segments_ibd`, `ibd_window_frac`, `dist_split_ibd`, `te_contrast_ibd`: the identity-by-
  descent mask (`--ibd-ratio`, default 0.25; 0 = off). Recent IBD (selfing, a
  bottleneck) leaves two copies near-identical over megabases; their within-group
  distance goes to ~0 and cross/within soars with no divergence between the
  groups -- `ddLepDrab1` chr09, where HAP1-HAP2 and HAP3-HAP4 tracts overlap,
  read as a regional split (`partially_resolved`) and the split sat inside the
  IBD. A window where a copy is closer than `--ibd-ratio` x the genome's
  allelic level (median distance from each copy's window to its nearest other
  copy) to a copy of its own group has that within distance floored at the
  allelic level: the ratio then asks whether the other group is further than
  ordinary alleles, which real lineages are even when each is internally
  near-identical (`SchCurv1` chr19 keeps its whole-chromosome split).
  `split_segments_ibd` lists the segments the unfloored track called that the
  floor removes (reported, not counted); `ibd_window_frac` is the floored share
  of windows, averaged over copies (IBD between two of four copies leaves the
  median copy unfloored). `dist_split` is pulled up the same way, so
  `dist_split_ibd` scales it by (floored / unfloored windowed cross-within ratio;
  the two ratios agree within 0.97-1.23x where there is no IBD), capped by the
  floored windowed ratio itself (windows only partly inside a tract are not
  floored), and decides the distance-split evidence; the `resolved_lineages` bar
  keeps `dist_split`, as that call also needs the floored split along most of the
  chromosome. Copies identical by descent share their TE insertions too, so
  `te_contrast_ibd` recomputes the TE contrast with the within-lineage marker fraction
  scaled up by floored / unfloored within distance for the TE split's grouping, and
  decides the TE evidence. Both are blank, and the raw
  values decide, on chromosomes with no floored window. IBD tracts must be at
  least half `--min-segment-bp` long. Simulated in `autotetraploid_ibd`.
- `copy_state`: the reading for this chromosome number:
  - `fusion_lineages`: fused in some haplotypes, not others, which splits the
    copies into a fused and an unfused lineage (the snow carp mechanism, Xie et al. 2026).
  - `resolved_lineages`: balanced split, `dist_split` >= 2x threshold, and a
    whole-chromosome windowed split.
  - `partially_resolved`: >= 2 of {`dist_split` >= 1.25, `te_contrast` >= 1/3
    (`--te-contrast`; the ratio 2 before 0.5.0), windowed segment}.
  - `candidate`: exactly one of those.
  - `tetrasomic_like`: none. The copies are interchangeable, as expected under
    polysomic inheritance (or complete homogenization).
  - `one_divergent_copy`: the split isolates one copy from the rest
    (`outlier_hap` names it), on chromosome-wide evidence (distance split >=
    1.25 or TE contrast >= 1/3). A windowed segment alone does not count here: one
    of four copies carrying a divergent block in some region is ordinary
    haplotype structure in a polysomic genome (`drLytSali1`, tetrasomic by
    classical genetics, had 12/15 chromosomes in this state on regional
    segments alone; now 1/15). It has two readings, so check which:
    - One haplotype is odd on most chromosomes (`most_frequent_outlier_hap`):
      likely assembly quality, see the assembly-quality confound above
      (`ddHypMacu1` HAP1, 8/8).
    - The isolated copy changes haplotype between chromosomes, at a consistent
      magnitude: a genuinely divergent genome copy (AAAB-like; `daPilAura1`, one
      copy at split 1.3-1.7 on all 9 base chromosomes).

    With 3 copies every split is one-vs-two, so triploids land here by
    construction.

    Presence/absence differences count too. In simulations at 0.2% allelic
    divergence, giving every copy but one an 8-14% deletion made the complete
    copy the divergent one (split 1.1-1.4) and put a `regional` split over the
    missing region. A copy assembled less completely than its siblings can
    therefore read as divergent; compare lengths and `unplaced.tsv` before
    reading it as biology.
  - `not_assessable`: < 3 copies and no homeolog or partition partner to pool with.
- `state_basis`, `pooled_with`: what the state was read from:
  - `copies`: the chromosome's own >= 3 copies (all three lines of evidence).
  - `fusion`: a confirmed fusion.
  - `partition_pool`: as `homeolog_pool`, for species with no accepted homeolog
    pairs but a significant genome-wide bipartition from the `structure` stage
    (`structure/genome_partition.tsv`, k=2 row, z >= `--partition-z` (10), smaller
    group >= a quarter of the chromosomes). Each chromosome is pooled with its
    reciprocal best match in the other group (`pooled_with`); chromosomes without
    a reciprocal match stay `not_assessable`. `daInuConz1` (16/16, z=10.6),
    `dmRanRepe1` (16/16, z=10.9), `dcCerAlpi1` (32/36, z=18.9).
    **The evidence here is the partition test, not the pooled state.** Any two
    different chromosome numbers are far more distant than two alleles: pooling
    each chromosome of the diploid `ddMalSylv1` with its nearest other number
    gives `dist_split` 22-47, i.e. `resolved_lineages`. So `resolved_lineages`
    from either kind of pool means "the copies do not interchange across the two
    numbers"; it does not separate allopolyploidy from a long-diploidized
    autopolyploid, and with a partition pool it adds nothing beyond the
    partition's z. What pooling *can* show is the opposite case, a partner as
    close as the allele (`tetrasomic_like`, most of `lpElePalu1`).
  - `homeolog_pool`: the chromosome has < 3 copies (two-haplotype assemblies),
    so its copies were pooled with those of its FDR-accepted homeolog partner
    (`pooled_with`) and split as one group. A two-haplotype tetraploid has 2
    copies per number but 4 per homeolog pair. `group_a`/`group_b`/`dist_split`
    then describe the pooled group. Only whole-chromosome distance exists across
    different numbers, so the state is `resolved_lineages` (`dist_split` >= 2x
    threshold: the two numbers are separate lineages, e.g. every allo anchor,
    `daGleHede1` 3.2-4.6), `candidate` (1-2x), `tetrasomic_like` (< 1x: the
    homeolog is as close as the same-number copy, so the copies are
    interchangeable across numbers, e.g. most of `lpElePalu1`), or
    `one_divergent_copy`.
  - `none`: nothing to read it from.
- `ancient_partner`, `distance_ratio`, `ancient_state`: the FDR-accepted
  homeolog partner from `homeologs/` and its `distance_ratio`
  (`ploidy_ancestry_summary.tsv`). `ancient_state` is `paired`, `unpaired`, or
  `fusion_partner` when a detected fusion explains the pair (`SchCurv1`
  chr19<->chr22). Those pairs are fused chromosomes, not retained WGD duplicates.
- `residual_bp`, `residual_frac`, `residual_terminal_bp`, `residual_support`,
  `residual_segments`, `residual_controlled`: residual tetrasomy between this
  chromosome and its homeolog partner, from `residual_tetrasomy.tsv` (blank
  when windowed-homeologs did not run or the chromosome is unpaired).
  `residual_support` is how many copies of the pair's two numbers show a
  significant near-allelic run (more than half are needed); the bp and segments
  are the best-covered copy's, labelled `start`/`end` within 10% of a
  chromosome end, else `interior`. A pooled pair read as `resolved_lineages`
  that keeps residual tetrasomy becomes `partially_resolved`. A chromosome
  with several partners (homeology map blocks) sums its pairs:
  `residual_partners` lists them, `residual_support` is `chrNN:k/n` per
  partner and segments end in `~chrNN`.
- `exchange_bp`, `exchange_support`, `exchange_segments`: homeologous-exchange
  candidates -- stretches where a copy is closer to a homeolog copy than to its
  own chromosome's other copies (below half their distance, which is itself
  beyond `--residual-ratio` times the allelic level). The copy carries its
  homeolog's sequence there: a homeologous exchange, or a contig scaffolded on
  the wrong chromosome. Tested against a shuffle null of its own; no pair vote
  (an exchange is usually in one copy), `exchange_support` says how many.
  Since 22 October 2026 the own copies must show it from their side too: at
  least half as many windows far from the carrier, in runs of 3 or more, read
  from each own copy. Distances are read from one copy's windows, so a stretch
  missing from the other haplotype's assembly reads as divergence one way only
  (charr chr09, masu chr18); those go to `exchange_one_way_bp` in
  `residual_tetrasomy.tsv` instead.
- `block_partners`: the homeology map's partners for this chromosome with the
  bp of blocks on each.
- `lineage_switches`: copies that are one lineage's sequence along part of
  their length and another's along the rest, e.g.
  `HAP1:0.0-40.0Mb~HAP2;40.0-81.4Mb~HAP1B` (`icStrMela3` chr09: the A copy in
  HAP1 matches the other A to 40 Mb and the B copy after it, AAB reading ABB
  there). The exchange columns compare different chromosome numbers; this is
  the same event when subgenome copies share a number. Runs of one nearest copy
  must cover ≥ 10% of the chromosome; over each run the copy must be ≥ 2.5×
  closer to its neighbour than to the other run's neighbour, and that other
  copy must be ≥ 3× the genome's allelic level away (switches between allelic
  haplotypes in an autopolyploid are ordinary recombination). Homeologous
  exchange or a phasing switch between copies.

**`ibd_tracts.tsv`** (when the IBD mask is on): runs of windows where two copies
of a chromosome are near-identical (below the IBD cut), along `unit_a`, one
direction per pair, one-window gaps bridged, at least half `--min-segment-bp` long (1 Mb by default): `chrom`, `unit_a`,
`unit_b`, `start`, `end`, `length`, `n_windows`, `median_distance`. Summary
metrics: `ibd_cut`, `ibd_copy_frac` (share of all copies' windows with a
near-identical other copy), `ibd_tracts`, `ibd_masked_split_chromosomes` and
`_list` (chromosomes with a split segment the mask removed). On the panel
`ddLepDrab1` reads 11% of windows IBD, `drRosCani1` 42%, `ddHesMatr1` 35%.

**`residual_tetrasomy.tsv`**: one row per copy of a paired chromosome. A
window is *near-allelic* when its distance to the closest copy of the homeolog
partner is below `--residual-ratio` (default 3) times the chromosome's allelic
level, below `--residual-homeolog-frac` (default 0.25) of the species' median
homeolog distance, and not equally close to the control chromosome; the
copy's own homolog must be within the same cut (since 22 October 2026; before,
within 3 times the allelic level, which let windows where a homeolog was
closer than the copy's own allele through). The allelic level
(`allele_level`) is, per pair of copies, the lower of the two directions'
median window distance (sequence missing from one copy inflates only the
other's direction), the closest such copy, then the median over the
chromosome's copies, so a divergent subgenome copy does not inflate it. Runs
of near-allelic windows (gaps of one window bridged) count when they have more
near-allelic windows than the 95th percentile of the genome-wide longest run
with the same labels shuffled over all tracks, floored at `--residual-min-run`
(default 8) windows (`null_max_run`), and are at least `--min-segment-bp` long.
In the summary, residual tetrasomy that is >= 90% at chromosome ends is low
confidence: repeat families shared only by the two homeologs pass the control.
Columns: `chrom`, `partner`, `anchor`, `control`, `n_windows`,
`n_near_allelic`, `n_shared_with_control` (windows discarded because the
control was as close), `allele_level`, `longest_run`, `null_max_run`,
`segments`, `covered_bp`, `covered_frac`, `n_exchange`, `exchange_segments`,
`exchange_bp`, `exchange_reverse_windows` (the fewest far windows any own
copy shows back against this copy), `exchange_one_way_bp` (exchange segments
dropped because the own copies do not show them), `n_low_complexity`. One row
per copy and partner.

Low-complexity windows are read by neither test: a window whose sequence
compresses (zlib) to under 0.75 of the genome's median ratio is a satellite
array or repeat-dense, where position-free containment cannot tell shared
repeats from shared sequence (`daLatClan1` chr03/chr04 read 0.0005 apart over
29–40 Mb but align at 98–99% against 99.9–100% for the alleles). Homeologous centromeres share a satellite family, so the control does
not remove it: `daGleHede1`'s chr14/chr17 "residual" block (16–22 Mb) had
k-mer containment near 1 against both homeologs but alignment identity
94–96% and a compression ratio of 0.06–0.13 against 0.32 elsewhere. Ratios are
cached in `windowed/window_complexity.tsv`.

Why a pair vote: in a haplotype scaffolded onto the other
(`scaffold_by_reference.py`), a contig from a still-tetrasomic region aligns
equally well to both homeologs and can be placed on the wrong one. That shows
from the two copies it touches; real residual tetrasomy shows from all four.
Positions along a scaffolded haplotype are borrowed from the reference one, so
quote the unscaffolded haplotype's coordinates.

**`rediploidization_summary.tsv`**: genome-level counts.
- Chromosome numbers per `copy_state`; `n_distinct_fusions` (distinct
  chromosome combinations) and `n_fused_scaffolds` (one per haplotype carrying
  one: `SchCurv1` = 1 and 2).
- `partition_pool_z`: present when chromosomes were pooled across the genome
  partition; the z of the k=2 partition used.
- `most_frequent_outlier_hap`: one haplotype isolated on many chromosomes is a
  haplotype-level issue, not per-chromosome biology.
- Ancient-paired chromosome count, with the median and coefficient of variation
  of `distance_ratio`: tight and high = one synchronized, long-finished event;
  wide spread = pairs resolving at different times.
- `residual_tested_chromosomes`, `residual_chromosomes`, `residual_bp`,
  `residual_terminal_frac`, `residual_null_run_windows`, `residual_controlled`:
  the residual-tetrasomy test genome-wide (present when windowed-homeologs ran).
- `exchange_chromosomes`, `exchange_bp`, `exchange_list`: homeologous-exchange
  candidates genome-wide.
- `map_*`: the homeology map's summary (`homeologs/homeology_map_summary.tsv`):
  duplicated fraction, blocks, partner pairs, chromosomes with two or more
  partners, block-divergence median and CV.

**Caveats.** Every state is a descriptive reading of one individual's
assemblies, not a measurement of inheritance mode (that needs segregation
data). The thresholds are provisional, tuned on the snow carp anchors
(`SchCurv1`: chr19+22 fusion, chr17 regional split, the rest tetrasomic-like).
The thresholds are CLI flags; the residual-tetrasomy null's 200 permutations and
the seeds of every permutation null are fixed in the code, so runs are
reproducible. `ploidyspec simulate` genomes check the states end to end
(`tests/end_to_end.rs`).

## `structure/` — genome-wide partitions and pair synchrony

Read from `homeologs/` (no new k-mer work).

**`pair_synchrony.tsv`**: one row. `n_accepted_pairs`, `pair_depth_median` and
`pair_depth_cv` of the accepted homeolog pairs' `mean_distance`. One
whole-genome duplication diverges every pair to about the same depth (low CV,
`daGleHede1` 0.04); several events, or pairs resolving at different times,
spread them out.

**`genome_partition.tsv`**: every k at which the chromosome numbers factor into
k groups (average-linkage clustering of the chromosome-number distance matrix)
more than random partitions with the same group sizes, at |z| >= 2. The null is
500 permutations with a fixed per-species seed, so z-scores are reproducible
for a species. They differ by permutation noise (about ±1) from the numbers
quoted from the old panel-wide script, which shared one random stream across
species.

Retired 2026-10-07 (`inheritance_metrics.tsv`): `partition_consistency`, run
length / `flip_rate`, `mean_windowed_cv`, `distance_ratio_cv` and
`combined_allo_score`. `partition_consistency` and the windowed metrics were
driven by haplotype-labelling and window-registration artefacts
(INTERPRETATION.md, "Phase 2 hand-check: corrections"), and `distance_ratio_cv`
is confounded by tetrasomic homogenization. Their last panel values are in
`meta/archive/auto_allo_spectrum.tsv`.

## `ploidyspec panel` — cross-species tables

`ploidyspec panel --results results --outdir meta --categories meta/species_categories.tsv`
collects every species' outputs. Core tables:
- `panel_summary.tsv`: one row per species: chromosome numbers and modal copies
  per chromosome; median allele (same-number) and cross-number distance; accepted
  homeolog pairs and their synchrony; the k=2 and strongest genome partition z;
  distinct fusions; and the number of chromosomes in each rediploidization
  state.
- `genome_partition.tsv`: the `structure/` partitions stacked, computed in memory
  for species that haven't run the stage.
- `rediploidization_panel.tsv`: one row per species from
  `rediploidization_summary.tsv`.
- `te_subgenomes_panel.tsv`: one row per species with `te_subgenomes/` outputs: the
  whole-chromosome `call` and its scores, `excess_over_null` (consistent
  fraction minus null maximum), sets agreeing with distance, the blocks-only
  call (`n/a` where it restricted nothing: no set spans two numbers, or no
  homeology blocks), numbers whose copies fall in different clusters, the mean
  painted-foreign fraction and the cluster membership
  (`S1: chr01,chr04,... | S2: ...`; `chr20[HAP1]` when a number's copies split).

Supplementary (`supplementary/`):
- `te_markers_panel.tsv`: `te_contrast_median` (the within-genome contrast:
  median TE-marker `split_contrast` over chromosomes with >= 3 copies) and the
  absolute `te_marker_fraction_mean`, for reference only. A confirmed diploid
  (`ddMalSylv1`) reaches 0.25 per chromosome, above the allo anchor
  `daGleHede1`'s 0.22.
- `poly_space_features.tsv` / `poly_space_loadings.tsv` / `poly_space_pca.png`:
  an exploratory PCA over six numbers every genome with two or more copies
  has (allele distance, homeology-map duplicated fraction, paired fraction,
  best partition z, resolved and tetrasomic fractions). No imputation: a
  species missing a feature is listed as `excluded` (in practice the
  one-haplotype assemblies). No significant partition counts as z = 0, and a
  genome with nothing assessable as 0 resolved and 0 tetrasomic.

`ploidyspec panel` accepts `--categories` but does not use it: give it to
`ploidyspec-plots --panel`, which draws the PCA and colours it by category.

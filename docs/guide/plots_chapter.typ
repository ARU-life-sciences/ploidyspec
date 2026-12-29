// Reading the diagnostic plots -- included by ploidyspec_guide.typ
#import "guide_lib.typ": *

Every stage writes tables, and `ploidyspec-plots` draws the figures from them
(`ploidyspec all` calls it; `report.html` collects them). This chapter takes them
one at a time: what is drawn, how to read it, the patterns that matter, and the
traps. The examples are simulated genomes with a known answer (Chapter 9), drawn
by `docs/guide/make_figures.sh`: 10 Mb chromosomes of random sequence with
transposable-element families, eight per set. They are cleaner than real
assemblies, but every pattern sits where the scenario's truth table puts it.

== Conventions shared by every heatmap

- *Colour runs from yellow (close) to dark purple (far)* (matplotlib's
  `viridis_r`). Yellow always means "similar sequence".
- *The scale is stretched* to the 2nd–98th percentile of the values in that
  plot (stated in the title), so colours are comparable within a plot, not
  between plots. Read the colour bar: when the range is narrow, noise fills
  the whole colour scale (@fig-auto).
- *Light grey means no data*: a copy shorter than the others ends earlier, or
  a cell is masked on purpose (the diagonal of a contrast heatmap).
- *Distances are k-mer distances*, not alignment identity: roughly the
  per-base divergence where sequence is shared, but containment-based window
  distances saturate in repeat-dense sequence (Section 6.10).

== Whole-chromosome distance heatmap (`matrix/whole_chrom_distance_heatmap.png`)

*What it shows.* Every chromosome copy against every other, at the chosen k
(Section 5.2), clustered so that similar copies sit together.

#figure(image("fig/sim_allo_heatmap.png", width: 78%),
  caption: [Simulated allotetraploid (two haplotypes × 16 numbers: progenitor
  A as chr01–08, B as chr09–16). Yellow 2 × 2 squares on the diagonal: the two
  alleles of each chromosome (0.004). Green squares next to them: a homeolog
  pair, e.g. chr01 with chr09 (0.064). Everything else is purple: unrelated
  chromosomes (0.24–0.25).]) <fig-allo-heatmap>

*How to read it.* Look for the block sizes along the diagonal:
- *Yellow squares the size of the copy number* (2 × 2 with two haplotypes,
  4 × 4 with four): the copies of each chromosome. In a tetrasomic genome the
  4 × 4 block is uniformly yellow; in a genome with two lineages per chromosome
  it splits into two yellow 2 × 2 squares inside a lighter 4 × 4.
- *Green blocks pairing two numbers*: homeologs. If most numbers have one, the
  genome has duplicated sets (here all eight).
- *A copy whose row is lighter or darker than its siblings'*: one divergent
  copy (AAAB-like, or an odd haplotype).

*Traps.* A yellow cell far from the diagonal between two different numbers
means a numbering mismatch: check `chrom_label_corrections.tsv` (the matrix
stage fixes most). Chromosome size also shifts the background colour slightly
(Section 6.4), which is why the homeolog test uses adjusted distances.

== Contrast heatmap (`whole_chrom_distance_heatmap_contrast.png`)

The same matrix with the diagonal masked (white) and the colour stretched over
the remaining values. Masking the near-zero self cells lets the background use
the whole colour range, so faint structure among unrelated chromosomes, for
example two groups of chromosomes that share repeat families (the two
progenitors of an allopolyploid), becomes visible. Read it for *structure in the
background*, not for the copies themselves.

#figure(image("fig/sim_allo_contrast.png", width: 62%),
  caption: [The simulated allotetraploid, contrast version: the homeolog squares
  stand out against the background. Each progenitor's chromosomes share one TE
  family, so the background is slightly closer within A and within B (0.238)
  than across (0.248); @fig-allo-pairs shows the two levels.])

== k-resolution diagnostic (`matrix/k_resolution_diagnostic.png`)

*What it shows.* For every pair of copies (one grey line each), the corrected
distance at each k given with `--k` (default 15 and 23); points are red where
that k is below the chance-collision floor (Section 5.2).

#figure(image("fig/sim_allo_kres.png", width: 66%),
  caption: [The simulated allotetraploid at k = 15 and 23. Three bands: alleles
  (0.004), homeologs (0.062–0.064) and unrelated chromosomes (0.22–0.25). No
  point is red: both k are above the floor, and the matrix uses k = 23.])

*How to read it.* The distances should level off as k grows: the plateau is
the real divergence, and the matrix uses the largest usable k. Distinct bands
are the classes of comparison; a genome with homeologs has a middle band. Red
points at large k mean those pairs are beyond what k-mers can measure. Give a
wider sweep (`--k 11,15,19,23`) to see where short k-mers start to be shared by
chance.

== Homeolog candidates (`homeologs/homeolog_pairs.png`)

*What it shows.* Every pair of chromosome numbers, ranked by mean distance;
accepted homeolog pairs in red and labelled.

#figure(image("fig/sim_allo_pairs.png", width: 85%),
  caption: [The simulated allotetraploid: eight accepted pairs (red, 0.064–0.065)
  far below the background. The background has two steps: 56 pairs within one
  progenitor's set (0.238) and 56 across the sets (0.248).]) <fig-allo-pairs>

*How to read it.* A clean duplication shows a *gap* between a low cluster and
the rest. A gradual slope without a gap, with a few red points at its foot,
means weak evidence: read the z-scores in `homeolog_candidates_ranked.tsv`.
The plot shows raw distances; acceptance is tested on size-adjusted ones
(Section 6.4), so a red point can sit slightly above a blue one. Steps in the
background, as here, are the subgenomes' own repeats: when they are large, the
cross-subgenome test finds the pairs (Section 6.4).

== Reordered chromosome-number heatmap (`homeolog_pairs_reordered_heatmap.png`)

*What it shows.* Chromosome numbers (each averaged over its copies) clustered
by average linkage, accepted pairs outlined in red.

#figure(image("fig/sim_allo_reordered.png", width: 58%),
  caption: [The simulated allotetraploid: eight yellow 2 × 2 squares, each
  outlined, on a flat background: two sets of eight.])

*How to read it.* The square sizes give the number of sets: 2 × 2 for sets
of two (tetraploid on a two-haplotype assembly), 3 × 3 for three (a hexaploid
history). Larger blocks of moderate colour without outlines are diffuse group
structure (the genome partition, Section 6.7).

== Homeology map (`homeologs/homeology_map.png`)

*What it shows.* Each chromosome of the mapped haplotype as a bar, painted
along its length by the chromosome its homeolog block lies on (labels give the
partner number). Grey: no homeolog detected. Hatched and faded: a block
without a block back from the partner (not counted).

#figure(image("fig/sim_segmental_map.png", width: 100%),
  caption: [Simulated segmental homeology: an old duplication followed by a
  fusion. chr01 is painted by chr02 along its first 10 Mb and by chr03 along
  the rest: its two arms are homeologous to two different chromosomes. chr04–07
  are two whole pairs. In the simulated allotetraploid every chromosome is one
  colour, painted by its single partner over its whole length.])

*How to read it.* One colour per chromosome along most of its length: a
duplicated genome with intact chromosomes. Two or more colours on one
chromosome: its arms are duplicated on different chromosomes, i.e. fusions,
fissions or translocations since the duplication. Mostly grey: no detectable
duplication, or one too old for k-mers (Section 3.3). `map_duplicated_frac`
and `map_multi_partner_chromosomes` in `rediploidization_summary.tsv` give the
same picture as numbers.

== Windowed tracks along a chromosome (`windowed/windowed_chrNN.png`, `_heatmap.png`)

*What it shows.* Along each copy of one chromosome number, in 250 kb windows,
the distance to each other copy (position-free, Section 5.4). The line plot
draws one line per directed pair; the heatmap one row per directed pair
("HAP3 vs HAP1" = windows of HAP3 against the whole of HAP1).

#figure(image("fig/sim_redip_chr01_heatmap.png", width: 100%),
  caption: [Simulated rediploidized autotetraploid, chr01, split into two
  lineages along its whole length: HAP1 vs HAP2 and HAP3 vs HAP4 are yellow all
  along (0.004), every cross row (HAP1/HAP2 against HAP3/HAP4) is dark (0.022).
  The rows end at slightly different points (grey): every simulated haplotype
  but HAP1 carries a transposition and an inversion, so copies differ in
  length and order.]) <fig-redip-chr01>

#figure(image("fig/sim_redip_chr02.png", width: 92%),
  caption: [The same genome's chr02 as lines: split over its first 40% only
  (`partially_resolved`, regional). The cross pairs (0.022) sit far above the
  within-lineage pairs (0.004) up to 4–5 Mb, then join them. Where the split
  ends differs between rows because each row is in its own copy's
  coordinates.]) <fig-redip-chr02>

#figure(image("fig/sim_auto_chr04_heatmap.png", width: 100%),
  caption: [Simulated autotetraploid, chr04: four interchangeable copies. The
  colour scale spans only 0.0036–0.0041, so ordinary noise fills it: a
  speckle with no bands. This is what `tetrasomic_like` looks like.]) <fig-auto>

*How to read it.*
- *All rows similar and low*: interchangeable copies (tetrasomic-like).
- *Rows in two groups*, low within and high across, all along: two lineages
  (`resolved_lineages`, `fusion_lineages`).
- *Groups that appear only over part of the chromosome*: a regional split
  (`partially_resolved`).
- *One copy's rows dark everywhere*: one divergent copy.
- *A row that is low then high, while another goes high then low at the same
  point*: a copy changing lineage (a lineage switch, Section 6.9).

*Traps.* Isolated dark spikes in one row are usually sequence present in one
copy and missing from the other (gaps, unplaced contigs), not divergence.
Short scattered blocks in a polysomic genome are ordinary haplotype structure;
the tool only counts splits that beat a null (Section 6.9). Copies that share a
recent ancestor are near-identical along tracts, which hides a split there
(`ibd_tracts.tsv`, Section 6.9).

== Genome overview (`windowed/windowed_genome_overview*.png`)

Every chromosome's heatmap side by side on one shared colour scale, x axis in
Mb. Use it to find the chromosomes worth opening.

#figure(image("fig/sim_redip_overview.png", width: 90%),
  caption: [The simulated rediploidized genome. chr01: two lineages along its
  whole length. chr02: a split over its first half. chr03: HAP3 and HAP4 run to
  20 Mb because they carry chr04 fused on; beyond 10 Mb their windows have no
  counterpart in the unfused HAP1 and HAP2 copies (dark). chr04–06 have two
  rows only, because HAP3 and HAP4 hold them fused (chr05+chr06 on an unplaced
  scaffold). chr07 and chr08: uniformly close, tetrasomic-like.])

*How to read it.* Look for *banding*: rows that stay dark or light over long
stretches. Speckle is noise or ordinary polymorphism; bands are structure. A
number with fewer rows than the others has copies held elsewhere: fused, or
unplaced.

== Tracks between homeologs (`homeologs/windowed_chrAAxBB*.png`, overview)

The same plots for the copies of a homeolog pair: windows of each copy of one
number against each copy of the other. The level is the homeolog distance; a
stretch where it falls to the allelic level is a residual-tetrasomy or
exchange candidate (Section 6.10).

#figure(image("fig/sim_resid_tracks.png", width: 92%),
  caption: [Simulated residual tetrasomy, chr01 × chr09, every copy against
  every copy. Three zones: near 0 (0.001) over the first ~3 Mb, the satellite
  array every simulated chromosome starts with, a decoy the residual test
  leaves out; diverged homeologs (0.062) over the next ~4 Mb; and the allelic
  level (0.004) along the last 6 Mb, where the homeologs still behave as one
  pool (6.1 Mb of residual tetrasomy called on chr01, chr02, chr09 and chr10).
  The HAP2 rows are shifted by the rearrangement each simulated haplotype but
  HAP1 carries.]) <fig-resid>

*How to read it.* A drop seen from *all* copies of both numbers, in sequence
that is not repeat-dense, is residual tetrasomy (@fig-resid). A drop in one
copy only, while its own homolog stays far, is an exchange. A drop exactly
where the chromosome is repeat-rich, typically mid-chromosome or at the ends,
is most likely shared repeats such as a centromeric satellite: the tool
excludes those windows, but the plot still shows them. A flat track, as in the
simulated allotetraploid (0.059–0.062 along all of chr01 × chr09), is a pair
diverged to one depth throughout.

== TE paintings (`te_subgenomes/painting.png`, `subgenomes/te_markers_windowed_*.png`)

*What it shows.* The subgenome-repeat test (Section 6.8) paints each copy in
500 kb windows by the cluster whose repeat k-mers its window holds: one colour
per cluster (S1, S2, ...), grey where the likelihood ratio is under 5 nats
(ambiguous). One row per copy, grouped by chromosome number; the label gives
the cluster of the whole copy.

#figure(image("fig/sim_allo_painting.png", width: 100%),
  caption: [The simulated allotetraploid: chr01–08 painted S1 and chr09–16 S2
  along their whole length, each progenitor's own TE family. The two short S2
  patches on chr07 are windows where few markers fell.])

*How to read it.* Copies from different subgenomes should each be painted in
their own colour along long stretches: separate repeat histories. Copies of
one lineage share a colour. Runs of another cluster's colour inside a copy
(`foreign_segments.tsv`, at least three windows) point to exchange between
subgenomes, or to a repeat family that spread after the duplication. A genome
painted mostly grey has no subgenome-specific repeats, which is expected of an
autopolyploid and also of an old allopolyploid whose repeats have turned over.

With `--with-te-paint` a second, pairwise painting is drawn for each pair of
copies (`subgenomes/te_markers_windowed_*.png`): blue for the first copy's
markers, red for the second's, grey when both or neither dominate. It separates
copies window by window only where their repeats differ strongly; read it
together with `te_contrast`.

== Fusion profile (`rediploidization/fusion_profile_<scaffold>.png`)

*What it shows.* Along a fused chromosome, each window's distance to the
unfused copies of the component it belongs to (coloured by component), and to
the other fused copy (grey). The title gives the junction and the gradient
(Section 6.9).

#figure(image("fig/sim_redip_fusion.png", width: 100%),
  caption: [The simulated rediploidized genome, HAP3's chr03+chr04: the chr03
  part (blue) and the chr04 part (orange) meet at 11.0 Mb. Divergence from the
  unfused copies is 0.024 all along and the gradient is 1.0, because the
  simulator splits the fused lineage off at one moment along its whole length.
  The two fused copies (grey) stay 0.004 apart throughout.])

*How to read it.* A peak at the junction falling towards the ends:
recombination with the unfused copies stopped first next to the fusion and
divergence is spreading outwards (#tc(<Xie2026-aq>)). A flat profile, as in
the simulation: divergence the same along the whole fused chromosome, either a
young fusion or an old one whose divergence has already spread. The grey points
show the fused lineage's own diversity.

== Panel PCA (`meta/supplementary/poly_space_pca.png`)

*What it shows.* An exploratory principal component analysis of six numbers
per species (allelic distance, homeology-map duplicated fraction, paired
fraction, best partition z, resolved and tetrasomic fractions), each scaled to
unit variance; species missing any number are left out. Run
`ploidyspec panel --results DIR --outdir META`, then
`ploidyspec-plots --panel META` (`--categories` colours the points).

*How to read it.* Read the loadings before the positions: an axis that runs
from duplicated fraction, paired fraction and partition z to tetrasomic
fraction separates duplicated genomes from undivided or tetrasomic ones; one
loaded on resolved fraction against allelic distance separates genomes whose
chromosomes split into lineages from high-heterozygosity, tetrasomic ones. It
is a picture of where species sit relative to each other, not a classifier.

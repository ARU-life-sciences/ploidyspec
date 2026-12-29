// ploidyspec guide: the method, the tool, every output and diagnostic plot
// Build (from the repository root):
//   bash docs/guide/make_figures.sh     # only to redraw fig/sim_* from simulated genomes
//   typst compile --root . docs/guide/ploidyspec_guide.typ

#import "guide_lib.typ": *

#set document(title: "ploidyspec guide", author: "ploidyspec project")
#set page(
  paper: "a4",
  margin: (x: 2.2cm, top: 2.4cm, bottom: 2.4cm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(8pt, fill: grey)
      ploidyspec guide #h(1fr) ploidyspec 0.5.0 · December 2026
    ]
  },
  footer: context {
    if counter(page).get().first() > 1 [
      #set text(8pt, fill: grey)
      #h(1fr) #counter(page).display() #h(1fr)
    ]
  },
)
#set text(font: "Libertinus Serif", size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.62em, spacing: 1.0em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => {
  pagebreak(weak: true)
  v(0.6em)
  set text(17pt, fill: accent, weight: "bold")
  it
  v(0.4em)
}
#show heading.where(level: 2): it => {
  v(0.5em)
  set text(12.5pt, fill: accent)
  it
  v(0.15em)
}
#show heading.where(level: 3): it => {
  v(0.3em)
  set text(11pt, style: "italic")
  it
}
#show raw.where(block: false): it => box(fill: rgb("#f1f3f5"), inset: (x: 2pt), outset: (y: 2pt), radius: 2pt, text(size: 9pt, it))
#show raw.where(block: true): it => block(fill: rgb("#f7f8fa"), inset: 8pt, radius: 4pt, width: 100%, text(size: 8.5pt, it))
#show figure.caption: it => text(size: 9pt, it)
#set table(stroke: 0.4pt + rgb("#cbd5e0"), inset: 5pt, align: left)
#show table: set text(size: 8.8pt)
#show table: set par(justify: false)

// an algorithm box: numbered steps in a framed block
#let algo(title, body) = block(
  stroke: 0.6pt + accent, radius: 4pt, inset: 10pt, width: 100%, breakable: true,
  [#text(weight: "bold", fill: accent, size: 9.5pt)[Algorithm: #title] #v(-0.2em) #set text(size: 9.6pt); #body],
)
#let params(..rows) = table(
  columns: (1.6fr, 0.9fr, 3fr),
  table.header([*Parameter (flag)*], [*Default*], [*Why this value*]),
  ..rows,
)
#let stage(name, body) = box(
  fill: soft, stroke: 0.6pt + accent, radius: 4pt, inset: 6pt, width: 100%,
  [#text(weight: "bold", size: 9pt, fill: accent, name) \ #text(size: 8pt, body)],
)
#let arrow = align(center + horizon, text(14pt, fill: accent, sym.arrow.r))

// ---------------------------------------------------------------- title page
#v(3cm)
#text(30pt, weight: "bold", fill: accent)[ploidyspec]
#v(0.1cm)
#text(15pt)[Reading polyploidy, its origin and its return to diploidy \ from haplotype-resolved genome assemblies]
#v(0.8cm)
#line(length: 100%, stroke: 1pt + accent)
#v(0.5cm)
#text(11pt)[The method, the tool, and every output and diagnostic plot]
#v(2cm)
#grid(columns: (1fr, 1fr), gutter: 0.8cm,
  note(title: "What this is")[
    One place to understand the whole tool: why it exists (Chapters 1–3),
    how to run it (4), how each number is computed (5–6), what every output
    file and plot means (7–8), how it is tested (9), and how to interpret a
    result (10).
  ],
  note(title: "Status")[
    Reflects ploidyspec 0.5.0 (December 2026). The figures are drawn from
    genomes made by `ploidyspec simulate`, with a known answer
    (`docs/guide/make_figures.sh`).
  ],
)

#pagebreak()
#outline(title: [Contents], indent: auto, depth: 2)


// ================================================================ 1
= At a glance

Give ploidyspec the haplotype-resolved assembly of one individual (two or
more haplotype FASTA files, or one file with haplotypes named in the
headers) and it answers four questions, each with the evidence behind it and
a confidence:

#table(
  columns: (1.15fr, 2.3fr, 1.3fr),
  table.header([*Question*], [*How ploidyspec answers it*], [*Where*]),
  [*1. What is the ploidy?*],
  [Counts the haplotype copies of each chromosome (an extra chromosome set held
   in one file is split out), then looks for chromosome numbers that are
   themselves duplicated: homeolog pairs, genome partitions, and blocks of
   segmental homeology.],
  [Sections 6.3–6.7, 10],
  [*2. Auto-like or allo-like?*],
  [Whether the copies of each chromosome are interchangeable or fall into
   lineages that do not mix, consistently across chromosomes; for two-haplotype
   assemblies, through homeolog pairs and residual tetrasomy.],
  [Sections 6.9–6.11],
  [*3. What do the TE markers say?*],
  [Whether repeat (transposable element) k-mers private to one copy track the
   lineages: a within-genome contrast, not an absolute score.],
  [Sections 6.8, 8.11],
  [*4. Is there evidence of rediploidization?*],
  [Fusions between copies and the divergence spreading from them, chromosomes
   split into lineages along all or part of their length, residual tetrasomy,
   homeologous exchange and lineage switches, chromosomes rearranged since the
   duplication, and pairs or blocks diverged to different depths.],
  [Sections 6.9–6.11],
)

It does this from DNA sequence alone: no gene annotation, no reference
genome, no read data, no alignment. The core measurement is k-mer distance
between chromosome copies, whole and in windows. Section 2.7 compares this with
published methods.

#caution(title: "The one thing to remember")[
  Sequence from a single individual shows how its chromosome copies relate
  to each other today. It shows inheritance-like structure, not inheritance
  itself (that needs crosses or populations), and not origin. A long
  rediploidized autopolyploid can look exactly like an allopolyploid. The
  outputs are worded accordingly: "tetrasomic-like", "resolved lineages",
  "allo-like", never "is an autopolyploid".
]


= Background: why this question, why now

This chapter summarizes the literature the method rests on; Section 2.7 sets
ploidyspec beside the other methods. All works are listed in Appendix C.

== Polyploidy is common, and its categories are blurry

Whole-genome duplication (WGD) has happened again and again in the history
of plants and animals. Most lineages have been through several cycles of
duplication and diploidization, and all seed plants descend from polyploid
ancestors @Doyle2017-ii @Van-de-Peer2009-hf. Phylogenomic surveys keep finding
new WGDs; duplicate genes from them are lost roughly exponentially, with a
half-life of about 21.6 million years in angiosperms @Ren2018-pj @Qiao2019-wp.
Established WGDs may be rare successes among many failed polyploids, but they
coincide with radiations and novelty @Van-de-Peer2009-hf, and much basic
biology of polyploids is still open @Soltis2010-jk.

Polyploids are traditionally sorted into two kinds. *Autopolyploids* double a
genome within one species; their chromosome copies are near-identical and
pair freely at meiosis (*polysomic*, or *tetrasomic* in a tetraploid,
inheritance). *Allopolyploids* combine the genomes of two diverged species;
each chromosome has a preferred partner from its own parent (*disomic*
inheritance), and the two parental sets remain as *subgenomes*.
#tc(<Stebbins1947-ei>) already added a third class, the *segmental
allopolyploid*, whose parents were only partly diverged, so that some
chromosomes pair disomically and some polysomically.

The two kinds are defined in two incompatible ways. *Taxonomic* (mode-of-origin)
definitions ask whether one species or two contributed the genomes; *genetic*
or *cytological* definitions ask whether inheritance is polysomic or disomic
@Doyle2017-ii. The two often disagree. #tc(<Lv2024-yo>) found pure or
predominantly polysomic inheritance in 39 of 43 putative autopolyploids
(91%), but also in seven species that are taxonomically allopolyploid, with a
further five partly polysomic; inheritance can relabel species. Complex
polyploids with more than two contributing lineages, and introgression between
cytotypes, blur the picture further @Leal2024-va.

#tc(<Twyford2025-xy>) argue that the binary is better seen as a
*continuum*, or a multidimensional "poly-space", because the definitions
disagree and because genomes move through that space over time. Their Box 2
makes the point that matters most here: after duplication a genome undergoes
*diploidization* (or *rediploidization*), and a diploidized autopolyploid can
have diverged duplicate chromosomes "indistinguishable from those in a classic
allopolyploid". They suggest measurable axes to place genomes in poly-space:
heterozygosity, sequence divergence between duplicated sets, gene-level
divergence, and structural variation, ideally from haplotype-resolved genomes.
Phased genomes are what now make these questions answerable: which part of the
genome came from which lineage, and whether the lineages have mixed
@Thomas2026-kv. ploidyspec measures several of these axes directly
(Section 10.4).

== Meiosis decides what the sequence records

What a polyploid genome looks like after some time depends on how its
chromosomes pair. In a new polyploid, related chromosomes can form multivalents
or pair with any partner; stable polyploids usually evolve diploid-like,
bivalent pairing, under genetic control that is now partly known
@Grandont2013-or @Soares2021-rh. The transition from polysomic to disomic
inheritance need not wait for dedicated pairing genes: in simulations, drift
together with a threshold for pairing fidelity is enough, inversions and
reduced chiasma numbers help, and sub- or neofunctionalization speeds it up
@Le-Comber2010-au.

The transition is rarely genome-wide at once. In tetraploid rose, pairing is
*partially preferential*, differs between chromosomes, varies along chromosome
arms, and depends on the genotype @Bourke2017-hd. In apomictic _Brachiaria
decumbens_, homologs pair preferentially across the genome but one chromosome
segregates multisomically @Worthington2016-jx. The Adriatic sturgeon shows
tetrasomic segregation at 11 of 14 loci and disomic at three
@Dalle-Palle2022-vr, and an AABB banana shows both disomic and polysomic
inheritance cytologically @Jeridi2012-vy. Mixed inheritance within one genome
is therefore expected, not exceptional. For ploidyspec this is why every
reading is made per chromosome and per window.

Inheritance itself is measured from crosses, populations or cytology:
segregation in mapping populations @Bourke2017-hd @Bicknell2023-qk, allele
dosage in families @Delaval2024-dr, approximate Bayesian computation on
population samples @Roux2015-wy, and the population-genetic tools reviewed by
#tc(<Dufresne2014-rt>). One assembled individual cannot measure inheritance;
it records the sequence consequences of past pairing.

== Rediploidization: the time axis of the continuum

#tc(<Xie2026-aq>) caught rediploidization near its start (commentary in
#tc(<Xie2026-zb>)). Snow carps (Schizothoracinae) share one autotetraploid
origin. In _Schizopygopsis younghusbandi_ most of the 25 chromosome quartets
are still tetrasomic: their four copies are about equally similar
(Ks ≈ 0.01). But on ten chromosomes, two of the four copies have fused with
another chromosome (five fusions). On those chromosomes, fused copies pair
with fused copies and unfused with unfused, so the quartet has split into two
lineages that diverge. Divergence is highest at the fusion site and spreads
outwards along the arms, and the fusions happened in three "waves" of
different ages. A separate mechanism, a centromeric inversion, made the short
arm of chromosome 17 disomic while the long arm stayed tetrasomic. The authors
also note that downstream consequences of rediploidization, such as biased
gene loss and expression between the two lineages, mimic subgenome dominance
in allopolyploids.

At the other end of the time axis, salmonids show what a duplication about 80–95
million years old looks like. Their ancestor was autotetraploid, and
rediploidization was slow and regional @Lien2016-lf. About a quarter of each
salmonid genome rediploidized only after the lineages had split
(*lineage-specific ohnologue resolution*, LORe), more than 50 million years
after the WGD, so these regions have diverged less than the rest
@Robertson2017-ya. In Atlantic salmon the most similar duplicated regions
(above 90% sequence similarity, 25.6% of the anchored sequence) cluster in
seven pairs of chromosome arms, each a large collinear block that includes a
telomere @Lien2016-lf; in
resequencing data from charr, whitefish and salmon they are where deviant SNPs
concentrate @Dallaire2023-bn. The same pattern holds on deeper timescales:
across 74 teleost genomes some duplicated regions stayed tetraploid for more
than 60 million years after the teleost WGD, which points to an autopolyploid
origin @Parey2022-ic; and sturgeon and paddlefish share one WGD that was masked
for decades because the two lineages separated before rediploidization was half
done @Redmond2023-fm. Rediploidization also reshapes karyotypes: the
"pseudotriploid" _Cardamine cordifolia_ (2n = 24) is a diploidized tetraploid
whose chromosome number fell from 32 by terminal translocations
@Mandakova2016-ul, and the mangrove _Sonneratia_ rearranged its chromosomes
extensively after a whole-genome triplication @Feng2024-ew. Gene loss during
rediploidization proceeds mainly by DNA deletion rather than pseudogenization
@Crombez2025-iz, and allele loss is already measurable in a young
autotetraploid @Yu2023-rd; #tc(<Li2021-dp>) review the patterns in plants.

This is the pattern ploidyspec was built to read: per chromosome, and
along each chromosome, whether the copies still behave as one pool or have
separated.

== Homoeologous exchange blurs things from the other side

Allopolyploids do not stay neatly separated either. Homoeologous exchange (HE)
is recombination between chromosomes of different subgenomes
@Gaeta2010-va @Mason2020-mz @Deb2023-bo. HE can be reciprocal, or "with
replacement", where one subgenome's segment is overwritten by a copy of the
other's, homogenizing that region. It is common in young allopolyploids,
concentrated towards chromosome ends, often biased towards one subgenome, and
leaves a mosaic @Deb2023-bo. In a nascent wheat allotetraploid, HEs are biased
to low-copy, subtelomeric regions, behave like homologous recombination
hotspots, and often fall within genes @Zhang2020-ms. Repeated rounds of HE
with replacement act as a "polyploid ratchet" @Gaeta2010-va and produce
presence/absence variation @Hurgobin2018-nw; fixed exchanges can leave a
genome that looks partly auto- and partly allopolyploid, a modern route to
segmental allopolyploidy @Mason2020-mz. Segmental allopolyploid genomes have
been described in peanut @Leal-Bertioli2018-gp, sour cherry
@Wohner2023-pu and the decaploid _Thinopyrum ponticum_ @Deng2026-gt;
allotriploid AAB bananas carry frequent exchanges between A and B
@Xie2024-lk; and allopolyploid dodders show homoeologous recombination between
subgenomes @Segawa2025-tu. HE is not universal: three independent origins of
_Brachypodium hybridum_ show none @Mu2023-qq, and the young allopolyploid
_Arabidopsis suecica_ shows no "genome shock" but gradual adaptation of meiosis
@Burns2021-gz @Burns2024-md.

For ploidyspec this means an allopolyploid can show local blocks where one
homeolog carries the other's sequence. ploidyspec reads these as exchange
candidates and as lineage switches, and keeps them apart from residual
tetrasomy, where homeologs still pair in an old autopolyploid.

== Repeats and centromeres turn over fastest

The fastest-changing parts of a genome are repeats. Centromeric satellites have
diverged between the subgenomes of wheat @Su2019-kj; in _Brachypodium_,
centromeres turned over between homologous pairs from diploid to tetraploid
@Chen2024-qk; in cotton, centromeric repeats of the D progenitor invaded the A
subgenome after polyploidization @Yan2025-bz, and TE landscapes evolved
asymmetrically between subgenomes @Shi2026-ar. Repeats active in one
progenitor before the merger are therefore a subgenome label that survives
after unique sequence has diverged beyond alignment. This is the basis of
TE-signature subgenome phasing @Gordon2019-in @Session2023-vh @Jia2022-bo, and
subgenome-specific TE content is used to support allopolyploid origins in new
assemblies @Song2024-am @Robbins2026-qo @Nieuwenhuis2024-hf.

Two consequences for ploidyspec. Because each subgenome carries its own
repeats, a chromosome can be closer to the others of its own subgenome than to
its homeolog, and homeolog pairs then stand out only against the
cross-subgenome background (Section 6.4). And shared satellites masquerade as
near-identical sequence: a centromeric satellite inherited by two homeologs
reads as residual tetrasomy unless it is screened out (Section 6.10).

== Divergence records isolation, not duplication

A preprint by #tc(<Gaynor2026-rc>) (bioRxiv; not yet peer reviewed) makes
an argument that applies to any divergence-based method, including ours.
Using haplotype-phased polyploid assemblies, they find that synonymous
divergence (Ks) builds up only between gene copies that do not recombine.
Copies on chromosomes that pair at meiosis stay similar, whatever the
ploidy. Duplicate-gene divergence therefore detects meiotic isolation, or
divergence inherited from hybridizing parents, rather than genome
doubling as such. That is why tetrasomic autopolyploid copies stay close.
Simulations make the same point for Ks histograms: the peak can mark parental
divergence, the last migration between parents, or the ancestral coalescence,
and can be hidden at zero @Dunn2025-qy. Gene conversion between WGD duplicates
is highest just after polyploidization and declines with time @Qiao2019-wp.

ploidyspec's distances behave the same way, and we use this deliberately.
Low distance among all copies of a chromosome means the copies still mix.
Two clusters at a consistent depth mean two lineages have been isolated
from each other. Divergence alone cannot say whether the isolation came
from hybridization (allo) or evolved later (rediploidized auto). It also
explains a blind spot: an old autopolyploidy that stayed tetrasomic leaves
little divergence to find.

== Other ways to tell auto from allo, and how ploidyspec differs

- *Gene-loss balance (P-index; #tc(<Wang2019-zs>)).* After duplication, an
  allopolyploid tends to lose genes unequally between subgenomes (biased
  fractionation), and an autopolyploid equally. Wang et al. turn this into
  a 0–1 index from gene collinearity against an outgroup genome, with
  about 0.3 separating auto from allo. It needs gene annotation, synteny,
  and a suitable outgroup. Xie et al. found biased gene loss towards the
  fused copies in an autopolyploid, and #tc(<Parey2022-ic>) biased retention
  in the autopolyploid teleost WGD, so biased fractionation can also arise
  after rediploidization.
- *Duplicated BUSCOs and gene clusters.* #tc(<McHale2025-wt>) detect the
  ancient land snail and slug WGD from the proportion of duplicated BUSCO
  genes (16–21% in Stylommatophora versus 0.5–1.5% in other molluscs) and
  follow it in the patchwork retention of duplicated Hox clusters, mirroring
  vertebrates; #tc(<Farhat2023-fp>) infer a WGD in neogastropods from synteny,
  Hox duplication and Ks. These approaches suit old duplications whose copies
  have diverged beyond the reach of k-mer comparison.
- *Gene trees and ancestral karyotypes* (#tc(<Robertson2017-ya>);
  #tc(<Parey2022-ic>); #tc(<Redmond2023-fm>)) date when each duplicated region
  stopped recombining, across many species. They need annotated genomes of
  many related species.
- *k-mer spectra from reads* (GenomeScope 2.0 and Smudgeplot,
  #tc(<Ranallo-Benavidez2020-uv>); Tetmer, #tc(<Becher2020-go>)) estimate
  ploidy, heterozygosity and subgenome divergence without an assembly, but
  summarize the whole genome in one number. Tetmer showed tetraploid
  _Euphrasia_ to be allopolyploid with about 5% subgenome divergence
  @Becher2020-go; the same read-based profiling detects polyploidy across
  Microsporidia @Khalaf2024-xo. #tc(<Jenike2025-uu>) review k-mer methods for
  biodiversity genomics.
- *Subgenome phasing* assigns chromosomes of a known allopolyploid to
  subgenomes: by repeat signatures @Gordon2019-in @Session2023-vh, by
  subgenome-specific k-mers (SubPhaser, @Jia2022-bo, which fails on
  autopolyploids by design), or by differential divergence against related
  genomes (M3, @Lv2025-te). #tc(<Zhang2023-va>) benchmark these;
  #tc(<Session2024-sl>) reviews the field. They assume allopolyploidy and
  answer "which subgenome", not "auto or allo".
- *Allele dosage and segregation.* Gaynor et al. and Xie et al. use
  genotype classes (AAAB/ABBB versus AABB) or resequencing of many
  individuals to infer disomic versus polysomic inheritance directly.

ploidyspec sits between these. It uses chromosome-scale, haplotype-resolved
assemblies of one individual, as produced at scale by the Darwin Tree of
Life project, and reads structure chromosome by chromosome and along
chromosomes, without annotation. It complements gene-based methods rather
than replacing them.

== Haplotype-resolved assemblies make this possible

Polyploid genomes were long assembled as collapsed mosaics
@Kyriakidou2018-xv. Long reads, Hi-C and new phasing methods now separate
haplotypes in polyploids @Zhao2025-yc: a tetraploid potato with four
haplotypes, where about 50% of the genome turned out identical by descent and
about 20% structurally rearranged @Sun2022-tc; hexaploid sweet potato
@Yang2017-zi; the amphitriploid (AAABBB) gibel carp @Wang2022-am; AAB bananas
@Xie2024-lk; octoploid strawberry @Song2024-am; autopolyploid snow carps
@Xie2026-aq; a phased masu salmon @Wu2026-zm. The Earth BioGenome Project
aims to sequence all eukaryotes @Exposito-Alonso2020-qh and has set standards
for phased reference assemblies @Howe2026-nw. ploidyspec is designed for
exactly this stream of assemblies, and treats the assembly as part of the
measurement: reference-guided scaffolding @Alonge2019-fr can place a contig on
the wrong homeolog, which then reads as exchange or residual tetrasomy.

== What we are trying to achieve

=== The aim

Given a haplotype-resolved assembly, describe where the genome sits on two
axes:

+ *Origin-like structure:* do the chromosome copies form one interchangeable
  pool (auto-like), or separate lineages at a consistent depth across the
  genome (allo-like), or something in between?
+ *Rediploidization:* has a once-tetrasomic genome started to split into
  lineages, where, by what mechanism (fusion, inversion, gradual
  divergence), and how far has it gone?

The tool should run on any species without tuning, report evidence rather
than labels, and say when a question cannot be answered from the data.

=== Design principles

- *Reference-free and annotation-free.* Everything comes from k-mers of the
  assembled sequence, so a newly assembled species can be analysed the day
  its assembly is released.
- *Per chromosome, then per window.* Genome-wide summaries hide exactly the
  heterogeneity that rediploidization creates.
- *Descriptive states, not verdicts.* Each chromosome gets a state with the
  numbers that produced it.
- *Several independent lines of evidence.* Whole-chromosome distance,
  windowed distance, repeat markers, chromosome fusions and genome-wide
  partitions each fail differently, so agreement between them carries
  weight.
- *Validated on genomes with a known answer.* A simulator builds synthetic
  assemblies (diploid, auto, allo, rediploidizing, mislabelled) and an
  end-to-end test checks the whole pipeline against the truth.

// ================================================================ 4

= Auto, allo and rediploidization: what the data can show

== Two axes, not one label

A polyploid genome has two copies or more of a whole chromosome set. The
classical labels sort polyploids by *origin*: an *autopolyploid* duplicates one
genome, an *allopolyploid* joins two diverged genomes. They differ in what
happens at meiosis. Autopolyploid copies are interchangeable and pair at
random (*polysomic*, in a tetraploid *tetrasomic*, inheritance); allopolyploid
copies pair with their own parent's partner (*disomic* inheritance), so the
parental sets persist as *subgenomes*.

#tc(<Twyford2025-xy>) argue this is a continuum, and their key point for us is
that genomes move along it. After a duplication, an autopolyploid gradually
*rediploidizes*: chromosomes stop pairing at random, region by region, and the
copies diverge into two lineages that eventually look exactly like the
subgenomes of an allopolyploid. So ploidyspec reports two separate axes:

+ *Origin-like structure*: today, do the copies of each chromosome form one
  interchangeable pool, or separate lineages at a consistent depth?
+ *Rediploidization*: is there evidence of the transition from the first state
  to the second: where, by what mechanism, and how far it has gone?

== What each process leaves in the sequence

The table below is the conceptual core of the tool: every reading in
ploidyspec is one of these signatures.

#figure(
  table(
    columns: (1.25fr, 2.2fr, 1.5fr),
    table.header([*Process*], [*What it leaves in one individual's assembly*], [*Where ploidyspec sees it*]),
    [Recent autopolyploidy, still tetrasomic],
    [All copies of a chromosome about equally close; no lineage structure; repeat content shared.],
    [`copy_state = tetrasomic_like`; pooled pairs tetrasomic-like],

    [Allopolyploidy (two diverged parents)],
    [Copies fall into two groups at a consistent depth on every chromosome; each group carries its parent's repeat bursts.],
    [`resolved_lineages` throughout; homeolog pairs with low `pair_depth_cv`; TE split],

    [Rediploidization by fusion (snow carps)],
    [Some copies of a chromosome fused to another chromosome; fused and unfused copies form lineages; divergence highest at the fusion.],
    [`fusions.tsv` (`status = fusion`); `fusion_lineages`; `lineage_divergence`],

    [Rediploidization by inversion or gradual divergence],
    [A lineage split along part of a chromosome only.],
    [`partially_resolved` with `split_extent = regional`],

    [Residual tetrasomy (salmonids)],
    [In an old, mostly rediploidized duplication, a few regions where homeologs still pair and stay as close as alleles.],
    [`residual_*` columns; `residual_tetrasomy.tsv`],

    [Homeologous exchange (allopolyploids)],
    [One copy carries its homeolog's sequence over a stretch: closer there to the homeolog than to its own homolog.],
    [`exchange_*` columns],

    [Karyotype change since the duplication],
    [A chromosome whose arms are duplicated on two different chromosomes.],
    [homeology map: `multi_partner_list`],

    [Asynchronous resolution],
    [Homeolog pairs or blocks diverged to different depths.],
    [`pair_depth_cv`; `block_dist_cv`],

    [Delayed (LORe-like) rediploidization],
    [Homeolog blocks far less diverged than the rest but not near-allelic: arms that stopped recombining late (salmonid LORe).],
    [homeology map: `n_lore_blocks`, `lore_bp`, `lore_pairs`; block `low_divergence`],

    [An extra divergent set (AAB, AAAB)],
    [One copy of every chromosome stands apart from the others.],
    [`one_divergent_copy`; extra-set split (Section 6.3)],
  ),
  caption: [Processes, their signatures, and the outputs that read them.],
)

== What one individual cannot tell you

Four limits shape every answer the tool gives.

+ *A rediploidized autopolyploid looks allopolyploid.* Once the lineages have
  separated everywhere, nothing in today's sequence records whether they
  started as one genome or two. ploidyspec says "allo-like" and adds that a
  long-rediploidized autopolyploid looks the same. Only leftovers of the
  transition (residual tetrasomy, fusions, a mix of states) point to an
  autopolyploid origin.
+ *Divergence records isolation, not duplication* @Gaynor2026-rc:
  copies that still recombine stay similar. A tetrasomic autopolyploid leaves
  little to see beyond equal distances. A pair of number sets that is *not*
  detected is therefore one of two opposite things: copies so similar they
  still recombine (then they show as near-identical copies, not as missing
  pairs), or copies diverged beyond k-mer reach.
+ *Exchange and residual tetrasomy are mirror images.* Both make homeologs
  locally near-identical. The difference is which copies agree: in residual
  tetrasomy all copies are close to each other; in an exchange one copy carries
  its homeolog's sequence and is far from its own homolog. ploidyspec now
  tests both (Section 6.10) because the first version confused them.
+ *k-mers see homeology only up to about 8–10% divergence.* Homeologs a few
  percent apart are mapped along most of their length. Towards 8–10% the window
  map loses them first, while the whole-chromosome test, which pools every
  k-mer of both chromosomes, can still find the pair; in a genome made mostly
  of fast-turning-over transposons it may find it only against the
  cross-subgenome background. Older duplications fade below detection.
  "Not detected" never means "not there".

#caution(title: "Assembly artefacts look like biology")[
  Missing sequence reads as divergence; a contig placed on the wrong homeolog
  reads as exchange or residual tetrasomy; one haplotype file numbering its
  chromosomes differently reads as a broken genome. Much of this guide's
  algorithmic detail is about guarding against these.
]

== How the four answers are built

#figure(
  table(
    columns: (1fr, 2.6fr),
    table.header([*Question*], [*Built from*]),
    [Ploidy], [copies per number (assembly) × duplicated sets (homeolog pairs, genome partition, or homeology map), with odd copy numbers flagged],
    [Origin-like structure], [per-chromosome states; for two-copy genomes the pooled homeolog pairs, residual tetrasomy (≥ 2 pairs) and the partition; one-copy-apart patterns],
    [TE markers], [the within-genome contrast `te_contrast`, or the subgenome-repeat call, never the absolute fraction],
    [Rediploidization], [fusions; mixtures of states; regional splits; residual tetrasomy; exchange; rearrangements and block-divergence spread from the map; pair synchrony],
  ),
  caption: [Section 6.11 gives the full decision logic.],
)

// ================================================================ 3

= Running ploidyspec

== Input

ploidyspec needs, for one individual, every haplotype at chromosome scale,
described by a *manifest*: a two-column table of FASTA path and haplotype
label.

```
# fasta_path                         hap_label
data/sp/sp.hap1.1.primary.fa.gz      HAP1
data/sp/sp.hap2.1.primary.fa.gz      HAP2
```

Use `AUTO` instead of a label when one file holds several haplotypes named
in the headers. Each chromosome-scale sequence (default ≥ 1 Mb) needs a
chromosome number, read from the header: `chromosome: 4` in the
description, or `SUPER_4` in the name. Other naming schemes are handled with
`--chrom-regex`/`--hap-regex`. Shorter or unnumbered sequences are listed in
`unplaced.tsv`, and the large ones are still tested as possible fused
chromosomes.

#note(title: "What counts as 'a copy'")[
  ploidyspec counts what the assembly contains. A tetraploid can be
  assembled as four haplotypes (four copies of each chromosome number) or as
  two haplotypes in which each base chromosome appears under two numbers
  (two copies each, arranged in homeolog pairs). Both are handled, and the
  answers to the four questions take the layout into account.
]

== Installing and running

```
cargo install ploidyspec          # or a release binary (GitHub releases page)
pip install ./plots               # the figures (ploidyspec-plots), from a clone
ploidyspec check                  # can the figures be drawn?
ploidyspec all --manifest manifests/sp.tsv --outdir results/sp --threads 8
ploidyspec all ... --full         # adds windowed-homeologs and te
ploidyspec panel --results results --outdir meta                 # many species
```

`ploidyspec` reads the FASTAs and counts k-mers itself (with mmkt) and needs
nothing else at run time; `ploidyspec-plots` needs Python with numpy and
matplotlib. Every stage can be run on its own, and each skips work already
done, so an interrupted run resumes. `report.html` in the output directory
collects tables and plots from whatever has run.

*Resources.* Memory scales with the longest chromosome, not with genome size;
the README's Performance section gives measured times. The simulated genomes
of Chapter 8 (160–320 Mb in 10 Mb chromosomes) took 3–7 minutes each on 4
threads with `--full`, at most 1.7 GB. k-mer tables dominate disk use;
`--cleanup` removes them and keeps every result.

== The pipeline

#figure(
  grid(
    columns: (1fr, auto, 1fr, auto, 1fr, auto, 1fr),
    gutter: 4pt,
    stage("1 prepare")[manifest → chromosome copies (units); naming or automatic numbering],
    arrow,
    stage("2 kmers")[k-mer table per unit at each k (mmkt)],
    arrow,
    stage("3 matrix")[all-vs-all distances; renumbering and extra-set check],
    arrow,
    stage("4 homeologs")[whole-chromosome homeolog pairs (FDR)],
  ) + v(6pt) + grid(
    columns: (1fr, auto, 1fr, auto, 1fr, auto, 1fr),
    gutter: 4pt,
    stage("5 windowed")[distance along each copy vs its same-number copies],
    arrow,
    stage("6 windowed-homeologs")[homeology map (blocks) → tracks between homeolog copies + controls],
    arrow,
    stage("7 structure")[genome partitions; pair synchrony],
    arrow,
    stage("8 rediploidization")[fusions, lineage states, residual tetrasomy, exchange],
  ) + v(6pt) + grid(
    columns: (1fr, auto, 1fr, 1fr),
    gutter: 4pt,
    stage("9 summary, 10 report")[four answers with confidence and evidence; HTML page],
    arrow,
    stage("optional: te")[repeat k-mers private to one copy or subgenome],
    stage("many species: panel")[cross-species tables],
  ),
  caption: [`ploidyspec all` runs these in order. Stage 6 runs with
  `--with-windowed-homeologs` (recommended), te with
  `--with-te`; `--full` turns on both. Each stage reads only files written by earlier stages,
  so any stage can be re-run on its own.],
)

== Vocabulary used throughout

/ Unit: one assembled copy of one chromosome, named `HAP2_chr05`: haplotype `HAP2`, chromosome number 5.
/ Copies: the units sharing a chromosome number. Their count is set by the assembly, not inferred.
/ Same-number (allelic) distance: distance between copies of one chromosome number. In a diploid this is heterozygosity.
/ Homeologs: different chromosome numbers that descend from one ancestral chromosome through a duplication.
/ Duplicated sets: chromosome numbers that fall into groups of homeologs (pairs, triples) across most of the genome.
/ Pooling: reading a chromosome together with its homeolog partner when each number has only two copies.
/ State: the per-chromosome reading (`tetrasomic_like`, `resolved_lineages`, ...), Section 6.9.
/ Block: a stretch of a chromosome whose closest other chromosome is consistently the same one (Section 6.6).


= Measurement primitives

Every number in ploidyspec comes from comparing sets of k-mers (words of k
bases). There is no alignment, no annotation and no reference genome.

== k-mer tables

mmkt counts every canonical k-mer of a sequence (a k-mer and its reverse
complement count as one) into a sorted table, in FastK's table format. `kmers`
builds one table per unit and per k. The matrix stage counts the k-mers every
pair of tables shares in one pass over all of them (`mmkt shared`); the
windowed stages look up each window's k-mers in other copies' tables
(`mmkt windows`, below). All of it runs inside the `ploidyspec` binary.

== Whole-chromosome distance: Mash with a noise floor

#algo("pairwise distance between two units A and B")[
  + For each k in the sweep (default 15 and 23): $n_A$, $n_B$ = distinct k-mers;
    $s$ = shared k-mers; Jaccard $J = s \/ (n_A + n_B - s)$.
  + Mash distance $d = -1/k ln(2J \/ (1 + J))$, the per-base substitution rate
    under which a k-mer survives with probability $(1-d)^k$ @Ondov2016-jo.
  + Chance floor: two unrelated sequences share $E = n_A n_B \/ (4^k \/ 2)$
    k-mers by chance. Resolution $z = (s - E) \/ sqrt(E)$; k is usable if $z ≥ 5$.
  + Report $d$ at the *largest usable k* (most specific). If no k is usable,
    the pair is `resolution_limited` and reported without a distance.
]
On chromosome-scale sequences k = 23 is usable for practically every pair,
so k = 23 is the working scale. Typical values: alleles 0.0001–0.04,
homeologs 0.04–0.10, unrelated chromosomes 0.07–0.16.

== Window distance: containment

For a window W of one copy and a whole other copy B, containment
$c$ = fraction of W's k-mer *positions* whose k-mer occurs anywhere in B, and
$d = -ln(c) \/ k$ (1.0 if nothing is shared). Containment is asymmetric and
position-free: it asks whether W's sequence exists anywhere in B, not at the
same coordinate.

== Position-free windows

#algo("windowed track of copy A against copy B")[
  + Tile A along its own coordinates in windows (default 250 kb, step =
    window).
  + In one pass over A (`mmkt windows`), look up each window's k-mer positions
    in A's *own* table, which gives the valid positions (Ns and gaps drop out of
    the denominator instead of reading as divergence), and in the table of
    every copy A is compared with.
  + Per window and copy: $c$ = present / valid; $d = -ln(c) \/ k$.
]
This replaced comparing windows at equal coordinates, which fell out of
register after the first indel larger than a window.

== Statistical tools used repeatedly

- *Robust z*: (value − median) / (1.4826 × MAD), with the MAD floored. Used for
  fusion containment and homeology-map windows; resistant to the very outliers
  being looked for.
- *Shuffle nulls*: labels (near-allelic, exchange, same-partner) are shuffled
  across the whole genome and the longest run recorded, 100–500 times; a real
  run must beat the 95th percentile. This adapts automatically to each
  species' noise level and window density.
- *Floors on nulls*: when a genome is nearly homozygous, near-allelic windows
  are rare and the shuffled maximum falls to 3–4 windows, so short clusters
  would pass. Run nulls are floored (8 windows by default).
- *Benjamini–Hochberg FDR* for homeolog pairs (Section 6.4).
- *Votes across copies*: real lineage structure or residual tetrasomy is seen
  from every copy; an assembly error is usually seen from the one or two
  copies it touches.

// ================================================================ 4
= The stages, algorithm by algorithm

== prepare: from a manifest to chromosome copies

#algo("prepare")[
  + Read the manifest: FASTA path and haplotype label (`AUTO` = read the
    haplotype from headers with `--hap-regex`).
  + Read each FASTA (plain, gzip, BGZF or zstd) once for its sequence names and
    lengths; a duplicate name is an error. Sequences shorter than `--min-len`
    (1 Mb) go to `unplaced.tsv`.
  + Unlocalised sequences (`unloc`, `_random`) are excluded: NCBI names them
    "chromosome N" too, which would give two units the same number.
  + Chromosome number from the header (`chromosome: N`, `SUPER_N`, or
    `--chrom-regex`). `--chrom-naming detect` falls back to automatic numbering
    when no header has a number.
  + *Automatic numbering*: per haplotype, keep sequences ≥ 10% of the median
    length of the longer half (chromosome-scale); the reference haplotype (most
    such sequences, excluding contig-level ones) is numbered by length; the
    others get provisional numbers (≥ 1001) that the matrix stage replaces by
    their closest reference chromosome.
  + Write `sequences.tsv` (one row per unit) and `unplaced.tsv`.
]

== kmers

Extracts each unit to `chroms/` and counts its k-mer table per k with mmkt
(`ktabs_kNN/`). Each table records its source file, size and modification
time, and the sequence name and length; any change rebuilds it (a re-run on a
renumbered assembly once silently reused old sequences).

== matrix: distances, renumbering, extra sets

The all-vs-all distance matrix (Section 5.2), then three checks on chromosome
numbering, all using that matrix and all logged in
`matrix/chrom_label_corrections.tsv`. Every check renames the unit's files on
disk, so all later stages see the corrected numbers.

#algo("renumbering between haplotype files")[
  + Reference = the source file with most units. Only other files are ever
    changed (correcting both sides of a swap independently can merge two
    chromosomes).
  + For each other unit: distance to its declared number's reference copies vs
    to the best other number. Ratio ≥ 1.5 makes it a candidate.
  + Match the file's units one-to-one to reference numbers, closest first
    (two units cannot claim one number).
  + Apply a move when the matched number is ≥ 3× closer than the declared one;
    a mutual swap needs only ≥ 2× on both sides.
  + A move into a slot whose occupant stays would duplicate a unit name. If the
    occupant is no closer to its own label than to the slot the matching gave
    it, it is *displaced* there (the label had no support). If the move vacates
    the occupant's matched slot, costs it ≤ 5% and improves the two units'
    summed distance ≥ 1.5×, the pair is *swapped* (evidence on one side only:
    one unit is clearly closer to the other's number, while the other is
    tied).
    Otherwise the whole file's batch is rejected as `ambiguous`, never partly
    applied.
]
The displacement rule is for files whose numbering differs from the
reference in long cycles (7 → 9 → 10 → … → 7). If one unit in a cycle has no
allele in the reference file at all, it stays put and blocks the cycle, and
without displacement the whole correction is rejected.

#algo("extra chromosome set in one haplotype (odd ploidy)")[
  + Private numbers: numbers present in one haplotype only.
  + For each private unit: mean distance to every *shared* number's copies;
    background = the median of those.
  + Match private units one-to-one to shared numbers, closest first; keep a
    match if background / distance ≥ 1.3.
  + If at least 3 units and at least half the private units match, they are an
    extra set: they become a new haplotype (`HAP1` → `HAP1B`) carrying the
    matched numbers (`status = extra_set`).
]
The case is an AAB triploid assembled in two files, one holding A as
chr1–10 and B as chr11–20: each B chromosome is clearly closer to one A number
than to the rest (simulated in `allotriploid_one_file`). A single private
chromosome, such as a fusion leftover, is never a set.

== homeologs: whole-chromosome pairs

#algo("homeolog pairs")[
  + For every pair of chromosome numbers (i, j): the mean distance over all copy
    combinations, so each number is one node whatever its copy count.
  + *Size adjustment*: regress these distances on log(L_i) + log(L_j) and
    |log L_i − log L_j| (three rounds, dropping pairs beyond 3 robust SD so
    homeologs do not shape the fit) and keep each pair's residual around the
    mean. Pairs are tested, and the partition and pooling are run, on these
    `adjusted_distance` values.
  + Fit the background: mean and SD of all pair distances, σ-clipping low values
    (2σ, 3 rounds) so a genome full of homeologs does not hide its own signal.
  + z = (d − mean) / SD; one-sided normal p; Benjamini–Hochberg q.
  + Accept pairs with q ≤ 0.05 *and* d ≤ 0.98 × median background (`--min-effect`
    2%), greedily one partner per number, closest first.
  + *Subgenome partition*: cut the average-linkage tree of the raw
    number-to-number distances at two groups, and fit the size model with a
    same-set term added. The partition is accepted when the same-set
    coefficient (in robust SD) is at least 10 SD above 200 random splits of
    the same group sizes (z ≥ 10) and the smaller set holds ≥ 25% of the
    numbers.
  + *Cross-subgenome test*: with an accepted partition, remove only the size
    terms (keeping the set effect) and test the cross-set pairs against the
    cross-set background, as above. The result replaces the genome-wide test
    only if it finds more pairs (`pair_test` in `subgenome_partition.tsv`).
]
The size adjustment exists because whole-chromosome distance depends on the
chromosomes' sizes and on their size difference. Without it, clustering can
sort chromosomes into large and small instead of into homeolog pairs.

But the size adjustment alone also removed real subgenomes. In an
allopolyploid each subgenome carries its own repeats, so non-homologous
chromosomes of one subgenome can be closer than homeologs across them. Tested against every other pair in the genome, the
homeologs then do not stand out. When one subgenome is also larger, the size
regression absorbs the split. The subgenome partition and the cross-subgenome
test find such pairs: with the within-set pairs out of the background, each
homeolog stands out against the other cross-set pairs. The partition's bar
(z ≥ 10) is set well above what genomes without subgenomes reach, and a
partition that misplaces chromosomes does not replace the genome-wide test
unless it finds more pairs.

The 2% effect floor exists because a tight background makes tiny
differences significant: on simulated diploids, a pair 1.25% below the median
reached z = −4. Outputs: `homeolog_pairs.tsv`, every candidate in
`homeolog_candidates_ranked.tsv`, and per chromosome in
`ploidy_ancestry_summary.tsv` (`distance_ratio` = homeolog distance / own
allelic distance).

== windowed: along each chromosome, same number

For each chromosome number, every copy is windowed against every other copy of
that number (Section 5.4, k = 15). These tracks carry the lineage splits along
chromosomes (Section 6.9) and each copy's own-homolog distance per window,
which the residual and exchange tests need (Section 6.10).

== windowed-homeologs: the homeology map, then pair tracks

This stage first maps homeology genome-wide, then computes windowed tracks
between the copies of every homeolog pair (whole-chromosome pairs plus block
pairs from the map), plus control tracks.

#algo("homeology map")[
  + Take the haplotype with the most chromosomes. Window every chromosome
    (250 kb) against every *other* chromosome of that haplotype, at k = 23
    (Section 5.4; n² profiles).
  + *Repeat cap*: k-mers occurring more than 3 times in a chromosome are left
    out (`--map-max-count`; 0 keeps all). Otherwise repeat arrays shared between
    chromosomes read as near-identical homeology, and a repeat family spread
    over one progenitor's chromosomes hides the homeolog among them (simulated
    in `segmental_shared_te`).
  + *Size correction*: a larger chromosome contains more of any window's k-mers.
    Fit one slope of window distance on log(target length) over all (window,
    target) pairs, dropping outliers, and subtract it.
  + *Cross-subgenome mode*: when the homeologs stage used the cross-subgenome
    test, each window is scored only against the other subgenome's
    chromosomes, so its own subgenome's shared repeats cannot win.
  + Per window: the closest chromosome, the median distance to all others, and
    robust z = (median − closest) / (1.4826 MAD). Homeolog-like if z ≥ 3.
  + Label each window with its closest chromosome if homeolog-like, else none.
    A *block* is a run of one label, bridging up to 2 windows of anything else.
  + Null: shuffle the labels over the whole genome (shuffling within a
    chromosome would keep a chromosome homeologous end to end as long as
    itself); a block must be longer than the 95th percentile of the longest
    shuffled run, at least 6 windows and `--min-segment-bp` (2 Mb).
  + *Reciprocity*: a block A → B counts only if B has a block back on A.
  + Pairs of numbers with ≥ 2 Mb of reciprocal blocks join the pair list;
    chromosomes with reciprocal blocks on two or more partners are reported.
  + *Low-divergence (LORe-like) blocks*: with at least 6 reciprocal blocks,
    a block is LORe-like when its median distance lies between 0.25× and
    0.6× the median of all reciprocal blocks, and the pair is low in both
    directions. Below 0.25× it is `near_allelic`, left to the
    residual-tetrasomy test and its repeat guards.
]
Why the size correction: in a repeat-rich genome with very large chromosomes
every window can be about equally close to every chromosome, and the closest is
then simply the largest, which produces false blocks onto it. A per-target
baseline would also remove this, but absorbs real homeology where many
chromosomes are related, so a single slope is used. Why k = 23: at k = 15 about
40% of a window's k-mers occur by chance in any 100 Mb chromosome, and the
homeologs of an old duplication barely stand out from unrelated chromosomes.
Why reciprocity: homeology runs both ways, repeats need not. Without it, shared
repeats give short one-way blocks at a fraction of the homeolog distance, and a
diploid gains blocks it should not have; with it, the simulated diploid has
none and the simulated allotetraploid exactly its eight pairs.

Why a LORe-like class: in salmonids about a quarter of the genome
rediploidized tens of millions of years after the rest @Robertson2017-ya
@Lien2016-lf. Those arms stopped recombining late, so they are less diverged
than other homeologs, but they are no longer near-identical, so the
residual-tetrasomy test (Section 6.10) is blind to them by design. The map
sees them as reciprocal blocks well below the median block distance. The
band's lower bound keeps near-allelic blocks out (they are residual tetrasomy
or repeats, Section 6.10), and the two-way rule drops one-way low blocks. A
second, younger duplication looks the same, so the reading names both.

#algo("pair tracks and controls")[
  + For each pair (i, j): window every copy of i against every copy of j and the
    reverse (k = 15), giving per window the distance to each partner copy.
  + Control: each paired chromosome against one unrelated chromosome (a paired
    number that is none of its partners), same windows.
]

== structure: partitions and synchrony

#algo("genome partition")[
  + Cluster chromosome numbers by average linkage on the number-to-number
    distances, recording every k from n groups down to 2.
  + Separation = mean between-group / mean within-group distance.
  + Null: 500 random groupings with the same group sizes (seeded per species).
    z = (observed − null mean) / null SD; report k with |z| ≥ 2.
]
A strong balanced two-group partition is a candidate subgenome structure; the
rediploidization stage pools chromosomes across it (Section 6.9). Where the
genome-wide pair test finds nothing, the size-independent subgenome partition
of the homeologs stage (Section 6.4) can give the same sets and the cross-set
pairs. `pair_depth_cv` = SD / mean of the accepted pairs' distances: one
duplication event diverges every pair to about the same depth (a low CV).

== te (optional): TE markers and subgenome-specific repeats

Two readings of repeat (TE-like) k-mers, both with `--with-te` or `--full`.

*Markers between copies* (`subgenomes/`). For each pair of copies of a
chromosome, at k = 13: high-copy k-mers (count ≥ 100 in at least one copy,
mostly repeats), and markers among them, enriched in one copy:
$|E| ≥ 1$ for $E = log_2((a+1) \/ N_a) - log_2((b+1) \/ N_b)$, on the true
counts $a$ and $b$ normalised by each copy's k-mer total $N$ (mmkt's enrich
score; a twofold difference). `te_marker_fraction` = markers / high-copy k-mers
of both copies. For chromosomes with three or more copies, the copies are split
in two by distance, and `split_contrast` = (cross − within) / (cross + within +
0.02) of the fractions across and within the two groups: 0 is no structure,
1/3 is twice the markers across as within. The 0.02 keeps a split read from a
few hundred k-mers from making a large contrast. The absolute fraction does not
separate diploid, auto and allo genomes; the within-genome contrast does, and
`rediploidization` reads it as `te_contrast`. Before 0.5.0 every count below
100 read as 0 before a twofold test (`--marker-rule floor`), so a k-mer at 150
in one copy and 99 in the other was a marker.

*Subgenome-specific repeats* (`te_subgenomes/`). Do the same repeat k-mers mark
one group of copies across chromosome numbers, as when progenitors with
separate TE histories merged (allo-like), rather than differing copy by copy
(auto-like)? The method follows Jaron and Cerca's k-mer approach to separating
subgenomes.

#algo("subgenome-specific repeats")[
  + Homeologous sets: all copies of a number joined with the copies of its
    homeolog partners.
  + A k-mer (k = 15) is differential in a set when its copies split, at the
    largest gap in density, into high (each ≥ 20 occurrences) and low (≥ 10×
    lower).
  + Cluster the copies (average linkage on phi over k-mers differential in ≥ 2
    sets) into 2, 3 and 4 clusters. A k-mer is *consistent* when, in every set
    it splits, its high copies fall in one cluster that holds none of its low
    copies.
  + Null: shuffle each k-mer's calls among each set's copies (1,000 times),
    which keeps every per-set split and breaks the linkage across sets.
  + Call `subgenome_specific_repeats` if the consistent fraction is ≥ 0.15 and
    above the null maximum, at least 5 sets can be checked against the split by
    distance and ≥ 2/3 of them agree, the two haplotypes of each chromosome fall
    in one cluster, and the clusters are not just the shorter and longer
    homeologs. Otherwise the first rule that fails names the call (`none`,
    `none_within_null`, `none_too_few_sets`, `none_disagrees_with_distance`,
    `none_haplotype_incoherent`, `none_length_confounded`).
  + Paint each copy's 500 kb windows by the Poisson likelihood of their marker
    counts under each cluster's rates (Section 8.11).
]
The haplotype guard: the two haplotypes of a chromosome come from one
progenitor, so subgenome-specific repeats must put them in one cluster; with
≥ 5 haplotype pairs and more than 25% in different clusters the call is
`none_haplotype_incoherent`. Where this test ran, the summary's TE answer reads
its call.

== rediploidization: fusions and per-chromosome states

=== Fusions

#algo("fusion detection")[
  + Candidates: placed copies ≥ 1.4× the median length of their sibling copies,
    and unplaced scaffolds ≥ half the median chromosome length.
  + For a candidate, containment of each *other* chromosome's best copy in it
    (shared k-mers / that copy's k-mers).
  + Background: containment between every pair of ordinary units of different
    numbers; robust z.
  + A component needs z ≥ 10, ≥ 2× the background median, and ≥ ¼ of the
    strongest hit.
  + Placed copies only: the partner must be ≥ 2.5× more enriched in the
    candidate than in its least-enriched unfused sibling (`sibling_excess`).
    Ancient homeology is shared by every copy; a fusion is not.
  + `status = fusion` when every partner number is *missing* from that
    haplotype (absorbed, not duplicated); otherwise
    `candidate_partner_present`.
  + `lineage_divergence` = $-ln(c) \/ k$ of the partner containment: how long the
    fused lineage has been diverging.
]
A fusion on one haplotype in a genome with no other duplication is a fusion
polymorphism or a scaffolding join, not rediploidization; the summary says so.

=== Lineage split within a chromosome number

#algo("split, extent and null (three or more copies)")[
  + Bipartition: seed with the two most distant copies, assign the rest to the
    closer seed. `dist_split` = mean cross-group / mean within-group distance;
    *balanced* if both groups have ≥ 2 copies.
  + Along every copy that has a partner in its own group: per window, mean
    distance to the other group / mean distance to its own group. Split windows
    have ratio ≥ 1.25; segments are runs (1-window gaps bridged) ≥ 2 Mb.
  + The *median copy*'s covered fraction is the reading (a real split shows from
    every copy). `whole` if ≥ 50%, `regional` if any segment.
  + Null: repeat for groupings that *cut across* the observed one (other
    balanced splits; or isolating each other copy), pooled genome-wide. The
    extent counts only if it beats that null's 95th percentile and every
    crossing grouping of its own chromosome.
]

=== Lineage switches

#algo("lineage switches (three or more copies)")[
  + Along each copy, label every window with its closest other copy of the same
    number; runs of one label (2-window gaps bridged) covering ≥ 10% of the
    chromosome and ≥ 2 Mb are kept.
  + Two consecutive runs with neighbours X then Y are a *switch* when over the
    first the copy is ≥ 2.5× closer to X than to Y (median over windows), over
    the second the reverse, and the far copy sits ≥ 3× the genome's allelic
    level away (per chromosome the most allelic copy's median closest
    distance; median over chromosomes).
]
The exchange readout compares different chromosome numbers; when subgenome
copies share a number, an exchange shows as a switch: a copy that reads as A
for part of its length and as B after it. In polysomic genomes the nearest copy changes in
short blocks between equally close copies, which the contrast and lineage-level
rules exclude.

=== Divergence along fused chromosomes

Each confirmed fusion is windowed along the fused sequence against the unfused
copies of its components (`d_unfused`, labelled by component) and the other
fused copy (`d_fused`). The junction is the boundary that best separates the
two components' windows; `junction_gradient` = median `d_unfused` within the
inner 20% of each arm over the outer 20%. Above 1 means divergence peaks at the
fusion site @Xie2026-aq.

=== Identity by descent

Copies that share a recent ancestor (selfing, a bottleneck) are near-identical
over megabases. Their within-group distance goes to about 0, so cross over
within soars with no divergence between the groups, and a split appears where
there is none.

#algo("identity-by-descent mask")[
  + The genome's allelic level: the median distance from each copy's window to
    its nearest other copy.
  + A window where a copy is closer than `--ibd-ratio` (0.25) × that level to a
    copy of its own group has this within distance floored at the allelic
    level. Runs of such windows at least half `--min-segment-bp` long are the
    tracts in `ibd_tracts.tsv`.
  + The split is read on the floored track: is the other group further than
    ordinary alleles? Real lineages are, even when each is internally
    near-identical.
  + `dist_split_ibd` and `te_contrast_ibd`, the distance split and TE contrast
    recomputed with the floor, decide those two rules; segments only the
    unfloored track called are listed in `split_segments_ibd`, not counted.
]
Simulated in `autotetraploid_ibd`: every chromosome stays `tetrasomic_like`.

=== Pooling for two-copy genomes

With two copies per number nothing can be split. The chromosome is pooled with
its whole-chromosome homeolog partner (four copies), or else with its
reciprocal best match across a significant (z ≥ 10, balanced) two-group
partition. Pooled groups are read on whole-chromosome distance only.

=== States

#figure(
  table(
    columns: (1.15fr, 2.7fr),
    table.header([*State*], [*Rule*]),
    [`fusion_lineages`], [the chromosome is a component of a detected fusion],
    [`resolved_lineages`], [balanced split, `dist_split` ≥ 2.5 and extent `whole`; pooled: `dist_split` ≥ 2.5 (any two different numbers are far apart, so for pooled pairs this mostly says "these are homeologs, not alleles")],
    [`partially_resolved`], [two or more of: `dist_split` ≥ 1.25, `te_contrast` ≥ 1/3, a windowed segment; pooled: resolved but carrying residual tetrasomy],
    [`candidate`], [exactly one of those],
    [`tetrasomic_like`], [none: the copies are interchangeable],
    [`one_divergent_copy`], [one copy apart, with chromosome-wide (distance or TE) evidence; a windowed segment alone does not count],
    [`not_assessable`], [fewer than three copies and nothing to pool with],
  ),
  caption: [Per-chromosome states (`rediploidization_by_chrom.tsv`).],
)

== Residual tetrasomy and homeologous exchange

Both read the pair tracks of Section 6.6 against each copy's own-homolog track
from Section 6.5, for every homeolog pair (whole-chromosome or block).

#algo("residual tetrasomy")[
  + *Allelic level* per copy: per pair of copies, the lower of the two
    directions' median window distance (sequence missing from one copy inflates
    only the direction read from the other); the copy's closest such copy; per
    chromosome the median over its copies; capped at 1.5×
    the genome median (a chromosome carrying a large exchange must not raise its
    own yardstick).
  + Per window of a copy, *near-allelic* when all of:
    - closest partner copy < 3 × max(allelic level, 0.001);
    - closest partner copy < 0.25 × the species' median homeolog distance;
    - the copy's *own* homolog is within the same cut (in residual
      tetrasomy every copy is close to every other);
    - the unrelated control is not as close (shared repeats are close to every
      chromosome carrying them);
    - the window is not low-complexity: its sequence compresses (zlib) to at
      least 0.75 of the genome's median ratio.
  + Runs of near-allelic windows (1-window gaps bridged) count when longer than
    the 95th percentile of the genome-wide longest run under shuffling (200
    permutations), floored at 8 windows, and ≥ 2 Mb.
  + *Pair vote*: the pair has residual tetrasomy when more than half the copies
    of its two numbers show a counted run (3 of 4 with two haplotypes).
  + Per chromosome: the best-covered copy's segments, summed over partners;
    segments within 10% of an end are `start`/`end`.
]
#algo("homeologous exchange")[
  + Per window of a copy: *exchange-like* when the closest partner copy is less
    than half the distance to the copy's own homolog, and the own homolog is
    beyond 3 × allelic level.
  + Runs against their own shuffle null (same floor and length).
  + *Reverse check*: each own copy, read back against the carrier, must be
    beyond 3 × allelic level over at least half as many windows (runs of ≥ 3) at
    the corresponding place (same fraction of its length ± 10%, either
    orientation). Segments failing it are `exchange_one_way_bp`: sequence
    missing from the own copy's assembly, not an exchange.
  + No pair vote: an exchange is usually carried by one copy;
    `exchange_support` says how many.
]
#caution(title: "Why the complexity guard matters")[
  Position-free containment cannot tell shared repeats from shared sequence.
  A centromeric satellite shared by two homeologs reads as near-allelic in
  every copy direction, although it compresses far better than the rest of the
  chromosome and aligns well below allelic identity. Homeologous centromeres
  inherit one satellite family, so the unrelated control does not remove it;
  the complexity guard does. Every chromosome of the simulated
  `residual_tetrasomy` scenario starts with the same satellite array as a
  decoy (@fig-resid).
]

#caution(title: "Why the own-homolog condition matters")[
  The first version counted any window close to a homeolog copy. An exchange in
  one copy then passed the pair vote from the three copies that see it (the
  simulated `segmental_homeology` scenario failed this way), and so did contigs
  that reference-guided scaffolding had swapped between homeologs: in those
  windows the copy's own homolog was at homeolog distance, not missing.
]

#caution(title: "Distances are read one way")[
  Each window's distance is −ln(containment)/k of _its_ k-mers in the other
  copy, so sequence missing from the other copy reads as divergence: a stretch
  that one haplotype's assembly lacks reads far from that copy, while the copy
  that lacks it reads near 0 back. That is why the allelic level takes the
  lower direction and exchanges need the reverse check. And where a
  chromosome's own copies are barely closer than its homeologs, an own-homolog
  condition of 3 × the allelic level alone admits windows where a homeolog
  copy is _closer_ than the copy's own allele, which then reads as residual
  tetrasomy seen by three of four copies. The own homolog must therefore lie
  within the same cut as the partner.
]

== summary: the decision logic

The summary reads the files above and answers four questions, each with a
confidence and the evidence it used. In order of evaluation:

*Ploidy.* Copies = the modal copy number per chromosome (high confidence: it is
what the assembly contains). Duplicated sets, first match wins: a genome
partition into groups of ≥ 2 numbers (k ≥ n/4, z ≥ 10); homeolog pairs covering
≥ 50% of the numbers; a balanced k = 2 partition; reciprocal homeology-map
blocks covering ≥ 30% of the genome with ≥ 2 pairs (then x is not read from the
numbers, since the sets are reshuffled). With ≥ 3 pairs but no sets, an older
duplication "shows on part of the genome". Odd copy numbers and split-out extra
sets are stated.

*Origin-like structure.*
+ A fusion on one haplotype with no other duplication: not assessable.
+ Two copies and no duplication evidence (no sets, fewer than 3 whole-
  chromosome pairs at |z| ≥ 5, and fewer than 3 map pairs): not assessable
  (gar and bowfin pass one pair each; Stagnicola one strong and two marginal).
+ One copy apart on most chromosomes: the same haplotype every time is read as
  an assembly or phasing problem, unless that haplotype is a split-out extra
  set, which reads as AAB-like (high); changing haplotype reads as A…AB-like.
+ Two-copy (pooled) genomes: tetrasomic-like on most pairs → auto-like;
  residual tetrasomy on ≥ 2 independent pairs → "auto-like origin, mostly
  rediploidized"; ≥ 60% split → allo-like (high if pair-depth CV ≤ 0.06).
+ Three or more copies: mostly tetrasomic → auto-like; mostly split →
  allo-like; a mixture → mixed.

*TE markers.* Where the subgenome-repeat test ran, its call is the answer
(Section 6.8). Otherwise the pairwise markers are read: a TE contrast on
chromosomes that also split by distance means separate repeat histories.

*Rediploidization.* Fusions (between copies of a duplicated genome) → yes
(high); mixtures of split and tetrasomic-like chromosomes → likely under way;
two-copy genomes with residual tetrasomy → partly; no residual tetrasomy but
chromosomes with two or more homeolog partners → advanced; otherwise diverged
throughout. Exchange candidates, rearrangements and block-divergence spread
(CV ≥ 0.15) and LORe-like blocks (at least one reciprocal pair, ≥ 4 Mb) are
appended as "Also:". Residual tetrasomy ≥ 90% at chromosome ends is low
confidence (homeolog-specific subtelomeric repeats pass the control), although
real delayed rediploidization and homoeologous exchange are also biased
towards chromosome ends @Lien2016-lf @Zhang2020-ms, so terminal signal is
flagged, not discarded.

== report, panel, simulate, cleanup

`report` writes one self-contained HTML page per species. `panel` stacks all
species into `panel_summary.tsv`, `rediploidization_panel.tsv`,
`species_summaries.tsv`. `simulate` writes synthetic assemblies with a known
answer (Chapter 9). `cleanup` deletes k-mer tables and keeps every result.

// ================================================================ 5

= What every output means

`OUTPUTS.md` in the repository documents every column. This chapter is the
map: what each file is for and the columns you will actually read.

#table(
  columns: (1.6fr, 2.8fr),
  table.header([*File*], [*What to read in it*]),
  [`sequences.tsv`], [one row per unit: `unit_id`, `hap`, `chrom`, `seq_id`, `length`, `source`; `numbering` (`names`/`auto`)],
  [`unplaced.tsv`], [every excluded sequence and why (`below-min-len`, `unlocalised`, `no-chrom-match`, ...)],
  [`matrix/whole_chrom_pairs.tsv`], [per unit pair: `chosen_k`, k-mer counts, `jaccard_at_chosen_k`, `distance`, `resolution_limited`],
  [`matrix/ploidy_summary.tsv`], [copies per chromosome number and which haplotypes],
  [`matrix/chrom_label_corrections.tsv`], [`status` (`corrected`, `displaced`, `extra_set`, `ambiguous`), old/new number, the distances and ratio, `new_hap`],
  [`matrix/*heatmap*.png`], [the full matrix; the contrast version shows block structure],
  [`homeologs/homeolog_pairs.tsv`], [accepted pairs: `mean_distance`, `z_score`, `q_value`],
  [`homeologs/ploidy_ancestry_summary.tsv`], [per chromosome: partner, `distance_ratio`],
  [`homeologs/subgenome_partition.tsv`], [the two subgenomes, their z against random splits, and which pair test was used],
  [`homeologs/homeology_map.tsv`], [per window: `best`, `best_dist`, `median_dist`, `z`, `homeolog_like`],
  [`homeologs/homeolog_blocks.tsv`], [per block: `chrom`, `partner`, `start`–`end`, `median_dist`, `position`, `reciprocal`, `low_divergence`],
  [`homeologs/homeology_map_summary.tsv`], [`duplicated_frac`, `n_partner_pairs`, `multi_partner_list`, `block_dist_cv`, `n_lore_blocks`, `lore_bp`],
  [`homeologs/homeology_map.png`], [each chromosome painted by its partner; hatched = unmatched],
  [`homeologs/windowed_chrAAxBB.png`], [window distances between the copies of a homeolog pair],
  [`windowed/windowed_all.tsv`], [per window of `unit_a` vs `unit_b` (same number): `kmers_a`, `shared`, `distance`],
  [`structure/genome_partition.tsv`], [partitions with `group_sizes`, `separation_ratio`, `z_score`, `groups`],
  [`structure/pair_synchrony.tsv`], [`pair_depth_median`, `pair_depth_cv`],
  [`subgenomes/te_marker_fraction_by_lineage.tsv`], [`split_contrast` per chromosome],
  [`te_subgenomes/summary.tsv`], [the subgenome-repeat test per number of clusters: consistent fraction, null, `call`],
  [`rediploidization/fusions.tsv`], [per tested scaffold: `components`, `containment`, `sibling_excess`, `lineage_divergence`, `status`],
  [`rediploidization/rediploidization_by_chrom.tsv`], [per chromosome: groups, `dist_split`, `te_contrast`, IBD columns, `split_extent`, `split_segments`, `copy_state`, `state_basis`, `pooled_with`, residual and exchange columns, `block_partners`],
  [`rediploidization/residual_tetrasomy.tsv`], [per copy and partner: windows, near-allelic and shared-with-control counts, `allele_level`, runs vs null, segments, exchange segments],
  [`rediploidization/rediploidization_summary.tsv`], [genome-level counts, residual and exchange totals, `map_*` metrics],
  [`summary.tsv`, `summary.md`], [the four answers, confidence, evidence],
  [`report.html`], [everything on one page],
)

#note(title: "Reading a per-chromosome row in practice")[
  Start with `copy_state` and `state_basis` (`copies`, `homeolog_pool`,
  `partition_pool`, `fusion`). For `copies`, look at `dist_split` and
  `split_extent`; for a pool, at `pooled_with` and `dist_split`. Then
  `residual_support` (e.g. `chr17:3/4` = 3 of the pair's 4 copies show a
  counted run), `residual_segments` (`HAP1:16.8-19.5Mb(interior)~chr17` = on
  HAP1, 16.8–19.5 Mb, mid-chromosome, against chr17), and the exchange columns
  the same way.
]

// ================================================================ 6

= Reading the diagnostic plots

#include "plots_chapter.typ"


= Validation

== Simulated genomes

`ploidyspec simulate` writes random-sequence genomes with transposable-element
families at high copy number; every haplotype except HAP1 carries a
transposition and an inversion, so copies are not collinear. The end-to-end
tests (27, in `tests/end_to_end.rs`;
`cargo test --release --test end_to_end -- --ignored --test-threads 1`) run the whole
pipeline on each scenario and compare its calls with the scenario's
`truth.tsv`.

#table(
  columns: (1.3fr, 2.7fr, 1.4fr),
  table.header([*Scenario*], [*What it contains*], [*Checked*]),
  [diploid], [two haplotypes], [no pairs, no blocks],
  [autotetraploid], [four equivalent haplotypes], [all `tetrasomic_like`, no blocks],
  [autotetraploid, 2 hap], [the same, each base chromosome numbered twice], [pairs (i, i+n), pooled `tetrasomic_like`],
  [allotetraploid], [two progenitors, own TE bursts, 2 haplotypes], [`resolved_lineages`, no residual tetrasomy],
  [rediploidized], [whole and 40% lineage splits, a placed and an unplaced fusion], [states, both fusions, and the fusion junction at the middle of each fused copy],
  [mislabelled], [one file shifted by one, a swap in another], [all relabelled],
  [residual tetrasomy], [diverged homeologs except the last 60% of two pairs; a satellite at every chromosome start], [residual on exactly those four chromosomes; satellite excluded; "auto-like origin"],
  [allotriploid, one file], [AAB with A + B in HAP1's file], [HAP1B split out; AAB-like],
  [segmental homeology], [a fused chromosome whose arms are homeologous to two others; an exchange in one haplotype], [two partners on chr01; exchange on HAP1 chr04 only],
  [segmental homeology, shared TEs], [the same, but each progenitor's chromosomes share one TE family], [chr01's two partners still found, with repeat k-mers left out of the map],
  [autotetraploid with IBD], [recent identity by descent between pairs of copies over parts of chr01 and chr02], [all `tetrasomic_like`; the tracts in `ibd_tracts.tsv`],
)

= Interpreting results, and the limits

== A reading order for any species

+ *Is the assembly what you think?* `sequences.tsv`, `unplaced.tsv`,
  `chrom_label_corrections.tsv`, `ploidy_summary.tsv`. Many corrections,
  `ambiguous` rows, or uneven copy counts come first.
+ *Is there a duplication?* Homeolog pairs, the partition, the homeology map.
  If none: two-copy genomes are not assessable for origin.
+ *How do the copies relate?* States per chromosome; for two-copy genomes the
  pooled pairs and residual tetrasomy.
+ *What traces of transition?* Fusions, regional splits, residual tetrasomy,
  exchange, chromosomes with two partners, divergence spread.
+ *Then* the summary sentences, with their evidence.

== Patterns and what they mean

#table(
  columns: (1.6fr, 2.5fr),
  table.header([*Pattern*], [*Most likely reading*]),
  [all copies equally close; no lineages], [tetrasomic: recent autopolyploid, not yet rediploidized],
  [two lineages at one depth everywhere, synchronous pairs], [allo-like: allopolyploid, or a long-rediploidized autopolyploid],
  [mixture of tetrasomic and split chromosomes, fusions], [rediploidization in progress (snow carps)],
  [diverged pairs with near-allelic stretches on ≥ 2 pairs], [autopolyploid origin with residual tetrasomy (salmonid-like); check terminal fraction and assembly history],
  [chromosomes with blocks on two partners], [karyotype rearranged since the duplication],
  [homeolog blocks far less diverged than the rest, both directions], [delayed (LORe-like) rediploidization of those regions, or a younger duplication],
  [two subgenomes, chromosomes closer within a subgenome than to their homeologs], [allopolyploid: each subgenome carries its progenitor's repeats; pairs show only against the cross-subgenome background],
  [a strong partition but no detectable homeolog pairs], [subgenomes separated by repeat history after unique sequence diverged beyond k-mer reach],
  [two copies, no pairs, no partition, in a known polyploid], [the second set is diverged beyond k-mer reach, or the assembly holds one set per haplotype; not evidence of recombining copies],
  [one copy apart, same haplotype always], [assembly/phasing problem, or a split-out extra set (AAB)],
  [one copy apart, haplotype changing], [AAAB-like, a divergent extra genome],
  [exchange in one copy], [homeologous exchange, or a contig on the wrong homeolog],
)

== Limits

- One individual: structure, not inheritance; not origin.
- The assembly is part of the measurement (Section 3.3).
- Old duplications fade below k-mer detection (~8–10% divergence).
- Thresholds are provisional (tuned on simulations and real assemblies) and
  every one is a command-line flag (Appendix A).
- Holocentric genomes (sedges, for example) break and fuse chromosomes readily
  @Hipp2009-hz @Bures2013-zm @Mandrioli2020-hc, so chromosome numbers need not
  track ancestral units, and arm- and junction-based readings are weaker.
- Inheritance is per chromosome and can be partial or genotype-dependent
  @Bourke2017-hd @Dalle-Palle2022-vr; "allo-like" on a chromosome means its
  copies do not mix today, not that the species is disomic everywhere.
- Repeat signals (the TE contrast and subgenome repeats, the subgenome partition) separate subgenomes by the
  same principle as TE-signature phasing @Session2023-vh; they are not
  independent of repeat turnover at centromeres @Su2019-kj @Chen2024-qk.

== Where ploidyspec sits in poly-space

#tc(<Twyford2025-xy>) propose placing polyploids in a multidimensional space
of measurable genomic features. ploidyspec provides several axes from one
assembly:

#table(
  columns: (1.4fr, 2fr),
  table.header([*Twyford et al. axis*], [*ploidyspec measurement*]),
  [Heterozygosity / segregating variation], [`allelic_distance_median`: distance between copies of the same chromosome number],
  [Sequence divergence between duplicated sets], [homeolog pair distance, `distance_ratio`, `dist_split`],
  [Structural divergence], [fusions between copies; regional lineage splits],
  [Temporal heterogeneity (diploidization)], [mix of states across chromosomes; `pair_depth_cv`; fusion `lineage_divergence`; LORe-like blocks],
  [TE distribution], [`te_contrast` (within-genome contrast); the subgenome-repeat call],
)

`ploidyspec panel` stacks these numbers across species, and
`ploidyspec-plots --panel` draws an exploratory PCA from them (Section 8.13).
It is a picture, not a classifier.

// ================================================================ A

#set heading(numbering: none)
= Appendix A: parameters

#params(
  [`--k`], [15,23], [largest k above the chance floor is used; k = 23 is usable on chromosome-scale sequence],
  [`--min-len`], [1 Mb], [chromosome-scale sequences only],
  [rename ratio / swap], [3× / 2×], [real numbering mismatches are far above 3×; a mutual swap has evidence from both sides],
  [extra-set ratio, min units], [1.3×, 3], [a second set's chromosomes are clearly closer to one number each; a fusion leftover is one unit],
  [`--fdr-alpha`, `--min-effect`], [0.05, 2%], [a 1.25% difference reached z = −4 on simulated diploids],
  [`--window`, `--window-k`], [250 kb, 15], [allelic resolution along chromosomes],
  [map k, z, min block], [23, 3, 6 windows + null], [chance hits negligible at k = 23],
  [map pair minimum], [2 Mb reciprocal], [one short block is not a pair],
  [`--dist-split`, `--te-contrast`, `--window-split`], [1.25, 1/3, 1.25], [tuned on simulations and real assemblies; 1/3 is about twice the markers across lineages as within],
  [`--ibd-ratio`], [0.25], [a copy closer than a quarter of the allelic level to one of its own group is identical by descent there],
  [`--map-max-count`], [3], [leaves repeat k-mers out of the homeology map],
  [`--min-segment-bp`], [2 Mb], [shortest segment or block],
  [`--residual-ratio`], [3], [near-allelic = within 3× the allelic level],
  [`--residual-homeolog-frac`], [0.25], [true residual windows sit far below the homeolog distance; repeats and missing sequence close to it],
  [`--residual-min-run`], [8 windows], [in near-homozygous genomes the shuffled maximum falls to 3–4 windows],
  [allelic cap], [1.5× genome median], [a large exchange hid itself at 5×],
  [exchange ratio], [2×], [homeolog clearly closer than own homolog],
  [fusion: long ratio, z, sibling excess], [1.4×, 10, 2.5×], [a fused partner is far more enriched in the fused copy than in unfused siblings; homeology alone is not],
  [partition z for pooling], [10], [a balanced two-group partition far above random splits],
  [subgenome partition z, smaller set, permutations], [10, 25%, 200], [genomes with subgenomes score far above 10, genomes without them well below],
  [summary: residual pairs, duplication pairs, map fraction], [2, 3, 30%], [one pair is not an origin: a genome without a duplication can pass one pair],
  [LORe-like band, min blocks], [0.25–0.6× median block distance, 6], [below 0.25× is the residual test's (near-allelic); salmonid delayed rediploidization @Lien2016-lf],
  [LORe-like reading], [≥ 1 two-way pair, ≥ 4 Mb], [one short low block is noise],
)


= Appendix B: glossary

/ Allelic distance: distance between copies of the same chromosome number.
/ Block: a run of windows whose closest other chromosome is consistently the same.
/ Containment: fraction of one sequence's k-mers present in another.
/ Disomic / tetrasomic: pairing with a fixed partner / at random among four.
/ Extra set: a second chromosome set held in one haplotype file under other numbers.
/ Homeolog: a chromosome derived from the same ancestral chromosome through polyploidy.
/ Homeologous exchange: a stretch of one homeolog replaced by the other's sequence.
/ LORe: lineage-specific ohnologue resolution; regions that rediploidized late, after speciation (salmonids).
/ Mixed inheritance: some chromosomes or loci segregate disomically, others polysomically, in one species.
/ Pooling: reading two homeologous numbers' copies together.
/ Reciprocal block: a block whose partner has a block back on it.
/ Residual tetrasomy: regions of an otherwise rediploidized genome where homeologs still behave as one pool.
/ Rediploidization: the return of a polyploid to disomic behaviour, region by region.
/ Segmental allopolyploid: a polyploid whose subgenomes are only partly diverged, so pairing is partly preferential (Stebbins 1947).


= Appendix C: references

All works cited in this guide, and further literature reviewed for it
(86 works).

#set text(size: 9pt)
#bibliography("references.bib", title: none, full: true, style: "apa")

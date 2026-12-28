# TE-marker rules: the floor rule against enrich's score

The scripts here (`run.sh`, `panel_run.sh`) ran on commit 30bb21f: they call the hidden
`te-marker-rules` command and the `te-markers` and `subgenome-report` stages, which 0.5.0
merged into the `te` stage (check out 30bb21f to rerun them). `merge_check.sh` checks the
merged stage against their panel outputs (below).

Does marking TE k-mers by mmkt enrich's score give better markers than te-markers'
rule? The rule today (`floor`) reads every count below `--min-count` (100) as 0 and
then asks for 2x, so a k-mer at 150 in one copy and 99 in the other is a marker (150
against 0) although its true ratio is 1.5. The alternatives use the true counts, with
the 100 floor on the larger count only:

| rule | marker when |
|---|---|
| `floor` | te-markers today: both counts floored at 100, then 2x |
| `raw2`, `raw4` | true counts, 2x (4x) |
| `e1`, `e2` | enrich's `E = log2((a+1)/N_A) - log2((b+1)/N_B)`, N each copy's k-mer total: \|E\| >= 1 (2) |

`ploidyspec te-marker-rules` (hidden) tallies all five from one enrich pass per pair
of same-number copies; the denominators (k-mers >= 100 in each copy) are the same for
every rule. `run.sh` runs it on the species in `species.tsv` (an LSF array, from
symlinked k=13 tables; nothing is written into ploidyspec-results), and `analyse.py`
compares them:

```
bq -a 1-31 -n 4 -m 8G -t 4h -- "PLOIDYSPEC_RS=$BIN dev/te_marker_rules/run.sh"
python3 dev/te_marker_rules/analyse.py      # EXP=/lustre/.../ploidyspec-exp/te_marker_rules
```

Adopted in 0.5.0: `e1` is te-markers' default (`--marker-rule enrich`; `floor` keeps
the old rule), and the lineage split is reported as a contrast (CHANGELOG).

## Results (2026-12-17, 28 panel species and 3 simulated genomes)

The `floor` rule reproduces the published `te_markers_summary.tsv` of every species,
pair for pair, so the tally is the te-markers rule exactly.

**Floor artefacts are a large share of today's markers:** 13-92% of a species'
markers are not supported by the true counts (41% in the diploid ddMalSylv1, 89%
between wheat's homologous copies, 45-54% in the auto anchors).

**Homolog noise falls, homeolog signal holds** (mean marker fraction):

| | floor | raw2 | e1 | e2 |
|---|---|---|---|---|
| diploid ddMalSylv1 (homologs) | 0.135 | 0.080 | 0.079 | 0.056 |
| auto anchors (homologs) | 0.246 | 0.133 | 0.126 | 0.088 |
| wheat A x B (homeologs) | 0.418 | 0.320 | 0.312 | 0.175 |
| wheat A x B / diploid | 3.1 | 4.0 | 3.9 | 3.1 |

**The within-genome split separates further.** The six species te-subgenomes calls
subgenome_specific_repeats against the auto anchors and the species it calls none
(median split per species): with `floor` the positives' smallest split is 1.69 and the
negatives' largest 1.22; with `e1`, 2.16 against 1.17 (raw2 2.15 / 1.18). Within the
lineages of the allo-like species the markers nearly vanish (daHieSnow1 0.116 -> 0.004,
drSorBris1 0.159 -> 0.029) while across them they mostly stay (0.248 -> 0.082, 0.495
-> 0.356); in the auto anchors both fall together (SchCurv1 within 0.169 -> 0.071,
across 0.242 -> 0.109), so their split stays near 1.

Caveats: te-subgenomes is itself a TE method, so agreeing with it is not ground truth;
there are three auto anchors; the simulated genomes have too few high-copy k-mers for
the true-count rules (their homolog markers are all floor artefacts). The split is a
ratio of means, which runs to 20-114 when the within fraction nears 0: with the new
rule a bounded statistic (a log ratio with a pseudocount, or the difference) reads
better. `e1` and `raw2` differ little here (same-number copies have similar sizes);
`e1` also corrects for copies of unequal length.

## On the panel (2026-12-18)

`panel_run.sh` reran te-markers, subgenome-report, rediploidization and summary on node-
local copies of the 82 panel species with te-markers outputs, under the floor rule and
under the new default (`panel_compare.py`). The floor run gives every published copy state
(1,804 of 1,804 chromosomes), so differences are the rule's alone.

With the plain contrast (cross - within) / (cross + within), 30 chromosomes in 14 species
changed copy state, all towards more TE support, and about 13 of them rested on two marker
fractions near 0 (ddSalTria1 chr08: 0.0000 within, 0.0015 cross, contrast 1.0). The
contrast was therefore shrunk, (cross - within) / (cross + within + 0.02): with it 21 of
1,818 chromosomes in 13 species change (81 species; lpTriTurg1_AB has no matrix stage to
run rediploidization on), every one on a cross-lineage marker fraction of at least 2.5%,
and two one-copy-apart calls the floor artefacts had made (ddSalTria1 chr01, daBudDavi1
chr05) are dropped. Among them is SchYoun1 chr17, candidate -> partially_resolved, the
snow carp chromosome with the second, inversion-based rediploidization mechanism; wheat's
A and B sets, mMicAgr2 and qqAraQuad2 do not change. Summary answers change in 11
species, mostly the TE answer by a chromosome or two; rediploidization's answer in three (daBudDavi1 and daGalBore1 "No sign yet" ->
"Little sign", ddHypPerf1 "Little sign" -> "Likely under way"). The species medians keep
the separation: te-subgenomes' positives 0.36-0.93 (drSorBris1 0.93, daHieSnow1 0.78),
the auto anchors and "none" species at most 0.07.


## The merged `te` stage (2026-12-28)

0.5.0 merged te-markers, te-markers-windowed, subgenome-report and te-subgenomes into the
`te` stage and counts each copy's marker k-mers in memory instead of reading k=13 tables
through enrich. `merge_check.sh` ran `te` on 12 panel species (wheat A, Hesperis, both snow
carps, drLytSali1, daGleHede1, ddMalSylv1, drTriRepe1, ddLepDrab1, icStrMela3, daPilAura1,
ddSalTria1) and compared with the `enrich_shrunk` run above: `te_markers_summary.tsv` 12/12
and `auto_allo_index.tsv` 12/12 identical, `te_marker_fraction_by_lineage.tsv` 7/7 (the
species with three or more copies), and the subgenome-repeat calls (k, chosen, consistent
fraction, call) equal to the panel's in all 10 species where the panel ran that test.
Peak memory 2.1-17.2 GB on 2 threads (Hesperis the largest); the whole stage took 3-39
minutes per species.

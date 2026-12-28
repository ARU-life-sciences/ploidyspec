# Input: haplotype files, chromosome names and manifests

ploidyspec needs to know, for each sequence, which **haplotype copy** it is and which
**chromosome number** it represents. The haplotype comes from the file it is in (or the
manifest). The chromosome number can come from the headers, or ploidyspec can work it out.

## Chromosome numbers

- **No names needed** (`--chrom-naming auto`, and the default whenever no header carries a
  chromosome number). In each haplotype, sequences of at least `--min-len` that are also
  at least a tenth of the median length of its larger sequences count as chromosome-scale;
  the rest go to `unplaced.tsv`. The haplotype with the most chromosome-scale sequences is
  numbered by length (1 = longest), and every other haplotype's sequences take the number
  of the reference chromosome they share most k-mers with (one-to-one matching in the
  `matrix` stage). Tested on simulated assemblies with every name removed and the
  sequences shuffled. A sequence that matches nothing keeps a provisional number from
  1001 and is reported in the log.
- **From headers** (`--chrom-naming names`, or the default when headers carry numbers),
  read with the patterns below. Get your assembly's naming close to one of them and you
  won't need to configure anything.

Header patterns for the chromosome number, any of:

- `chromosome: <N>` (or `chromosome<N>`, case-insensitive) anywhere in the description.
- `chromosome: <N><L>` or `chromosome: <L><N>` with a subgenome letter A-I (wheat `3B`,
  bird `1A`, *Brassica* `C09`, cotton `D13`). These are numbered 100 x letter + number
  (A = 1), so `3B` becomes chromosome 203 (`chr203` in unit names) and `C09` becomes 309.
- `SUPER_<N>_HAP<M>` (chromosome, then haplotype, as several Tree of Life assemblies
  name them).
- `SUPER_<N>` or `SUPER-<N>` in the sequence name, as long as nothing else immediately
  follows the number (so `SUPER_22_unloc_1` does not match).

The haplotype number is read from headers only when a manifest row is marked `AUTO`
(below): `HAP<N>_SUPER` or `HAP<N>-SUPER` in the sequence name.

If your headers match none of these, give `--chrom-regex` and `--hap-regex`: a regex with
one capturing group for the number. Patterns combined with `|` may each have their own
group, and the one that matched is used. `--chrom-regex` may be given several times; each
is tried in order and the first match wins. An example, for scaffolds named
`SUPER_<N>_HAP<M>` with the haplotype read from the name:

```sh
ploidyspec all --manifest sp.tsv --outdir results/sp --hap-regex '(?:SUPER_\d+_)?HAP(\d+)(?:_SUPER)?'
```

After `prepare`, check `unplaced.tsv` in the output directory. If far more sequences ended
up there than expected, the regex isn't matching.

Each haplotype must be chromosome-scale. A haplotype assembled only to contigs can first be
placed on a scaffolded haplotype of the same individual, for example with minimap2.

## Input files

Each haplotype is one FASTA file: plain, gzip or BGZF. Plain gzip cannot be read at random,
so it is recompressed to BGZF (or decompressed) into `<outdir>/inputs/`; a FASTA in a
directory you cannot write to is linked from there so its index can be written. With
`--fasta hap1.fa hap2.fa ...` the files are labelled HAP1, HAP2, ... in order (written to
`<outdir>/manifest.tsv`). If one haplotype's headers carry chromosome numbers and
another's do not, all are numbered automatically.

## Manifests

A manifest (`--manifest`, in place of `--fasta`) is a TSV of
`<fasta_path>\t<haplotype_label|AUTO>`, one row per assembly file. Use an explicit label
(`HAP1`, `HAP2`, ...) when one file is exactly one haplotype copy, and `AUTO` when one file
holds several haplotype copies told apart by their headers (`--hap-regex` or the default
above). Lines starting with `#` are comments.

```
/data/sp/sp.hap1.fa.gz	HAP1
/data/sp/sp.hap2.fa.gz	HAP2
```

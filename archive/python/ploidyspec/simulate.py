"""
Synthetic haplotype-resolved assemblies with a known answer, for end-to-end
testing and for calibrating thresholds against ground truth.

Every haplotype except HAP1 also carries a transposition (a block of 8-14% of
the chromosome, cut from 42-50% along it and reinserted at the start) and an
inversion (8%, at 65-85%), so copies are not collinear: coordinates are out of
register from the start of the chromosome, as between real independently
assembled haplotypes. Equal-coordinate window comparisons break on this;
position-free ones must not. Both keep sequence content unchanged: a deletion
of that size is presence/absence variation larger than the simulated allelic
divergence, and reads (correctly) as a divergent copy.

Each scenario writes one FASTA per haplotype (`chromosome: N` in placed
sequences' headers, the format `prepare` reads by default), a manifest, and
`truth.tsv` listing what the pipeline should recover. Sequence is random
(no real genome needed) with transposable-element-like repeat families
inserted at high copy number so the te-markers stage has repeat content to
work with.

Scenarios:
- diploid: 2 haplotypes of one genome.
- autotetraploid: 4 haplotypes, all equally related -- polysomic,
  every chromosome tetrasomic_like.
- autotetraploid_2hap: the same four equivalent copies, but assembled the way a
  two-haplotype curated assembly of a tetraploid is -- each base chromosome
  numbered twice (i and i+n), two copies in each haplotype. The homeologs stage
  pairs (i, i+n); the rediploidization stage pools them and should read the
  four copies as interchangeable (tetrasomic_like).
- allotetraploid: two progenitor genomes diverged from a common ancestor, each
  with its own TE burst (one family across all its chromosomes), numbered as separate chromosomes (1..n from A,
  n+1..2n from B) in 2 haplotypes -- the usual layout of a curated
  allopolyploid assembly. Homeolog pairs (i, i+n) are the expected finding,
  and pooling each pair should read as two separate lineages
  (resolved_lineages).
- rediploidized: an autotetraploid where HAP3/HAP4 have partly split off as a
  second lineage, one mechanism per chromosome:
    chr1  whole-chromosome lineage split           -> resolved_lineages
    chr2  split over the first 40% only            -> partially_resolved
    chr3+chr4 fused in HAP3/HAP4, placed as chr3    -> fusion_lineages (placed long copy)
    chr5+chr6 fused in HAP3/HAP4, unplaced scaffold -> fusion_lineages (unplaced scaffold)
    remaining chromosomes untouched                 -> tetrasomic_like
- residual_tetrasomy: a salmonid-like two-haplotype assembly of an old
  autotetraploid. Homeolog pairs (i, i+n) have diverged like the
  allotetraploid's, except the last `residual_frac` of chr1/chr(1+n) and
  chr2/chr(2+n), which stayed as close as alleles (still pairing and
  exchanging). Two pairs, since one is not enough to read origin from. Every
  chromosome starts with the same satellite array (`satellite_frac` of its
  length), a decoy that is near-identical between all chromosomes, not just
  homeologs. Expected: chr1, chr2, chr(1+n), chr(2+n) partially_resolved, the other pooled
  pairs resolved_lineages, and no residual tetrasomy in the satellites.
- allotriploid_one_file: an AAB triploid assembled the way icStrMela3 is --
  HAP1's file holds both its A set (chr1..n) and the B set, numbered n+1..2n,
  HAP2 the other A set. B is a progenitor diverged like the allotetraploid's.
  The matrix stage must split B out as a third copy (HAP1B) of chr1..n, and
  every chromosome reads one_divergent_copy with HAP1B the odd copy.
- segmental_homeology: an old duplication followed by karyotype change, in
  two haplotypes. Four ancestral chromosomes a-d were duplicated into
  diverged copies P and Q (as the allotetraploid's progenitors); since then
  P.a and P.b have fused into chr1 while Q.a (chr2) and Q.b (chr3) stayed
  apart, and c and d stayed as whole pairs (chr4/chr5, chr6/chr7). HAP1's
  chr4 carries Q.c sequence over its first `exchange_frac` (a homeologous
  exchange). Expected: the homeology map finds chr1's arms on chr2 and chr3
  (chr1 has two partners), and the exchange is read on chr4 from HAP1 only.
  Each chromosome's TE burst is its own family.
- segmental_shared_te: segmental_homeology, but P and Q each carry one TE
  family across all their chromosomes (a burst spread through a progenitor
  genome). The progenitor's other chromosomes then share the family's
  k-mers with every window, so the homeology map must still find chr1's two
  partners (it does with repeat k-mers left out, the --map-max-count default).
- autotetraploid_ibd: the autotetraploid with recent identity by descent --
  HAP2 copies HAP1 over most of chr1 and HAP4 copies HAP3 over an overlapping
  stretch (the ddLepDrab1 chr09 pattern), HAP2 copies HAP1 over half of chr2.
  Near-identical pairs make within-pair distance ~0 and fake a lineage split;
  expected: every chromosome tetrasomic_like, the tracts in ibd_tracts.tsv.
- mislabelled: the autotetraploid, but HAP4's file numbers its chromosomes in a
  shifted order (its chr1 is really chr2, ...) and HAP3's file swaps chr5 and
  chr6 -- the ddLepDrab1 and ddHesMatr1 assembly-labelling problems. The
  matrix stage must relabel them and the result must read like the
  autotetraploid (every chromosome tetrasomic_like).
"""

import csv
import os

import numpy as np

from .common import log

SCENARIOS = ("diploid", "autotetraploid", "autotetraploid_2hap", "allotetraploid", "rediploidized",
             "mislabelled", "residual_tetrasomy", "allotriploid_one_file", "segmental_homeology",
             "segmental_shared_te", "autotetraploid_ibd")
COMPLEMENT = np.array([3, 2, 1, 0], dtype=np.uint8)  # A<->T, C<->G in 0..3 coding
LETTERS = np.frombuffer(b"ACGT", dtype=np.uint8)

DEFAULTS = dict(
    n_chrom=8,
    chrom_len=1_500_000,
    het=0.002,  # per-haplotype substitution rate from its lineage
    lineage_div=0.02,  # divergence of a rediploidized lineage
    allo_div=0.03,  # each progenitor's divergence from the common ancestor
    te_families=2,
    te_len=1000,
    te_copies=120,  # per chromosome per family: clears te-markers' --min-count 100
    te_copy_div=0.01,
    rearrange=True,  # transposition + inversion in every haplotype but HAP1
    residual_frac=0.6,  # residual_tetrasomy: terminal share of chr1-2/chr(1-2+n) left undiverged
    satellite_frac=0.3,  # residual_tetrasomy: shared satellite array at every chromosome start
    satellite_unit=2000,
    exchange_frac=0.5,  # segmental_homeology: share of HAP1 chr4 replaced by its homeolog
    ibd_div=0.00004,  # autotetraploid_ibd: residual divergence inside an IBD tract (het / 50)
)


class Simulator:
    def __init__(self, seed, **params):
        self.rng = np.random.default_rng(seed)
        self.p = {**DEFAULTS, **params}

    def random_seq(self, n):
        return self.rng.choice(4, size=n, p=[0.3, 0.2, 0.2, 0.3]).astype(np.uint8)

    def mutate(self, seq, rate, start=0, end=None):
        """Substitutions at `rate` within seq[start:end]; returns a new array."""
        out = seq.copy()
        end = len(seq) if end is None else end
        hit = np.flatnonzero(self.rng.random(end - start) < rate) + start
        out[hit] = (out[hit] + self.rng.integers(1, 4, size=len(hit))) % 4
        return out

    def te_family(self):
        return self.random_seq(self.p["te_len"])

    def insert_copies(self, seq, family, copies):
        """Insert `copies` slightly diverged copies of `family` at random positions."""
        cuts = np.sort(self.rng.integers(0, len(seq), size=copies))
        parts, prev = [], 0
        for c in cuts:
            parts.append(seq[prev:c])
            parts.append(self.mutate(family, self.p["te_copy_div"]))
            prev = c
        parts.append(seq[prev:])
        return np.concatenate(parts)

    def genome(self, n_chrom, families):
        chroms = []
        for _ in range(n_chrom):
            s = self.random_seq(self.p["chrom_len"])
            for fam in families:
                s = self.insert_copies(s, fam, self.p["te_copies"])
            chroms.append(s)
        return chroms

    def burst(self, seq, family=None):
        """Lineage-specific TE burst: `family` (a new one when None) at high copy
        number. A progenitor genome passes one family for all its chromosomes, as
        a TE expanding in it spreads genome-wide (what te-subgenomes looks for)."""
        return self.insert_copies(seq, self.te_family() if family is None else family, self.p["te_copies"])

    def haplotypes(self, chroms, n_hap):
        return [[self.mutate(c, self.p["het"]) for c in chroms] for _ in range(n_hap)]

    def satellite(self, unit, length):
        """A tandem array of slightly diverged copies of one repeat unit."""
        n = max(1, length // len(unit))
        return np.concatenate([self.mutate(unit, self.p["te_copy_div"]) for _ in range(n)])

    def rearrange(self, seq):
        """A transposition (a block of 8-14% of chrom_len cut from 42-50% along
        and reinserted at the start) and an inversion (8% of chrom_len,
        starting 65-85% along). Content and length are unchanged."""
        L = self.p["chrom_len"]
        n = len(seq)
        t_start = int(self.rng.uniform(0.42, 0.50) * n)
        t_len = int(self.rng.uniform(0.08, 0.14) * L)
        block = seq[t_start:t_start + t_len]
        seq = np.concatenate([block, seq[:t_start], seq[t_start + t_len:]])
        i_start = int(self.rng.uniform(0.65, 0.85) * len(seq))
        i_end = min(len(seq), i_start + int(0.08 * L))
        return np.concatenate([seq[:i_start], COMPLEMENT[seq[i_start:i_end][::-1]], seq[i_end:]])


def to_text(seq):
    return LETTERS[seq].tobytes().decode()


def write_fasta(path, records):
    with open(path, "w") as f:
        for name, desc, seq in records:
            f.write(f">{name} {desc}\n" if desc else f">{name}\n")
            text = to_text(seq)
            for i in range(0, len(text), 80):
                f.write(text[i : i + 80] + "\n")


def build_scenario(name, seed, params):
    """Returns ({hap: [(seq_name, description, seq)]}, [truth rows])."""
    sim = Simulator(seed, **params)
    p = sim.p
    n = p["n_chrom"]
    ancestral = [sim.te_family() for _ in range(p["te_families"])]

    def placed(hap, chrom, seq):
        return (f"{hap}_chr{chrom}", f"chromosome: {chrom}", seq)

    haps, truth = {}, []
    if name in ("diploid", "autotetraploid"):
        n_hap = 2 if name == "diploid" else 4
        genome = sim.genome(n, ancestral)
        for i, chroms in enumerate(sim.haplotypes(genome, n_hap), 1):
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        state = "not_assessable" if n_hap == 2 else "tetrasomic_like"
        truth = [dict(chrom=f"chr{c:02d}", copy_state=state, fusion="", homeolog="")
                 for c in range(1, n + 1)]

    elif name == "autotetraploid_2hap":
        genome = sim.genome(n, ancestral)
        copies = sim.haplotypes(genome, 4)
        for i in (1, 2):
            chroms = copies[i - 1] + copies[i + 1]
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        for c in range(1, 2 * n + 1):
            partner = c + n if c <= n else c - n
            truth.append(dict(chrom=f"chr{c:02d}", copy_state="tetrasomic_like",
                              fusion="", homeolog=f"chr{partner:02d}"))

    elif name == "allotetraploid":
        ancestor = sim.genome(n, ancestral)
        progenitors = []
        for _ in range(2):
            fam = sim.te_family()
            chroms = [sim.burst(sim.mutate(c, p["allo_div"]), fam) for c in ancestor]
            progenitors.append(chroms)
        genome = progenitors[0] + progenitors[1]
        for i, chroms in enumerate(sim.haplotypes(genome, 2), 1):
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        for c in range(1, 2 * n + 1):
            partner = c + n if c <= n else c - n
            truth.append(dict(chrom=f"chr{c:02d}", copy_state="resolved_lineages",
                              fusion="", homeolog=f"chr{partner:02d}"))

    elif name == "rediploidized":
        if n < 6:
            raise SystemExit("rediploidized scenario needs --n-chrom >= 6")
        genome = sim.genome(n, ancestral)
        d = p["lineage_div"]
        L = p["chrom_len"]
        # lineage X (HAP1/HAP2) is the ancestral genome; lineage Y (HAP3/HAP4)
        # differs from it on chr1-chr6 only
        y = list(genome)
        y[0] = sim.burst(sim.mutate(genome[0], d))
        y[1] = sim.mutate(genome[1], d, 0, int(0.4 * L))
        fused_34 = sim.burst(sim.mutate(np.concatenate([genome[2], genome[3]]), d))
        fused_56 = sim.burst(sim.mutate(np.concatenate([genome[4], genome[5]]), d))
        for i in (1, 2):
            chroms = [sim.mutate(c, p["het"]) for c in genome]
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        for i in (3, 4):
            hap = f"HAP{i}"
            recs = [placed(hap, 1, sim.mutate(y[0], p["het"])),
                    placed(hap, 2, sim.mutate(y[1], p["het"])),
                    placed(hap, 3, sim.mutate(fused_34, p["het"])),
                    (f"{hap}_fused_5_6", "", sim.mutate(fused_56, p["het"]))]
            recs += [placed(hap, c, sim.mutate(genome[c - 1], p["het"])) for c in range(7, n + 1)]
            haps[hap] = recs
        expected = {1: ("resolved_lineages", ""), 2: ("partially_resolved", ""),
                    3: ("fusion_lineages", "chr04"), 4: ("fusion_lineages", "chr03"),
                    5: ("fusion_lineages", "chr06"), 6: ("fusion_lineages", "chr05")}
        for c in range(1, n + 1):
            state, partner = expected.get(c, ("tetrasomic_like", ""))
            truth.append(dict(chrom=f"chr{c:02d}", copy_state=state, fusion=partner, homeolog=""))
    elif name == "residual_tetrasomy":
        ancestor = sim.genome(n, ancestral)
        cut = int((1 - p["residual_frac"]) * len(ancestor[0]))
        progenitors = []
        for _ in range(2):
            # chr1's and chr2's tails kept pairing with their homeologs: no
            # divergence and no lineage-private TE burst there (exchange would
            # share insertions)
            fam = sim.te_family()
            chroms = [np.concatenate([sim.burst(sim.mutate(c[:cut], p["allo_div"]), fam), c[cut:]]) if i < 2
                      else sim.burst(sim.mutate(c, p["allo_div"]), fam) for i, c in enumerate(ancestor)]
            progenitors.append(chroms)
        unit = sim.random_seq(p["satellite_unit"])
        sat_len = int(p["satellite_frac"] * p["chrom_len"])
        genome = [np.concatenate([sim.satellite(unit, sat_len), c]) for c in progenitors[0] + progenitors[1]]
        for i, chroms in enumerate(sim.haplotypes(genome, 2), 1):
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        for c in range(1, 2 * n + 1):
            partner = c + n if c <= n else c - n
            state = "partially_resolved" if c in (1, 2, 1 + n, 2 + n) else "resolved_lineages"
            truth.append(dict(chrom=f"chr{c:02d}", copy_state=state, fusion="", homeolog=f"chr{partner:02d}"))
    elif name == "allotriploid_one_file":
        ancestor = sim.genome(n, ancestral)
        a, b = ([sim.burst(sim.mutate(c, p["allo_div"]), fam) for c in ancestor]
                for fam in (sim.te_family(), sim.te_family()))
        a1, a2 = sim.haplotypes(a, 2)
        haps["HAP1"] = ([placed("HAP1", c, s) for c, s in enumerate(a1, 1)]
                        + [placed("HAP1", c + n, s) for c, s in enumerate(b, 1)])
        haps["HAP2"] = [placed("HAP2", c, s) for c, s in enumerate(a2, 1)]
        truth = [dict(chrom=f"chr{c:02d}", copy_state="one_divergent_copy", fusion="", homeolog="")
                 for c in range(1, n + 1)]
    elif name in ("segmental_homeology", "segmental_shared_te"):
        ancestor = sim.genome(4, ancestral)
        if name == "segmental_homeology":
            # a private family per chromosome
            P, Q = ([sim.burst(sim.mutate(c, p["allo_div"])) for c in ancestor] for _ in range(2))
        else:
            # one family across each progenitor, as a TE expanding in it spreads genome-wide:
            # the progenitor's other chromosomes share it, so they become every window's
            # second-best match unless repeat k-mers are left out (homeology-map --map-max-count)
            P, Q = ([sim.burst(sim.mutate(c, p["allo_div"]), fam) for c in ancestor]
                    for fam in (sim.te_family(), sim.te_family()))
        genome = [np.concatenate([P[0], P[1]]), Q[0], Q[1], P[2], Q[2], P[3], Q[3]]
        h1, h2 = sim.haplotypes(genome, 2)
        cut = int(p["exchange_frac"] * len(h1[3]))
        h1[3] = np.concatenate([sim.mutate(Q[2], p["het"])[:cut], h1[3][cut:]])
        haps["HAP1"] = [placed("HAP1", c, s) for c, s in enumerate(h1, 1)]
        haps["HAP2"] = [placed("HAP2", c, s) for c, s in enumerate(h2, 1)]
        partners = {1: "chr02,chr03", 2: "chr01", 3: "chr01", 4: "chr05", 5: "chr04", 6: "chr07", 7: "chr06"}
        truth = [dict(chrom=f"chr{c:02d}", copy_state="", fusion="", homeolog=partners[c])
                 for c in range(1, 8)]
    elif name == "autotetraploid_ibd":
        # recent identity by descent in a polysomic autotetraploid (selfing or a
        # bottleneck): on chr1 HAP2 copies HAP1 over 5-80% and HAP4 copies HAP3 over
        # 25-95%, overlapping like the ddLepDrab1 chr09 tracts; on chr2 only HAP2
        # copies HAP1 (40-90%). No lineages anywhere: every chromosome tetrasomic_like.
        genome = sim.genome(n, ancestral)
        copies = sim.haplotypes(genome, 4)

        def copy_tract(src, dst, chrom, lo, hi):
            a, b = int(lo * len(copies[src][chrom])), int(hi * len(copies[src][chrom]))
            seg = sim.mutate(copies[src][chrom][a:b], p["ibd_div"])
            copies[dst][chrom] = np.concatenate([copies[dst][chrom][:a], seg, copies[dst][chrom][b:]])

        copy_tract(0, 1, 0, 0.05, 0.80)
        copy_tract(2, 3, 0, 0.25, 0.95)
        copy_tract(0, 1, 1, 0.40, 0.90)
        for i, chroms in enumerate(copies, 1):
            haps[f"HAP{i}"] = [placed(f"HAP{i}", c, s) for c, s in enumerate(chroms, 1)]
        truth = [dict(chrom=f"chr{c:02d}", copy_state="tetrasomic_like", fusion="", homeolog="")
                 for c in range(1, n + 1)]
    elif name == "mislabelled":
        genome = sim.genome(n, ancestral)
        for i, chroms in enumerate(sim.haplotypes(genome, 4), 1):
            labels = list(range(1, n + 1))
            if i == 4:  # file numbers chromosomes shifted by one: its chr k is chr k+1
                labels = [n] + labels[:-1]
            if i == 3:  # chr5 and chr6 swapped
                labels[4], labels[5] = 6, 5
            haps[f"HAP{i}"] = [placed(f"HAP{i}", lab, s) for lab, s in sorted(
                zip(labels, chroms), key=lambda x: x[0])]
        truth = [dict(chrom=f"chr{c:02d}", copy_state="tetrasomic_like", fusion="", homeolog="")
                 for c in range(1, n + 1)]
    else:
        raise SystemExit(f"unknown scenario {name!r}; choose from {', '.join(SCENARIOS)}")
    if p["rearrange"]:
        for hap in list(haps)[1:]:
            haps[hap] = [(nm, desc, sim.rearrange(s)) for nm, desc, s in haps[hap]]
    return haps, truth


def simulate(scenario, outdir, seed, params):
    names = SCENARIOS if scenario == "all" else (scenario,)
    for i, name in enumerate(names):
        sdir = os.path.abspath(os.path.join(outdir, name))
        os.makedirs(sdir, exist_ok=True)
        log(f"simulating {name} -> {sdir}")
        haps, truth = build_scenario(name, seed + i, params)
        with open(os.path.join(sdir, "manifest.tsv"), "w") as m:
            m.write("# fasta_path\thap_label\n")
            for hap, records in haps.items():
                path = os.path.join(sdir, f"{name}.{hap}.fa")
                write_fasta(path, records)
                m.write(f"{os.path.basename(path)}\t{hap}\n")
        with open(os.path.join(sdir, "truth.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["chrom", "copy_state", "fusion", "homeolog"],
                               delimiter="\t")
            w.writeheader()
            w.writerows(truth)
    return [os.path.join(outdir, n) for n in names]

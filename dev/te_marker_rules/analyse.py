"""The TE-marker rules compared (dev/te_marker_rules/README.md): python3 analyse.py [EXP]

Reads EXP/<species>.rules.tsv (ploidyspec te-marker-rules) for the species in
species.tsv and, from each species' own outputs, the published te_markers_summary.tsv
and the lineage groups of te_marker_fraction_by_lineage.tsv. Writes EXP/pairs.tsv (every
pair, every rule), EXP/species.tsv (per species and rule) and EXP/groups.tsv, and prints:

1. validation: the floor rule (te-markers' own) must give the published marker counts;
2. per rule, the marker fraction of homolog pairs (diploid, auto, allo copies within a
   subgenome) against homeolog pairs (wheat A x B, the simulated AAB's B copy against an
   A copy), and the lineage split (cross / within mean fraction, subgenome_report's) of
   the species with >= 3 copies, grouped by label;
3. the floor artefacts: floor markers the true counts do not support (not raw2 markers).
"""

import csv
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = sys.argv[1] if len(sys.argv) > 1 else "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-exp/te_marker_rules"
RESULTS = "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results"
GOLDEN = "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden/runs/oracle"
RULES = ["floor", "raw2", "raw4", "e1", "e2"]


def tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))


def species():
    out = []
    with open(os.path.join(HERE, "species.tsv")) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            sp, src, label, why = line.rstrip("\n").split("\t")
            out.append((sp, RESULTS if src == "results" else GOLDEN, label, why))
    return out


def frac(r):
    d = int(r["n_highcopy_a"]) + int(r["n_highcopy_b"])
    return (int(r["n_markers_a"]) + int(r["n_markers_b"])) / d if d > 0 else 0.0


def homeolog_pairs(sp, src, pairs):
    """Pairs known to be homeologs: wheat A x B (every pair), and in the simulated AAB
    every pair with the B copy (HAP1B, the extra set split out of HAP1's file)."""
    if sp == "lpTriTurg1_AB":
        return set(pairs)
    if sp == "sim_allotriploid_one_file":
        return {p for p in pairs if "HAP1B" in p[0] or "HAP1B" in p[1]}
    return set()


def main():
    pair_rows, sp_rows, report = [], [], []
    bad_validation = 0
    by_label = {}
    for sp, src, label, why in species():
        path = os.path.join(EXP, f"{sp}.rules.tsv")
        if not os.path.exists(path):
            print(f"  {sp}: no {path}")
            continue
        rows = tsv(path)
        sdir = os.path.join(src, sp, "subgenomes")
        pub = {(r["unit_a"], r["unit_b"]): r for r in tsv(os.path.join(sdir, "te_markers_summary.tsv"))}
        mine = {(r["unit_a"], r["unit_b"]): r for r in rows if r["rule"] == "floor"}
        same = sum(1 for k, r in mine.items() if k in pub and all(
            r[c] == pub[k][c] for c in ("n_markers_a", "n_markers_b", "n_highcopy_a", "n_highcopy_b")))
        if same != len(mine) or len(mine) != len(pub):
            bad_validation += 1
            report.append(f"  VALIDATION {sp}: floor rule matches {same} of {len(mine)} pairs ({len(pub)} published)")
        lin_path = os.path.join(sdir, "te_marker_fraction_by_lineage.tsv")
        lineage = tsv(lin_path) if os.path.exists(lin_path) else []
        homeo = homeolog_pairs(sp, src, list(mine))
        floor_n = sum(int(r["n_markers_a"]) + int(r["n_markers_b"]) for r in mine.values())
        raw2_n = sum(int(r["n_markers_a"]) + int(r["n_markers_b"]) for r in rows if r["rule"] == "raw2")
        chrom_of = {(r["unit_a"], r["unit_b"]): r["chrom"] for r in rows}
        for rule in RULES:
            fr = {(r["unit_a"], r["unit_b"]): frac(r) for r in rows if r["rule"] == rule}
            for k, v in fr.items():
                pair_rows.append(dict(species=sp, label=label, unit_a=k[0], unit_b=k[1], rule=rule,
                                      kind="homeolog" if k in homeo else "homolog", fraction=f"{v:.6f}"))
            homol = [v for k, v in fr.items() if k not in homeo]
            homeol = [v for k, v in fr.items() if k in homeo]
            splits = []
            for lr in lineage:
                ga = set(lr["group_a"].split(","))
                within, cross = [], []
                for (a, b), v in fr.items():
                    if chrom_of[(a, b)] != lr["chrom"]:
                        continue
                    (within if (a in ga) == (b in ga) else cross).append(v)
                if within and cross and statistics.mean(within) > 0:
                    splits.append(statistics.mean(cross) / statistics.mean(within))
            row = dict(species=sp, label=label, rule=rule, n_pairs=len(fr),
                       homolog_mean=f"{statistics.mean(homol):.4f}" if homol else "",
                       homeolog_mean=f"{statistics.mean(homeol):.4f}" if homeol else "",
                       n_lineage=len(splits),
                       split_median=f"{statistics.median(splits):.3f}" if splits else "",
                       n_split_ge2=sum(s >= 2 for s in splits) if splits else "",
                       floor_artefact_share=f"{1 - raw2_n / floor_n:.4f}" if floor_n else "")
            sp_rows.append(row)
            by_label.setdefault((label, rule), []).append(row)
    write(os.path.join(EXP, "pairs.tsv"), pair_rows)
    write(os.path.join(EXP, "species.tsv"), sp_rows)

    print("== 1. validation (floor rule against the published te_markers_summary.tsv)")
    print("\n".join(report) if report else "  every species: the floor rule gives the published counts, pair for pair")

    print("\n== 2a. marker fraction of homolog pairs (noise) and homeolog pairs (signal), mean over species")
    print(f"{'label':20s}" + "".join(f"{r:>10s}" for r in RULES))
    labels = sorted({k[0] for k in by_label})
    group_rows = []
    for label in labels:
        vals = []
        for rule in RULES:
            v = [float(r["homolog_mean"]) for r in by_label[(label, rule)] if r["homolog_mean"]]
            vals.append(statistics.mean(v) if v else float("nan"))
            group_rows.append(dict(label=label, rule=rule, homolog_mean=f"{vals[-1]:.4f}"))
        print(f"{label:20s}" + "".join(f"{x:10.4f}" for x in vals))
    for sp in ("lpTriTurg1_AB", "sim_allotriploid_one_file"):
        line = []
        for rule in RULES:
            r = next((r for r in sp_rows if r["species"] == sp and r["rule"] == rule), None)
            line.append(f"{float(r['homeolog_mean']):10.4f}" if r and r["homeolog_mean"] else f"{'':>10s}")
        print(f"{sp + ' homeologs':20s}" + "".join(line))
    print("\n   signal / noise: homeolog mean over the diploid's homolog mean")
    dip = {r["rule"]: float(r["homolog_mean"]) for r in sp_rows if r["species"] == "ddMalSylv1"}
    for sp in ("lpTriTurg1_AB", "sim_allotriploid_one_file"):
        line = []
        for rule in RULES:
            r = next((r for r in sp_rows if r["species"] == sp and r["rule"] == rule), None)
            line.append(f"{float(r['homeolog_mean']) / dip[rule]:10.2f}" if r and r["homeolog_mean"] and dip.get(rule)
                        else f"{'':>10s}")
        print(f"{sp:20s}" + "".join(line))

    print("\n== 2b. lineage split (cross / within), median per species")
    print(f"{'species':26s}{'label':16s}" + "".join(f"{r:>8s}" for r in RULES))
    for sp, src, label, why in species():
        rr = [r for r in sp_rows if r["species"] == sp]
        if not rr or not any(r["split_median"] for r in rr):
            continue
        print(f"{sp:26s}{label:16s}" + "".join(f"{float(r['split_median']):8.2f}" if r["split_median"] else f"{'-':>8s}"
                                              for r in rr))
    print("\n   separation: te-subgenomes species against auto + none species (median splits)")
    for rule in RULES:
        pos = [float(r["split_median"]) for r in sp_rows if r["rule"] == rule and r["label"] in ("te_subgenomes", "sim_allo")
               and r["split_median"]]
        neg = [float(r["split_median"]) for r in sp_rows if r["rule"] == rule and r["label"] in ("auto", "none", "sim_auto")
               and r["split_median"]]
        if pos and neg:
            auc = sum((p > n) + 0.5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg))
            print(f"  {rule:6s} positive {statistics.median(pos):.2f} (min {min(pos):.2f})  negative "
                  f"{statistics.median(neg):.2f} (max {max(neg):.2f})  AUC {auc:.2f} ({len(pos)} vs {len(neg)})")
    write(os.path.join(EXP, "groups.tsv"), group_rows)

    print("\n== 3. floor artefacts: share of the floor rule's markers the true counts do not support (not raw2)")
    for sp, src, label, why in species():
        r = next((r for r in sp_rows if r["species"] == sp and r["rule"] == "floor"), None)
        if r and r["floor_artefact_share"]:
            print(f"  {sp:26s}{label:16s}{100 * float(r['floor_artefact_share']):6.1f}%")
    return 1 if bad_validation else 0


def write(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())

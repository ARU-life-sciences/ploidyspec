"""The TE-marker rule's effect on the panel (after panel_run.sh):
python3 panel_compare.py [EXP] [A B]   (two run dirs under EXP/panel, default floor enrich)

For every species run under both rules (EXP/panel/{floor,enrich}/<species>/), compares:
- the copy state of every chromosome (rediploidization_by_chrom.tsv), with both TE contrasts;
- the four summary answers (summary.tsv): the answer text up to its first colon, and the
  confidence;
- the median TE contrast (te_marker_fraction_by_lineage.tsv).
Also the floor run against the published outputs (ploidyspec-results), which shows how far
today's code is from the published results apart from the rule (copy states only).
Writes EXP/panel/changes.tsv (one row per changed chromosome or answer) and prints a summary.
"""

import csv
import os
import statistics
import sys
from collections import Counter

EXP = sys.argv[1] if len(sys.argv) > 1 else "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-exp/te_marker_rules"
RESULTS = "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/results"


def tsv(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def states(d):
    rows = tsv(os.path.join(d, "rediploidization", "rediploidization_by_chrom.tsv")) or []
    return {r["chrom"]: r for r in rows}


def head(text):
    return text.split(":")[0].split(".")[0].strip()


def contrast(row, col):
    v = row.get(col, "")
    if not v:
        return None
    x = float(v)
    return (x - 1) / (x + 1) if col == "te_split" else x


A, B = (sys.argv[2], sys.argv[3]) if len(sys.argv) > 3 else ("floor", "enrich")


def main():
    species = open(os.path.join(EXP, "panel", "species.txt")).read().split()
    changes, trans, ans_changes = [], Counter(), Counter()
    n_done, n_sp_state, n_chrom, n_chrom_changed, drift = 0, 0, 0, 0, Counter()
    te_med = []
    for sp in species:
        f, e = (os.path.join(EXP, "panel", rule, sp) for rule in (A, B))
        if not (os.path.exists(os.path.join(f, "summary.tsv")) and os.path.exists(os.path.join(e, "summary.tsv"))):
            continue
        n_done += 1
        sf, se = states(f), states(e)
        changed_here = 0
        for chrom, rf in sf.items():
            re_ = se.get(chrom)
            if re_ is None:
                continue
            n_chrom += 1
            if rf["copy_state"] != re_["copy_state"]:
                changed_here += 1
                trans[(rf["copy_state"], re_["copy_state"])] += 1
                changes.append(dict(species=sp, kind="copy_state", item=chrom, floor=rf["copy_state"],
                                    enrich=re_["copy_state"],
                                    detail=f"te_contrast {rf.get('te_contrast', '')} -> {re_.get('te_contrast', '')}; "
                                           f"dist_split {rf.get('dist_split', '')}; extent {rf.get('split_extent', '')}"))
        n_chrom_changed += changed_here
        n_sp_state += changed_here > 0
        af = {r["question"]: r for r in tsv(os.path.join(f, "summary.tsv"))}
        ae = {r["question"]: r for r in tsv(os.path.join(e, "summary.tsv"))}
        for q, rf in af.items():
            r2 = ae.get(q)
            if r2 and (head(rf["answer"]) != head(r2["answer"]) or rf["confidence"] != r2["confidence"]):
                ans_changes[q] += 1
                changes.append(dict(species=sp, kind=f"answer:{q}", item=q,
                                    floor=f"{head(rf['answer'])} [{rf['confidence']}]",
                                    enrich=f"{head(r2['answer'])} [{r2['confidence']}]", detail=""))
        lf = tsv(os.path.join(f, "subgenomes", "te_marker_fraction_by_lineage.tsv")) or []
        le = tsv(os.path.join(e, "subgenomes", "te_marker_fraction_by_lineage.tsv")) or []
        cf = [float(r["split_contrast"]) for r in lf if r["split_contrast"]]
        ce = [float(r["split_contrast"]) for r in le if r["split_contrast"]]
        if cf or ce:
            te_med.append((sp, statistics.median(cf) if cf else None, statistics.median(ce) if ce else None, len(cf), len(ce)))
        # drift: the floor run against the published copy states
        pub = states(os.path.join(RESULTS, sp))
        for chrom, rf in sf.items():
            if chrom in pub:
                drift["same" if pub[chrom]["copy_state"] == rf["copy_state"] else "differ"] += 1
    with open(os.path.join(EXP, "panel", "changes.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["species", "kind", "item", "floor", "enrich", "detail"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(changes)
    print(f"{n_done} of {len(species)} species run under both rules")
    print(f"\ncopy states: {n_chrom_changed} of {n_chrom} chromosomes change, in {n_sp_state} species")
    for (a, b), n in trans.most_common():
        print(f"  {a:20s} -> {b:20s} {n}")
    print("\nsummary answers that change (first clause or confidence):")
    for q, n in ans_changes.most_common():
        print(f"  {q:24s} {n} species")
    for c in changes:
        if c["kind"].startswith("answer"):
            print(f"    {c['species']:14s} {c['item']:22s} {c['floor']}  ->  {c['enrich']}")
    print("\nmedian TE contrast per species (floor -> enrich; chromosomes with a value)")
    for sp, a, b, na, nb in sorted(te_med, key=lambda x: -(x[2] if x[2] is not None else -9)):
        fa = f"{a:.3f}" if a is not None else "  -  "
        fb = f"{b:.3f}" if b is not None else "  -  "
        print(f"  {sp:14s} {fa} -> {fb}   ({na} -> {nb})")
    print(f"\nfloor run against the published copy states: {drift['same']} same, {drift['differ']} differ "
          "(code drift since those runs, not the rule)")


if __name__ == "__main__":
    main()

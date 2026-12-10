"""Golden cases for the FastK -> mmkt engine swap (phase 0/1; see README.md).

Each case is (name, manifest, extra ploidyspec args, memory GB, threads, hours).
Simulated cases use the end-to-end test's settings (tests/test_end_to_end.py
RUN_ARGS), panel species the panel's (workflows/sanger/run_one.sh with --full)."""
import csv
import os

GOLDEN = os.environ.get("GOLDEN", "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-golden")
JOBS = "/lustre/scratch122/tol/teams/blaxter/users/mb39/ploidyspec-results/workflows/sanger/jobs.tsv"

SIM_SCENARIOS = ("diploid", "autotetraploid", "autotetraploid_2hap", "allotetraploid", "rediploidized",
                 "mislabelled", "residual_tetrasomy", "allotriploid_one_file", "segmental_homeology",
                 "segmental_shared_te", "autotetraploid_ibd")
SIM_ARGS = ["--k", "15,23", "--min-len", "400000", "--window", "100000", "--min-segment-bp", "200000",
            "--residual-min-run", "3", "--with-te-markers", "--with-windowed-homeologs", "--threads", "4"]
PANEL_ARGS = ["--k", "11,13,15,17,19,23", "--window-k", "15", "--min-len", "1000000", "--window", "250000",
              "--full", "--threads", "8"]
# name: (memory GB, hours); 8 threads each
SPECIES = {"drRosCani1": (48, 24), "ddLepDrab1": (48, 24), "ddEmpNigr1": (48, 24),
           "ddHesMatr1": (160, 48), "OncMaso1": (96, 48), "SchCurv1": (96, 48)}


def _panel_args(sp):
    with open(JOBS) as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and row[0] == sp:
                manifest, regex, hap = row[1], row[2] if len(row) > 2 else "", row[3] if len(row) > 3 else ""
                args = []
                for pat in filter(None, regex.split("|")):
                    args += ["--chrom-regex", pat]
                if hap:
                    args += ["--hap-regex", hap]
                return manifest, args
    raise KeyError(sp)


def cases():
    out = {}
    for s in SIM_SCENARIOS:
        out[f"sim_{s}"] = (os.path.join(GOLDEN, "inputs", "sim", s, "manifest.tsv"), SIM_ARGS, 8, 4, 2)
    for sp, (mem, hours) in SPECIES.items():
        manifest, args = _panel_args(sp)
        out[sp] = (manifest, args + PANEL_ARGS, mem, 8, hours)
    return out


if __name__ == "__main__":
    for name, (manifest, args, mem, threads, hours) in cases().items():
        print(f"{name}\t{mem}G\t{threads}\t{hours}h\t{manifest}\t{' '.join(args)}")

"""Writes pynum_vectors.tsv: KIND, INPUT, EXPECTED as Python 3.12 / numpy 2.2
compute them, for src/pynum.rs's test. python3 make_pynum_vectors.py > pynum_vectors.tsv"""
import random
import statistics
import sys

import numpy as np

rng = random.Random(42)
out = [f"# python {sys.version.split()[0]}, numpy {np.__version__}"]


def floats(n):
    kind = rng.choice(["dist6", "dist", "mixed", "z"])
    if kind == "dist6":
        return [round(rng.uniform(0.0, 0.2), 6) for _ in range(n)]
    if kind == "dist":
        return [rng.uniform(0.0, 0.2) for _ in range(n)]
    if kind == "z":
        return [rng.gauss(0, 3) for _ in range(n)]
    return [rng.choice([1e-6, 1e-3, 1, 1e3, 1e8]) * rng.random() * rng.choice([1, -1]) for _ in range(n)]


def row(kind, xs, want):
    out.append(f"{kind}\t{','.join(repr(x) for x in xs)}\t{want}")


for _ in range(150):
    xs = floats(rng.choice([rng.randint(1, 12), rng.randint(1, 120)]))
    row("stats", xs, f"{statistics.mean(xs)!r}|{statistics.pstdev(xs)!r}|{statistics.median(xs)!r}")
for _ in range(50):
    xs = [round(x, 6) for x in floats(rng.choice([rng.randint(1, 20), rng.randint(100, 300)]))]
    a = np.array(xs)
    row("np", xs, f"{float(np.mean(a))!r}|{float(np.median(a))!r}")
for _ in range(60):
    xs = [rng.randint(1_000_000, 900_000_000) for _ in range(rng.randint(1, 6))]
    row("mean_int", xs, repr(float(statistics.mean(xs))))
for _ in range(80):
    items = []
    for _ in range(rng.randint(1, 30)):
        if rng.random() < 0.4:
            items.append(rng.randint(1_000_000, 900_000_000))
        else:
            items.append(statistics.mean([rng.randint(1_000_000, 900_000_000) for _ in range(rng.randint(2, 4))]))
    s = sum(items)
    out.append(f"sum\t{','.join(repr(x) for x in items)}\t{s if isinstance(s, int) else repr(s)}")
gs = [0.0, 1.0, 0.5, 1e-5, 1e-4, 9.99999949e-5, 0.000123456789, 123456.5, 1234567.0, 999999.5, 1e300, 5e-324,
      2.5e-16, 0.05, 1 / 3, 2 / 3, 12345678901.0, -0.00012345]
gs += [10 ** rng.uniform(-320, 10) for _ in range(150)]
for x in gs:
    row("g6", [x], format(x, ".6g"))
    row("g4", [x], format(x, ".4g"))
for seed in [0, 1, 2, 42, 20261021, 2**32 + 7, 2**40 + 5, 123456789]:
    r = random.Random(seed)
    v = list(range(20))
    r.shuffle(v)
    out.append(f"shuffle\t{seed}\t{','.join(map(str, v))}|{r.random()!r}")
print("\n".join(out))

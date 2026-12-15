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
def test_seq(seed, length, kind):
    """The LCG sequence pynum.rs's test_seq builds (see there)."""
    x = seed
    def nxt():
        nonlocal x
        x = (x * 6364136223846793005 + 1442695040888963407) % 2**64
        return b"ACGT"[x >> 62]
    s = bytearray()
    if kind == 1:
        unit = bytes(nxt() for _ in range(37))
        while len(s) < length:
            s.append(unit[len(s) % len(unit)])
    elif kind == 2:
        while len(s) < length:
            if len(s) >= 2000 and len(s) % 1000 == 0:
                start = len(s) - 1700
                s += s[start:start + 300]
            else:
                s.append(nxt())
        del s[length:]
    else:
        s.extend(nxt() for _ in range(length))
    return bytes(s)


import zlib  # noqa: E402

for seed, length, kind in [(1, 1000, 0), (2, 50_000, 0), (3, 250_000, 0), (4, 250_000, 1), (5, 250_000, 2),
                           (6, 1_000_000, 2), (7, 100, 1), (8, 0, 0), (9, 249_999, 0), (10, 2_000_000, 0)]:
    out.append(f"zlib\t{seed},{length},{kind}\t{len(zlib.compress(test_seq(seed, length, kind), 1))}")
for seed, n, k in [(0, 10, 3), (0, 1000, 40), (1, 5000, 2000), (2, 30, 30), (3, 100, 6), (4, 22, 5), (5, 3000, 3)]:
    out.append(f"sample\t{seed},{n},{k}\t{','.join(map(str, random.Random(seed).sample(range(n), k)))}")
for _ in range(40):
    xs = floats(rng.randint(2, 80))
    row("stdev", xs, repr(statistics.stdev(xs)))
for seed in [0, 1, 2, 42, 20261021, 2**32 + 7, 2**40 + 5, 123456789]:
    r = random.Random(seed)
    v = list(range(20))
    r.shuffle(v)
    out.append(f"shuffle\t{seed}\t{','.join(map(str, v))}|{r.random()!r}")
print("\n".join(out))

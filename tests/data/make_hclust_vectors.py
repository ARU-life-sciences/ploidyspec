"""Writes hclust_vectors.tsv for src/hclust.rs: N, condensed distances (repr),
max clusters, scipy's fcluster(linkage(y, "average"), t, "maxclust") labels.
python3 make_hclust_vectors.py > hclust_vectors.tsv"""
import random
import sys

import numpy as np
import scipy
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

rng = random.Random(7)
print(f"# scipy {scipy.__version__}, numpy {np.__version__}")
for case in range(220):
    n = rng.choice([2, 3, 4, 5, 6, 8, 12, 12, 20, 40])
    kind = rng.choice(["ties", "ties", "float32", "smooth"])
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if kind == "ties":
                v = rng.choice([1.0, 1.0, 1.0, 0.5, 0.25, 0.75])
            else:
                v = rng.random() * 2
            d[i, j] = d[j, i] = v
    if kind == "float32":  # as te_subgenomes.cluster: float32 symmetrised, then float64
        d32 = d.astype(np.float32)
        d = ((d32 + d32.T) / 2).astype(np.float64)
    y = squareform(d, checks=False)
    t = rng.randint(2, 5)
    lab = fcluster(linkage(y, method="average"), t, criterion="maxclust")
    print(f"{n}\t{','.join(repr(float(v)) for v in y)}\t{t}\t{','.join(map(str, lab))}")

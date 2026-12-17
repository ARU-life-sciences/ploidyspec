"""
ARCHIVED, NOT MAINTAINED. This is the Python version of ploidyspec, kept only as
the reference the Rust version (the repository root) was validated against, file
for file (dev/golden/), and for `ploidyspec-py simulate`. It gets no fixes or
features: use the Rust `ploidyspec`. See archive/python/README.md.
"""

import os

# One BLAS thread per process unless the caller asked for more. ploidyspec runs its own
# worker processes and threads, and numpy's OpenBLAS otherwise starts one thread per
# allocated core in each of them (te-subgenomes: 8 workers x 8 threads on 8 cores).
# Same outputs, ~30% less CPU in te-subgenomes (drRosCani1, dev/golden/te_threads.py).
# Must run before numpy is first imported; only the BLAS libraries read these.
for _var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

__version__ = "0.4.0"

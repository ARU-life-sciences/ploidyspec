# ploidyspec, Python version: archived

**Archived and not maintained.** This directory holds the Python implementation of
ploidyspec, the tool itself up to 0.3.0. The maintained ploidyspec is the Rust program at
the repository root (`cargo install --path .`), which replaced it in 0.4.0. This code
gets no bug fixes or new features; report and fix problems in the Rust version.

It is kept, still runnable, because:

- it is the reference the Rust version was checked against, output file by output
  file, on 11 simulated genomes and 6 panel species (`dev/golden/`, whose frozen copy of
  this code is the oracle);
- `ploidyspec-py simulate` writes the simulated genomes with a known answer, and
  `tests/test_end_to_end.py` checks a run recovers it; with `PLOIDYSPEC_BIN` naming the
  Rust binary that test runs the Rust version, which is how CI uses it.

To run it (needs samtools and FastK, or mmkt; see the 0.3.0 README in the history):

```
pip install ./archive/python          # installs `ploidyspec-py`
ploidyspec-py simulate --scenario allotetraploid --outdir demo
./archive/python/ploidyspec.sh all --fasta demo/allotetraploid/*.fa --outdir demo/py
python -m unittest discover -s archive/python/tests
```

The figures it drew inline are now drawn by `ploidyspec-plots` (`plots/`, maintained),
from the same plotting code.

# ploidyspec-plots

The figures for a [ploidyspec](../README.md) run. ploidyspec writes tables and no
figures; this draws them from the tables:

```
pip install ./plots                                  # from the repository root
ploidyspec-plots --outdir results/mysp                # every figure of one species
ploidyspec-plots --panel meta --categories cats.tsv   # the panel's poly-space PCA
```

`ploidyspec all` runs it before writing the report when it is on `$PATH` (or named by
`$PLOIDYSPEC_PLOTS`), so `report.html` embeds the figures. Needs Python >= 3.9, numpy
and matplotlib. Tests: `python -m unittest discover -s plots/tests`.

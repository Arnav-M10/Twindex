# Final oriented phase round

See `docs/phase_diagram.md`, “Final compute round”, for the outward-rounded
results and reproduction command. `summary.csv` stores exact rational claims,
leaf counts, timings and paths to the matched input pair and saved paving.

15 completed cells, 30 fresh-process VALID replays, 11 improved upper bounds,
4 non-improvements. Measured generation plus replay: 48.39 minutes;
45-minute budget checked between cells, so the final cell overran it.
All pavings: 512 leaves, depth 4, zero inside leaves, zero numerical failures.
Solver order 32, candidate degree 14, whitened sensor splitting. Entire original
phase Problems preserved, including rounded data and full prior. No trusted
core or theorem changes. Unresolved leaves remain in the outer enclosure.

The four cubic ε = 10⁻⁴ oriented results all have U = 1000. At nine sensors,
the earlier monotone U = 937.5 remains stronger and is retained in the figure.

Environment: Python 3.11.17, NumPy 2.4.6.
Large JSONs are repository evidence; only the summary CSV enters the sdist.
Resuming `studies/oriented_sweep.py --phase-final` skips completed pair/budget
entries. The figure locates completed rows but reads bounds from certificates,
with exact full-Problem matching and the best earlier claims retained.

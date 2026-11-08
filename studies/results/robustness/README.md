# Robustness evidence

`summary.csv` records one exactly checked pair and one full-prior monotone
paving per case at 1,024 leaves. `budget128/summary.csv` repeats the degree-one
and degree-two cases at 128 leaves. Filenames in each CSV are relative to that
CSV's directory. Rational `lower` and `upper` values are authoritative;
timings are observations on the development machine, not portable bounds.

Generation command (from repository root, with the studies extra installed):

```sh
PYTHONPATH=. python studies/robustness.py --max-leaves 1024
PYTHONPATH=. python studies/robustness.py --max-leaves 128 \
  --cases degree1 degree2 --output studies/results/robustness/budget128
```

All pairs and pavings are independently replayed before the row is saved.
Numerics and LP seeds are untrusted; only exact VALID checks establish the
reported bounds. A failed LP seed leaves the checked generating point as a
zero-gap fallback. A budget-limited paving retains every unresolved box.
The script tries LP margins 0.9, 0.7, 0.5, 0.3 and 0.1 and retains the largest
exact-certified gap. It does not claim an optimal lower or upper bound.

Selected certificates in `examples/study/robustness/` are replayed by CI.
The remaining, larger certificates are repository artifacts, not included in
the source distribution or the routine test suite. See `docs/phase_diagram.md`
for the experimental settings and interpretation.

Additional uniform-nine-sensor runs use 10,000 leaves and are saved in
`budget10000/`:

```sh
PYTHONPATH=. python studies/robustness.py --max-leaves 10000 \
  --cases uniform9 --output studies/results/robustness/budget10000
```

Environment: Python 3.11.17, NumPy 2.4.6, SciPy 1.17.1; runs set
`OPENBLAS_NUM_THREADS=1`. Data generation uses numerical order 32, twelve decimal
places, and verifies the generating parameter exactly. LP-seeded candidates
use order 48. `paving_seconds` includes the generator's internal replay;
`replay_seconds` includes the additional replay and saving the JSON artifact.

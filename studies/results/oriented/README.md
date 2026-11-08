# Oriented SIVIA: a tighter cubic diameter bound

The 1024-leaf sensor-whitened paving certifies **D <= 125.01258**, improving the
previous upper bound of 718.75 on the **identical full-prior problem**. Combining
it with the existing LP-seeded pair gives the outward-rounded interval

```
101.69308 <= D <= 125.01258.
```

The exact upper bound is
`20806694402569926170901680991525/166436816923467140470122554624`.
The lower bound comes from `../phase/lp_seeded/d3_m17_eps100000.json`, whose
problem equals `../phase/d3_m17_eps100000_pair.json` and the new paving's problem:
degree 3, 17 sensors, epsilon 1e-5, prior [0,1000]^4, target theta_0. The paving
has no inside leaves, so it contributes no lower bound by itself. The numerical
linearised estimate is 112.9923113; it is not a certified diameter bound.

## Reproduction and results

Run from the repository root with the search dependencies installed:

```sh
PYTHONPATH=. python studies/oriented_sivia.py --leaves 1024
PYTHONPATH=. python studies/oriented_sivia.py --leaves 1024 --split-metric parameter
```

All four trials replayed VALID, with no inside leaves and no numerical failures.
Times are local wall-clock measurements; runs overlapped and are not a controlled
performance benchmark.

| split metric | leaves | outside | unresolved | U (rounded up) | generation (s) | replay (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| sensor | 128 | 111 | 17 | 1000 | 43.7 | 35.5 |
| sensor | 1024 | 834 | 190 | 125.01258 | 335.4 | 269.5 |
| parameter | 256 | 70 | 186 | 1000 | 17.6 | 6.3 |
| parameter | 1024 | 692 | 332 | 1000 | 188.1 | 129.5 |

The winning certificate and every summary are retained beside this file.
Uninformative certificates were discarded; the commands regenerate them. The
small generator tests cover exact replays, numerical failure, unobserved
singular directions, zero-width priors, and nonzero boundary conditions without
replaying the large research certificate in CI.

## Generator

The generator whitens the sensor Jacobian at the prior midpoint using an SVD,
rounds the matrix entries to multiples of 2^-24, then computes the inverse and
root coverage in exact rational arithmetic. The scaled singular values are
approximately 5.08980, 0.764312, 0.131645, and 0.0223641. No singular-value or
linearised estimate is used as a certificate claim.

The queue alternates the lower and upper target extremes and splits the widest
whitened coordinate. Local affine families use directional finite differences;
if a box centre has negative coefficients, a family is extrapolated from a
nonnegative reference. A numerical vertex residual screen saves exact checks.
Only an exact residual bound and exact sensor analysis authorize a classified
leaf. The complete generated certificate is replayed before being saved.
Numerical failures leave unresolved boxes; the partition always covers the
exact transformed root. No monotone-corner assumptions are made.

The parameter-weighted ablation multiplies each phi-width by the largest
absolute entry of that matrix column. It prioritizes physical parameter
variation, aiming to control nonlinear remainders. At these budgets it leaves
many more unresolved leaves and fails to improve the old upper bound. Sensor
whitening alone also fails at 128 leaves; the 1024-leaf refinement is essential
to the reported result. No optimality or convergence rate is claimed.

## Adversarial review of Theorem 8 and its implementation

No false-VALID certificate path was found in the oriented checker. In particular:

- Inverting the matrix and enclosing the entire affine image of the prior
  establishes coverage, including points on split boundaries.
- A negative expansion centre is harmless: the expansion is an algebraic
  identity over the whole leaf; the barrier is applied only to theta in the
  prior, where q is nonnegative.
- Strict hull disjointness is sufficient to discard a leaf. Mere contact with
  the boundary is not sufficient.
- An inside leaf's entire hull must lie in the prior. Its target extrema are
  attained at parallelotope vertices, so its lower-bound contribution is valid.
- The full matrix, including its signs, enters the directional residual
  expansion. Exact tests compare this expansion with direct residuals.

One helper API issue was fixed: `exact_inverse` accepted floats via `Fraction`,
and `interval_image` could propagate floats through arithmetic. Certificate
parsing already rejected them, so this was not an exploit through JSON. Both
helpers now use the core rational parser, with regression tests for floats,
booleans, nonfinite values, and reversed interval endpoints.

The successful tree has depth 46 (schema limit 200). Its remaining target
coordinate enclosure is contained in [437.33992, 562.35250], rounded outward.
The phi-widths of the two extreme unresolved leaves are approximately
[1.17, 1.47, 0.97, 1.38] and [0.59, 0.74, 0.48, 0.69], respectively. Refinement
has therefore reached the intended sensor-scale coordinates, unlike the
128-leaf trial. Further refinement could tighten U; a tighter witness pair
could raise L. Neither improvement is assumed in the reported bracket.

A fresh process loaded the saved winning certificate and the existing witness
pair, asserted exact equality of both problems with the original phase problem,
and replayed both VALID at depth 4. The paving replay took 264.7 seconds. The
machine-readable record is `independent_replay.json`.

## Multi-instance follow-up

`sweep/summary.csv` checkpoints completed follow-up cases. Paths in that CSV
are relative to the repository root. Rational bounds are authoritative;
floating timing fields are observations, not portable guarantees. Each CSV row
requires a fresh-process exact VALID replay of both its paving and pair, exact
equality of their full Problem objects, and lower <= upper. Unfinished cases
are absent from the CSV. A JSON written before an interrupted replay is not a
completed result until it has a CSV row.

```sh
PYTHONPATH=. python studies/oriented_sivia.py --leaves 1024
PYTHONPATH=. python studies/oriented_sweep.py --leaves 512 --minutes 40
```

The sweep reads saved problems rather than regenerating numerical data. It
uses a sensitivity SVD at the prior midpoint, rationalises the transform with
denominator 2^24, and verifies transformed-prior coverage exactly. Numerical
order is 32, candidate degree 14, depth 4; unresolved leaves always remain in
the outer enclosure. The proposed directions and screening are untrusted.
Full-width pairs need no further upper-bound search and are skipped.
The budget is checked between cases, and can overrun by the final case.

These large JSON files stay in the repository. Only summary CSVs and the
compact pair/pavings in `examples/study/oriented/` enter the source distribution.
The 32-leaf CI sample deliberately records U=1000: it tests replay and coverage,
and demonstrates that a small leaf budget need not give a useful upper bound.
The 64-leaf sample improves U to less than 591.217488, still much weaker than
the 512-leaf U below 29.458665. Both samples replay in fresh processes in CI.

Environment for this follow-up: Python 3.11.17, NumPy 2.4.6, macOS 26.7 arm64.
See `docs/phase_diagram.md` for results and finite-budget limitations.

The saved sweep completed ten cases at 512 leaves, about 43.6 minutes of
generation plus fresh replay (the last case began before the 40-minute
between-case deadline). All ten pavings and pairs were VALID, with exact
Problem equality, no numerical failures, and no inside leaves. Seven upper
bounds improve the previous saved bounds. The three U=1000 results remain
honest negative budget results. The centre/high-noise pair already proves
D=1000 and was skipped. Additional cubic phase cells were not attempted.

At epsilon=1e-5 the new disjoint layout enclosures prove the strict order
uniform < boundary cluster < centre cluster. The degree-two problems exactly
match their 17-sensor phase counterparts at both tested noise levels. All
three off-centre generators now have upper bounds below 175. Exact values,
paths, leaf counts and timings are in `sweep/summary.csv`.

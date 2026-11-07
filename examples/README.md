These files replay with `twindex check examples/NAME.json`. Invalid examples
intentionally return exit 1; inconclusive examples intentionally return exit 2.
Generate them with `PYTHONPATH=. python examples/generate.py` (requires numpy).
Bundled copies in `twindex/data` support `twindex example NAME` after installation.

- `witness_theta500.json`: VALID; the generating parameter theta=(500,500,500,500)
  is certified data-compatible for the main problem.
- `regression_pair.json`: VALID; analytic barrier candidate over [0,4]^4, gap 4.
- `theta500_pair.json`: VALID; local witness search near theta=500, epsilon=1/1000;
  each witness satisfies rho/8 <= epsilon/10. The gap is a certified lower bound,
  with no claim that this heuristic maximises it globally.
- `invalid_gap.json`: INVALID; claimed gap exceeds the exact parameter gap.
- `invalid_bc.json`: INVALID; a polynomial violates the zero boundary condition.
- `inconclusive.json`: INCONCLUSIVE; the analytic candidate at theta=1000 has
  insufficient residual accuracy to decide compatibility.
- `box_inside.json`: VALID; the entire [0,2]^4 box is data-compatible.
- `box_outside.json`: VALID; the entire [0,4]^4 box misses the theta=500 data.

- `paving_regression.json`: VALID; adaptive paving over [0,4]^4, with every
  undecided leaf retained in the outer enclosure.
- `paving_theta500.json`: VALID; local prior [499,501]^4, synthetic data near
  theta=500, certified L = U = 2. This is a local prior, not a global enclosure
  over [0,1000]^4.

Generate a paving for an existing certificate's problem with
`twindex sivia examples/regression_pair.json --output paving.json --max-leaves 64`.
`--min-width` limits subdivision; reaching either budget leaves unresolved boxes.
A VALID paving can have a wide upper bound: it certifies the reported enclosure,
not completion of the numerical search.

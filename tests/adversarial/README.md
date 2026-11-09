# Adversarial replay corpus (PR3)

`corpus.json` freezes 91 standalone certificate attacks and controls. Each object
contains `id`, `certificate`, `expected` (the precise three-way verdict), and
`reason` (the mathematical or schema oracle). Expectations were written from the
contract, not recorded from checker outputs. Run:

```sh
PYTHONPATH=. python -m pytest -q tests/test_adversarial_corpus.py
python scripts/check_proof_mutations.py
```

The PDE controls use source zero, homogeneous boundary/initial data and candidate
zero: the exact solution is zero for every nonnegative parameter. The ODE controls
use x'=0, x(0)=0 and candidate zero. Thus |y| <= epsilon is both necessary and
sufficient without approximation error. Boundary cases use epsilon=1/4 and
perturb y by exactly 1/1000. A failed sufficient tube condition is INCONCLUSIVE;
malformed artifacts and exact incompatibility of a witness are INVALID.

Coverage includes every supported kind: witness/pair/box/paving, oriented paving,
witness2/pair2, witness_heat/pair_heat, witness_ode/pair_ode, box_ode/paving_ode,
and elementary lifted witness and uniform exclusion paths. Cases exercise:

- Noise equality and strict exclusion on both sides of equality.
- Missing children, endpoint splits, forbidden caller-supplied gap/overlap bounds,
  forged roots and upper claims smaller than the retained hull.
- Out-of-range targets and a legal target swap that invalidates the claimed gap.
- Corrupt lifted auxiliary initialization, a missing auxiliary trajectory,
  denominator intervals touching zero, truncated segments, jumps and zero radii.
- Rational strings exceeding the 4000-character limit and trees exceeding depth
  200. These are bounded regression inputs, not stress-testing resource isolation.

Hypothesis tests generate rational noise boundaries, interior split points,
equivalent rational spellings, duplicated observations and relaxed noise bounds.
The witness/exclusion property uses identical exact problem objects to test that
nonemptiness and all-prior exclusion cannot both certify. All generators are
bounded and deterministic in CI. The corpus replays without numerical search.

The scheduled/manual `proof-mutations.yml` job runs a deliberately small campaign
of nine named comparison mutations in disposable source copies. It first requires
an unmodified green baseline, then requires an assertion failure for every mutant;
collection/infrastructure errors do not count as kills. It checks acceptance
strictness, exact gap comparisons, upper-hull comparisons and strict ODE exclusion.
It does not establish exhaustive mutation coverage or absolute soundness. Source
anchor changes require reviewing the campaign. No mutation changes the checkout.

To add a discovered failure, minimize its certificate, add an independently
justified expected verdict and reason, and retain it even after fixing the bug.
Changes to resource limits may require updating a fixture with a documented
contract rationale; never update its verdict just to match the implementation.

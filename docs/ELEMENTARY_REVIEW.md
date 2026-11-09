# Elementary lifting review (31de017)

Codex, 2026-11-08. Reviewed `twindex/elementary.py`, its integration in
`ode.py`, and THEORY §7.4, Theorem 12, from an isolated archive of 31de017.
The polynomial U worktree was not overwritten by the incoming changes.

## Findings requiring changes

1. **Evaluator limitations are reported as INVALID.** `check_witness_ode`
   catches every initialization `ProblemError` as an invalid initial state.
   For `x'=exp(65)`, `x(0)=0`, the model is defined, but the evaluator's range
   restriction produces INVALID. Likewise `x'=1/x`, `x(0)=1/10**60` returns
   INVALID because `_ieval` rounds its strictly positive argument to an
   interval containing zero. Neither proves the IVP undefined. Distinguish
   exact zero denominators (INVALID) from unresolved interval denominators
   and supported-evaluator limits (INCONCLUSIVE). Preserve singleton rational
   arguments before reciprocation where possible. This is a verdict-contract
   bug; no false VALID was found.

   Reproducer (run on 31de017):

   ```python
   from fractions import Fraction as F
   from twindex.ode import ODEModel, ODEProblem, ODECandidate, check_witness_ode
   from twindex.poly import Poly
   for rhs, init in [('exp(65)', '0'), ('1/x', '1/10**60')]:
       m = ODEModel(['x'], ['a'], [rhs], [init])
       p = ODEProblem(m, ((F(0), 'x', F(0)),), F(1), ((F(0), F(1)),))
       c = ODECandidate((F(0), F(1)),
                        (tuple(Poly() for _ in m.states),), F(1))
       print(check_witness_ode(p, [0], c))
   ```

2. **Generated size and parser recursion are unbounded.**
   `ODEModel(['x'], ['a'], ['-'*1200+'exp(x)'], ['0'])` raises an uncaught
   `RecursionError`. Summing `exp(x+k)` for `k=0..59` creates 61 states despite
   the certificate's 50-state input limit. Bound AST nodes/depth, atom count
   and total generated states before differentiation/allocation. Convert
   parser recursion failures into a schema error. These are availability
   defects, not mathematical counterexamples.

## Mathematical assessment

The repr key is injective for these closed tagged tuples (strings, Fractions,
integer powers); equivalent but differently written arguments merely add states.
User names cannot collide with the generated `__` namespace. The `ddot` loop
includes all lifted states, while argument dependencies are earlier atoms;
all physical RHS polynomials already exist. Cross-coupled physical equations
therefore correctly reference atoms created later in another RHS.

For each finite lifted solution, the reciprocal invariant follows directly
from `(Dz)'=D' z (1-Dz)`. This does not require a sign bound over the whole
candidate tube. Exponential invariance and the coupled sine/cosine uniqueness
argument pin the true function and phase. The proof remains valid even when
the coefficients of these scalar/linear identities depend on later atoms:
along a fixed lifted trajectory they are continuous functions of time. The
creation-order language describes expression dependencies, not an acyclic
dependence of every lifted differential equation.

In `_series`, after incrementing k the sum contains precisely the Taylor terms
of degrees below k. The Lagrange remainder is at most `|x|**k/k!` for sin/cos
and for negative-x exp; positive-x exp multiplies by
`3**(floor(x)+1) >= exp(x)` since e < 3. The stopping rule affects width and
termination, not validity of that remainder. Outward rounding is correct for
negative values too. The midpoint/radius trigonometric enclosure follows from
the global derivative bound 1. Nested interval arithmetic is conservative.
Derived reciprocals are evaluated in creation order with earlier values in
the environment, so nested parameter-only divisions remain exact.

The entry error charges the farthest endpoint of each initial enclosure,
in the weighted norm. The midpoint returned by `specialise` is not used as
the exact irrational initial value in the proof. Observable composition
correctly takes only physical components. These checks close the earlier
arbitrary-exp-initial-value and phase counterexamples.

`tests/test_elementary_review.py` adds independent high-precision Decimal exp
checks, exact alternating-series trig references at boundary and signed
rational arguments, polynomial chain-rule identities for nested/cross-coupled
atoms, deduplication, and nested derived constants. It needs no numpy/scipy and
skips only while the incoming elementary module is absent from this branch.

## Upper-bound integration

The agreed first U slice remains polynomial-only. Extending it requires
uniform parameter-box initialization, including derived reciprocal constants
and nested elementary enclosures. A fixed-theta `initial_enclosure(theta)`
does not supply that uniform bound automatically. The U checker explicitly
rejects the elementary grammar, including parameter-only rational rates.
Do not remove that guard on merge without a reviewed uniform extension.

Next: Claude Code should fix the initialization verdict distinction and size
limits, merge both batches, and adversarially review the uniform U checker.

## Validation and handoff

- Polynomial U branch: full suite **498 passed**; focused U/review run
  **30 passed, 1 skipped** (elementary is not merged here yet).
- Archived 31de017 plus the new review test file: **31 passed** (15 existing,
  16 independent checks).
- Ruff, strict mypy on 13 core files, `git diff --check`, and strict MkDocs pass.
- The U batch is recorded on this branch as `4e9f66c`, with the required Codex
  trailer. The two review files remain uncommitted: `git add` cannot create
  the worktree's `index.lock` (`Operation not permitted`). Claude Code can
  commit these files and integrate after addressing the review findings.

# Independent reference replay (TDX-044)

This is a separate implementation for differential testing, not a replacement
for `twindex.checker` and not a new trusted backend. It imports no `twindex`
module. Run from the repository root:

```sh
PYTHONPATH=. python -m pytest -q -s tests/test_reference_checker.py
TWINDEX_REF_EXAMPLES=4000 PYTHONPATH=. python -m pytest -q -s tests/test_reference_checker.py
TWINDEX_REF_STUDIES=1 PYTHONPATH=. python -m pytest -q -s tests/test_reference_checker.py::test_shipped_and_adversarial
```

`check_certificate(decoded_json, cells=16)` returns plain dictionaries containing
exact `Fraction` quantities. Supported envelopes are versions 1 and 2, ordinary
1-D `witness`, `pair`, `box` and axis-aligned `paving`, plus `witness_ode`,
`pair_ode`, `box_ode` and `paving_ode` (see "ODE reference" below), including
rational `witness_ode`/`pair_ode` witnesses checked by direct rational tubes
(THEORY 7.5, Theorem 13; see "Direct rational tubes" below). Witnesses with a stored
`frame` (THEORY 7.7, Theorem 16) are checked by `ode.frame_tube`, which bounds integrals by
enclosures on subintervals and ends with the positive solution of `g = |V| M + B g`; the
production checker uses Bernstein means and a scaled norm instead. Other kinds and transformed
pavings return `UNSUPPORTED`; these are counted explicitly, never as successes.
JSON decoding itself uses Python's standard library in the harness; the reference
performs its own schema walk and lexical rational parsing. It is intended for
bounded test inputs, not as an untrusted-input service/resource sandbox.

## Different implementation choices

* Polynomials are sparse exponent maps, not production `Poly` instances.
  Multiplication is sparse convolution and powers use repeated multiplication.
* The sup bound uses natural interval Horner on a uniform rational grid, with
  exact rational endpoints. It does not use Bernstein conversion, de Casteljau,
  or any production bound. At each Horner step the four endpoint products
  enclose every product of the two input intervals; adding a coefficient
  preserves enclosure. Induction encloses the polynomial on each grid cell.
  Taking the largest absolute endpoint over a covering grid therefore bounds
  the true residual sup on all of [0,1], including between grid points.
* Paving nodes are flattened into a leaf ledger. Child boxes must partition
  their inherited parent at a strictly interior split. The root is the prior,
  so induction proves coverage, including degenerate prior axes. A separate
  volume sum checks accounting; it cannot alone prove coverage when some
  axes are degenerate. Hulls are computed from the flat ledger and compared
  with production's reported lower/upper widths and leaf counts, even when
  the reference leaves a classification undecided.
* Ordinary fixed-candidate paving leaves are independently rechecked with the
  uniform residual/barrier bound. For r(x,theta)=r(x,0)+sum theta_j v_j(x),
  the triangle bound sup|r| <= sup|r(x,0)|+sum hi_j sup|v_j| covers the
  whole nonnegative box. Per-candidate component bounds are reused across leaves. Corner and sensitivity leaves have their
  schema and references checked but remain `INCONCLUSIVE`; their mathematics
  is outside this reference's proof subset. Their stated geometry is still
  checked. A coverage or hull result alone never certifies such leaves.

The reference can be much weaker: natural interval evaluation loses cancellation
in high-degree candidates. `INCONCLUSIVE` versus a production decision is allowed
in either direction. Opposite `VALID`/`INVALID` verdicts are a soundness alarm.
The harness also compares exact sensor deviations and pair gaps when both accept,
and exact paving widths and leaf counts when both accept a paving. Different
rigorous residual upper bounds are expected and need not be numerically equal.

## Shared assumptions and limits

Both implementations rely on the same barrier theorem (and, for ODEs, Theorems 11-13), existence/uniqueness and
monotonicity assumptions, certificate contract, Python interpreter, integer and
`fractions.Fraction` arithmetic, and standard JSON decoder. This is independent
implementation evidence, **not an independent proof of the theorem**, independent
arithmetic, or external human review. The ODE reference is implemented in
`twindex_ref/ode.py` (below), including elementary lifting.
2-D PDEs, heat and oriented pavings remain outside the reference's scope, as
do affine-sensitivity families (in boxes and paving leaves), which stay
INCONCLUSIVE.

## Review and reproducibility log

The differential harness discovers every standalone certificate in `examples/`,
`twindex/data/`, and `benchmarks/frozen/`, plus all 91 entries of the PR3 corpus.
It reports unsupported cases, rather than filtering them before replay. The
archived `studies/results/` certificates are added with `TWINDEX_REF_STUDIES=1`.
Archive replay uses production depth 0 and reference cells 1: both remain rigorous
but weaker, while partition and hull checks are unchanged. The initial default-depth
archive attempt was interrupted after 394 seconds to bound scheduled CI cost.
Shipped/corpus checks retain production depth 6 and reference cells 16.
CI runs shipped/corpus replay on pushes and PRs; weekly CI runs 4,000 deterministic
Hypothesis examples. Archive replay remains opt-in: the larger run was interrupted
after several minutes even with coarse bounds. No completed archive differential
result is claimed, and archives are excluded from scheduled CI to keep it bounded.

Generated cases cover nonzero cubic residuals, exact noise boundaries, witness
pairs, gap/parameter/boundary/schema mutations, exact quadratic extrema, rational
spellings, two-axis pavings, target swaps, unresolved/outside leaves and degenerate
prior axes. Analytic checks evaluate the known residual formula at rational
points and compare the interval sup bound with the exact quadratic maximum.
Sampling is a regression oracle; rigor comes from interval enclosure, not samples.

Initial replay on 2026-11-08: 83 shipped artifacts yielded 4 VALID, 5 INVALID,
36 INCONCLUSIVE and 38 UNSUPPORTED. All 91 adversarial entries and 4,000 generated
witness/pair cases completed without a conflicting VALID/INVALID result. The
large candidates mostly remain inconclusive; this limitation is retained rather
than borrowing a production bound. Later additions to the corpus change counts;
the test prints the current inventory. See the handoff post for final full-suite
and optional archive-attempt status and the commit identifier (if staging is available).

The differential review also exposed a production schema bug: `version: 2.0`
was accepted because Python tuple membership equates 2.0 with 2. The contract
requires a JSON integer. `twindex.certificate.parse_certificate` now checks the
integer type before version membership; `test_version_requires_json_integer`
retains the reproducer. This was a malformed-envelope acceptance, not a failure
of the barrier inequalities.

A separate review of the concurrent TDX-035 commit d177d21 found a resource
issue in `evaluate_rational`: `1e1001` bypasses the rational parser's exponent
limit, and `((2**64)**64)**64` produces a 262145-bit numerator from a short
expression. Nesting further powers grows the result exponentially despite the
2000-character/500-node limits. No huge input was executed. Recommended follow-up:
reuse bounded literal parsing and check intermediate rational bit sizes before
powers/multiplications. This finding concerns availability, not a false exact
result, and remains for the derived-target owner to address.

The new `sir_r0_pair.json` also entered `test_forward.py`'s dynamic corpus:
that test compared its derived beta/gamma gap to the shared IR's coordinate
beta gap. The shared verifier is coordinate-only and correctly rejects that
different claim. The test now explicitly skips derived-target claims, while
`test_derived_targets.py` continues to replay them natively. Extending the
shared IR to derived targets remains separate follow-up work, rather than an
unqualified cross-backend agreement claim.

Final local validation: full suite 1011 passed, 1 skipped; reference suite 11 passed
with 4,000 generated witness/pair cases; Ruff and strict typing of the changed
trusted parser passed. Current shipped inventory is 84 (4 VALID, 5 INVALID,
36 INCONCLUSIVE, 39 UNSUPPORTED). All 91 adversarial corpus entries were offered
to the reference; only overlapping kinds participate in verdict comparisons.

## 1-D boxes (2026-12-04)

`box` claims say that every parameter in `centre +- half_width` is compatible
(`inside`) or that none is (`outside`). For a constant candidate the reference
uses the exact identity `r(theta) = r(c) + sum_j (theta_j - c_j) b_j f(p)`
(the residual is affine in theta), so `rho = sup|r(c)| + sum_j h_j sup|b_j f(p)|`.
Corner boxes use THEORY Theorem 6: `alpha, beta >= 0` and `g >= 0` (proved by
interval lower bounds on cells, disproved by a negative sample), then each
sensor lies in `[p_hi(x) - rho_hi b(x), p_lo(x) + rho_lo b(x)]`. Affine
sensitivity families have their schema checked and stay INCONCLUSIVE.

Box sup bounds take the smaller of interval Horner and the centred form from
`ode.py`. Interval Horner alone tightens only linearly in the cell width where
monomial coefficients cancel, as they do near `x = 1` for Bernstein-basis
products: the shipped `box_inside` example stayed INCONCLUSIVE even at 1024
cells. Both bounds are sound, so their minimum is too. All 9 shipped and
corpus boxes agree with production, and generated plain and corner boxes
(4,000 in the nightly run) never give opposite verdicts.

## ODE reference (2026-12-04)

`twindex_ref/ode.py` replays `witness_ode` and `pair_ode` certificates from
THEORY sections 7.3 and 7.4 (Theorems 11 and 12) alone, for polynomial and
elementary right-hand sides (`exp`, `sin`, `cos`, division, negative integer
powers). Anything its parser does not accept returns `UNSUPPORTED`.
Implementation choices that differ from `twindex.ode` and `twindex.elementary`:

* Expressions are read by a recursive-descent parser with its own tokenizer,
  not Python's `ast`. It accepts the closed grammar (numbers, names, `+ - * /`,
  parentheses, unary signs and `**` with an integer literal), mirrors Python's
  precedence (`-x**2` is `-(x**2)`), and rejects inputs Python would reject
  (such as `007`). Parsing failures are UNSUPPORTED, never INVALID, so a
  grammar difference can only lose coverage, not raise a false alarm.
* Residual sup bounds use the exact centred form: for each of `cells` uniform
  cells, the residual is Taylor-shifted to the cell midpoint `m` and bounded by
  `|r(m)| + sum_k |c_k| r^k` with `r` the half-width. This is rigorous for
  every point of the cell because `|x - m| <= r`. Production uses Bernstein
  coefficients with de Casteljau subdivision.
* The log-norm bound encloses every Jacobian entry by natural interval
  evaluation over the box `t in [b0 + h a, b0 + h b]`,
  `v_j in enclose(p_j, cell) +/- delta w_j`. That box contains every tube point
  over the cell, so the interval contains `dF_i/du_j(t, v)`. Diagonal entries
  use the interval's upper end (signed); off-diagonal entries use the largest
  absolute endpoint times `w_j / w_i`. Production expands the Jacobian in the
  tube variables instead.
* Propagated bounds are rounded up to multiples of `2**-128` (production:
  `2**-96`). Rounding up only weakens bounds, so it is sound.
* Lifting is re-derived from Theorem 12: atoms innermost first, left to right,
  deduplicated by argument structure, sine and cosine created as a pair, and
  parameter-only reciprocals as exact derived constants. The auxiliary order
  must match the witness for coverage, but not for soundness: a mismatched
  order gives large initial errors and INCONCLUSIVE, never VALID or INVALID.
  INVALID requires the tube around the reference's own lifted system to
  validate.
* `exp(x)` for `x >= 0` is the positive Taylor sum plus the geometric tail
  `x^k/k! / (1 - x/(k+1))`, and `exp(-x) = 1/exp(x)`. `sin` and `cos` use the
  alternating-series bound (the error is at most the first omitted term once
  terms decrease). Production uses a Lagrange remainder with a `3^ceil(x)`
  factor. Endpoints are rounded outward to multiples of `2**-192`. An interval
  initial value charges its farther endpoint to `E_0`.
* Measurements on a break use the earlier segment, as production does, so that
  exact deviations can be compared. Either choice is sound.

When both checkers return VALID, the harness compares exact deviations at
every measurement and the exact pair gap. An analytic test uses `u' = -a u`,
whose data equal `exp(-a t)` to within `1e-30`, and checks that the
candidate's deviation from the true solution lies within the certified bound.

Replay on 2026-12-04 covered 45 ODE certificates: 28 shipped, the corpus and
the frozen benchmarks. 26 VALID, 11 INVALID and 3 INCONCLUSIVE verdicts agree
with production, including the lifted Michaelis-Menten certificates and the
corpus's lifted cases. Five influenza pairs are VALID in production and
INCONCLUSIVE in the reference at the default 16 cells; all five become VALID at
64 cells. There were no opposite VALID/INVALID verdicts. Tests also check the
series bounds against 60 digits of `e`, against `math` across the supported
range, and against `sin^2 + cos^2 = 1`. Decay problems rewritten with a
derived reciprocal, `exp` of a parameter or a state reciprocal must still
agree.

### ODE boxes and pavings (2026-12-04)

`box_ode` and `paving_ode` apply Theorem 11 uniformly over a parameter box, as
DESIGN section 6.4 states. `check_box` writes each parameter (and each derived
constant `1/D(theta)`, enclosed over the box) as `centre + radius * s` with
`|s| <= 1`, expands the residual exactly in `tau` and `s`, and bounds it by the
sum over `s`-monomials of each coefficient's centred-form supremum. The
log-norm reuses the interval Jacobian with the parameters as intervals. Initial
errors are exact `s`-expansions for polynomial models and interval enclosures
for lifted ones. A box is VALID (excluded) only if some measurement's deviation
minus its uniform error bound exceeds the noise bound; nothing is ever claimed
compatible. A denominator that may vanish on the box is INCONCLUSIVE, as in
production. `check_bounds` walks the paving tree with its own ledger (split
inside the parent, two children, candidate indices) and accepts the claimed
upper bound only if every outside leaf is excluded and the unresolved leaves'
target hull is no wider than the claim.

When both return VALID, the harness compares the hull width and the leaf counts
for pavings and the excluding measurement for boxes. Replay agrees on all three
shipped ODE pavings (upper bounds 7/16, 67/128, 3/128, including the lifted
Michaelis-Menten paving) and on all 20 corpus `box_ode`/`paving_ode` rows.
Wrapping production's `check_box_ode` in the bounds test suites gave 440 boxes:
296 INCONCLUSIVE, 140 VALID and 2 INVALID agree, and the reference raised no
verdict production contradicts. An analytic test uses `u' = a`, `u(0) = 0`, for
which the error bound at `t = 1` is exactly the box radius, so the box is
excluded iff it lies strictly outside `[y - eps, y + eps]`.

### Direct rational tubes (2026-12-05)

THEORY 7.5 (Theorem 13) is implemented in `twindex_ref/ode.py` from the written
theorem only; production's `_segment_bounds_rational`, `_tube_range`,
`check_witness_ode` and `rational_form` were not read.

* `quotient` builds `N_i / D_i` from the parse tree by the 7.5 rules (unreduced;
  `(a ± c)/b` only when the two denominators are equal as polynomials, and
  `(a/b)^0 = b/b`, so `b` stays in the denominator; `1/1` before 2026-12-09). A tree with `exp`, `sin` or `cos` is not rational.
* Mode selection (`direct_mode`): the model is rational but not polynomial,
  lifting adds at least one auxiliary state, and the witness's first segment
  has one polynomial per user state. Otherwise the lifting path runs unchanged
  (in particular when lifting adds only derived constants such as `1/k`, where
  the counts coincide). Box and paving certificates always lift.
* Bounds are per cell of a uniform grid in `tau`. `D_i`, `P_ij` are enclosed on
  each cell's tube by the intersection of two sound enclosures: natural
  interval evaluation on the cell box, and a mean-value form
  `G(t, p(t)) + sum_k [dG/dv_k on the box] * delta * w_k`, where `G(t, p(t))` is
  the exact composition in `tau` bounded by the centred form. (The mean-value
  point lies on the segment from `p(t)` to `v`, inside the tube, hence inside
  the box.) `D_i` must be proved of one strict sign on every cell, the same
  sign throughout; otherwise the segment is undecided and the witness is
  INCONCLUSIVE. `L`, `U` are per cell, which is sound (the cells cover the
  tube) and tighter than one pair per segment. Residual: centred-form sup of
  `p_i' D_i(t, p) - N_i(t, p)` on the cell over `L_i w_i`. Log-norm:
  `sup P_ii / L^2` if positive, else `/ U^2`; off-diagonal `sup |P_ij| / L^2 * w_j / w_i`.
* If a segment's tube test fails at `cells`, direct mode retries with `4 * cells`
  and `16 * cells` (every grid is sound; the first that closes is used). The
  lifting path keeps a single grid, so its documented behaviour is unchanged.
* A denominator that is identically zero at `theta` (for example a
  parameter-only factor `1/(k - 1)` at `k = 1`), or zero at the initial state, is
  INCONCLUSIVE in direct mode, since 7.5 says an unproved sign is undecided.
  Production returns INVALID for these (as 7.4 does for lifting). The verdicts
  are compatible (INVALID versus INCONCLUSIVE), but differ.

Tests (`tests/test_reference_checker.py::test_direct_rational_*`) generate
witnesses with production's `fit_witness_ode` for Michaelis-Menten, Hill
repression, Holling predator-prey (2 states), `x' = -k x / (x + 1/200)` and a
negative denominator `k x / (-x - 1/10)`. All five are VALID in both checkers
with identical exact deviations. An analytic oracle uses the implicit solution
`x + ln(x)/200 = 1 - t`. Mutations (measurement +1, delta 1e-30, a corrupted
coefficient, a shifted initial value) are never VALID. Denominators that vanish
on the tube (`(x - 1/2)/(x - 1/2)` along `x = t`, `1/(1 - x)` past its blow-up,
`0/(x - 1/50)` where the solution crosses `1/50`) are INCONCLUSIVE in both. A
rational-mode MM pair, a production-lifted MM witness and the shipped lifted
MM gallery pair also replay VALID.

A scratch scan (not in CI) of 168 verdict pairs (12 one-state models
`-k x/(x + c)`, 8 two-state rational models, measurement offsets, 4 and 16
cells) found no opposite verdicts: 55 VALID/VALID, 78 INVALID/INVALID, 18
INCONCLUSIVE/INCONCLUSIVE, and 17 where production decided and the reference
stayed INCONCLUSIVE. Sampling the exact residual and weighted log-norm (41
times per segment, tube corners and centre) never exceeded production's `rho`
or `mu`, including on a 3-state Goldbeter-type cell-cycle model (128 segments).

Production defect found during this work: a model whose denominator is
identically zero as a polynomial, such as `"-k*x/(x-x)"`, makes
`twindex.checker.check_certificate` raise `twindex.mpoly.ExpressionError:
division by zero` from the model constructor instead of returning a verdict.
The reference returns INCONCLUSIVE.

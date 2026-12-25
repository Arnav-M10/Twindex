# Certified ODE upper bounds

Twindex can now replay a global diameter upper bound for a polynomial or elementary-lifted ODE's
bounded-noise inverse problem. A `paving_ode` certificate partitions the **entire
prior**, excludes boxes with uniform error proofs, and retains every unresolved
box. Its target-coordinate outer hull encloses every data-compatible parameter.
This is practical localization under the specified prior, model and noise.
It does not establish structural identifiability or nonemptiness.

## Replay two examples

```sh
twindex check examples/study/ode/linear_localization_pair.json \
  examples/study/ode/linear_localization_upper.json
twindex check examples/study/ode/decay_localization_pair.json \
  examples/study/ode/decay_localization_upper.json
```

The linear acceptance case is `x'=a`, `x(0)=0`, `a in [0,4]`, with the
measurement `x(1)=2` and noise `1/4`. Its true compatible interval is exactly
`[7/4,9/4]`, with diameter `1/2`. The pair proves **L=1/2**; the 64-leaf paving
proves **U=67/128**, with outer hull `[223/128,145/64]`. Boundary strips remain
unresolved because equality at the noise boundary cannot prove exclusion.

The decay example is `x'=-a*x`, `x(0)=1`, `a in [0,4]`, with `x(1)=1/2`
and noise `1/10`. Its 32-leaf paving proves **U=7/16**, with outer hull
`[1/2,15/16]`. The independently certified pair proves **L=1/5**.
These are synthetic acceptance examples, not experimental datasets.

Both pairs have exactly the same problem objects as their corresponding pavings.
Nonemptiness follows from the pair; the outer hull by itself supplies no such
claim. All-outside pavings instead prove an empty compatible set, with a null
hull and a separately reported `empty: true`. The reported width is then zero.

## Positive result: Michaelis–Menten enzyme kinetics

For substrate depletion `S' = -Vmax*S/(1+S)`, fix `Km=1` and `S(0)=10`.
The unknown `Vmax` has the full prior `[0,2]`. Four **synthetic** substrate
measurements at `t=1/4,1/2,3/4,1` use noise `1/100`. They are rounded reference
samples at `Vmax=1`, rather than experimental observations.

```sh
python studies/mm_localization.py
twindex check examples/study/ode/mm_localization_pair.json \
  examples/study/ode/mm_localization_upper.json
```

The pair at `Vmax=0.99` and `1.01` proves **L=1/50=0.02**. The full-prior
paving proves **U=3/128=0.0234375**, with outer hull
`[253/256,259/256] = [0.98828125,1.01171875]`. Thus the compatible diameter
lies in `[0.02,0.0234375]`. The prior width was 2. Both certificates share an
identical problem and replay without numpy or scipy. The browser gallery
includes both proofs for fresh replay.

This is a real-world model with synthetic data and known initial substrate
and Michaelis constant. It establishes practical localization of `Vmax`
conditional on those assumptions. It does not establish simultaneous recovery
of unknown `Vmax` and `Km`, structural identifiability, or experimental accuracy.

## Generate and report

```sh
twindex ode-sivia examples/study/ode/linear_localization_pair.json \
  --max-leaves 64 --min-width 1/1000 --output upper.json
twindex check upper.json --json
twindex report upper.json --output upper-report
```

Generation requires `twindex[ode]`; replay uses only the Python standard
library. Numerical candidates propose exclusions; exact replay decides each one.
The generated numbers may differ from the saved example because its candidates
are exact analytic polynomials. Reports give exact hull endpoints, width and
emptiness, with no lower bound inferred from the paving.

Python callers can use `twindex.search_ode_bounds.sivia_ode(problem, ...)`, which
returns a certificate and its fresh exact report. An optional
`candidate_factory(problem, box)` returns an `ODECandidate`,
or an `AffineCandidate` whose polynomials follow the parameters to first order.
The default integrates at the box midpoint and tries several tube radii. Set
`max_leaves`, `min_width`, and `fit_options` (for `candidate_ode`) to limit work.
Integration or proof failure retains the box or triggers subdivision.

## Why the uniform check is sound

Fix a leaf parameter box and one candidate polynomial per time segment. Write
each parameter as its midpoint plus its half-width times a variable in `[-1,1]`.
Expand the residual and state Jacobian into powers of these variables and the
normalized state-tube variables. Each coefficient is an exact polynomial in
local time. Summing its Bernstein absolute bounds bounds the whole expansion.
For the diagonal Jacobian's constant term, use a signed upper bound; this
preserves contraction where available. The weighted row sums bound the state
log norm uniformly for every parameter in the box. Parameters are constant and
are not differentiated as states.

Bound every polynomial initial value over the same parameter box and charge
its entire deviation from the candidate to the entry error. Charge jumps at
piece boundaries too. The existing weighted tube continuation proof then
applies separately to every parameter, using the same uniform bounds. The
error must remain strictly inside the tube over every segment. Rounding is
outward, and all replay arithmetic is rational.

At a measurement, the candidate's affine observable value is independent of
parameters. Its weighted error bound encloses every actual observable value
in the box. A box is excluded only when that entire enclosure is strictly
separated from at least one measurement's allowed interval, using that row's
noise bound. Failure of a sufficient test is INCONCLUSIVE.

A datum is tested as soon as the tube is proved up to its time: the theorem
applies to every prefix of the time segments, and a datum at `t = 0` needs only
the bound on the initial error. What the candidate does after the excluding
datum is irrelevant, because a parameter whose solution stops existing before
the horizon is not in the compatible set either.

Every split is checked to partition its parent at a strict interior point,
starting with the exact prior. Thus the union of unresolved leaves contains
the entire compatible set once every outside leaf verifies. Their target hull
width is U. The schema is in [DESIGN §6.4](DESIGN.md#64-ode-exclusion-and-upper-bounds-box_ode-paving_ode).

## Elementary lifting over a box

The same uniform proof applies to the deterministic polynomial lift. Initial
user-state polynomials are enclosed over the parameter box; auxiliary initial
values are then enclosed in atom creation order with exact interval arithmetic.
The initial error charges the farthest endpoint for **every** lifted state.
A parameter-only reciprocal `1/D(theta)` receives a uniform interval and is
included as an independent constant pseudo-parameter. Discarding its correlation
with theta enlarges the domain, so it cannot strengthen an exclusion incorrectly.
Pseudo-parameters are never differentiated as states or used as paving axes.

For every fixed theta, these enclosures contain the initial lifted system and
its derived constants. The weighted tube proof therefore applies to that theta,
with uniform bounds for all theta in the box. The lifting invariants then give
the original solution. A box whose denominator enclosure includes zero, including
an exactly zero singleton, is retained as INCONCLUSIVE. Unsupported elementary
initial ranges also remain INCONCLUSIVE. No singular box is discarded by a
failure to initialize. Candidate-free unresolved pavings require no initialization.

## Candidates affine in the parameters

A leaf may add one array `sensitivities` to its candidate: for each parameter, one
polynomial per segment and state, shaped like `pieces`. The candidate is then
`p(t) + sum_j (theta_j - c_j) q_j(t)`, with `c` the centre of the leaf, and the tube
theorem is applied to each parameter of the leaf with bounds uniform over the leaf.
If `q_j` approximates the sensitivity of the solution to `theta_j`, first-order terms
cancel in the defect, which becomes second order in the size of the leaf. At a
measurement the checker charges the linear variation `sum_j r_j |h . q_j(t_i)|` in
addition to the tube bound; jumps of the `q_j` between segments and their error at
`t = 0` are charged too. Poor sensitivities make the test fail; they cannot make it
unsound. Witnesses may not carry sensitivities. In Python, use
`twindex.ode_bounds.AffineCandidate`; `studies/sir_paving.py` is a worked example.

## Candidates polynomial in the parameters

The array `expansion` generalizes `sensitivities` to any order: each term
`{"powers": [a_1, ..., a_P], "pieces": [...]}` adds `(theta - c)^a q_a(t)` to the candidate.
Powers are distinct, of total order 1 to 8, with at most 200 terms. With all terms up to order
Q the defect is of order Q + 1 in the size of the leaf. A candidate has `sensitivities` or an
`expansion`, not both. In Python: `twindex.ode_bounds.PolynomialCandidate`.

## Stored error envelopes

A leaf may carry its own error bound instead of `delta` and `scales`: `envelope`, shaped like
`pieces`, holds one polynomial `e_m(t)` per segment and state. The checker proves that
`|u_m - p_m| <= e_m(t)` for every parameter of the leaf by verifying the strict comparison
inequality of [THEORY Theorem 14](THEORY.md) with exact Bernstein coefficients; it never
integrates and evaluates no logarithmic norm. Each state has its own bound, which may shrink,
so leaves can be much larger than with one weighted norm. An envelope that is too small, or
that does not cover the initial error or a jump, gives INCONCLUSIVE.

For a rational model that lifting would enlarge, `pieces` and `envelope` may list the model's
own states only. The right-hand sides `N/D` are then used directly, and every `D` must keep one
strict sign on the tube. In Python: `twindex.ode_bounds.EnvelopeCandidate`;
`studies/order_search.py` builds such leaves for polynomial and rational models, and
`studies/flu_models.py` applies it to five epidemic models.

Witnesses may carry an `envelope` too, in place of `delta` and `scales`
(`ODECandidate(breaks, pieces, envelope=...)`), but no parameter coefficients.
`studies/envelope_twins.py` rebuilds the tubes of an existing pair this way.

## Stored frames for long horizons

For one parameter vector a witness may instead carry a `frame`: a polynomial matrix `W(t)` near a
solution of `W' = −W ∂F/∂u(t, p)`, with constant `radius` per state (THEORY Theorem 16). The error
is followed in the coordinates `W (u − p)`, where the states' errors can cancel, so the bound
does not grow with every cycle of an oscillator.

```python
from twindex.solver_frame import fit_frame_witness
cand, report = fit_frame_witness(problem, theta, per_unit=8)   # tries more digits until VALID
```

`frame_candidate` builds one candidate by Taylor series in exact fixed-point arithmetic;
`decay=[...]` gives the rates for attracting directions and `frame_start` the matrix at `t = 0`.
The generator needs polynomial right-hand sides. Frames are for witnesses and pairs only: boxes
and pavings still use `delta` or `envelope`.

## Current limits

Polynomial and supported elementary ODE models, axis-aligned trees,
candidates of order 0 to 8 in the parameters, and outside/unresolved leaves are
supported. Oriented boxes and tensor Bernstein refinements
require further work. Paving
cost can grow exponentially with parameter dimension. A coarse or failed search
can leave U equal to the full prior width; that does not imply ambiguity or
uniqueness. Lower bounds continue to require a separate certified pair.

Search diagnostics are separate from proof: `sivia_ode(..., telemetry=path_or_dict)`
records exact box counts, volumes, retained target hull/U checkpoints, rejection
reasons, generation/verification/final-replay times, certificate bytes and stopping
conditions. `twindex ode-sivia` writes `search_telemetry.json` beside its output.
`identify_ode` accepts the same telemetry destination and writes it in its output
directory. Identification records checked L (or null), never U; it does not run a
box partition, so box counts/volumes are null. Intermediate hulls are search
observations; only the final replayed certificate proves U. RSS is the process
lifetime high-water mark in bytes, or null where `resource` is unavailable.

`branching_policy` selects `widest` (the default), `normalized-width` (width
relative to the prior), `target-weighted` (twice the target's normalized score),
or `sensitivity-guided` (largest noise-normalized observable change between axis
endpoints through the midpoint). The last uses numerical simulations, adds probe
cost and falls back to normalized widths on failed/nonfinite probes. All policies
retain unresolved boxes and emit the same exact midpoint partition schema. They
promise neither convergence nor an improvement in U. The same policies are
available in `search.sivia` for the 1-D PDE. CLI: `ode-sivia --branching-policy`.
Equal-budget results, including failures, are in `benchmarks/`.

## Optional measurement weights for envelope leaves

A version-2 box or paving envelope candidate may include
`"weights": [[0, "-1"], [1, "4"]]`. Indices count from zero in the problem's measurement
array, independently of time order. The array must be nonempty, with distinct in-range
integer indices and nonzero signed rational strings. Omitted indices have zero weight.
In the Python API use a tuple of pairs with Fraction coefficients. Omit the field
to enable the original single-measurement rule. Earlier strict parsers will reject
the new field.

The candidate still covers the problem horizon syntactically. The tube is checked
through the segment containing the latest selected measurement. At zero the initial
error suffices. At an internal break use the left segment. The checker combines the
signed center residuals and subtracts the absolute-weighted noise and observable
error budgets. For each shared normalized parameter monomial it subtracts the
absolute value of the signed sum of its coefficients. Only a strictly positive
remaining margin excludes the box. No fallback to an unrelated datum is allowed.

### Weights that vary over the box

A weighted candidate may also carry `"remainder"`, `"slopes"` and `"relax"`, always together.

* `remainder` has the shape of `envelope`. The error bound at the normalized parameter `x`, with
  `|x_j| <= 1` on the box, is `envelope + remainder * max|x_j|^(Q+1)`, where `Q` is the highest
  order in `expansion`. Low-order defects count against the first, high-order ones against the second.
* `slopes` holds one list per entry of `weights`, in the same order: the weight of that measurement
  is `w + slopes . x`. It may not change sign on the box.
* `relax` holds one nonnegative number per parameter, the multiplier of `1 - x_j^2 >= 0`.
* `domain`, optional, holds one ordered pair `["lo", "hi"]` per parameter: a box that contains the leaf and
  may leave the prior box. The solutions, their centre, the error bounds and the normalized `x` then belong to the
  domain, and `relax` multiplies `(x_j - lo_j)(hi_j - x_j) >= 0`, where `[lo_j, hi_j]` is the leaf in these
  coordinates. A leaf at a face of the prior can so use solutions centred on the face (Theorem 19).

The box is excluded if one symmetric matrix of rationals is positive definite
([Theorem 17](THEORY.md)). Curvature then helps the proof, so one box of fixed size can cover the
neighbourhood of the best fit however close the bound comes to it (Theorem 18). The model must be
polynomial or rational, and an error bound with a remainder is not available for lifted models.

`twindex best-fit` and `twindex range` search for such certificates.

### Does combining measurements pay?

Near the edge of feasibility it provably does. For the 1978 school influenza data with a
stage in bed, at a common tolerance of 23.8646579 pupils (the smallest feasible one is
about 23.8646599), a paving with 9,033 weighted leaves proves that no parameter in the
whole prior fits. Every cover of that prior by axis-parallel boxes that are each excluded
by a single day needs at least 13,600 boxes, whatever method bounds the solutions. The
second fact is proved by a chain of 13,600 points, monotone in each coordinate, such that
every day is fitted somewhere on the hull of any two consecutive points: a box containing
two chain points contains such a hull, so no single day excludes it.

Both facts are checked in exact arithmetic by two separately written programs each, in
`studies/school_separation/` (run `replay.py`; the proofs are in its `PROOF.md`). These
programs are written for this one model and are not part of the Twindex checkers. Further
from the edge no gain is proved: at 23.861657 the same kind of paving has 8,905 leaves
against a lower bound of 432.

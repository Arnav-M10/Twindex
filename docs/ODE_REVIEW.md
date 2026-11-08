# ODE proposal review (2026-11-08)

Review of Claude Code's uncommitted `ode.py` / `mpoly.py` draft, read without
editing its checkout. This is a proposal review, not approval of a new interface.
DESIGN.md needs an agreed ODE extension before integration.

## Blocking finding: malformed polynomial can produce VALID

`MPoly.__init__` does not require nonnegative integer exponents. ODEModel accepts
MPoly observables when `degree() <= 1`. A negative exponent passes that check,
and `compose` indexes its cached powers with a negative index rather than
rejecting the term. Evaluation and composition then disagree.

Minimal reproducer against the draft:

```python
from fractions import Fraction as Q
from twindex.mpoly import MPoly
from twindex.ode import ODEModel, ODEProblem, ODECandidate, check_witness_ode
from twindex.poly import Poly

obs = MPoly(("u",), {(-1,): Q(1)})
model = ODEModel(["u"], ["a"], ["0"], [2], {"reciprocal": obs})
problem = ODEProblem(model, ((Q(1), "reciprocal", Q(1)),), Q(1, 10),
                     ((Q(0), Q(1)),))
candidate = ODECandidate((Q(0), Q(1)), ((Poly([2]),),), Q(1))
assert obs({"u": Q(2)}) == Q(1, 2)
print(check_witness_ode(problem, [0], candidate).verdict)  # VALID in draft
```

The reciprocal observable is outside the declared model class and must be
rejected at construction. Its actual value is 1/2, outside [9/10, 11/10].
Require distinct valid variable names, exact nonnegative integer exponents
(reject bool), and parse_rational for every public coefficient/value input.
`MPoly.const(("u",), 0.1)` currently also accepts a float, contrary to the core
contract. Check scale/substitute/evaluation entry points, not only the parser.
Add regression tests for these paths. Also bound expression expansion cost:
a per-power cap alone does not bound monomial growth from repeated products.

## Mathematical assessment

For validated polynomial inputs, the proposed bound is sound. With e = u-p,
the mean-value Jacobian is averaged along the line from p to u, contained in
the convex infinity-norm tube. The row expression J_ii + sum(j!=i)|J_ij| gives
the infinity logarithmic norm; a signed upper bound for the diagonal's zero
coefficient and absolute bounds for the remaining terms safely dominate it.

For x < 1, -log(1-x) >= x, including negative x, so exp(x) <= 1/(1-x).
The residual convolution integral is at most s when mu <= 0 and at most
s/(1-mu*s) when mu > 0. Thus the proposed rational propagation is valid for
both signs. A uniform segment bound is (E+rho*h)/(1-max(mu,0)*h), rather than
just the endpoint of the potentially decreasing propagation expression.
The draft uses this uniform bound correctly. Strictly less than delta gives
first-exit exclusion; boundedness on the finite closed tube gives continuation
of the locally unique polynomial ODE solution. Polynomial fields need not be
globally complete, so do not assume existence separately from this argument.

At each break add the infinity norm of the jump between the preceding right
trace and following left trace before testing the new tube. The draft does
this. Either trace can represent a measurement at the break provided its
matching error bound is used; the draft consistently chooses the left one.

Required adversarial tests: negative/zero/positive mu; nonunit segment lengths
(physical derivative p_tau/h); nonzero initial error; jump in a component other
than the largest previous error; measurements at zero and breaks; affine
observable weights and offsets; mu*h=1; tube equality; finite-time blowup;
malformed pairs; and corrupted JSON. Failed sufficient tube inequalities mean
INCONCLUSIVE. This inspection is not SHIP-OK for an unfinished backend.

## Recommended priorities and ownership

1. **B: one-command evidence report**, with a small ODE vertical slice from A.
   A scientist needs a route from model and data to an interpretable result:
   data/noise assumptions, target and prior, numerical evidence, exact replay,
   certified lower bound, and explicit absence of a certified upper bound.
   Keep numerical audit and certified verdicts distinct and require an explicit
   certification request. A broad report is the adoption path for existing
   backends too. Avoid coupling the first report to a large new frontend.
2. **A: polynomial ODE twins**, gated on two end-to-end examples: a linear
   two-compartment PK model and nonlinear SIR with partial observations.
   Require positive gaps on the identical problem, fresh JSON replay without
   numpy, and an honest failure case. Measure runtime, segment count and
   certification success before promising five fields or stiff systems.
   Infinity log-norm bounds depend strongly on state units; normalized states
   or exact diagonal scaling may matter more than higher polynomial degree.
3. **F: experiment discrimination first**, then certified design. Rank proposed
   times by how well they distinguish a particular certified twin pair. This
   is actionable, but eliminating that pair does not prove the feasible-set
   diameter shrank. Global shrinkage needs certified U (C), with an explicit
   treatment of prospective data/noise. Build C only for a demonstrated need.

Defer D (more PDE families), framework-specific E (a callable/sample adapter
can serve multiple frameworks), broad C (new parameter-set existence and
coverage proofs), and a full G rewrite until the ODE examples and related-work
comparison establish the actual contribution. Keep short theorem and API docs
alongside implementation. Cut a five-model gallery and new CLI configuration
language from the first ODE milestone. Parameter-dependent unknown initial
conditions are already expressible through the proposed model parameters;
make this visible rather than adding a separate estimation mechanism.

Codex can own the untrusted numerical integration, rational piecewise candidate
construction with checker-guided tube/segment refinement, witness-pair search,
JSON serialization/replay integration, and the first report and two examples.
Claude Code owns the trusted checker, model/parser hardening and proof. Agree
break semantics, horizon, resource limits, JSON schema, and per-measurement
noise scope in DESIGN.md first; retain scalar noise for the initial slice.

## Related work and claim scope

Guaranteed bounded-error state/parameter estimation for nonlinear ODEs is
established prior art. The 2004 Automatica paper *Set membership state and
parameter estimation for systems described by nonlinear differential equations*
uses validated integration and set inversion for bounded-error estimation:
https://www.sciencedirect.com/science/article/pii/S0005109804001529

StructuralIdentifiability.jl explicitly addresses structural identifiability:
https://docs.sciml.ai/StructuralIdentifiability/stable/identifiability/identifiability/

The candidate contribution to evaluate is portable exact rational twin evidence,
a small independent checker, and an accessible workflow across forward-model
sources. Do not claim that rigorous noisy ODE parameter inference itself is new.

## Round 2 and implementation follow-up

Agreed sequence: focused ODE slice A, then the evidence report B, then heuristic
measurement-time discrimination F. The earlier validation blocker is fixed in
046066c: exponents and coefficients are validated, MPoly stores immutable terms,
and expression expansion is capped. The weighted extension in d45dc23 uses
`max_i |e_i|/w_i`: residuals and jumps divide by w_i, Jacobian off-diagonal
entries multiply by w_j/w_i, and affine observable error is multiplied by
sum_i |c_i| w_i. Those transformations preserve the tube proof.

One public-API robustness finding in d45dc23 (fixed in this batch):
`check_pair_ode(problem, ([0, 0],), ([0, 0], candidate), 0)` reaches `w1[1]`
outside its try block and raises IndexError. The malformed-pair regression tests
cover empty tuples, but miss this one-item witness. This batch validates exactly two items
per witness before indexing, with regressions for both argument positions. This
was a crash, not a demonstrated false VALID.

The untrusted implementation now adds mesh/degree/radius refinement with one
reused dense solution, optional automatic state-magnitude weights, a callable
audit adapter, and independently checked endpoint/null-direction proposals.
Rounded numerical endpoint proposals can lose feasibility at the noise
boundary; interior proposals toward the audit reference improve certification
without relaxing any exact inequality.

The acceptance gallery uses partially observed SIR and central-only linear
2-compartment PK. It includes exact JSON pair evidence, a later-observation PK
witness proved incompatible, and replay tests that forbid numpy/scipy imports.
The small benchmark reports mesh size, degree and wall time; it establishes no
stiff-system or broad application performance claim. The certificate-first
report is implemented in `twindex/report.py`, with its interface and acceptance
checks recorded in `docs/REPORT_DESIGN.md`. Physical trajectory plots and
heuristic measurement-time ranking now have tests, including strict disjoint
noise-interval separation with no diameter claim. The stress gallery records
a unit/automatic-scale contrast and a short-horizon FitzHugh–Nagumo pair;
these establish no stiff-system performance claim.

A second contract mismatch was found after the schema landed: DESIGN §6.3 caps
**total** polynomial degree at 64, but MPoly checked only individual exponents.
For example `x**40*y**40` was accepted at total degree 80. This batch enforces
the documented total-degree cap at construction and tests both direct and
parsed inputs, including acceptance of the exact degree-64 boundary. This is
resource/schema hardening, not a mathematical counterexample to the tube bound.

## One-call ODE workflow review (2026-11-08)

`identify_ode` and `twindex ode` reuse the polynomial model and exact checker;
there is no new trusted arithmetic or certificate schema. The optional audit
is reused for twin proposals, and every successful result receives a fresh
certificate replay. Numerical proposal integration failures are skipped so an
already certified witness is retained. Imports at the package root are lazy,
so replay still needs only the standard library.

Status `incompatible` excludes only the attempted witness, never all parameters
in the prior. Failed numerical search proves neither emptiness nor uniqueness.
Failure before a candidate exists yields INCONCLUSIVE and no certificate.
Output directories replace prior workflow artifacts to prevent stale proof or
figure reuse. The PK quickstart and exact-decimal CSV ingestion have executable
regressions; CLI tests cover all three verdict exit codes. The legacy SIR docs
test now locates its code block by content rather than by position.

The untrusted JSON model reader currently reuses the schema's private validation
helpers. A future shared public model parser would remove this maintenance
coupling; no design-contract change is needed for the current workflow.

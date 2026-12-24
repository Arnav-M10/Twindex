# Known limitations

This page lists what Twindex does **not** do or claim. It is updated with every
release. When a limitation is lifted, it moves to the changelog.

## What the certificates mean

| statement | what Twindex can certify |
|---|---|
| a parameter value fits all measurements | yes: `witness`, a **compatible witness** |
| two parameters both fit, so ambiguity is at least L | yes: `pair`, a **lower bound** |
| every compatible parameter lies in a set of width at most U | yes, for 1-D BVPs and ODE models, via full-prior `paving` / `paving_ode` (an **upper bound**) |
| a region of parameters is incompatible | yes: `box` / `box_ode`, an **exclusion** |
| the compatible set is nonempty | only through a witness. An upper bound alone does not show nonemptiness |
| structural identifiability (uniqueness from ideal, noise-free data) | **no**; this is a different question, see structural tools such as StructuralIdentifiability.jl |
| a statistical confidence or credible interval | **no**; noise is a *bounded* set chosen by the user, not a probability model |
| that the model or the noise bound describes reality | **no**; that requires external validation |

A pair proves that ambiguity is *at least* L. It does not say the true range is
L, and failing to find a pair proves nothing.

## Scope of the certified backends

- **ODE models:**
  - Right-hand sides use polynomials, division, integer powers, `exp`, `sin` and
    `cos`. Logarithms, square roots, non-integer powers, events, switching,
    delays and stochastic terms are not supported.
  - Observables must be affine in the states.
  - Proofs hold on a finite horizon.
  - Stiff systems, long horizons and chaotic dynamics may give INCONCLUSIVE or
    need many segments. The [stiff benchmark](stiff.md) certifies boundary
    layers up to stiffness 1e5 and scaled Robertson kinetics up to
    k2 = 3e5. It does **not** certify the classical Robertson problem, or Van
    der Pol beyond a few time units, because the diagonally weighted max-norm
    log-norm grows too fast.
- **ODE upper bounds:**
  - Pavings split axis-aligned boxes at the widest coordinate and use midpoint
    candidates, so their cost grows quickly with the number of parameters.
  - The demonstrated examples have one to three parameters.
  - Parameter-only reciprocals in lifted models are enclosed as independent
    constants, which is sound but can be loose.
- **PDEs:**
  - The 1-D steady problem, the 2-D elliptic problem on the unit square and the
    1-D heat equation, with q ≥ 0 and nondecreasing odd-power nonlinearities.
  - Boxes and pavings exist only for the 1-D problem.
  - No general geometries, Neumann or Robin conditions, or variable diffusion.
- **Numerical audits of arbitrary Python models** (`audit_model`,
  `twindex audit-model`) are **numerical evidence only**. They never produce
  VALID unless a separate exact problem is certified with `certify_audit`.

## Imported log-scale bounds

PEtab observables on a log scale have bounds such as ±0.35 log10. The importer
converts each to a linear interval with exact rational ends, rounded outward
by a relative 1e-9. Outward is the safe direction for excluding parameters
(pavings, INVALID); for a twin it means the fit is proved for an interval
slightly wider than the stated log bound. `studies/hiv_inward.py` shows how to
rebuild the intervals rounded inward and replay a certificate on them; the
HIV-1 twins in the paper pass both ways.

## Examples and their assumptions

- **1978 influenza (real data).** The counting-error allowance 3√c + 5 boys is
  an **assumed** noise envelope, not a measured instrument uncertainty. Treating
  bed counts as the infected compartment is a modelling choice. Results that
  reach R₀ = 20 are limited by the prior.
- **Michaelis–Menten localization (synthetic data).** Km = 1 and S₀ = 10 are
  fixed and known, and the data are rounded numerical integrations. The result
  shows that the method can certify localization. It says nothing about the
  precision of any real enzyme assay.
- **SIR, pharmacokinetic, FitzHugh–Nagumo, Hill and predator–prey templates.**
  These use **synthetic** data generated from nominal parameters.

## Engineering limits

- **Size limits.** Inputs are size-limited:
  - expression length 20,000 characters and 5,000 syntax nodes;
  - polynomial total degree 64 and 20,000 terms;
  - at most 50 lifted states and 2,000 segments;
  - rational strings of 4,000 characters;
  - certificate files of 64 MB, JSON nesting depth 512 and integer literals of
    4,000 digits. Duplicate JSON keys are rejected, because a certificate with
    two values for one key is ambiguous.

  Inputs beyond these limits are rejected or give INCONCLUSIVE.
- **Arithmetic cost.** Exact arithmetic is slow for high-degree candidates and
  many segments. Search time and certificate size are not yet benchmarked
  systematically.
- **Rational models are checked directly; elementary ones are lifted.**
  Since Theorem 13 (THEORY §7.5) rational right-hand sides are certified
  without lifting. On BIOMD0000000003 (Goldbeter's mitotic oscillator, imported
  with `twindex import-sbml`; 3 states, 3 free parameters, synthetic data) this
  turned `--target all` from INCONCLUSIVE after 2.5 hours into three certified
  twin pairs in 5–11 minutes. Models with `exp`, `sin` or `cos` still use lifting,
  which can be stiff when an argument is large; most BioModels entries remain
  untested.
- **Long oscillatory horizons.** The built-in search uses one tube radius, whose
  bound grows with the log-norm on every segment. On the Hudson Bay lynx–hare data
  with Lotka–Volterra it certifies 10 years but not all 20 (`studies/lynx_tube_limit.py`: 14 and 18 years for the two twins).
  A stored error envelope (THEORY Theorem 14) certifies all 20 years in a second
  (`studies/lynx_twins.py`), but it ignores cancellation between states too, so its
  bound still grows on much longer horizons. A stored frame (THEORY Theorem 16) follows the
  error in moving coordinates and certifies both solutions for 200 years
  (`studies/lynx_long_horizon.py`). Frames exist for single parameter vectors (witnesses and
  pairs) and polynomial models only, not for boxes, so they do not help upper bounds yet. The
  built-in search produces neither envelopes nor frames; `twindex.solver_frame` builds a frame
  for a given parameter vector.
- **Cost of upper bounds.** The number of leaves grows quickly with the number of
  parameters and as the bound nears the edge of feasibility. With candidates of
  second order in the parameters and stored envelopes we enclose the feasible range of a
  parameter within 2% for a coupled SIR model (93 leaves) and for the three-parameter
  theophylline model (157 and 205 leaves), and prove epidemic models with three and four
  parameters infeasible, which takes from 360 to 10,399 leaves
  (`studies/flu_models.py`, `studies/theophylline_order.py`). Built-in pavings (`identify_ode`) still use candidates
  independent of the parameters. `twindex best-fit` uses envelopes and affine weights; near a
  regular best fit its number of boxes stays bounded as digits are added (THEORY Theorem 18),
  but far from it the number still grows quickly with the number of parameters: two take about a
  minute, three much longer. It needs a right-hand side built from `+ - * /` and powers.
  Each datum is tested as soon as the tube is proved up to its time, and data at
  t = 0 need no tube at all, so parameters that blow up after a violated datum
  are still excluded.
- **PEtab coverage.** `import-petab` turns 9 of the 35 Benchmark-Models-PEtab
  problems into Twindex problems; pre-equilibration, switches in time (`piecewise`),
  events, estimated scale factors and other non-affine observables are not
  supported yet (estimated offsets are). Of the 9, one imports only with
  `--eps`; four certify meaningful twins (Armistead at 3 σ),
  one certifies only under a placeholder noise σ, one has a placeholder σ that
  even its published fit misses, one is INCONCLUSIVE (a transient clonal
  expansion grows the tube bound by about e⁵⁰), and two large models (33 and
  35 states) do not finish in 20–40 minutes (see [real data](real-data.md)).
- **Large models in the exact checker.** Exact rational tube checks scale with
  the number of states and the size of the rational right-hand sides; for a
  35-state model (Laske et al. 2019) a single check takes several minutes.
- **Transient growth.** The tube bound uses one diagonal weighting per segment
  sequence; models with a strong transient expansion (Crauste et al. 2017, T
  cells) have a weighted log-norm near 10 for days, which no mesh can absorb.
  We have not tried stored envelopes on it.
- **Arbitrary code.** `twindex audit-model module:function` imports and runs
  your Python code. Use it only on code you trust.
- **Expert review.** The trusted core has had adversarial review by a second AI
  agent, an adversarial certificate corpus, mutation testing and, for 1-D and
  ODE certificates, an independent reference checker. It has
  **not** yet had an independent expert proof audit. The reference checker
  does not cover 2-D or heat certificates, oriented pavings, or
  affine-sensitivity families. It shares the barrier, tube and lifting theorems with the main
  checker.

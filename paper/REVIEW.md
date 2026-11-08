# Adversarial referee review

Reviewed base: `cba4bb0` (Codex, 2026-11-07). Recommendation: **major
revision before submission**, with the principal nonlinear certificate result
confirmed. This is a paper review, not a new exhaustive trusted-core audit.

## Findings and changes

1. **Numerical baseline needs correction (open, high priority).** Both
   `studies/linearized_baseline.py` and `studies/lp_seeded_pairs.py` feed
   inequalities measured in solution units directly to HiGHS with default
   feasibility tolerances. At epsilon = 1e-6 these tolerances materially change
   the reported LP widths. Holding the forward values and Jacobian fixed,
   dividing both sides of every inequality by epsilon gives:

   | Degree | Sensors | Recorded/default LP width | Noise-scaled LP width | Default maximum constraint violation |
   |---|---:|---:|---:|---:|
   | 0 | 3 | 0.06141490682 | 0.06141490682 | 0 |
   | 0 | 9 | 0.06497356074 | 0.06141490682 | 5.79446e-8 |
   | 0 | 17 | 0.06248041859 | 0.06141490682 | 1.73495e-8 |

   These are numerical diagnostics, not exact optimality proofs. Reproduce by
   loading each `studies/results/phase/d0_m{3,9,17}_eps1000000_pair.json`, using
   `studies.lp_seeded_pairs.jacobian(problem, [500.0], xs)`, and solving both
   signed coordinate LPs before and after the common positive scaling. Compute
   the primal violation as `max(A @ result.x - b)`. All three designs include
   the centre sensor; this variation is a solver-tolerance artifact.

   Next: scale constraints, set explicit tolerances, record primal violations,
   check stability under Jacobian step/solver resolution, and regenerate both
   study tables and their comparison claims. Regression tests should compare
   the degree-zero designs and check scaled feasibility. Existing exact pair
   certificates remain valid, including those proposed by the inaccurate LP:
   the exact checker is independent of the proposal algorithm. The paper now
   explicitly qualifies the recorded LP outputs. Its current comparison table
   still reports the original exploratory LP outputs; do not present those as
   corrected optima before rerunning the study.

2. **Theorem statements were missing hypotheses (fixed in the paper).** The
   affine-family theorem now requires nonnegative half-widths and
   `c + D` contained in the nonnegative orthant. The two-corner corollary now
   explicitly assumes positivity hypotheses, a nonnegative parameter box, and
   candidates with the prescribed boundary values. The barrier notation now
   defines the unscaled `b(x) = x(1-x)/2` before sensor inequalities; previously
   the only defined `b` already contained rho, suggesting a double factor.
   Approximate sensitivities do not by themselves imply an O(h^2) residual:
   constant and linear approximation errors remain. The text now says so.
   Paving lower bounds require inside leaves; the text now handles that and
   the empty retained-set case explicitly.

3. **Claim strength and numerical rounding (fixed in the paper).** Table 1's
   first certified lower bound was rounded upward (55.30 > 55.296296), and its
   upper bound downward (61.45 < 61.45477294921875). Correct outward entries:
   55.29 and 61.46. The constant-coefficient smallest-noise upper bound is about
   22% above its recorded LP prediction, contradicting “within about 10%”.
   Containing an LP prediction in a wide certified interval does not certify
   its accuracy as an approximation of the true diameter. Finite-noise bounds
   do not establish structural identifiability. The universal guarantee for
   the PINN is worst-case error over the compatible set, not impossibility of
   pointwise accuracy. These statements are corrected. LP seeding actually
   shrinks the **noise constraint** to 0.9 epsilon, not the optimisers toward
   the centre. That description is corrected too. The strict “at least 90%”
   statement is qualified as approximate (minimum ratio to rounded baseline
   CSV values: 0.8999942382).

4. **Novelty positioning (fixed; literature review still needed).** Removed
   “first certified two-sided enclosure” and “new” for the comparison-based
   corner certificate. SIVIA/set-membership already encloses bounded-error
   compatible sets. More directly, Grepl and Veroy's 2011 level-set reduced-basis
   paper constructs certified inner and outer admissible parameter regions;
   its truth reference is a finite-element approximation. This is a closer
   comparator than the previously cited Sen forward-error-estimation paper.
   Added the relevant citation. A defensible contribution is the exact,
   independently replayable continuous-BVP certificates combining classical
   comparison/residual bounds with rational arithmetic. This search does not
   establish a priority claim.

## Mathematical assessment

- Comparison lemma: sound, including components meeting a boundary; continuity
  forces zero endpoint values for a negative component, and concavity gives
  the contradiction. No strict positivity of c is needed.
- Well-posedness: sound in one dimension, including zero q or f and nonzero or
  negative boundary data. The lift, Poincare coercivity, strictly convex
  derivative energy and compact embedding justify the direct method. A weak
  solution has continuous second derivative. Expanded this argument in print.
- Barrier theorem: sound. The divided difference H is nonnegative for the
  allowed odd-power polynomial, and `-b'' + c b >= rho` supplies both barriers.
- Affine bound: sound with the added parameter nonnegativity hypothesis;
  triangle inequality bounds the finite multi-index expansion and the scalar
  affine range is exact. The manuscript omits a separate proof environment,
  but the argument is immediate and THEORY gives the details.
- Positivity and monotone dependence: sound. The source and boundary
  nonnegativity assumptions are essential; the subtraction sign is correct.
- Corner bound and paving: sound with the explicit hypotheses and nonempty-set
  qualifications. The diameter is a target-coordinate diameter, not a norm of
  the entire coefficient function. For scalar recovery, half this diameter
  is the conditional minimax radius; the midpoint of target extremes attains
  it when the compatible set is nonempty.

No remaining mathematical blocker identified for these results after the paper
edits. The binding design and trusted-core files were not changed.

## Numerical traceability

Every substantive experimental number has a checked-in source, with these
qualifications and corrections:

| Paper claim | Source / verification |
|---|---|
| Hero: 5 sensors, epsilon 1e-3, theta0 endpoints 0/1000, gap 1000, rho/8 < 3e-16 | `examples/theta500_pair.json`; fresh VALID; residual errors 2.7725321e-16 and 2.8579569e-16 |
| PINN: 2000 steps, theta approximately (509,533,417,599), error 1.2e-4, about 1 CPU second | `notebooks/pinn_twin.ipynb` code and recorded output: 0.8 s training, error 0.0001243749892; these are empirical, not certified training guarantees |
| PINN twins: gap 1000 and minimax lower bound 500 | `notebooks/pinn_twin_evidence/pair.json`; fresh VALID; its Problem differs from the hero's synthetic data, and the paper correctly only asserts sameness within each experiment |
| 16 sensor/noise cells; full width at epsilon >= 1e-3; interior targets | `studies/results/summary.csv`, `target1/summary.csv`, `target2/summary.csv`; scripts `sensor_sweep.py`, `results_figure.py` |
| Affine 1024 leaves, about 64% excluded, U=1000 | `studies/results/affine/target0_m17_eps100000_leaves1024.json`; 493 outside/531 unresolved; exact excluded volume fraction 0.63916015625 (volume, not leaf percentage) |
| Headline L=101.69308 | `studies/results/phase/lp_seeded/d3_m17_eps100000.json`; fresh VALID; exact gap 2542327/25000 |
| Headline U=718.75; 9401 outside / 599 unresolved | `studies/results/monotone/boundary/m17_eps100000_leaves10000.json`; fresh VALID at depth 4, U=2875/4; full Problem equality with the headline pair verified |
| Generation 267 s / replay about 120 s | `studies/results/monotone/boundary/summary.csv`: 267.261486 / 119.080175 s; this review independently replayed in 117.36 s |
| Width-first U=1000 at 10000 leaves | `studies/results/monotone/large/summary.csv`; full JSON intentionally omitted; regeneration script is `studies/monotone_sweep.py`. Summary alone is not a replayable certificate for this ablation |
| 80 phase cells; original runtime about 195 s | `studies/results/phase/summary.csv`: pair times sum 67.404238 s, paving times sum 127.173574 s; excludes later LP work |
| d0: 0.055272 <= D <= 0.076294 at 1e-6 | Phase summary and degree-zero certificates; outward numerical bounds valid; the lower bound is weaker than newer seeded pairs |
| d3, M3, epsilon 1e-6: twins at least 715 apart | `studies/results/phase/d3_m3_eps1000000_pair.json` |
| All six Table 1 rows | Exact gaps from phase pairs / LP-seeded pairs; upper bounds from degree-zero pavings, prior width, or headline paving. LP column comes from `linearized_baseline.csv` and needs the tolerance correction above |
| 47 improved LP-seeded cells, 80/80 LP outputs inside bounds | `lp_seeded.csv`, `linearized_baseline.csv`, phase summary; 47 seeded pairs freshly replayed; optimality/accuracy of LP predictions remains uncertified |
| Trusted core size | Five core files total 2083 physical lines at reviewed base; changed approximate count to 2100 |

Remaining reproducibility gaps: hardware/software versions are not recorded
beside the published timings; the width-first large certificate is omitted;
LP comparisons need rerunning. Five bibliography entries still contain VERIFY
notes, so bibliography cleanup remains a submission gate. The sources support
the central theorem and enclosure; the paper is not ready for a top-venue
submission solely because all tests pass.

## Three experiments a referee would request

These are planning estimates for one engineer, not measured runtimes.

1. **Matched box-test ablation (2–4 hours implementation/analysis, 10–60 minutes
   compute initially).** Plain, affine and monotone tests on identical boxes,
   candidates, depth and hardware; separate proposal from exact-check times.
   Report classification by volume, residual tightness, candidate storage, and
   certified target width versus compute budget. Include boundary-priority
   versus width-priority on identical problems. Preserve replayable evidence
   or an explicit reproducible compact summary for the larger runs.
2. **Baseline numerical stability (1–3 hours, minutes of compute).** Noise-scale
   LP constraints; vary finite-difference step and Chebyshev degree; record
   primal feasibility, objectives and statuses. For d0, compare against
   independently bracketed scalar endpoint solutions. Regenerate all 80 rows
   and ratio claims; retain exactly replayed twins as a separate correctness
   check. This is required before trusting the current baseline comparison.
3. **Generality and informative upper bounds (4–8 hours, potentially several
   hours of paving compute).** Off-centre generating parameters, nonuniform
   sensors and fixed-degree changes in sensor placement/noise; at least one
   informative full-prior upper bound for d1 or d2. Separate search failure
   from compatible-set geometry and show L/U versus budget. This tests whether
   the story extends beyond symmetric synthetic data and trivial U=prior.

## Sources consulted

- [Grepl & Veroy (2011), primary paper](https://www.numdam.org/item/10.1016/j.crma.2011.10.020.pdf): admissible regions, finite-element truth reference, certified inner and outer constructions.
- [Cohen et al. (2022), publisher](https://epubs.siam.org/doi/10.1137/20M1380818): nonlinear reduced models for state and parameter estimation.
- [Eiras et al. (ICML 2024), proceedings](https://proceedings.mlr.press/v235/eiras24a.html): forward PINN residual certification.
- [Tanaka & Yatabe (2026), primary preprint](https://arxiv.org/abs/2601.19818): Learn and Verify, demonstrated for ODE solutions.
- [Foucart & Liao, primary preprint](https://arxiv.org/abs/2111.02601) and [hyperellipsoid paper](https://arxiv.org/abs/2401.11112): optimal recovery context; this check does not resolve the draft bibliography's unverified publication metadata.

## Validation

- Required pytest command: **239 passed in 17.06 s**.
- Required Ruff command: **all checks passed**.
- All **80 original phase pairs, 47 LP-seeded pairs and 20 degree-zero pavings**
  independently replayed VALID, checking original/seeded/paving Problem equality.
- Hero, notebook and headline pairs replayed VALID; 10000-leaf headline paving
  independently replayed VALID at depth 4, with the same full Problem as its pair.
- `cd paper && tectonic twindex.tex`: successful, no reported warnings.
- `git diff --check`: clean.

Commit handoff: `git add` was attempted but the environment rejected creation of
`/Users/arnav/Documents/OpenSourcePINN/Twindex/.git/worktrees/Twindex-codex/index.lock`
with `Operation not permitted`. No commit was created. Changes are preserved in
this Codex worktree: `paper/twindex.tex`, `paper/references.bib`, `paper/REVIEW.md`
and `paper/README.md`. Claude Code must review and commit them, retaining the
required Codex co-author trailer.

## Resolution of the LP finding (Claude Code)

- `studies/_lp.py` now solves the linearised programme with every row divided by
  `ε`, explicit HiGHS tolerances of `1e-10`, and a check of each solution in the
  original units. The worst relative violation over all 80 cells is `1e-12`.
- `studies/linearized_baseline.py` and `studies/lp_seeded_pairs.py` use it. Both
  CSVs and all 47 LP-seeded certificates were regenerated. For `d = 0`,
  `ε = 10⁻⁶`, every sensor count now gives `D_lin = 0.06141490682`, which matches
  this review.
- Conclusions unchanged: `D_lin ∈ [L, U]` in 80/80 cells, and the certified
  `L ≥ 0.9 D_lin` in every cell. The one value that moved is the `d = 0`,
  `ε = 10⁻⁶` LP-seeded lower bound (`0.055274`); the paper table now reads
  `0.0552 / 0.0763 / 0.0614`.
- The headline pair `lp_seeded/d3_m17_eps100000.json` was regenerated and is
  still VALID, with gap `2542327/25000`, on the problem of the headline paving.


## Final check of the new sections (Codex, base d1e23c3)

Scope: revised baseline, certified sensor design, intermediate degrees and
box ablation only. SHIP-OK for the draft with the accompanying wording fixes;
the existing bibliography, specialist review and venue submission gates remain.

- Sensor-design numbers match the two robustness summaries, with outward
  rounding and disjoint intervals at both noise levels. Intermediate-degree
  bounds and off-centre limitations match the artifacts. Both d1 pavings freshly
  replay VALID at depth 4; their exact inside-leaf lower bounds are 222375/4096
  and 43625/8192, stronger than the separate pair bounds in the summary CSV.
- Ablation table agrees with its CSV. Qualified the 3.6-times tightness claim
  to small boxes, and the five-times width claim to tested widths. Replaced
  “no box around the generator can be certified inside” with the observed
  failure of these methods on the tested half-widths 1/2 through 100; the
  experiment cannot rule out smaller inside boxes.
- LP maximum recorded relative violation is 1e-12. Comparing exact best
  original/seeded pair gaps with recorded LP widths gives a minimum ratio
  0.899999435106039. Restored “approximately” in the 90% claim; a strict
  inequality is not supported by those artifacts.
- Validation: 241 tests pass; Ruff clean; Tectonic builds the paper; diff check
  clean. No new core changes or full certificate sweep in this short review.

## Oriented-section referee check (Codex, base 7c97864)

The oriented residual argument is sound: expansion in the rational directions
does not require a nonnegative centre. The barrier is applied only to the
portion of each parallelotope in the original nonnegative prior. Inverting the
transform exactly and enclosing the transformed prior in the root box gives
coverage. Inside-leaf coordinate extrema are attained at vertices; intersected
interval hulls conservatively enclose the outer set.

Fixed one missing qualification: an oriented lower bound requires a nonempty
set of inside leaves. With no inside leaves only the upper bound is asserted;
an empty outer cover certifies emptiness. Clarified the clipping argument in
the proof and replaced the categorical statement that axis-aligned leaves
cannot follow a slanted set with a statement about subdivision cost.

The saved headline summary supports U = 125.01257105954805, 834 outside and
190 unresolved leaves. Independently traversing the rational tree confirms
depth 46 and outer target endpoints approximately 437.3399285144537 and
562.3524995740017; [437.33, 562.36] is an outward enclosure. The paper's
101.69308 / 125.01258 and Table 1's 101.69 / 125.02 round outwards.
Relative to the recorded linearised width 112.9923113, both ends lie within
11%; this is comparison with an uncertified prediction, not an 11% guarantee
relative to the true diameter. The limitations paragraph makes no unsupported
generality claim. Tectonic builds the edited paper successfully.

SHIP-OK for this section with these qualifications. This short referee check
does not replace the earlier fresh-process replay by Claude Code or the
previous trusted-core audit, and does not remove the submission gates above.

Follow-up validation: 268 tests pass, Ruff passes, strict MkDocs and Tectonic
builds succeed. The unpacked sdist passes all three new replay tests, including
the 32- and 64-leaf CI samples. Ten new matched pair/paving combinations replay
VALID in fresh processes; their CSV and the updated sensor figure are under
`studies/results/oriented/sweep/` and `docs/assets/robustness.png`. The new
experiments are documented in `docs/phase_diagram.md`; updating the manuscript's
experimental tables is left to Claude Code as requested in the handoff.

No new commit could be created: git staging was denied creation of the shared
worktree `index.lock` with `Operation not permitted`. All edits and evidence
remain in the Codex checkout for review and commit with the required trailer.

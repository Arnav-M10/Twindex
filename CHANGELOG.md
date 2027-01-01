# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.18.6] - 2027-01-01

The library and both checkers are unchanged. This release adds proofs over the whole parameter range of the
three-parameter influenza model, and a proof that the bounded-count theorem of the article applies to a real best fit.

### Added

- `whole_box_proofs.zip`, attached to the release: four proofs. Three show that no parameters in the whole range of the
  influenza model with a free number of first cases fit 0.01% better than the best fit: 753 boxes with weights that vary
  over the box, 967 with constant weights, 2,216 with one measurement per box. The fourth is the range with constant
  weights (664 boxes). Both checkers accept all four: `studies/results/table5_replay.json`.
- `studies/verified_conditions.py`: proves, with 40 ordinary certificates, that the best fit of the two-parameter
  influenza model meets the conditions under which the number of boxes stays bounded as the precision grows. The
  certificates are in `studies/results/verified_conditions/sir`, and both checkers accept them.

### Fixed

- In the proof with 2,216 boxes, the second checker could not decide one box that the main checker accepts, because its
  error bound is coarser. That box has a new envelope, which both accept; the number of boxes is the same.

### Changed

- README and PyPI page: box counts near the best fit and over the whole range.

## [0.18.5] - 2026-12-31

The library and both checkers are unchanged. This release completes the archive of proofs behind the article.

### Added

- `figure3_and_table4_proofs.zip`, attached to the release: 28 proofs. For each curve of Fig. 3 of the article, except
  halving only, the proof at the finest precision reached; the proofs with weights that were missing for Table 4, also
  with constant weights; and the ranges from rounded counts. Both checkers accept all 28:
  `studies/results/table5_replay.json`.
- `studies/free_cuts_floor.py`: the idealised counts for one measurement per box, and with a first-order test, with the
  same free cuts as the certified search. The counts reported before used halving only and were up to 1.7 times as high.
- `studies/neighbourhood_size.py`: how large a neighbourhood of a best fit one box with affine weights covers.

- `studies/first_order_examples.py`: counts for Proposition 11 of the article. If boxes without an optimum may be dropped
  by a first-order test, one measurement per box needs only logarithmically many boxes, whatever the dimension of `W`.
- `studies/rounded_counts.py`: ranges from simulated counts that were rounded, an example whose error bound is known.
- `studies/lp_contraction.py`, option `RULE=B`: the linear-programming comparison with the cutting rule of the certified
  searches.

### Changed

- README and PyPI page: the box counts for each way to refute a box, and a fairer comparison with one measurement per box.

## [0.18.4] - 2026-12-30

The library and both checkers are unchanged. This release strengthens the baseline that the article compares weights with.

### Added

- `studies/single_counts.py`, option `SLAB=0.1` (free cuts): with one measurement per box, the search now cuts off the
  widest slab that one measurement refutes, instead of always halving. It saves up to 69% of the boxes: 229 instead of 400
  for the influenza best fit at 0.01%. Combined measurements still need the fewest (52).
- `table5_one_measurement.zip`, attached to the release: the seven proofs of Table 5 found this way. Both checkers accept
  them.
- `studies/repair.py`: proves again the boxes that the second checker leaves undecided.
- `studies/results/normal_times.json`: the three searches timed at normal priority.
- `studies/tumour_empty_rate.py`: how often random errors alone leave no parameter for the tumour data.


## [0.18.3] - 2026-12-29

The library itself is unchanged. This release attaches 16 proofs that the article cites and improves the second checker.

### Added

- `table5_proofs.zip`, attached to the release: the proofs behind Table 5 of the article (six-digit ranges for the
  oxygen-demand, influenza and theophylline data, two sharp bounds on best fits), each found by up to four searches.
  Both checkers accept all 16: `studies/results/table5_replay.json`.

### Changed

- `studies/results/{box,range}_counts.json`: all counts with constant and affine weights again, with the cuts of 0.18.2
  (field `cuts`). Affine weights now need the fewest boxes for every range compared.
- The second checker halves its time cells further where an error envelope is nearly tight (24 times instead of 6). It had
  left three six-digit ranges undecided that the main checker accepts; it now accepts them too.

## [0.18.2] - 2026-12-28

### Changed

- **`range`, `best-fit` and `refute` choose better cuts.** When a box cannot be refuted, the search now halves the parameter
  that moves some measurement most, in units of its error bound. To six digits the range of the theophylline absorption rate
  needs 72 boxes instead of 827; a range of the oxygen-demand data needs 32 instead of 116 at three digits. Most other claims
  tried change little; near the best fit of the influenza model with a stage in bed the new rule needs 18 to 53% more.
  Certificates, their format and both checkers are unchanged.

### Added

- `studies/ablation.py`: does the test or the choice of cuts save boxes? With the same cuts, weights on every box and one
  measurement first need almost the same number (`studies/results/ablation.json`).
- `studies/single_counts.py`: boxes and time when one measurement must refute each box. For the ranges compared in the
  article it is faster than weights, even to six digits; weights are faster near the best fit of the larger models.
- `studies/mixed_counts.py`: one measurement first on each box, weights only where that fails. It proved all 32 claims
  tried, ranges with 20 to 66 boxes and best fits with 23 to 134. For the best fit with a stage in bed affine weights
  alone need fewer. It is slower than one measurement per box on
  ranges and faster near best fits (`studies/results/low_priority_times.json`). On the whole boxes of the influenza models with
  three parameters it needs 470, 488 and 748 boxes, against 525, 530 and 1,375 with affine weights alone.

- `studies/optimality_conditions.py` also reports the curvature that decides whether constant weights have a proven bound.
  At 9 of the 20 best fits and range ends in the article they do not, and affine weights do.
- `studies/proof_sizes.py`: size and checking time of 27 proofs, made before the change of the cuts. One measurement first, then
  weights, gave the smallest or nearly the smallest file for all claims but the ranges of the influenza models, where one
  measurement per box did.
- `studies/same_start.py`: a control. One measurement per box needs as many boxes if its search begins with the same cuts as
  the search with weights.
- `studies/first_order_floor.py`: how few boxes might suffice if boxes without an optimum could be dropped as well. On
  samples, without proof, far fewer than with one measurement per box, but still more for sharper claims.
- `studies/lp_certificate.py` turns the boxes and slabs of linear programs with contraction into exact proofs. All four
  cases passed the checker; the proofs are larger than those of the package's own search.

### Fixed

- `studies/order_search.py` could not prove claims sharper than about 0.1% of the bound: a fixed safety margin, a badly
  conditioned fit of degree 14, and an error bound that left no room for rounding. No released proof is affected.

## [0.18.1] - 2026-12-25

The library is unchanged. This release adds the proofs and scripts that the article cites.

### Added

- `studies/count_bounds.py`: the 1978 influenza data with error bounds that grow with the count, 10 pupils plus a
  share of it. With 20% no parameters of the SIR model fit; with 30% both ranges are proved to six digits with
  as many boxes as for three (74 and 68).
- The range of the infection rate with a stage in bed, proved to six digits (1,407 boxes, 1,375 for three).
- `studies/other_ranges.py`: numerical ranges of the remaining parameters, and best fits in much wider boxes.
- TaylorModels.jl now confirms 130 parameter vectors and rejects 124 altered ones.

### Changed

- `studies/weighted_audit.py` accepts a separate bound for each measurement.
- `studies/optimality_conditions.py` also covers the theophylline range.

## [0.18.0] - 2026-12-25

### Fixed

- `best-fit`, `range` and `refute` no longer lose the large box around the best point when the
  requested accuracy is very high: a preview on a coarse mesh rejected it. Certificates were
  never affected, only the number of boxes and the search time.
- `studies/weighted_audit.py` rounded measurement times to whole units. That was exact for the influenza
  data, the only data it had been used for; it now uses the times as given.

### Added

- **`twindex check` uses all cores** on proofs with many boxes (`--workers N` to limit it, and
  `twindex.check(path, workers=N)` in Python;
  `max_megabytes=N` there admits files above 64 MB). The trusted checker still verifies that the boxes cover
  everything and decides; a missing or failed box is refused. A 54-box proof takes 13 s instead of 70 s.
- `python -m twindex` works like the `twindex` command, and `twindex --version` prints the version.
- `studies/short_proofs.py`: a model for which one box and a short file prove the best fit at
  every accuracy tried, up to 200 binary digits.
- TaylorModels.jl, which shares no code with Twindex, confirms all 118 parameter vectors behind the
  published pairs and best fits and rejects all 112 altered ones (`studies/external`).
- `studies/local_search.py`: how often an ordinary local optimiser finds the proved ends of the ranges.
- Studies behind the article: a lower estimate of the number of boxes when each box uses one
  measurement, the smallest error bound for all 12 theophylline subjects, and how far random
  SIR epidemics lie from their best deterministic curve.
- `studies/range_counts.py`: boxes needed to prove a range with constant and with affine weights. For the
  recovery rate of the SIR model to six digits: 493 against 56.
- `studies/lp_contraction.py`: linear programs with contraction of boxes, the nearest existing method, on
  the enclosures of this package. `ideal_weights.py` and `one_datum_floor.py` take boxes off the best fit.
- The range of the theophylline absorption rate at +-0.4 mg/L, proved to six digits with 827 boxes.
- The influenza model with a free number of first cases: range of the infection rate to six digits (530 boxes,
  525 for three) and the best possible fit to three and six digits (754 and 756 boxes).
- THEORY Theorem 21: a proof of length O(m^2) bits for m correct binary digits.

## [0.17.0] - 2026-12-25

### Added
- **`twindex range`: the range of a parameter, proved from both sides.** One certificate shows that
  nothing outside two values fits the data, another shows two parameter sets that fit near its
  ends. Also `Model.range(...)` in Python (`docs/range.md`, `twindex.search_range`).
- **Solutions centred on a face of the box** (THEORY Theorems 19 and 20). The optional field `domain` of a graded envelope
  candidate lets the family of solutions live on a box larger than the leaf. Under stated conditions the number
  of boxes for a range, or for a best fit on a face of the box, stays bounded however many digits are
  asked for. On the 1978 influenza data 54 boxes prove the range of the infection rate to three
  and to six digits. Both checkers implement the field separately; an adversarial audit with some 95,000 random and altered certificates found no false acceptance.
- The second checker reports the proved interval of a paving (`hull`).

### Changed
- `twindex best-fit` starts with a box centred at the best fit. The influenza example needs 54 boxes
  instead of 119.

### Fixed
- `refute` no longer fails when a parameter has a range of zero width, or when a measurement at `t = 0`
  excludes the whole box.

## [0.16.0] - 2026-12-25

### Corrected
- **The tumour result was too strong.** The source's 0.21 is the standard deviation of one caliper
  reading minus the mean of two readings. One reading has √2 times that error if the two are independent.
  With the corrected bounds the Gompertz law is infeasible for 3 of 20 animals, not 9, and the logistic law
  for 6, not 11. All 40 cases are certified again. The earlier certificates were correct for the bounds they state;
  the bounds were wrong.

### Added
- **`twindex best-fit`: the best possible fit of a model, proved.** One certificate shows that no
  parameters in the box keep every measurement within a limit, another that the parameters found
  keep them within a slightly larger one. `--digits` sets how close the two are, and `--versus`
  proves which of two models can fit the same data better (`docs/best-fit.md`, `twindex.search_limit`).
- **`twindex.Model`: a short way in from Python.** Equations as text (`S' = -beta*S*I`), data as lists,
  arrays or columns, and answers as sentences: `model.best_fit(...)`, `model.twins(...)`. It works in a
  notebook or a plain script (`twindex.simple`).
- **Affine weights and graded envelopes** (THEORY Theorem 17). Optional fields `remainder`,
  `slopes` and `relax` of a weighted envelope candidate. The weights vary over the box, and a box is
  excluded by one positive definite rational matrix. Near a regular best fit the number of boxes
  then stays bounded however sharp the limit (Theorem 18). Both checkers implement the
  test separately; certificates without the fields are read exactly as before.
- `twindex check --max-megabytes N` replays proofs above the usual size limit of 64 MB of text.
- **Templates `flu` and `flu_bed`** with the real counts of the 1978 school influenza outbreak.
- **Weighted pavings at practical bounds** (`studies/results/weighted_practice`, a study outside the
  checkers). For the model with a stage in bed at 20 pupils, 1,345 leaves, 469 of them refuted by several
  data, prove the feasible set empty (the earlier single-datum search needed 1,598; the two searches differ
  in more than the test). For the oxygen-demand data with the same splitting rule, 77 leaves against 454.
  `studies/weighted_practice_check.py` rebuilds the tree and replays every file with both checkers.

- **A proved gain from combining measurements** (`studies/school_separation/`). On the 1978
  school data with a stage in bed, at a common tolerance of 23.8646579 pupils, a paving with
  9,033 leaves that are each excluded by a weighted sum of days proves that no parameter
  fits, while every cover by axis-parallel boxes that are each excluded by a single day
  needs at least 13,600 boxes. Two separately written, model-specific programs check each
  fact in exact arithmetic; they are not part of the checkers. The gain is proved only this
  close to the smallest feasible tolerance.

- **An outside tool confirms a three-parameter infeasibility proof.** TaylorModels.jl, which shares no code or
  theory with Twindex, proves again that no parameters of the model with a stage in bed come within 20
  pupils of the 1978 counts: 99,541 pieces cover the whole parameter box, checked exactly
  (`studies/external/stage_boxes_tm.jl`, `studies/stage_tm_check.py`). It took 164 processor-hours.

### Fixed
- The page number of the 1978 influenza report (BMJ 1978;1:587) in the README, a study and the demo page.

## [0.15.0] - 2026-12-23

### Added
- **Weighted exclusion for envelope leaves.** A box or paving envelope candidate
  may carry `weights`, signed rational multipliers on chosen measurements. The
  box is excluded when the weighted sum of the residuals strictly exceeds the
  weighted noise, error and parameter-variation budgets, so several measurements
  can refute a box that no single one does. Both checkers implement the test;
  certificates without the field are read exactly as before
  (`docs/ode-upper.md`, `tests/test_measurement_weights.py`).

- **Stored frames for long horizons** (THEORY Theorem 16, `twindex.frame`, fields `frame`, `radius`
  and optional `decay` of a witness). The error is followed in the coordinates `W (u − p)` of a
  stored polynomial matrix `W`, where the errors of the states can cancel. Both exact checkers
  implement the test, with different bounds. `twindex.solver_frame` builds such witnesses for
  polynomial models by Taylor series in exact fixed-point arithmetic. Witnesses and pairs only;
  certificates without the new fields are read exactly as before.
- `studies/lynx_long_horizon.py`: the lynx–hare twins rebuilt with frames (both checkers VALID,
  117 kB), and the two solutions certified for 40, 100 and 200 years with a proved error below
  5·10⁻⁶ and at most 16 decimal digits per coefficient. There are no data after year 20, so beyond
  it this certifies the solutions, not a fit. The floating-point generator of stored envelopes
  reaches 20 years and gave no certificate for 30 years or more within its time limit.
- THEORY Theorem 15: stored envelopes are complete for strictly refuted parameters.
- `studies/sweep_twins.py`: the twins for a range of bounds, rebuilt with stored envelopes. Both
  checkers now accept all 12 pairs, and the lynx–hare ranges are wider than before.
- `studies/tumour_initial_volume.py`: how the tumour result depends on the fixed initial volume.
- Coverage study: drift that starts at zero, next to drift centred on the mean sampling time.

### Fixed

- The 0.14.0 notes and the documentation said that one tube radius fails around year 12 on the
  lynx–hare data. With finer meshes it reaches 14 and 18 years for the two twins, not 20
  (`studies/lynx_tube_limit.py`).
- Sphingolipid twins: the noise of this problem is proportional to the state, but the bounds had
  used σ at the published fit. `studies/sphingolipid_twins.py` rebuilds the pair with the correct
  bounds (k00 = 0.0010 and 166.4). The old certificates are valid for the bounds they state.
- `studies/external/controls_checker.py` widens the parameter box for controls outside it, so that
  the data, not the box, decide.

## [0.14.0] - 2026-12-22

### Added

- **Leaves that store their own error envelope** (`twindex.ode_bounds.EnvelopeCandidate`,
  field `envelope`): one polynomial bound per state, verified by an exact comparison
  inequality instead of a logarithmic norm (THEORY Theorem 14). Both checkers support it.
- **Witnesses with envelopes** (`ODECandidate(..., envelope=...)`): twins on all 20 years of
  the lynx–hare data are now certified, where one tube radius failed around year 12.
- **Candidates of order up to 8 in the parameters** (`PolynomialCandidate`, field
  `expansion`), generalizing `sensitivities`.
- **Rational models in pavings without lifting**: with an envelope, a leaf may use the
  model's own states and its right-hand sides N/D directly.
- `studies/order_search.py`, a search for such leaves, with certificates for epidemic models of
  the 1978 influenza data (`studies/flu_models.py`), a sampling audit that integrates the model
  from the certificate alone (`studies/paving_audit.py`) and a replay script
  (`studies/replay.py`).
- **Large infeasibility proofs**: no SIR model with a free initial number in bed (1,080
  leaves), and no model with a separate stage in bed (three parameters: 1,598 leaves; four:
  10,399 leaves), fits those data within ±20 pupils in its parameter box. Both checkers accept
  every leaf. The files are attached to this release; `studies/results/large_pavings.json`
  lists their SHA-256 sums, `large_replay.json` the verdicts on the whole files, and `studies/paving_tiles.py` checks that split parts tile the box.

### Changed

- **The second checker is several times faster**: it bounds polynomials in integer arithmetic,
  with results equal to the earlier rational ones.

Certificates without the new fields are checked exactly as before. Versions up to 0.13.0
reject the new fields.

## [0.13.0] - 2026-12-22

### Changed

- **Paving leaves use data on the proved prefix.** Both checkers now test each
  datum as soon as the tube is validated up to its time (data at t = 0 need only
  the initial error). Every previously VALID paving stays VALID; some that were
  INCONCLUSIVE are now proved. HIV-1 at ±0.2 log10 is excluded by a single leaf.

### Added

- **Leaf candidates affine in the parameters.** A paving or box candidate may carry
  `sensitivities` (`twindex.ode_bounds.AffineCandidate`): first-order variation over the
  leaf is charged at its true size and only a second-order remainder goes through the
  logarithmic norm. Both checkers support it; certificates without the field are
  unchanged. Versions up to 0.12.0 reject the field.
- Two-sided SIR certificates for the 1978 school influenza data
  (`studies/sir_paving.py`) and a two-sided three-parameter theophylline paving
  (`studies/theophylline_paving.py`), with float audits.
- Gompertz and logistic tumour growth on 20 animals with a published
  measurement-error model (`studies/gompertz.py`, `studies/logistic.py`): every
  case is proved infeasible (9 and 11 animals) or bracketed from both sides. The
  logistic pavings certify a model nonlinear in the state. Tighter BOD, HIV-1 and theophylline pavings (`studies/tight_paving.py`)
  and a closed-form audit of every excluded leaf (`studies/paving_closed_form.py`).
- TaylorModels.jl translator: `exp`, `sin`, `cos` and explicit time.

- Independent confirmation of every twin pair of the paper's main results with TaylorModels.jl, a
  validated Taylor-model integrator that shares no code with Twindex, with
  negative controls (`studies/external/`).
- Checking-cost table for every paper certificate (`studies/cost_table.py`),
  direct-rational versus recast ablation on Goldbeter's oscillator
  (`studies/rational_ablation.py`), and the JAMC manuscript (`paper/jamc/`).

### Security

- **PEtab log-scale bounds and twin claims.** `twindex import-petab` turns a
  bound on a log-scale observable into a linear interval rounded *outward* by a
  relative 1e-9. That is the safe direction for excluding parameters, but a
  twin proved on such data is proved for an interval about 1e-9 wider than the
  stated log bound. `studies/hiv_inward.py` rebuilds the HIV-1 intervals rounded
  inward and replays the paper's twins: both pairs stay VALID under both
  checkers. Until the importer offers both directions, twin claims on imported
  log-scale data hold for the slightly wider intervals (docs/known-limitations.md).
- **Soundness fix, direct rational tubes.** Turning a rational right-hand side
  into one quotient N/D dropped the condition that an inner denominator is
  nonzero, so `1/(1/y)` was treated as `y`, also where `y = 0`, and both
  checkers could accept a parameter at which the model as written has no
  solution. Inner denominators now stay in D (`(a/b)/(c/d) = ad²/(bcd)`,
  `(a/b)^(−k) = b^(k+1)/(aᵏb)`), so the tube's sign check covers them
  (THEORY §7.5). No certificate in the repository changed verdict.
- **Soundness fix, zero powers.** The same rules turned `(a/b)^0` into `1/1`,
  dropping `b`: `y' = -(1/y)**0` was certified past the point where `y = 0`.
  `(a/b)^0` is now `b/b` in both checkers. No certificate in the repository
  changed verdict.
- **Checker agreement and denial of service (second adversarial round).** No
  false claim was accepted, but the two checkers disagreed on some malformed
  inputs: Python keywords (`lambda`, `None`, `True`, ...) are now rejected as
  names in both; a leading space in an expression is accepted by both; the
  reference checker reads an empty `"s": []` on a paving leaf as no
  sensitivities, like the main checker; and `twindex_ref.load` decodes files
  as strictly as the main checker (no duplicate keys, floats or NaN). Powers
  whose coefficients would exceed 65,536 bits are refused, so nested constant
  powers such as `((((10**64)**64)**64)**64)` no longer stall either checker.
  A non-UTF-8 file is INVALID instead of a traceback, and the problem SHA-256
  covers a pair's `target_expr`. The cases are kept in `tests/data/redteam2/`.
- **Soundness fix, expression grammar.** Python's `ast` NFKC-normalises
  identifiers and drops `#` comments, so a model text could declare a
  look-alike parameter (a math-italic k) that never entered the dynamics, and
  the main checker accepted the claim. Model expressions, names and rationals
  are now plain ASCII in both checkers (letters, digits, `_`, `+ - * / ** ( ) .`
  and spaces); literals go through the exact-rational parser with its limits,
  which also removes a disagreement between the checkers on huge literals and
  a slow path. Found by an internal adversarial review.
- `twindex check` prints a SHA-256 digest of the problem stored in each
  certificate, so a reader can confirm which model, data and bounds a verdict
  is about.

### Added

- `studies/bound_shape.py`: theophylline with a combined absolute + relative
  bound at 1.5, 2 and 3 times its smallest feasible value, and HIV-1 without
  its t = 0 measurement; every certificate replays VALID under both checkers.
- `studies/profile_recheck.py`: multistart re-check of the profile at every
  twin's value; `studies/figure_bod.py`: the BOD paving, compatible set, twins
  and joint likelihood region in one figure.
- Coverage study: projection of the joint 95% likelihood region (the
  like-for-like comparator of the compatible set) and its width.

- `studies/bound_sweep.py`: the certified twins for BOD, theophylline and
  lynx–hare at bounds of 1.1, 1.5, 2 and 3 times the smallest feasible bound.
- The sphingolipid problem certifies at 2σ (k00 = 0.00124 and 265.8).
- `studies/coverage.py`: a calibrated-σ error model (C_y is then a 95% set
  too), the drift-term interval width, and the split of C_y misses into empty
  and silent; theophylline C_y coverage now tests k_a alone, like the
  intervals. `studies/coverage_table.py` generates the paper's and the docs'
  tables from the JSON.
- [Certified twins vs 95% intervals](https://arnav-m10.github.io/Twindex/vs-likelihood/): profile
  likelihoods for every certified real-data problem (`studies/profile_all.py`)
  and a coverage simulation with bounded, non-Gaussian errors
  (`studies/coverage.py`). In six of ten problems the 95% interval excludes
  a parameter value that provably fits every measurement within its bound
  (four of ten with σ equal to the bound); under a slow drift within the bound
  the interval with estimated σ contains the truth 46% of the time. Profiles
  start from the twins, find interval ends by bisection, use the log10 scale
  for HIV-1, and report σ-sensitivity variants; the coverage study also
  reports the width of the bounded-error set.
- `studies/coverage.py` replaces `studies/coverage_bod.py`: three settings
  (BOD with 6 and 12 points, theophylline), nine error models including
  untruncated Gaussian, drift of three sizes and AR(1), and two standard
  remedies (a drift term, AR(1) least squares) next to the compatible set.
- `studies/profile_all.py`: a calibrated-σ variant (Šidák: the bound holds at
  all n points with probability 95%), and twins are tested as whole parameter
  vectors (χ² with p degrees of freedom).
- A certified paving attempt for theophylline (3 parameters): 4,000 boxes give
  only the trivial bound; recorded as a limitation.
- `CITATION.cff` gains ORCID and affiliation; `.zenodo.json` added for archiving
  releases.
- `studies/real_data.py` keeps a case's paving record when the case is rerun,
  and the reference checker decodes certificates itself.
- `studies/profile_covid.py`: a profile likelihood of R0 for the Bertozzi et
  al. COVID-19 problem (numerical, scipy only), plotted next to the certified
  twins; both say R0 is not determined over [1.5, 5].

- `import-petab` imports estimated observable offsets: each becomes a free
  parameter (PEtab bounds as prior, nominal value as the search start) carried
  by a constant state, so the observable stays affine. An estimated scale
  factor multiplying a state is refused with a hint to `--fix` it.
- `import-sbml` and `import-petab` translate the SBML symbol `time` to `t`, so
  smooth time-dependent inputs such as `exp(-k*time)` import (switches with
  `piecewise` are still refused). Tested end to end with both checkers.
- `import-petab` expands SBML assignment-rule variables in observable and noise
  formulas (e.g. a total over several species).

### Fixed

- `import-petab` replaced an observable that names an assignment-rule variable
  by that variable's stored SBML value, a constant (Rahman_MBS2016's
  prevalence became 0). Such names are now expanded, and a rule variable is
  never treated as a fixed value. No published study input was affected (all
  re-import byte for byte).

### Changed

- Exact polynomial multiplication in the trusted core convolves integer
  numerators over common denominators (identical results, about 12 times
  faster); witness checks on larger models are about 3 times faster.
- Candidate trajectories integrate a compiled float right-hand side (the
  screening code path); when DOP853 needs more than 100,000 evaluations
  (a stiff system) the same tolerances go to LSODA. Candidates stay untrusted.
- Report plots sample the twins' observables and proved error bands in floats
  (display only; tested against exact evaluation), instead of exact
  arithmetic at every plotted point.
- Real-data study: BIOMD0000000003 `--target all` 95 → 39 minutes, HIV 2.3 →
  1.7 minutes, the test suite 5.1 → 3.5 minutes; every certified result is
  unchanged.

## [0.12.0] - 2026-12-06

### Added

- `import-petab` stores the problem's published fit (PEtab nominal values) as
  an `"estimate"` in `model.json`; `twindex ode` starts its search there when no
  `--estimate` is given. `read_ode_model(..., with_estimate=True)` returns it.
- `audit_model(..., targets=[...])` limits the nonlinear endpoint searches to
  the named parameters; `identify_ode` and `find_pair_ode` search only their
  target (about 20 times less work on models with many parameters).
- `audit_model(..., failed=(...))` counts an evaluation raising one of the
  given exceptions as a very large misfit instead of aborting the audit (an ODE
  that blows up for some parameters); the ODE workflow uses it. Such points are
  never accepted; `search["failed_evaluations"]` reports how many.
- `import-petab` warns when `--sigmas` relies on noise parameters that PEtab
  estimates and whose nominal values look like placeholders (1, 1000, ...).
- Armistead et al. 2024 (sphingolipids, PEtab) added to examples/petab and the
  real-data study: at 3 σ the rate k00 spans 0.001 – 330; both checkers agree.

### Changed

- Faster numerical search on stiff and larger models: screening simulations
  run on a plain-float compilation of the user's equations (polynomial,
  rational and elementary) with LSODA, evaluated only at measurement times;
  a blow-up or runaway integration fails that evaluation instead of hanging.
  Proof candidates are unchanged (DOP853 at 1e-12). On Zhao et al. 2020 (21
  free parameters) the numerical audit went from over 190 s to 3 s and the run
  now completes.
- Stronger twin search: the reference is the fit with the smallest worst-case
  misfit (a minimax refinement of least squares), endpoints that land just
  outside a bound are stepped back inside locally, and stalled endpoint
  searches restart from the best point found. Proved ranges grew for
  theophylline (ka 1.37 – 4.37/h, was 1.37 – 3.44) and lynx–hare (c 0.55 –
  1.5/yr, was 0.92 – 1.5); no study case lost ground.
- Witness search also tries each state's own peak magnitude as its weight
  (the floored magnitude weights flattened small compartments): Okuonghae et
  al. 2020 is now decided in seconds instead of INCONCLUSIVE after minutes.
- Exact Chebyshev-to-monomial conversion in integer arithmetic (22 times
  faster, identical output).

## [0.11.0] - 2026-12-05

### Added

- `twindex import-petab`: turn a PEtab v1 problem (SBML model plus condition,
  observable, measurement and parameter tables) into a Twindex model and data
  file for one condition. Estimated parameters become free with the PEtab bounds
  as their prior; `--eps` or `--sigmas` turns PEtab's standard deviations into
  a hard noise bound you choose; log observables become outward-rounded linear
  intervals; `--fix` holds parameters at nominal values. Unsupported features
  are refused with a reason. 8 of the 35 Benchmark-Models-PEtab problems
  import; the imported model is validated before anything is written. Python: `twindex.petab_to_problem`.
- `examples/petab/`: Bertozzi et al. 2020 (early COVID-19, New York and
  California) and Perelson et al. 1996 (HIV-1), from Benchmark-Models-PEtab.
- `twindex.sbml_to_model` in the Python API; SBML initial assignments are kept
  symbolic, so initial values can depend on free parameters.

### Changed

- `twindex ode` needs no `--eps` when the CSV has a per-row `noise` column,
  and its summary and report describe per-row bounds instead of a single ±eps.
- Wide positive prior ranges (two or more decades) are sampled log-uniformly
  for numerical search starts, including the geometric midpoint.
- Log-norm weights are also tried at each state's own magnitude, so models
  with states in the thousands or millions (viral loads, case counts) certify.

## [0.10.0] - 2026-12-05

### Added

- Direct rational tubes (THEORY §7.5, Theorem 13): models with rational
  right-hand sides are certified on the user's states, without lifting `1/D`
  into stiff auxiliary states. The piece count of a witness selects the mode, so
  existing certificates replay unchanged. Implemented independently in
  `twindex_ref` with differential tests.
- Real-data study (`examples/real_data/`, `studies/real_data.py`,
  `docs/real-data.md`): biochemical oxygen demand, theophylline
  pharmacokinetics, Hudson Bay lynx–hare and BIOMD0000000003, each certificate
  replayed by both checkers.

### Changed

- BIOMD0000000003 `--target all`: three certified twin pairs in 5–11 minutes
  (was INCONCLUSIVE after 2.5 hours).
- Optimal log-norm weights are tried for every multi-state model; rational
  models are simulated in their original form; faster numerical audit.
- The twin search steps numerically found endpoints slightly inward and
  re-fits, so twins on the edge of the noise bound are certified.

### Fixed

- A zero denominator such as `x/(x-x)` gives a verdict instead of a crash.
- ODE reports with more than 12 measurements no longer fail to plot.
- The reference checker accepts `x**(-1)` as written by `import-sbml`.

## [0.9.3] - 2026-12-05

### Added

- `twindex template [NAME]`: lists the seven bundled ODE templates, or writes
  one (model.json + synthetic data.csv) and prints the exact `twindex ode`
  command to run on it. Templates ship in the wheel.
- Model files may carry `"prior": {"NAME": ["LO", "HI"]}` default ranges, so
  `twindex ode` needs no `--box` flags; `--box` still overrides. Templates
  write it.
- `twindex import-sbml` and `twindex[sbml]`: SBML subset to model file
  (assignment rules, local parameters, integer Hill exponents, function
  definitions); unsupported constructs are refused by name. Six of eight early
  BioModels entries import and match libRoadRunner trajectories.
- `twindex ode --target all`: one verdict line per parameter, each with its own certificate.
- `twindex[ode]` install extra (numpy, scipy, matplotlib) for the whole ODE workflow.
- Twins gallery (docs/ode-gallery.md): five models, each a figure and a
  certificate that both checkers replay VALID.
- Related work now states the set-membership prior art plainly, with DOIs.
- R0 day by day vs profile likelihood (docs/flu-profile.md,
  studies/flu_profile.py): on the 1978 flu data both methods agree R0 is
  unidentifiable through day 5; the page explains where and why they differ.
- **Independent reference for ODE boxes and pavings**: `twindex_ref` now
  replays `box_ode` and `paving_ode` certificates (Theorem 11 uniformly over a
  parameter box, polynomial and lifted). It agrees with production on the three
  shipped ODE pavings, the 20 corpus rows and 440 boxes from the bounds test
  suites, and an analytic test pins the exclusion boundary exactly.
- **Independent reference for 1-D boxes**: `twindex_ref` replays `box`
  certificates (constant candidates and Theorem 6 corner boxes). It agrees on
  all shipped and corpus boxes and on generated ones.

### Changed

- Input errors name the fix: `^` suggests `**`, unsupported functions list the
  supported ones, an unknown observable lists the model's observables, and a
  bad CSV header shows the columns found. `--box R0=[1,3]` and CSV headers
  `time,obs,value` are accepted. Failed fits report how far the best numerical
  fit is from the noise bound.
- `report.md` for ODE certificates opens with a plain-words summary (which two
  values both fit, and what that does and does not imply); observations show
  decimals next to the exact values.
- ODE report figure: a misfit panel shows each twin's (model − data) at every
  measurement in units of the noise bound, with its proved error bar, against
  the ±1 band, so "both fit" is visible even when the curves overlap. The
  parameter panel draws the prior box and uses a log axis for priors spanning
  decades.
- **`twindex ode` speaks plainly**: it now prints the two parameter sets that
  both fit the data, what that means for any estimate (worst-case error at
  least half the certified gap), and how to re-check the proof; undecided and
  witness-only runs say what to try next. Every option has help text, the
  help shows an example, `--output` defaults to `twindex-out`, and `--box` or
  `--target` typos name the offending parameter and list the valid ones.
- **Faster exact Bernstein bounds** (trusted checker): Bernstein coefficients
  and the signed de Casteljau bound now run on integer numerators over one
  common denominator instead of `Fraction` sums. Values are identical, and all
  63 shipped and adversarial ODE reports are byte-identical. ODE workflows are
  about 2x faster: the full test suite went from 374 s to 212 s.

## [0.9.2] - 2026-12-04

### Added
- **Graded meshes for stiff ODEs**: when uniform meshes end INCONCLUSIVE,
  `fit_witness_ode` builds a checker-guided graded mesh (`adaptive_segments`,
  default 4 × `max_segments`; 0 disables). It bisects only the segments whose Theorem 11
  tube test fails, and also tries state-magnitude weights. Only the untrusted
  search changes; every result is replayed by the unchanged exact checker.
- **Stiff-system benchmark** (`studies/stiff_benchmark.py`, docs page *Stiff
  and long-horizon ODEs*):
  - boundary layers now certify up to stiffness 1e5 (1e3 before);
  - scaled Robertson kinetics certify up to k2 = 3e5 (k2 = 30 before);
  - Van der Pol certifies on short horizons.

  The classical Robertson problem and long Van der Pol horizons remain
  INCONCLUSIVE, with the diagnosed cause recorded.

## [0.9.1] - 2026-12-04

### Added
- **Independent ODE reference checker** (`twindex_ref/ode.py`): replays
  `witness_ode` and `pair_ode` certificates, polynomial and elementary
  (lifted), including derived targets, from THEORY Theorems 11 and 12 without
  production code. It uses its own expression parser, lifting, centred-form
  residual bounds, interval Jacobians and series enclosures of `exp`, `sin`
  and `cos`.
  Differential CI covers the shipped ODE certificates, the corpus and
  generated decay problems with an analytic enclosure oracle. It confirms 23
  shipped ODE certificates as VALID, including the 1978 influenza pairs and
  the lifted Michaelis-Menten models, with no opposite verdicts across 45 ODE
  certificates.

### Fixed
- The weekly proof-mutation campaign had failed closed since 0.9.0: the ODE
  pair gap check was rewritten for derived targets and its mutation anchor no
  longer matched. The anchor now targets the new check, and a mutant for the
  shared verifier (`twindex.forward`) was added; the campaign also runs
  `tests/test_forward.py`. 10/10 mutants are killed.

## [0.9.0] - 2026-11-09

### Added
- **Certified derived targets** for ODE pairs: `target_expr` (for example
  `"beta/gamma"`) certifies a gap in any rational function of the parameters.
  It comes with an exact closed evaluator and the example
  `examples/study/ode/sir_r0_pair.json`, which certifies an R0 gap of 3245/4178.
- Hardening: SECURITY policy and severity guide, an architecture and
  trust-boundary document, known limitations, a trusted-module manifest with an
  import-boundary test, a numpy-free wheel replay in CI, JSON budgets
  (64 MB, depth 512, no duplicate keys), an adversarial certificate corpus with
  a proof-mutation campaign, search telemetry, frozen benchmarks and
  branching policies, reason codes, typed results and
  `twindex inspect`.
- **Independent reference checker** `twindex_ref`: a separate 1-D
  witness, pair and paving implementation with differential CI on the shipped
  certificates, the adversarial corpus and 4,000 generated cases. Derived
  targets are also supported in the shared verifier.

### Fixed
- `check_certificate` accepted a decoded `version` of `2.0` as `2`; it now
  requires an int. Found by the reference checker.
- Derived-target evaluation is bounded: literals obey the certificate limits,
  and intermediate values are capped at 16,384 bits before powers and products.

### Added (continued)
- Shared problem IR and the validated-forward interface (`twindex.ir`,
  `twindex.forward`): one witness/pair verifier for every pointwise backend.

## [0.8.0] - 2026-11-08

### Added
- **Certified identifiability for polynomial ODEs**: `box_ode` and
  `paving_ode` certificates prove whole parameter boxes incompatible, uniformly
  in theta. Full-prior pavings give an exact upper bound U, and with a pair,
  L <= diam <= U. Includes an untrusted SIVIA search, the `twindex ode-sivia`
  command, reports and `docs/ode-upper.md`. Upper bounds extend to elementary
  (lifted) models through uniform interval enclosures.
- Flagship positive result: Michaelis-Menten Vmax certified to
  1/50 <= diam <= 3/128 over the prior [0, 2] (`studies/mm_localization.py`),
  shown in the live demo.
- Top-level facade: `tw.ODEModel`, `tw.identify_ode`, `tw.check` and more,
  loaded lazily so `import twindex` stays dependency-free.
- Four non-polynomial templates: Michaelis-Menten, Hill repression,
  Rosenzweig-MacArthur predator-prey and seasonal SIR.
- **Elementary ODE models** (THEORY Theorem 12). Right-hand sides may use
  division, negative powers, `exp`, `sin` and `cos`, so Michaelis–Menten,
  Hill, Monod, Holling, Arrhenius and forced models certify. The checker lifts
  them deterministically to polynomial systems with proved-faithful auxiliary
  states. Irrational initial values are exact rational intervals charged to
  the initial error, and parameter-only reciprocals are exact derived
  constants. Lifted models get automatic state scales in the solver.

## [0.7.0] - 2026-11-08

### Added
- **Live browser demo** (`docs/demo/`, published at /demo/). It covers the
  1978 boarding-school influenza outbreak, a certified twin for every prefix
  of the data, and the discovery loop. A "check this proof" button runs the
  exact checker in Pyodide inside a Web Worker. There is a gallery of
  certificates and drag-and-drop verification. CI replays every shipped
  certificate in WebAssembly against an expected-verdict manifest.
- **Real-data study** (`studies/flu_1978.py`, `studies/flu_1978_next.py`): SIR
  with R0 as a parameter on the BMJ 1978 counts. It uses prospective prefix
  searches and a compatibility witness for all 14 days. From five counts it
  certifies the separation of R0 = 2.52 and R0 = 20, and the recorded
  27 January count proves both incompatible.
- **Per-measurement noise bounds** for ODE problems (`ODEProblem(noise=...)`,
  JSON `problem.noise`, a CSV `noise` column). These suit heteroscedastic data
  such as counts.
- ODE templates (SIR, two-compartment PK, enzyme-complex mass action) with
  manifests, the `twindex.design.design_ode` experiment-design wrapper,
  `notebooks/ode_discovery.ipynb`, and a field-applicability page.
- A two-minute tour for newcomers (`docs/tour.md`).

### Changed
- The ODE checker rounds every per-segment upper bound up to a multiple of
  2^-96. This is sound, and it keeps certificates with many segments short and
  fast to check.

## [0.6.0] - 2026-11-08

### Added (ODE systems and evidence reports)
- **Certified polynomial ODE systems** (THEORY Theorem 11). Tube validation
  with exact residual and logarithmic-norm bounds, optional state scales for
  mixed units, `witness_ode`/`pair_ode` JSON certificates, and an exact, closed
  model-string grammar (`twindex.mpoly`). This covers mass-action kinetics,
  SIR/SEIR, pharmacokinetics, Lotka–Volterra, FitzHugh–Nagumo and others.
- Certified example: early-epidemic SIR data at `ε = 10⁻³` cannot determine
  `R₀` (twins with `R₀ = 2.5` and about `1.72`). A pharmacokinetic pair with an
  elimination-rate gap of `1/10`, plus an honest incompatible witness.
- Adaptive untrusted ODE solver with checker-guided refinement, automatic
  scales and audit-driven pair search.
- **One-call ODE workflow**: `twindex.identify_ode(...)` and
  `twindex ode model.json data.csv --eps ... --box p=lo,hi --target p --output dir/`.
  The CLI reads exact CSV decimals and writes a certificate and a report. A
  quickstart lives in `examples/ode_quickstart/`.
- `twindex.measurement.rank_measurement_times`: a heuristic ranking of
  times that discriminate a certified twin pair, plus an exact test that a
  future datum would exclude at least one twin.
- `twindex report certificate.json --output dir/`: a Markdown + PNG
  evidence report for every backend, with an exact replay, a certificate hash,
  a certified lower bound, and an explicit "no U claimed".

## [0.5.0] - 2026-11-08

### Added
- Oriented sweep (`studies/oriented_sweep.py`). It tightens seven upper
  bounds: the equispaced sensor layout to `D ≤ 204.47` (was 718.75), which proves
  the ordering equispaced < boundary-clustered < centre-clustered at
  `ε = 10⁻⁵`; `d = 2` to `26.30 ≤ D ≤ 29.46`; and three off-centre generators to
  `U < 175` (was 1000).
- Oriented upper bounds for 14 phase-diagram cells. The phase figure now
  shows certified two-sided bounds for every degree, for example
  `10.16 ≤ D ≤ 34.97` for `d = 3` and `2.63 ≤ D ≤ 3.01` for `d = 2` at
  `ε = 10⁻⁶` with 17 sensors.

- Final oriented phase round: 11 more tightened upper bounds (for example
  `d = 2`, `M = 3`, `ε = 10⁻⁶`: `2.908 ≤ D ≤ 3.349`), plus honest
  non-improvements at `ε = 10⁻⁴` for `d = 3`. Certified finding: for a constant
  coefficient at large noise the linearised analysis *underestimates* the
  ambiguity (`646.36 ≤ D ≤ 646.38` vs `D_lin = 614.15`).

### Added (two dimensions)
- **2-D certified checks** on the unit square (THEORY Theorem 9):
  `twindex.elliptic2d` (`Model2`, `Problem2`, `check_witness2`, `check_pair2`,
  2-D JSON certificates `witness2`/`pair2`), exact bivariate polynomials with
  certified sup bounds (`twindex.poly2`), and an untrusted 2-D Chebyshev solver
  with exact candidates (`twindex.solver2`). Certified 2-D twin pairs work end
  to end. Sources that are nonzero at a corner put a floor on the residual
  bound ρ (documented).

### Added (any forward model)
- **Numerical audit of arbitrary simulators:** `twindex.general.audit_model`
  and `twindex audit-model module:function`. Reports carry a scaled Jacobian,
  the SVD rank (FD tolerance `max(1e-7, diff_step)`) and numerically evaluated
  twins, and are always labeled `numerical_only`.
- **`certify_audit`:** replays audit endpoints against an explicit exact 1-D
  `Problem` and keeps a separate certified section. Only a fresh VALID replay
  counts, and the numerical report is never upgraded.

### Added (time-dependent)
- **Certified heat-equation checks** (THEORY Theorem 10):
  `u_t − u_xx + q(x;θ) f(u) = g` with exact boundary and initial data and the
  barrier `ρ·min(t, x(1−x)/2)`. Adds `twindex.parabolic`, JSON certificates
  `witness_heat`/`pair_heat`, an untrusted space-time solver
  (`twindex.solver_heat`), `docs/time-dependent.md`, and a replayable certified
  pair `examples/study/heat/twins_heat_pair.json` (gap 5, `ε = 10⁻³`).

### Fixed
- 2-D certificate schema: exact sensor and box arity, data must be an array, and
  the version must be the integer 2.

## [0.4.0] - 2026-11-08

### Added
- **Oriented pavings** (THEORY Theorem 8): parallelotope leaves `θ = o + Aφ`
  with an exact rational matrix `A`. The checker inverts `A` exactly, verifies
  coverage from the interval hull, and decides leaves with affine families in
  `φ`. New trusted module `twindex/linalg.py`.
- Oriented SIVIA (`studies/oriented_sivia.py`). It certifies
  `101.69308 ≤ D(θ₀) ≤ 125.01258` on the full prior for the cubic model (17
  sensors, `ε = 10⁻⁵`), down from the axis-aligned 718.75.
- Monotone contractor pavings (`studies/contractor_sivia.py`): an honest
  negative result for the upper bound (see `studies/results/contractor/`).

## [0.3.0] - 2026-11-07

### Added
- **Monotone two-corner boxes** (THEORY Lemma 2, Theorem 6, Corollary 7). When
  `g ≥ 0` and the boundary values are nonnegative, the solution is
  nonincreasing in every parameter, so a whole box is decided by two corner
  solutions. Around `θ̄ = 500` this is about 15× faster than affine families at
  the same box size. Available as box `corners` and paving-leaf `corners`.
- `poly.nonneg_status`: exact tri-state test of `p ≥ 0` on `[0, 1]`.
- **Monotone SIVIA** (`mode="auto"|"monotone"|"affine"|"plain"`, boundary
  priority, exact corner caching). It gives the first informative full-prior
  enclosure: `85.588919 ≤ D(θ₀) ≤ 718.75` (17 sensors, `ε = 10⁻⁵`, prior
  `[0,1000]⁴`).
- **Certified identifiability phase diagram** over coefficient degree, sensors
  and noise (80 cells). A constant coefficient is certified identifiable with
  nearly matching two-sided bounds.
- Paper draft (`paper/`), compiled with tectonic.

### Added after 0.3.0 (unreleased)
- Linearised (Jacobian) baseline across all 80 phase cells: the prediction lies
  inside the certified `[L, U]` in every cell.
- LP-seeded twin search: every certified lower bound reaches at least 0.8999 times the
  linearised width. The headline becomes `101.69308 ≤ D(θ₀) ≤ 718.75`.

## [0.2.1] - 2026-11-07

### Added
- **"Does your PINN have a twin?"** An executed, Colab-ready notebook
  (`notebooks/pinn_twin.ipynb`). It trains a small PINN, then exactly certifies
  twins on the same data. It runs in about 10 seconds on a CPU.
- README: Open in Colab badge, comparison table, results heatmap, proof sketch.

### Fixed
- Nonzero boundary values now flow through the numerical side as well: the
  solver, exact candidates, synthetic data, twin search, audit and affine SIVIA.
  The checker always handled them.
- The source distribution now includes everything its tests need: the notebook
  and its evidence, study inputs and figures.
- The notebook test checks the certified claim, independent of floating-point
  details that vary across platforms.
- Explicit UTF-8 text I/O everywhere, so Windows works.
- More precise wording: both twins fit the *same* data within ε, and estimators
  on their own provide no independently checkable proof.
- GitHub Actions updated to current major versions.

## [0.2.0] - 2026-11-07

### Added
- **General models.** `Model(degree, source, nonlinearity)`: Bernstein
  coefficients of any degree up to 20, a polynomial source term, and
  nonlinearities `Σ a_m u^m` with odd `m` and `a_m ≥ 0`. The original problem is
  `V1_MODEL`. The theory is generalised accordingly (THEORY §1, §3–§5).
- **Certificate format v2** with an explicit `problem.model` block. Version 1
  certificates are still read and checked unchanged.
- **Affine candidate families** (THEORY Theorem 3′): a box certificate can carry
  sensitivity polynomials, so that one certificate covers a whole parameter box
  with residual bound `Σ_α h^α ‖R_α‖`. Around `θ̄ = 500` this certifies boxes with
  5× the half-width (625× the volume) of the plain bound.
- **`twindex audit`**: certify how well a parameter can be recovered from your
  own measurements (CSV), noise level, prior and model.
- Model-aware solver, twin search and SIVIA.
- Affine SIVIA: pavings use sensitivity families by default. On the full
  `[0,1000]⁴` prior they now prove most leaves incompatible, but the compatible
  set is too thin for axis-aligned boxes, so certified upper bounds remain the
  prior width (see the study). A local example proves `L = U = 50` with one affine leaf.
- `twindex.fit`: certify any callable (a PINN, a solver) as an exact candidate.
- Inhomogeneous boundary values `u(0) = α`, `u(1) = β`.
- A redesigned landing page with a hero figure, typeset equations and a results gallery.
- Sensor/noise studies for targets θ₀, θ₁ and θ₂ with certified results, and an
  executable tutorial.
- `mypy --strict` on the trusted core, a 90% coverage gate, and CI on Linux
  (Python 3.10–3.13), macOS and Windows.

## [0.1.0] - 2026-11-07

First public release.

### Added
- Exact trusted core (standard library only, no floating point): rational
  parsing, exact polynomials, certified Bernstein sup-norm bounds, the model
  problem, a strict certificate format (v1), and the checker with VALID /
  INVALID / INCONCLUSIVE verdicts.
- Certificate kinds: `witness`, `pair`, `box` and `paving` (SIVIA-style
  two-sided bounds on the target diameter).
- Untrusted search side: a Chebyshev–Newton solver, exact candidate conversion,
  a local twin search and an adaptive SIVIA driver.
- `twindex` command line: `check`, `example`, `search`, `sivia`.
- Ten example certificates covering every kind and every verdict, replayed in
  CI on Python 3.10–3.13.
- Full proofs in `docs/THEORY.md`; interface contract in `docs/DESIGN.md`.

[0.4.0]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.4.0
[0.3.0]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.3.0
[0.2.1]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.2.1
[0.2.0]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.2.0
[0.1.0]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.1.0

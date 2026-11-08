# Evidence report proposal (milestone 2)

This describes the first implementation submitted for review. It does not change
DESIGN.md. See report.md for the user-facing command.

## First deliverable

`twindex report certificate.json --output report-dir` replays an existing
witness/pair certificate and writes `report.md`, `observations.png`, and
`replay.json`. It supports the 1-D, elliptic 2-D, heat and ODE witness/pair kinds.
Generation/search remains an explicit preceding step. The report never upgrades
a numerical audit to proof based on residuals or optimizer success.

Python entry point:

```python
write_report(certificate_or_path, output, *, forward=None, numerical_audit=None)
```

`forward(theta) -> measurement_vector` is an optional ordinary Python callable.
If supplied, it adds numerical prediction curves at the certificate parameters,
clearly labelled numerical. `numerical_audit` is an optional existing AuditReport;
its prior, observations, epsilon and dimensions must match the exact problem
after explicit numerical conversion. A mismatch raises instead of attaching an
unrelated audit. The initial implementation does not run expensive searches
implicitly. No new config language or framework dependency is introduced.

## Backend adapter

An internal adapter registry keyed by certificate kind uses each existing
trusted parser to expose exact measurements, prior, target name/index,
witness parameters, and measurement locations/observable names. It calls
`check_certificate` for the authoritative replay and normalizes its details
into exact candidate values and proved observation-error bounds where available.
The renderer does not reimplement residual or existence mathematics.

Plot observations by observation index, with coordinate/time/observable labels;
this handles mixed observables and multidimensional locations without inventing
a continuous curve between incomparable sensors. Plot bounded data intervals,
candidate samples and their proved error intervals separately. Numerical curves
are optional overlays and cannot change verdicts. Matplotlib is a lazy optional
report-generation dependency; JSON replay retains its standard-library boundary.

## Required content and verdict handling

The Markdown report records model equations, exact initial/boundary conditions,
polynomial/model-class assumptions, bounded deterministic noise, all measurement
locations/values, prior and scalar target. Include the source certificate hash,
Twindex version, replay reasons, and links to both JSON and PNG artifacts.

Only a fresh VALID pair replay gets a certified lower-bound statement L, using
the exact checked gap. State **no U claimed** and explain that a lower bound
proves ambiguity, while a small L or an unsuccessful search proves no uniqueness.
A VALID witness proves compatibility only. INVALID and INCONCLUSIVE reports
still render with their reasons and no certified pair-L claim. Never label the
problem itself invalid merely because a proposed witness is incompatible.

Numerical audit results occupy an explicitly labelled evidence section and
retain their limitations. Failed forward evaluations appear as unavailable
plots, without replacing the exact replay verdict. A malformed certificate
produces an error report and nonzero CLI exit status rather than fabricated
problem metadata. Use the existing check CLI exit mapping (0/1/2).

## Acceptance checks

- Replay the four supported backend pair examples; report L equals each exact
  checked claim, and every report explicitly says no U is claimed.
- Corrupt a gap, a boundary/initial value, and a tube radius: display the new
  INVALID/INCONCLUSIVE verdict without retaining a stale certified L.
- Report an audit with no positive certified pair without a uniqueness claim.
- Reject mismatched audit metadata and label optional numerical predictions.
- Replay copied certificates in a subprocess that forbids numpy/scipy; inspect
  generated Markdown and render each PNG before review.

Measurement-time ranking (milestone 3) remains separate. It will rank how a
specific twin pair differs at proposed times, explicitly as a numerical
heuristic. Excluding that pair cannot establish global diameter shrinkage.

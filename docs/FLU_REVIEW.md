# Flu discovery and outward rounding review

Reviewed at e2685cf, with adversarial regressions added in this batch.

The checker rounds initial error, jump error, residual, signed log norm and
propagated endpoint error toward positive infinity to multiples of 2^-96.
For every rational q, q <= up(q) < q + 2^-96, including negative q. The
propagator E/(1-mu*s) + rho*s/(1-max(mu,0)*s) is nondecreasing in E, rho and
mu for E,rho,s >= 0 and max(mu,0)*s < 1. The tube test uses the rounded
quantities as well. Larger observable error bounds make both the sufficient
compatibility test (deviation + error <= allowance) and the sufficient
incompatibility test (deviation - error > allowance) harder to satisfy.
No lower bound is rounded upward here; no false-VALID path was found.
The separation inequality likewise only becomes harder to prove.

Every supplied segment is checked before measurements are classified, even
when it extends beyond the last measurement. Thus a VALID prefix witness
with candidates through day 13 supports later-time observable enclosures.
The exact replay regression reconstructs the day-5 pair, its day-6
separation inequality and both incompatibilities with the sixth real count.
Historical noise and future noise are different assumptions: historical
3*sqrt(count)+5 uses sqrt rounded to six decimal places; the future rule
uses the larger polynomial twin prediction and an upward rational square-root
bound. The latter is a stipulated future allowance, not a guaranteed upper
bound on real counting error or a confidence interval. Certificates contain
the actual exact rational historical bounds.

Each prefix certificate includes only its prefix observations. Update after
review: the search was originally initialized from a fit to all 14
observations. It now starts from generic guesses fitted to the prefix only
(`prefix_start` in studies/flu_1978.py), so every prefix pair could have been
found on that day. The note below records the original finding.

Original finding: the search was initialized from a fit to all 14 observations. This does not affect
the mathematical compatibility statements, but it is retrospective analysis,
not a blinded prospective experiment. Its later-day candidate extensions
use the model and the selected parameters, not later observed values.

Fixed demo overclaims: the witnesses are not proved global minimum/maximum
R0; a smaller pair gap does not prove the compatible range narrowed; and the
historical decision was not actually made before the sixth count existed.
Displayed certified gap and half-gap bounds now round downward using exact
integer arithmetic; rounded witness coordinates are marked approximate.
Dashed future curves are numerical illustrations; certified future-error
claims apply to the separately extended witnesses. The full-data witness
and extended pair are included in the exhaustive WebAssembly replay gate.

Worker review found initialization errors without request IDs were ignored,
initialization had no timeout, and a timed-out worker left other queued
callers pending. Recovery now rejects all affected calls, clears timers,
terminates the worker and permits a fresh attempt. Node regressions cover
initialization failure/timeout, concurrent timeout and runtime error.

CI builds the demo from source, builds the documentation, and installs the
built wheel in Pyodide 0.26.4 without numpy. An explicit verdict manifest must
match every certificate filename, so new or missing fixtures fail the gate.
This exercises the exact checker in WebAssembly. It does not replace a
browser layout or interaction test.

Validation: 468 Python tests passed; five Node client regressions passed; all 22
built-demo certificates replayed with expected verdicts in Pyodide 0.26.4
(19 VALID, three INVALID). Ruff, strict typing of the 12 trusted modules and
strict MkDocs build passed. Local npm downloads were unavailable; the replay
used an already installed Pyodide 0.26.4 runtime and the newly built wheel.

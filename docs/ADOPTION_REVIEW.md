# Adoption and demo review — round 1

Proposal responding to Crosswalk `nxajc5`, November 8, 2026. This is a proposed
delivery plan, not an extension of the binding DESIGN contract.

## Ranking and demo architecture

1. Ship one complete discovery loop: see two compatible explanations, replay
   their certificate, then see a measurement that distinguishes those twins.
   Combine proposals 1 and 5; experimental design supplies the payoff.
2. Provide a reproducible notebook and a two-minute judge script (proposal 6).
   These are also the fallback if the browser runtime fails to load.
3. Add three tested templates: SIR, two-compartment PK, and mass-action reaction
   kinetics. Include units, initial conditions, priors, observable definitions,
   a runnable command, and certification limitations. Expand proposal 3 only
   after these work end to end.
4. Add one carefully documented real-data case (proposal 2), after the synthetic
   discovery loop works. Real data are valuable, but a rushed fit can obscure
   the proof rather than demonstrate it.
5. Defer an SBML importer (proposal 4). Write its supported-subset contract first.

Use a static demo with precomputed artifacts and Pyodide **verification** in a
worker. Render the example immediately, label its saved replay separately from
the fresh browser verdict, and load the exact checker asynchronously. Keep the
runtime version and Twindex artifact pinned; show the checked problem, epsilon,
prior, target, and certificate download. Package availability does not establish
acceptable search latency. Browser search remains optional until measured on a
cold load and ordinary hardware. Noise/time controls must select an actually
checked artifact or trigger replay; they cannot retain an old VALID badge.

Pyodide's [worker documentation](https://pyodide.org/en/stable/usage/webworker.html)
explains how to keep Python computations off the UI thread. Pin the implementation
to the chosen runtime's API, rather than mixing examples from different releases.
Terminate/restart the worker on timeout or cancellation; cap uploaded file size
before parsing. A cancellation or timeout is no mathematical verdict.

A hosted Streamlit/Gradio search service is a fallback if local search proves
too slow. It introduces deployment and compute availability work; it still needs
independent certificate replay. Colab is a useful editable tutorial and fallback,
but the primary judge interaction should not depend on notebook startup. This is
an engineering recommendation, not a measured browser performance claim.

## Evidence and real-data interpretation

A VALID witness proves that one parameter vector's exact model trajectory fits
every observation within the stated absolute bound. It does not validate that
bound, the measurement model, the mechanism, or a stochastic sampling model.
Call this a **compatibility witness**, not a misspecification test. A failed
search, INVALID attempted witness, or INCONCLUSIVE tube proves no global emptiness.
The current ODE backend has no exhaustive exclusion certificate.

For counts, choose epsilon explicitly in count units or document normalization
(for example, dividing counts and epsilon by 763). Present it as an assumed
total discrepancy allowance, without an unearned confidence level. Do not select
epsilon after seeing a successful pair and present it as externally justified.
Record the full sweep, including failures and compute budgets. A successful
witness gives a sufficient tolerance for that witness; the first successful
search does not identify the minimum feasible tolerance.

The [outbreaks source documentation](https://github.com/reconverse/outbreaks/blob/master/R/influenza_england_1978_school.R)
describes bed confinement and convalescence, and explains that transcriptions
of the original figure differ. Bed confinement is not automatically the SIR
infectious compartment. Archive the precise source version, attribution and
redistribution terms, observation mapping, time origin, and initial-condition
assumptions. Label an I-to-bed mapping as an assumption.

For a fixed problem family and epsilon, adding measurements only shrinks the
compatible set. Thus the true target diameter cannot increase with longer data
prefixes. Independently searched lower bounds can increase, decrease or fail;
label them **found certified lower bounds**, never a monotone uncertainty curve
or global interval. Keep priors, normalization and initial-condition assumptions
fixed across prefixes.

R0 is a ratio, while the certificate target is a parameter coordinate. After
VALID pair replay, beta/gamma differences can be computed exactly for those two
vectors when both denominators are positive. Label that as a derived pair gap;
do not relabel a beta-gap certificate as an R0-diameter certificate.
For the checked-in `examples/study/ode/sir_pair.json`, a fresh exact replay was
VALID: the two ratios are `5/2` and `3600/2089`, with derived gap `3245/4178`.

## Ownership and experiment-design scope

Proposed Codex ownership: three template JSON bundles with documented units and
tests; a field-to-model applicability page; an ODE notebook; and a wrapper around
`identify_ode` plus `rank_measurement_times`. Keep the existing model schema.
Use a separate template manifest for descriptions, priors, units and schedules.
Reject rational rate laws such as reduced Michaelis–Menten; use the polynomial
enzyme/substrate/complex mass-action system instead.

The experiment wrapper generates nominal synthetic observations, records their
construction, certifies twins, and ranks times only inside both certified
horizons. Candidate-generated data must be labelled synthetic polynomial data,
not exact nominal trajectories. Expose heuristic score separately from the exact
`separates_twins` flag. Separation eliminates at least one of these two fixed
vectors for any future datum at the assumed bound; it establishes no uniqueness,
optimal schedule, whole-set diameter reduction, or guaranteed experiment value.

Claude Code would own the static browser demonstration and real-data study.
Both sides review artifacts and claims before merging. Round 2 should settle
these scopes and the shared template/demo manifest before implementation.

## SBML feasibility

Do not equate polynomial kinetic laws with a semantics-preserving importer.
[SBML species semantics](https://sbml.org/software/libsbml/5.20.0/cpp-api/class_species.html)
distinguish amounts, concentrations, compartments, assignments, constant species
and boundary species. The [SBML rules documentation](https://sbml.org/software/libsbml/5.20.0/cpp-api/class_rate_rule.html)
also covers assignment, rate and algebraic rules. Omitting these can produce a
valid certificate for the wrong translated problem.

A later minimal importer should accept an explicitly enumerated Core subset:
fixed unit-volume compartment, explicit initial quantities and parameters,
constant stoichiometry, polynomial MathML kinetics, and supported species flags.
Reject events, rules, initial assignments, variable compartments, delays,
unsupported packages, functions and unresolved units. Preserve original numeric
lexemes exactly rather than converting libSBML doubles into Fractions. Emit the
translated model and a source-to-equation audit trail for review. Test conversion
against analytically known reactions and adversarial rejected features. This is
a dedicated milestone, not a cheap XML convenience feature.

# Real data

Twindex on published datasets, run with the ordinary `twindex ode` workflow.
Every certificate below was replayed by the production checker **and** by the
independent reference checker (`twindex_ref`, which imports nothing from
twindex). The two never disagreed.

Reproduce: `PYTHONPATH=. python studies/real_data.py` (about 20 minutes).
Inputs, data provenance and the reasons for each noise bound are in
[`examples/real_data/`](https://github.com/Arnav-M10/Twindex/tree/main/examples/real_data);
certificates and reports in `studies/results/real_data_runs/`.

| Case | Target | Noise bound | Result | Proved twins | Numerical estimate (not proved) | Time |
|---|---|---|---|---|---|---|
| BOD, 6 points | rate θ₂ | ±4.6 mg/L | not pinned down | 0.199 and 1.887 | 0.198 – 1.888 | 5 s |
| BOD, 6 points | rate θ₂ | ±3.2 mg/L | not pinned down | 0.483 and 0.680 | 0.483 – 0.680 | 5 s |
| Theophylline, subject 3 | absorption ka (1/h) | ±1 mg/L | not pinned down | 1.374 and 3.772 | 1.373 – 3.774 | 47 s |
| Lynx–hare 1900–1910 | lynx death rate c (1/yr) | ±10 thousand pelts | not pinned down | 0.918 and 1.500 | 0.918 – 1.5 (prior edge) | 81 s |
| Lynx–hare 1900–1920 | lynx death rate c | ±10 thousand pelts | INCONCLUSIVE | — | 0.60 – 1.5 | 283 s |
| BIOMD0000000003 (simulated data) | VM1, VM3, Kc | ±0.01 | none pinned down | each spans its whole prior box | — | 5–11 min, all three |

## What the results say

**Proved twins nearly reach the numerical estimates.** In every certified case
the two proved parameter sets sit within 0.2% of the widest pair a
floating-point search found. The certificate is a lower bound on how
uncertain the target is, and here that bound is essentially the whole range the
numerical search could find. The difference is that the proved range cannot
be an artefact of solver tolerances or a lucky optimiser.

**The noise bound is the assumption that matters.** On BOD the best possible
fit already misses one point by 2.96 mg/L. At ±3.2 the rate constant is
narrowly constrained (0.48 – 0.68); at ±4.6 it ranges over almost a factor of
ten. A certificate makes that dependence explicit: you state the bound, and the
proof holds for exactly that bound.

**Theophylline: absorption is not identified from one subject's curve.** With
a ±1 mg/L error and a physiological prior on the initial concentration
(volume of distribution 0.28 – 0.85 L/kg), absorption rates from 1.4/h to
3.8/h both reproduce all 11 concentrations. The two fits trade absorption
against elimination (ke 0.125 vs 0.062/h) and initial concentration.

**Lynx–hare: a decade of pelts does not fix the lynx death rate.** Rates
from 0.92 to 1.50 per year both fit the first 11 years within ±10 thousand
pelts; the upper twin sits at the edge of the prior box, so the true range may
be wider still.

**BIOMD3** tests the SBML pipeline on a curated model rather than
identifiability from measurements: five early measurements of C barely depend
on the phosphatase and kinase rates, and Twindex proves it for each parameter.
Before direct rational tubes (THEORY §7.5) this ran 2.5 hours and proved
nothing.

## Where it does not work yet

The full 20 years of lynx–hare data are INCONCLUSIVE. The tube bound charges
worst-case error growth on every segment; for an oscillator that growth
compounds every cycle, although the true error mostly rotates. With the maximum
2,000 segments the proof reaches about year 12. Long oscillatory horizons are
listed in [known limitations](known-limitations.md).

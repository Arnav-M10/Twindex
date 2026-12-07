# Certified twins next to 95% intervals, on every real dataset

A profile-likelihood interval is the standard way to report how well data
determine a parameter. For every certified twin pair on the
[real data page](real-data.md), we ran that analysis on exactly the same
problem: the same model, data, parameter box and noise level, read from the
certificate itself. The figure shows both answers.

![95% profile-likelihood intervals and certified twins for ten real-data problems](assets/profile_vs_twins.png)

- **Grey bar: 95% profile-likelihood interval.** The noise is Gaussian with σ
  equal to the certified bound divided by 2 (or by 3 where the study used
  3σ), and every other parameter is re-fitted within the box. Computed by
  multistart optimisation and continuation (`studies/profile_all.py`); this is
  numerical, not proved.
- **Orange dots: the certified twins.** Each provably fits every measurement
  within its bound; `twindex check` replays the proof.

| Problem | 95% interval | Certified twins |
|---|---|---|
| Theophylline, absorption ka (1/h) | 1.89 – 3.32 | **1.37** and **4.37** |
| HIV-1 (Perelson 1996), virion clearance c (1/day) | 1.45 – 1.77 | **1.23** and **2.48** |
| HIV-1, infected-cell death δ (1/day) | 0.45 – 0.70 | **0.35** and **1.01** |
| Lynx–hare 1900–1910, lynx death rate c | 0.77 – 1.35 | **0.55** and **1.50** |
| BOD, rate θ₂ (±4.6 mg/L) | 0.25 – 1.07 | **0.20** and **1.89** |
| BOD, rate θ₂ (±3.2 mg/L) | 0.32 – 0.85 | 0.48 and 0.68 |
| Sphingolipids (Armistead 2024), k00, 3σ | 0.001 – 198 | 0.001 and **330** |
| Carotenoids (Bruno 2016), init_b10_1 | 3.79 – 4.67 | 3.81 and 4.66 |
| COVID-19 California, R0 | 1.5 – 5 (whole box) | 1.50 and 5.00 |
| COVID-19 New York, R0 | 1.5 – 5 (whole box) | 1.50 and 5.00 |

Bold twins lie **outside** the 95% interval. In six of the ten problems, a
parameter value that fits every single measurement within its stated bound is
excluded by the 95% interval. The profile did not miss these fits: at every
twin's value the profiled likelihood is at least as high as the twin's own, so
the optimiser worked. The difference is in the assumptions.

## Two different questions

The interval answers: *if the errors are independent and Gaussian with this σ,
which values are statistically plausible?* A fit whose residuals are all near
1.5σ is very unlikely under that model, because independent errors rarely line
up, so it is excluded.

The certificate answers: *if every error is within its bound, and nothing more
is assumed, which values remain possible?* It allows errors that line up:
calibration bias, drift, correlated sampling errors, a slightly wrong model.

Neither is wrong. The interval is narrower because it assumes more. When the
extra assumptions fail, it can be confidently wrong.

## When the errors are bounded but not independent

How often does the 95% interval contain the true value when the errors stay
within the bound but are not independent Gaussian? This is a simulation on
the BOD model (`studies/coverage_bod.py`, 5,000 trials per row). The truth is
the fit to the real BOD data, and every error is within ±3.2 mg/L in every
trial. The interval for θ₂ is computed exactly on a fine grid, with σ
estimated and the small-sample F correction (the usual choice when σ is
unknown).

| Errors, all within ±3.2 mg/L | Interval contains the truth |
|---|---|
| Gaussian (σ = 1.6), truncated at 2σ | 95.0% |
| Uniform on [−3.2, 3.2] | 94.1% |
| Constant bias up to ±1.6, plus small noise | 90.9% |
| Gain error, proportional to the signal | 95.2% |
| **Linear drift up to ±2.2, plus small noise** | **45.6%** |

Under a slow drift, an instrument effect that is common in practice, the
nominal 95% interval contains the truth less than half the time. Without the F
correction it drops to 31%. The set of parameters compatible with the bound
contains the truth in **every** trial, by definition: the truth's residuals
are the errors themselves. Twindex certifies an enclosure of that set (an upper
bound, `twindex ode-sivia`; for the real BOD data, θ₂ ∈ [0.449, 0.752]) and
lower bounds on its size (twins).

## What to take from this

- If you can defend independent Gaussian errors, report the profile interval.
  It is narrower, and the twins do not contradict it.
- If you can only defend a bound on each error, the twins are the honest
  answer: at least this much ambiguity remains, whatever the errors' pattern
  within the bound. Where the two differ here, the twins are 1.6 to 3.9 times
  as far apart as the 95% interval is wide.
- Either way, the certified statement can be checked by a stranger without
  rerunning or trusting any optimiser.

Reproduce: `PYTHONPATH=. python studies/profile_all.py` (about 20 minutes) and
`python studies/coverage_bod.py` (seconds). BIOMD0000000003 is left out of the
figure: its data are simulated without noise, so an estimated σ is
meaningless. Its profile and twins agree when σ is known (all in
`studies/results/profile_all.json`).

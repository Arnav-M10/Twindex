# Certified twins next to 95% intervals, on every real dataset

A profile-likelihood interval is the standard way to report how well data
determine a parameter. For every certified twin pair on the
[real data page](real-data.md), we ran that analysis on exactly the same
problem: the same model, data, parameter box and noise level, read from the
certificate itself. The figure shows both answers.

![95% profile-likelihood intervals and certified twins for ten real-data problems](assets/profile_vs_twins.png)

- **Grey bar: 95% profile-likelihood interval.** The noise is Gaussian with σ
  equal to the certified bound divided by 2 (or by 3 where the study used
  3σ), and every other parameter is re-fitted within the box. For HIV-1 the
  likelihood is on the log10 scale, like the bound. Computed by multistart
  optimisation started also from the twins, with the interval's ends found by
  bisection (`studies/profile_all.py`); this is numerical, not proved.
- **Orange dots: the certified twins.** Each provably fits every measurement
  within its bound; `twindex check` replays the proof.

| Problem | 95% interval | same, σ = bound | Certified twins |
|---|---|---|---|
| Theophylline, absorption ka (1/h) | 1.86 – 3.32 | 1.41 – 4.69 | **1.37** and **4.37** |
| HIV-1 (Perelson 1996), virion clearance c (1/day) | 1.56 – 2.22 | 1.30 – 2.65 | **1.23** and **2.48** |
| HIV-1, infected-cell death δ (1/day) | 0.416 – 0.694 | 0.289 – 0.883 | **0.353** and **1.01** |
| Lynx–hare 1900–1910, lynx death rate c | 0.768 – 1.36 | 0.575 – 1.50 | **0.546** and **1.50** |
| BOD, rate θ₂ (±4.6 mg/L) | 0.249 – 1.07 | 0.066 – 10 | **0.199** and **1.89** |
| BOD, rate θ₂ (±3.2 mg/L) | 0.321 – 0.855 | 0.166 – 1.50 | 0.483 and 0.680 |
| Sphingolipids (Armistead 2024), k00, 3σ | 0.001 – 223 | 0.001 – 350 | 0.001 and **330** |
| Carotenoids (Bruno 2016), init_b10_1 | 3.75 – 4.72 | 3.29 – 5.22 | 3.81 and 4.66 |
| COVID-19 California, R0 | 1.5 – 5 (whole box) | 1.5 – 5 | 1.50 and 5.00 |
| COVID-19 New York, R0 | 1.5 – 5 (whole box) | 1.5 – 5 | 1.50 and 5.00 |

Bold twins lie **outside** the first 95% interval. In six of the ten problems,
a parameter value that fits every single measurement within its stated bound
is excluded by the 95% interval. The profile did not miss these fits: it was
started from the twins, and at no twin's value is the profiled likelihood
lower than the twin's own. In seven of the ten, the likelihood-ratio test
rejects at least one twin as a whole parameter vector, even where its value
lies inside the interval (sphingolipids, carotenoids).

**It does not depend on how the bound becomes a σ.** With σ estimated from
the data, or σ = bound/√3 (a uniform error's standard deviation), the same six
problems have a twin outside. Even with σ = bound, under which a Gaussian
error breaks the bound a third of the time, four still do (theophylline, both
HIV-1 parameters, lynx–hare).

**It is not always the wider answer.** For BOD at ±3.2 mg/L the certified
enclosure, θ₂ ∈ [0.449, 0.752], is narrower than the 95% interval: that bound
is close to the smallest achievable worst-case misfit and leaves little room.

## Two different questions

The interval answers: *if the errors are independent and Gaussian with this σ,
which values are statistically plausible?* A fit whose residuals are all near
1.5σ is very unlikely under that model, because independent errors rarely line
up, so it is excluded.

The certificate answers: *if every error is within its bound, and nothing more
is assumed, which values remain possible?* It allows errors that line up:
calibration bias, drift, correlated sampling errors, a slightly wrong model.

Neither is wrong. The interval is usually narrower because it assumes more. When the
extra assumptions fail, it can be confidently wrong.

## When the errors are bounded but not independent

How often does the 95% interval contain the true value when the errors stay
within the bound but are not independent Gaussian? This is a simulation on
the BOD model (`studies/coverage_bod.py`, 5,000 trials per row). The truth is
the fit to the real BOD data, and every error is within ±3.2 mg/L in every
trial. The interval for θ₂ is computed exactly on a fine grid three ways: σ
known (b/2), σ estimated, and σ estimated with the small-sample F correction
(the usual choice when σ is unknown). The bounded-error set's θ₂-extent is
computed exactly on the same grid, with θ₁ in the certificate's box [1, 60].

| Errors, all within ±3.2 mg/L | σ = b/2 | σ estimated | estimated + F | Interval width (F) | Compatible-set width |
|---|---|---|---|---|---|
| Gaussian (σ = 1.6), truncated at 2σ | 98.1% | 87.3% | 95.0% | 0.64 | 0.85 |
| Uniform on [−3.2, 3.2] | 90.2% | 85.9% | 94.1% | 0.94 | 0.66 |
| Constant bias up to ±1.6, plus small noise | 100% | 79.3% | 90.9% | 0.23 | 1.06 |
| Gain error, proportional to the signal | 100% | 86.8% | 95.2% | 0.22 | 1.06 |
| **Linear drift up to ±2.2, plus small noise** | 93.7% | 31.1% | **45.6%** | 0.22 | 1.05 |

The first three columns are how often the interval contains the true θ₂
(0.53); the widths are medians over the trials. With σ estimated, the usual
situation, a slow drift makes the nominal 95% interval contain the truth
less than half the time: the drift is absorbed into a confidently wrong
estimate and a small estimated σ. With σ known, the same interval covers 94%
of drift trials, so the failure is in estimating the noise. The drift model
is deliberately unfavourable (a pattern the rate parameter can partly mimic),
not typical.

The set of parameters compatible with the bound contains the truth in
**every** trial, by definition: the truth's residuals are the errors
themselves. Its price is width, about 1.05 against the interval's 0.22 under
bias and drift, and similar to the interval for random errors. Twindex
certifies an enclosure of that set (an upper bound, `twindex ode-sivia`; for
the real BOD data, θ₂ ∈ [0.449, 0.752]) and lower bounds on its size (twins).

## What to take from this

- If you can defend independent Gaussian errors, report the profile interval.
  It is narrower, and the twins do not contradict it.
- If you can only defend a bound on each error, the twins are the honest
  answer: at least this much ambiguity remains, whatever the errors' pattern
  within the bound. Where both twins lie outside the interval here, they are
  1.6 to 2.4 times as far apart as the 95% interval is wide.
- Either way, the certified statement can be checked by a stranger without
  rerunning or trusting any optimiser.

Reproduce: `PYTHONPATH=. python studies/profile_all.py` (about 30 minutes) and
`python studies/coverage_bod.py` (seconds). BIOMD0000000003 is left out of the
figure: its data are simulated without noise, so an estimated σ is
meaningless. Its profile and twins agree when σ is known (all in
`studies/results/profile_all.json`).

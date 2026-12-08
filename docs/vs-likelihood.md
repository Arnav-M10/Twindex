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

| Problem | 95% interval (σ = bound/2) | σ calibrated | σ = bound | Certified twins |
|---|---|---|---|---|
| Theophylline, absorption ka (1/h) | 1.85 – 3.32 | 2.01 – 3.03 | 1.41 – 4.69 | **1.37** and **4.37** |
| HIV-1 (Perelson 1996), virion clearance c (1/day) | 1.56 – 2.22 | 1.65 – 2.10 | 1.30 – 2.65 | **1.23** and **2.48** |
| HIV-1, infected-cell death δ (1/day) | 0.416 – 0.694 | 0.457 – 0.644 | 0.289 – 0.883 | **0.353** and **1.006** |
| Lynx–hare 1900–1910, lynx death rate c | 0.768 – 1.36 | 0.846 – 1.23 | 0.575 – 1.50* | **0.546** and **1.500** |
| BOD, rate θ₂ (±4.6 mg/L) | 0.249 – 1.07 | 0.305 – 0.895 | 0.066 – 10* | **0.199** and **1.887** |
| BOD, rate θ₂ (±3.2 mg/L) | 0.321 – 0.855 | 0.365 – 0.761 | 0.166 – 1.50 | 0.483 and 0.680 |
| Sphingolipids (Armistead 2024), k00, 3σ | 0.001* – 223 | 0.001* – 221 | 0.001* – 350 | 0.001 and **330.3** |
| Carotenoids (Bruno 2016), init_b10_1 | 3.75 – 4.72 | 3.87 – 4.59 | 3.29 – 5.22 | 3.813 and 4.660 |
| COVID-19 California, R0 | 1.5* – 5* | 1.54 – 5* | 1.5* – 5* | 1.503 and 5.000 |
| COVID-19 New York, R0 | 1.5* – 5* | 1.5* – 5* | 1.5* – 5* | 1.500 and 4.997 |

Bold twins lie **outside** the first 95% interval; * marks an interval that
reaches the prior box. In six of the ten problems, a parameter value that
fits every single measurement within its stated bound is excluded by the 95%
interval; where both twins are outside, they are 1.6 to 2.3 times as far
apart as the interval is wide. The profile did not miss these fits: it was
started from the twins, and at no twin's value is the profiled likelihood
lower than the twin's own. Testing a twin as a whole parameter vector (a
likelihood-ratio test with as many degrees of freedom as parameters), the test
rejects at least one twin in six of the ten problems.

**How the bound becomes a σ.** Reading the bound as 2σ is a convention, and
it is generous to the interval: with n independent Gaussian errors, all of
them stay within 2σ only with probability 0.954ⁿ (0.60 for 11 points). The
*calibrated* column picks σ so that the bound holds at all n points with
probability 95% (Šidák; bound/σ between 2.6 and 3.1), so both answers are 95%
statements under the same Gaussian model. Then a twin lies outside the
interval in **eight** of ten problems. With σ estimated from the data, or σ =
bound/√3 (a uniform error's standard deviation), the same six as in the first
column. Only with σ = bound, under which a Gaussian error breaks the bound a
third of the time, does the count drop to four (theophylline, both HIV-1
parameters, lynx–hare).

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

## When the errors are not independent Gaussian

How often does a 95% interval contain the true value when the errors are
bounded but drift, carry a bias or are correlated? `studies/coverage.py`
simulates three settings with 4,000 trials per row: the BOD model at its six
real measurement times, the same model at 12 times, and the theophylline model
at its 11 times. The truth is the fit to the real data. One parameter enters
linearly and is profiled out in closed form; the others lie on a fine grid, so
no optimiser can miss a fit. Intervals: σ known (b/2); σ estimated with the
small-sample F correction (the usual choice); with an added linear-in-time
nuisance term (the standard remedy for drift); and generalised least squares
with AR(1) errors of known correlation 0.8 (an oracle remedy for correlated
errors). "Compatible set" is the bounded-error set the certificates are about.

**BOD model, 6 points (the real design), b = 3.2 mg/L, true θ₂ = 0.531**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: interval (F) | width: set |
|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated | 98.1% | 95.0% | 95.9% | 99.7% | 100.0% | 0.64 | 0.84 |
| Gaussian σ = b/2, untruncated (bound can fail) | 94.8% | 94.7% | 96.2% | 99.6% | 93.8% | 0.72 | 0.79 |
| Uniform on [−b, b] | 91.2% | 94.9% | 96.9% | 99.4% | 100.0% | 0.95 | 0.64 |
| Constant bias + noise | 100.0% | 90.1% | 93.8% | 99.3% | 100.0% | 0.23 | 1.06 |
| Gain error + noise | 100.0% | 95.6% | 94.2% | 99.8% | 100.0% | 0.22 | 1.06 |
| Linear drift ±0.5b + noise | 99.6% | 61.3% | 94.5% | 94.0% | 100.0% | 0.22 | 1.06 |
| Linear drift ±0.7b + noise | 93.5% | 45.5% | 94.4% | 86.3% | 100.0% | 0.22 | 1.07 |
| AR(1), ρ = 0.8 | 94.8% | 69.5% | 89.7% | 94.7% | 100.0% | 0.30 | 1.02 |

**BOD model, 12 points, b = 3.2 mg/L**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: interval (F) | width: set |
|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated | 97.6% | 94.8% | 96.0% | 100.0% | 100.0% | 0.37 | 0.59 |
| Gaussian σ = b/2, untruncated (bound can fail) | 95.1% | 95.4% | 95.9% | 100.0% | 82.2% | 0.42 | 0.51 |
| Uniform on [−b, b] | 91.9% | 95.2% | 97.0% | 100.0% | 100.0% | 0.50 | 0.36 |
| Constant bias + noise | 100.0% | 83.8% | 93.3% | 100.0% | 100.0% | 0.14 | 0.97 |
| Gain error + noise | 100.0% | 95.2% | 94.8% | 100.0% | 100.0% | 0.13 | 0.97 |
| Linear drift ±0.5b + noise | 88.9% | 34.0% | 95.2% | 95.0% | 100.0% | 0.14 | 0.98 |
| Linear drift ±0.7b + noise | 66.2% | 23.9% | 94.7% | 82.5% | 100.0% | 0.13 | 0.96 |
| AR(1), ρ = 0.8 | 78.3% | 54.0% | 77.8% | 94.8% | 99.8% | 0.23 | 0.86 |

**Theophylline, 11 points (the real design), b = 1 mg/L, true ka = 2.47**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: interval (F) | width: set |
|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated | 97.3% | 94.8% | 94.6% | 98.0% | 100.0% | 1.45 | 2.57 |
| Gaussian σ = b/2, untruncated (bound can fail) | 95.4% | 95.5% | 95.6% | 98.0% | 81.3% | 1.65 | 2.41 |
| Uniform on [−b, b] | 91.1% | 95.0% | 94.7% | 98.1% | 100.0% | 2.01 | 2.04 |
| Constant bias + noise | 100.0% | 92.2% | 92.2% | 98.5% | 100.0% | 0.59 | 3.13 |
| Gain error + noise | 100.0% | 95.5% | 94.9% | 97.9% | 100.0% | 0.50 | 3.14 |
| Linear drift ±0.5b + noise | 100.0% | 96.0% | 94.9% | 98.3% | 100.0% | 0.55 | 3.12 |
| Linear drift ±0.7b + noise | 100.0% | 97.0% | 94.9% | 98.5% | 100.0% | 0.58 | 3.11 |
| AR(1), ρ = 0.8 | 97.3% | 82.4% | 80.3% | 94.9% | 100.0% | 0.83 | 3.05 |

What this shows:

- **Independent errors within the bound** (Gaussian, uniform, gain): every
  interval keeps about its nominal coverage and is as narrow as or narrower
  than the compatible set. Report the interval.
- **Slow drift on the BOD model**: the usual interval contains the truth in
  46% of trials with six points and 24% with twelve. More data make it worse,
  because it shrinks around a biased estimate; with twelve points even σ known
  covers only 66%.
- **It depends on the model**: on theophylline, drift of the same relative
  size barely matters (no absorption/elimination pair mimics a linear trend);
  correlated errors still cut coverage to 82%.
- **The right error model fixes it**: a drift term restores about 95% under
  drift, and AR(1) least squares restores 95% under AR(1) errors. Each can fail
  under the other structure (78–90%, 83–86%).
- **The compatible set needs no error model**: it contained the truth in
  every trial where the errors respected the bound, at the price of being 5–7
  times as wide as the usual interval under bias and drift. When the bound
  is violated (untruncated Gaussian), it misses the truth in 6–19% of trials
  or comes out empty, which at least flags that the bound is wrong.

Twindex certifies an enclosure of the compatible set (an upper bound,
`twindex ode-sivia`; for the real BOD data at ±3.2 mg/L, θ₂ ∈ [0.449, 0.752])
and lower bounds on its size (twins).

## What to take from this

- If you can defend independent Gaussian errors, or a specific error model
  such as a drift or AR(1) term, report the matching interval.
  It is narrower, and the twins do not contradict it.
- If you can only defend a bound on each error, the twins are the honest
  answer: at least this much ambiguity remains, whatever the errors' pattern
  within the bound. Where both twins lie outside the interval here, they are
  1.6 to 2.3 times as far apart as the 95% interval is wide.
- Either way, the certified statement can be checked by a stranger without
  rerunning or trusting any optimiser.

Reproduce: `PYTHONPATH=. python studies/profile_all.py` (about 30 minutes) and
`python studies/coverage.py` (a few minutes). BIOMD0000000003 is left out of the
figure: its data are simulated without noise, so an estimated σ is
meaningless. Its profile and twins agree when σ is known (all in
`studies/results/profile_all.json`).

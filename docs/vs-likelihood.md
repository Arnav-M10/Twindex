# Certified twins next to 95% intervals, on every real dataset

A profile-likelihood interval is the standard way to report how well data
determine a parameter. For every certified twin pair on the
[real data page](real-data.md), we ran that analysis on exactly the same
problem: the same model, data, parameter box and noise level, read from the
certificate itself. The figure shows both answers.

![95% profile-likelihood intervals and certified twins for ten real-data problems](assets/profile_vs_twins.png)

- **Grey bar: 95% profile-likelihood interval.** The noise is Gaussian with σ
  equal to the certified bound divided by 2, and every other parameter is
  re-fitted within the box. For HIV-1 the likelihood is on the log10 scale,
  like the bound. Computed by multistart optimisation started also from the
  twins, with the interval's ends found by bisection
  (`studies/profile_all.py`); this is numerical, not proved.
- **Orange dots: the certified twins.** Each provably fits every measurement
  within its bound; `twindex check` replays the proof.

| Problem | 95% interval (σ = bound/2) | σ calibrated | σ = bound | Certified twins |
|---|---|---|---|---|
| Theophylline, absorption ka (1/h) | 1.85–3.32 | 2.01–3.03 | 1.41–4.69 | **1.374**† and **4.371**† |
| HIV-1 (Perelson 1996), virion clearance c (1/day) | 1.56–2.22 | 1.65–2.10 | 1.30–2.65 | **1.230**† and **2.479**† |
| HIV-1, infected-cell death δ (1/day) | 0.416–0.694 | 0.457–0.644 | 0.289–0.883 | **0.353**† and **1.005**† |
| Lynx–hare 1900–1910, lynx death rate c (1/year) | 0.768–1.36 | 0.846–1.23 | 0.575–1.50* | **0.547**† and **1.499** |
| BOD, rate θ₂ (±4.6 mg/L) | 0.249–1.07 | 0.305–0.895 | 0.066–10* | **0.199** and **1.887**† |
| BOD, rate θ₂ (±3.2 mg/L) | 0.321–0.855 | 0.365–0.761 | 0.166–1.50 | 0.484 and 0.679 |
| Sphingolipids (Armistead 2024), k00, 2σ | 0.001*–174 | 0.001*–169 | 0.001*–188 | 0.0010 and 166.4 |
| Carotenoids (Bruno 2016), init_b10_1 | 3.75–4.72 | 3.87–4.59 | 3.29–5.22 | 3.814 and 4.660 |
| COVID-19 California, R0 | 1.5*–5* | 1.54–5* | 1.5*–5* | 1.504 and 4.999 |
| COVID-19 New York, R0 | 1.5*–5* | 1.5*–5* | 1.5*–5* | 1.500 and 4.996 |

Twin values are rounded inward, so each displayed gap is at most the
certified one. Bold twins lie **outside** the first 95% interval; † marks a
twin also outside the projection of the *joint* 95% likelihood region (all
parameters at once, χ² with as many degrees of freedom as parameters); *
marks an interval that reaches the prior box.

These answers are expected to differ: the interval assumes independent
Gaussian errors, while the certified set is exactly where a likelihood with
independent errors *uniform* on the bound is positive, so it admits errors
that line up. In five of the ten problems a value that fits every measurement
within its bound is outside the σ = bound/2 interval; where both twins are
outside, they are 1.6 to 2.3 times as far apart as the interval is wide. The
profile did not miss these fits: the profile grid includes every twin's
value, and re-optimising the profile there from the twin plus 20 random
starts (`studies/profile_recheck.py`) reproduced the values to within 10⁻⁷ (the
sphingolipid pair was replaced since and has not been re-optimised this way). Against the
joint region, which is the like-for-like comparison, a twin is outside in the
same five problems.

**How the bound becomes a σ.** Reading the bound as 2σ is a convention: with
n independent Gaussian errors, all of them stay within 2σ only with
probability 0.954ⁿ (0.60 for 11 points). The *calibrated* column picks σ so
that the bound holds at all n points with probability 95% (Šidák; bound/σ
between 2.6 and 3.1). Then both the certified set and the joint likelihood
region are exact 95% sets under the same Gaussian model; a point in one and
not the other means the bounded-error test has less power under Gaussian
errors, not that either is wrong. A twin is outside the calibrated interval
in seven problems and outside the calibrated joint region in five. With σ
estimated from the data, or σ = bound/√3 (a uniform error's standard
deviation), five problems have a twin outside the interval. With σ = bound,
under which a Gaussian error breaks the bound a third of the time, four do
(theophylline, both HIV-1 parameters, lynx–hare), and none against the joint
region.

**It is not always the wider answer.** For BOD at ±3.2 mg/L the certified
enclosure, θ₂ ∈ [0.481, 0.683], is narrower than the 95% interval: that bound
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
no optimiser can miss a fit. Intervals: σ known (b/2, or the true σ in the
calibrated rows); σ estimated with the small-sample F correction (the usual
choice); with an added linear-in-time nuisance term (the standard remedy for
drift); and generalised least squares with AR(1) errors of known correlation
0.8 (an oracle remedy for correlated errors). "Compatible set" is the
bounded-error set the certificates are about; it counts as covering when some
compatible parameter has the true target value. The error models (bias, gain,
drift, AR(1), noise levels, clipping) are spelled out in `studies/coverage.py`
and in the paper.

**BOD model, 6 points (the real design), b = 3.2 mg/L, true θ₂ = 0.531**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: F | width: joint region | width: drift term | width: set |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated at b | 98.1% | 95.0% | 95.9% | 99.7% | 100% | 0.64 | 0.68 | 9.93 | 0.84 |
| Gaussian σ = b/2, untruncated (bound can fail) | 94.8% | 94.7% | 96.2% | 99.6% | 93.8% | 0.72 | 0.68 | 9.93 | 0.79 |
| Gaussian, σ calibrated (bound holds with prob. 95%) | 95.1% | 94.8% | 96.1% | 99.7% | 99.7% | 0.51 | 0.50 | 3.20 | 0.92 |
| Uniform on [−b, b] | 91.2% | 94.9% | 96.9% | 99.4% | 100% | 0.95 | 0.68 | 9.93 | 0.64 |
| Constant bias + noise | 100% | 90.1% | 93.8% | 99.3% | 100% | 0.23 | 0.69 | 1.10 | 1.06 |
| Gain error + noise | 100% | 95.6% | 94.2% | 99.8% | 100% | 0.22 | 0.69 | 1.08 | 1.06 |
| Centred drift ±0.3b + noise | 99.9% | 81.2% | 94.4% | 98.0% | 100% | 0.22 | 0.69 | 1.08 | 1.06 |
| Centred drift ±0.5b + noise | 99.6% | 61.3% | 94.5% | 94.0% | 100% | 0.22 | 0.69 | 1.06 | 1.06 |
| Centred drift ±0.7b + noise | 93.5% | 45.5% | 94.4% | 86.3% | 100% | 0.22 | 0.69 | 1.07 | 1.07 |
| Drift from zero ±0.3b + noise | 100% | 94.1% | 94.8% | 99.6% | 100% | 0.22 | 0.69 | 1.07 | 1.06 |
| Drift from zero ±0.5b + noise | 100% | 91.5% | 95.0% | 99.3% | 100% | 0.22 | 0.69 | 1.08 | 1.06 |
| Drift from zero ±0.7b + noise | 100% | 88.4% | 93.9% | 99.1% | 100% | 0.22 | 0.69 | 1.08 | 1.05 |
| AR(1), φ = 0.8 | 94.8% | 69.5% | 89.7% | 94.7% | 100% | 0.30 | 0.68 | 1.37 | 1.02 |

**BOD model, 12 points, b = 3.2 mg/L**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: F | width: joint region | width: drift term | width: set |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated at b | 97.6% | 94.8% | 96.0% | 100% | 100% | 0.37 | 0.48 | 1.80 | 0.59 |
| Gaussian σ = b/2, untruncated (bound can fail) | 95.1% | 95.4% | 95.9% | 100% | 82.2% | 0.42 | 0.48 | 2.11 | 0.51 |
| Gaussian, σ calibrated (bound holds with prob. 95%) | 95.2% | 94.8% | 95.6% | 100% | 99.7% | 0.28 | 0.33 | 1.35 | 0.74 |
| Uniform on [−b, b] | 91.9% | 95.2% | 97.0% | 100% | 100% | 0.50 | 0.47 | 3.00 | 0.36 |
| Constant bias + noise | 100% | 83.8% | 93.3% | 99.9% | 100% | 0.14 | 0.48 | 0.71 | 0.97 |
| Gain error + noise | 100% | 95.2% | 94.8% | 100% | 100% | 0.13 | 0.48 | 0.69 | 0.97 |
| Centred drift ±0.3b + noise | 99.9% | 56.7% | 95.2% | 99.5% | 100% | 0.14 | 0.48 | 0.71 | 0.98 |
| Centred drift ±0.5b + noise | 88.9% | 34.0% | 95.2% | 95.0% | 100% | 0.14 | 0.49 | 0.71 | 0.98 |
| Centred drift ±0.7b + noise | 66.2% | 23.9% | 94.7% | 82.5% | 100% | 0.13 | 0.47 | 0.70 | 0.96 |
| Drift from zero ±0.3b + noise | 100% | 92.2% | 94.3% | 99.9% | 100% | 0.13 | 0.48 | 0.71 | 0.97 |
| Drift from zero ±0.5b + noise | 100% | 87.0% | 93.8% | 99.9% | 100% | 0.13 | 0.48 | 0.71 | 0.97 |
| Drift from zero ±0.7b + noise | 100% | 79.3% | 93.3% | 99.9% | 100% | 0.14 | 0.48 | 0.71 | 0.97 |
| AR(1), φ = 0.8 | 78.3% | 54.0% | 77.8% | 94.8% | 100% | 0.23 | 0.48 | 0.90 | 0.86 |

**Theophylline, 11 points (the real design), b = 1 mg/L, true ka = 2.47**

| Errors | σ known | σ estimated + F | drift term | AR(1) | compatible set | width: F | width: joint region | width: drift term | width: set |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian σ = b/2, truncated at b | 97.3% | 94.8% | 94.6% | 98.0% | 100% | 1.45 | 2.16 | 1.52 | 2.57 |
| Gaussian σ = b/2, untruncated (bound can fail) | 95.4% | 95.5% | 95.6% | 98.0% | 89.9% | 1.65 | 2.15 | 1.72 | 2.41 |
| Gaussian, σ calibrated (bound holds with prob. 95%) | 94.8% | 94.5% | 95.0% | 98.0% | 99.7% | 1.12 | 1.45 | 1.17 | 2.84 |
| Uniform on [−b, b] | 91.1% | 95.0% | 94.7% | 98.1% | 100% | 2.01 | 2.15 | 2.10 | 2.04 |
| Constant bias + noise | 100% | 92.2% | 92.2% | 98.5% | 100% | 0.59 | 2.16 | 0.63 | 3.13 |
| Gain error + noise | 100% | 95.5% | 94.9% | 97.9% | 100% | 0.50 | 2.15 | 0.51 | 3.14 |
| Centred drift ±0.3b + noise | 100% | 95.2% | 95.1% | 98.5% | 100% | 0.50 | 2.15 | 0.51 | 3.15 |
| Centred drift ±0.5b + noise | 100% | 96.0% | 94.9% | 98.3% | 100% | 0.55 | 2.15 | 0.51 | 3.12 |
| Centred drift ±0.7b + noise | 100% | 97.0% | 94.9% | 98.5% | 100% | 0.58 | 2.15 | 0.52 | 3.11 |
| Drift from zero ±0.3b + noise | 100% | 95.8% | 95.5% | 98.6% | 100% | 0.51 | 2.15 | 0.52 | 3.15 |
| Drift from zero ±0.5b + noise | 100% | 94.2% | 94.2% | 98.3% | 100% | 0.53 | 2.15 | 0.52 | 3.13 |
| Drift from zero ±0.7b + noise | 100% | 94.5% | 94.5% | 98.5% | 100% | 0.56 | 2.15 | 0.53 | 3.11 |
| AR(1), φ = 0.8 | 97.3% | 82.4% | 80.3% | 94.9% | 100% | 0.83 | 2.15 | 0.81 | 3.05 |

What this shows:

- **Independent errors within the bound** (Gaussian, uniform): every interval
  keeps about its nominal coverage. The compatible set is wider than the F
  interval under Gaussian errors and narrower or about as wide under uniform
  errors (it is exactly where a uniform-error likelihood is positive). A gain
  error is absorbed by the amplitude, so the intervals keep their coverage by
  construction.
- **Like for like** (calibrated rows, where the compatible set is an exact 95%
  joint confidence set): it is 1.8 (BOD, 6 points), 2.3 (12 points) and 2.0
  (theophylline) times as wide as the projection of the joint 95% likelihood
  region; both cover the target about 99% of the time. Against the marginal F
  interval the ratios are 1.8, 2.6 and 2.5. Under Gaussian errors, report the
  interval.
- **Drift on the BOD model**: its shape matters. If the drift starts at zero,
  the usual interval still covers in 88–94% of trials with six points and
  79–92% with twelve. If it changes sign at the mean sampling time ("centred"),
  with 0.3b to 0.7b the usual
  interval contains the truth in 46–81% of trials with six points and 24–57%
  with twelve. More data make it worse, because it shrinks around a biased
  estimate; with twelve points even σ known covers only 66% at the largest
  drift.
- **It depends on the model**: on theophylline, drift of the same relative
  size barely matters (no absorption/elimination pair mimics a linear trend);
  correlated errors still cut coverage to 82%.
- **The right error model fixes it**: a drift term restores 93–95% under
  drift on the BOD model, and AR(1) least squares restores 95% under AR(1) errors. Each can fail
  under the other structure (78–90%, 82–86%).
- **The compatible set needs no error model**: it contained the truth in
  every trial where the errors respected the bound, at the price of being 4.7
  to 7.2 times as wide as the usual interval under bias and drift. When the
  bound is violated (untruncated Gaussian), it misses the truth in 6–18% of
  trials. It is empty, which flags that the bound is wrong, in only 1–8%; in
  the remaining 3–10% it is non-empty and silently excludes the truth.

Twindex certifies an enclosure of the compatible set (an upper bound,
`twindex ode-sivia`; for the real BOD data at ±3.2 mg/L, θ₂ ∈ [0.481, 0.683])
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

Reproduce: `PYTHONPATH=. python studies/profile_all.py` (about 40 minutes) and
`python studies/coverage.py` (a few minutes). BIOMD0000000003 is left out of the
figure: its data are simulated without noise, so an estimated σ is
meaningless. Its profile and twins agree when σ is known (all in
`studies/results/profile_all.json`).

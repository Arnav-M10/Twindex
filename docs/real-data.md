# Real data

Twindex on published datasets and published models, run with the ordinary
`twindex ode` workflow (and `twindex import-petab` for PEtab problems). Every
certificate below was replayed by the production checker **and** by the
independent reference checker (`twindex_ref`, which imports nothing from
twindex). The two never disagreed.

Reproduce: `PYTHONPATH=. python studies/real_data.py` (about 70 minutes), then
`PYTHONPATH=. python studies/real_data.py --pave` for the upper bound.
Inputs, data provenance and the reasons for each noise bound are in
[`examples/real_data/`](https://github.com/Arnav-M10/Twindex/tree/main/examples/real_data)
and [`examples/petab/`](https://github.com/Arnav-M10/Twindex/tree/main/examples/petab);
certificates and reports in `studies/results/real_data_runs/`.

## Results

| Case | Target | Noise bound | Proved | Time |
|---|---|---|---|---|
| BOD, 6 points | rate θ₂ | ±4.6 mg/L | 0.199 **and** 1.887 both fit | 5 s |
| BOD, 6 points | rate θ₂ | ±3.2 mg/L | 0.484 **and** 0.679 both fit; **every fit lies in [0.481, 0.683]** | 5 s + 2 s |
| Theophylline, subject 3 | absorption ka (1/h) | ±1 mg/L | 1.374 **and** 4.371 both fit | 45 s |
| Lynx–hare 1900–1910 | lynx death rate c (1/yr) | ±10 thousand pelts | 0.547 **and** 1.499 (just below the prior edge) both fit | 1.4 min |
| Lynx–hare 1900–1920 | lynx death rate c | ±10 thousand pelts | 0.605 **and** 1.500 both fit (stored envelopes or frames; the built-in search alone is INCONCLUSIVE after 6 min) | 1 s to check |
| COVID-19, California, March 2020 ([PEtab](https://github.com/Arnav-M10/Twindex/tree/main/examples/petab)) | R0 | 2 σ (σ ≈ 172 cases) | R0 = 1.504 **and** 4.999 both fit | 12 s |
| COVID-19, New York, March 2020 (PEtab) | R0 | 2 σ (σ ≈ 639 cases) | R0 = 1.500 **and** 4.996 both fit | 12 s |
| HIV-1, Perelson et al. 1996 (PEtab) | virion clearance c (1/day) | ±0.35 log10 | 1.23 **and** 2.48 both fit | 1.7 min, both |
| same | infected-cell death δ (1/day) | ±0.35 log10 | 0.353 **and** 1.005 both fit | |
| same | published c = 2.06, δ = 0.53 | ±0.2 log10 | **proved not to fit** | 5 s |
| Carotenoid cleavage by CCD4, Bruno et al. 2016 (PEtab, condition 1) | initial amount `init_b10_1` | 2 σ | 3.814 **and** 4.660 both fit (several rate constants sit at their lower PEtab bound in both) | 1 min |
| Sphingolipid metabolism, Armistead et al. 2024 (PEtab, wild type) | rate k00 | 2 σ | 0.0010 **and** 166.4 both fit, with σ proportional to the state | 6 min |
| BIOMD0000000003 (simulated data) | VM1, VM3, Kc | ±0.01 | each spans its whole prior box | 39 min, all three |

"Both fit" means each parameter set provably reproduces every measurement
within its bound: a proved lower bound on how uncertain the target is. "Every
fit lies in" is a proved upper bound: no value outside the interval, anywhere
in the prior, fits.

## Models that cannot fit

A twin says that the data leave room. The opposite proof says that a model has
none: every box of parameters is excluded, so nothing in the stated ranges fits
([how](ode-upper.md), `studies/flu_models.py`).

For the 1978 school influenza outbreak with a common bound of ±20 pupils on all
13 daily counts:

| Model | Free parameters | Smallest bound at which it could fit (numerical) | Boxes in the proof |
|---|---|---|---|
| SIR | 2 | 24.85 | 73 |
| SIR with a free number of first cases | 3 | 24.17 | 1,080 |
| SIR with saturated incidence | 3 | 24.85 | 360 |
| With a stage in bed | 3 | 23.86 | 1,598 |
| With a stage in bed and free first cases | 4 | 23.86 | 10,399 |

None of the five fits. The largest proof is about 0.4 GB compressed and
replays in 3.8 core-hours in the main checker and 28 in the second. At ±40
pupils the SIR model does fit, and the same method pins its transmission rate
from both sides: twins at 1.6009 and 1.7744, and every fit inside
[1.5999, 1.7753].

![SIR twins on the 1978 data and the certified paving](assets/sir_paving.png)

On tumour volumes from 20 animals, with a published initial volume and error
model and nominal 95% bounds, the certificates settle all 40 cases of two growth
laws (`studies/tumour_table.py`). The Gompertz law is infeasible for 3 animals
and the logistic law for 6. The size of one caliper error comes from the source's repeated readings:
its 0.21 is the spread of one reading minus the mean of two, so one reading has √2 times that. Versions before 0.16
used 0.21 itself and so reported 9 and 11. The initial volume matters too: if it may
vary tenfold either way, only one animal stays infeasible for each law (numerical,
not certified).

![Certified ranges and proved misfits of two growth laws on 20 tumours](assets/tumour_growth.png)

## Long horizons

The lynx–hare twins fit all 21 years of counts. Rebuilt with stored frames
(THEORY Theorem 16), both solutions are certified far beyond the data, and both
checkers accept every row (`studies/lynx_long_horizon.py`):

| Horizon | Decimal digits per coefficient | Proved error at most | Certificate (gzip) |
|---|---|---|---|
| 20 years | 12 | 7·10⁻⁷ | 46 kB |
| 40 years | 12 | 3·10⁻⁶ | 91 kB |
| 100 years | 14 | 2·10⁻⁶ | 296 kB |
| 200 years | 16 | 5·10⁻⁶ | 739 kB |

There are no data after 1920, so the longer rows certify the solutions, not a
fit. Frames cover single parameter vectors so far, not boxes.

![Lynx-hare twins on the data and the proved error to 200 years](assets/lynx_long_horizon.png)

## What the results say

**The proved twins reach the edge of what fits.** For BOD at ±3.2 mg/L, a
brute-force grid puts the extremes of θ₂ over all fits at 0.4834 and 0.6799;
the proved twins are 0.4835 and 0.6798. The search starts from the fit with the
smallest worst-case misfit and follows the boundary of the fitting set, so a
thin, curved set of fits (as here) is still crossed end to end. Since 0.12 the
search also proves wider ranges than before for theophylline (ka up to 4.37/h,
was 3.44) and lynx–hare (c down to 0.55/yr, was 0.92).

**Both directions, on real data.** For BOD at ±3.2 mg/L the rate constant is
bracketed from both sides: 0.484 and 0.679 provably fit, and nothing outside
[0.481, 0.683] does (a 697-leaf paving over the prior 0.01 – 10, replayed by
both checkers; the certificate is stored gzipped). θ₂ = 1, for example, is
proved impossible.

**The noise bound is the assumption that matters.** On BOD the best possible
fit already misses one point by 2.96 mg/L. At ±3.2 the rate constant is
narrowly constrained; at ±4.6 it ranges over almost a factor of ten. A
certificate makes that dependence explicit: you state the bound, and the proof
holds for exactly that bound.

**Early COVID-19 counts do not determine R0.** Bertozzi et al. (*PNAS*, 2020)
fit an SIR model to the first days of confirmed cases. Within two of the
problem's own standard deviations, R0 near 1.5 and near 5 both fit, in both
states: almost the whole published prior range. The twins differ in γ by a
factor of 6 (California) to 8 (New York): early counts fix the growth rate γ(R0 − 1), not R0. This is the textbook
caveat, now with a proof attached to the actual data.

*Next to a profile likelihood* (for every problem on this page, see
[certified twins vs 95% intervals](vs-likelihood.md)). The standard analysis agrees
(`studies/profile_covid.py`, numerical only): profiling R0 over its PEtab
bounds, re-fitting γ, I0 and the noise σ at every point, the negative
log-likelihood rises by at most 1.26 (California) and 0.005 (New York), below
the 95% threshold of 1.92, so the likelihood-ratio interval is the whole range
[1.5, 5] in both states. The two answers say different things. The profile says
the data do not *statistically* favour any R0, under a Gaussian noise model,
for an optimiser that may have missed better fits. The certificate says two
specific parameter sets *provably* fit every count within 2σ, and anyone can
replay that with `twindex check`, without trusting the optimiser or the ODE
solver.

![Profile likelihood of R0 with the certified twins](https://raw.githubusercontent.com/Arnav-M10/Twindex/main/studies/results/profile_covid.png)

**HIV-1 (Perelson et al., *Science*, 1996).** With ±0.35 log10 (a factor of
2.2), the infected-cell death rate ranges at least from 0.353 to 1.005 per day,
an infected-cell half-life from about 0.7 to 2 days (the paper's headline was
1.6 days). At ±0.2 log10 the published estimates c = 2.06, δ = 0.53 are proved
not to fit: the model fixes the initial viral load at 1.86 million copies/mL,
while the first measurement is 1.03 million (0.26 log10 apart), and at day 1.03
the model misses by 1.95 million against an allowed 1.53 million. Numerically,
even freeing the initial viral load leaves a misfit of 0.217 log10, so ±0.2 is
probably too tight for this model; that last statement is not proved.

**Theophylline: absorption is not identified from one subject's curve.** With
a ±1 mg/L error and a physiological prior on the initial concentration
(volume of distribution 0.28 – 0.85 L/kg), absorption rates from 1.37/h to
4.37/h both reproduce all 11 concentrations. The two fits trade absorption
against elimination (ke 0.125 vs 0.056/h) and initial concentration.

**Lynx–hare: a decade of pelts does not fix the lynx death rate.** Rates
from 0.55 to 1.50 per year both fit the first 11 years within ±10 thousand
pelts, almost a factor of three; the upper twin sits just below the edge of the prior
box, so the true range may be wider still.

**BIOMD3** tests the SBML pipeline on a curated model rather than
identifiability from measurements: five early measurements of C barely depend
on the phosphatase and kinase rates, and Twindex proves it for each parameter.
Before direct rational tubes (THEORY §7.5) this ran 2.5 hours and proved
nothing. It now takes 5 minutes on an idle laptop and 39 minutes in the recorded run, which shared the machine with other jobs.

## PEtab coverage

`twindex import-petab` turns 9 of the 35 problems in
[Benchmark-Models-PEtab](https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab)
into Twindex problems (PEtab v1 files; for each, the condition with the most
measurements). Estimated observable offsets become free parameters carried by
constant states, and observables that name SBML assignment-rule variables are
expanded, and smooth time-dependent inputs (`exp(-k*time)`) become functions
of `t`. The others are refused with a reason: pre-equilibration (5), switches
in time (`piecewise`, 4), observables that are not affine in the states
(division by a state, estimated scale factors, powers: 6),
parameters changed by rules (4), events or rate rules (3), fitted non-integer
Hill exponents (2), a noise model that is not rational in the parameters (1),
and steady-state measurement times (1).

Of the 9, running `twindex ode` with 2σ noise on one parameter each (15-minute
limit), starting from the published fit:

| Problem | Outcome |
|---|---|
| Bertozzi_PNAS2020 (both states) | R0 not pinned down (above) |
| Perelson_Science1996 | c and δ not pinned down (above, ±0.35 log10) |
| Bruno_JExpBot2016 (carotenoid cleavage by CCD4) | `init_b10_1` = 3.814 **and** 4.660 both fit |
| Zhao_QuantBiol2020 (COVID-19 in China, 21 free parameters) | runs to completion (12 min) and certifies `R_Stage_I_Wuhan` over its whole prior, but the noise σ is a placeholder (1000 cases), so this says little |
| Armistead_CellDeathDis2024 (sphingolipids in zebrafish) | k00 = 0.0010 **and** 166.4 both fit at 2 σ, with σ proportional to the model state as in the PEtab problem (`studies/sphingolipid_twins.py`). Earlier releases fixed σ at the published fit instead, which gave 0.00124 and 265.8: valid for those bounds, but not the stated 2 σ |
| Okuonghae_ChaosSolitonsFractals2020 (COVID-19 in Lagos) | INVALID: the noise σ is a placeholder (1 case, on counts in the hundreds), so even the published fit misses; give a real `--eps` |
| Crauste_CellSystems2017 (T-cell response) | INCONCLUSIVE: during clonal expansion the weighted log-norm stays near 10, so the tube bound grows by about e⁵⁰ |
| Lucarelli_CellSystems2018 (TGF-β/SMAD signalling, 33 states, 69 free parameters) | not finished in 20 minutes |
| Laske_PLOSComputBiol2019 (influenza A replication, 35 states) | not finished in 40 minutes: simulation now takes seconds, but one exact check of a candidate for this 35-state rational model takes several minutes |

The search starts at the problem's published fit (PEtab nominal values). A
2 σ hard bound is often too tight when there are many measurements: some will
lie beyond 2 σ by chance. Noise standard deviations that PEtab itself
estimates are sometimes left at placeholder nominal values (1, 1000);
`import-petab` warns when `--sigmas` would rely on one. Fixing parameters you are not asking about
(`--fix`) makes the search smaller.

## Where it does not work yet

* The built-in search does not certify the full 20 years of lynx–hare data: its tube
  bound charges worst-case error growth on every segment and fails before year 20 (at 14 and 18 years in
  `studies/lynx_tube_limit.py`, with up to 2,000 segments).
  Stored error envelopes do certify twins on all 20 years (`studies/lynx_twins.py`:
  death rates 0.605 and 1.5 per year both fit), but are not yet part of the built-in search.
  Stored frames certify the same twins, and both solutions for 200 years
  (`studies/lynx_long_horizon.py`).
* A paving over Perelson's original PEtab bounds (10⁻⁵ – 10⁵) is impractical:
  extreme rates make the model very stiff. We narrowed the box to c ∈ [0.1, 100],
  δ ∈ [0.01, 10]. On that box a single-leaf certificate proves that no parameter
  fits at ±0.2 log10: the fixed initial load is 0.257 log10 from the first measurement.

Both are listed in [known limitations](known-limitations.md).

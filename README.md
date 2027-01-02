<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Arnav-M10/Twindex/main/docs/assets/logo-dark.svg">
    <img alt="Twindex" src="https://raw.githubusercontent.com/Arnav-M10/Twindex/main/docs/assets/logo-light.svg" width="560">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/Arnav-M10/Twindex/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Arnav-M10/Twindex/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://pypi.org/project/twindex/"><img alt="PyPI" src="https://img.shields.io/pypi/v/twindex.svg"></a>
  <a href="https://pypi.org/project/twindex/"><img alt="Python" src="https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue.svg"></a>
  <a href="https://arnav-m10.github.io/Twindex/"><img alt="Docs" src="https://img.shields.io/badge/docs-online-informational.svg"></a>
  <img alt="Typed core" src="https://img.shields.io/badge/core-mypy%20--strict-2f81f7.svg">
  <a href="https://colab.research.google.com/github/Arnav-M10/Twindex/blob/main/notebooks/ode_discovery.ipynb"><img alt="Open In Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
  <a href="https://arnav-m10.github.io/Twindex/demo/"><img alt="Live demo" src="https://img.shields.io/badge/live%20demo-check%20a%20proof%20in%20your%20browser-6B9BFF.svg"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
</p>

<p align="center">
  <b>Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.</b><br>
  <a href="https://arnav-m10.github.io/Twindex/demo/"><b>Live demo</b></a> ·
  <a href="https://arnav-m10.github.io/Twindex/tour/">2-minute tour</a> ·
  <a href="https://arnav-m10.github.io/Twindex/">Documentation</a> ·
  <a href="https://arnav-m10.github.io/Twindex/tutorial/">Tutorial</a> ·
  <a href="https://arnav-m10.github.io/Twindex/ode/">ODE models</a> ·
  <a href="https://arnav-m10.github.io/Twindex/audit/">Audit your data</a> ·
  <a href="docs/THEORY.md">Theory</a> ·
  <a href="examples/">Examples</a>
</p>

---

<p align="center">
  <a href="https://arnav-m10.github.io/Twindex/demo/"><img src="docs/assets/demo.gif" alt="Live demo: sliding through the 1978 flu outbreak, two R0 values fit the early counts, then the proof is checked VALID in the browser" width="90%"></a><br>
  <sub><b><a href="https://arnav-m10.github.io/Twindex/demo/">Live demo</a>:</b> real 1978 outbreak data. Before the peak, R₀ = 2.52 and R₀ = 20 both fit every count, and the proof replays VALID in your browser.</sub>
</p>

Least squares, Bayesian inference and physics-informed neural networks will
always *return* a parameter. On their own, they do not hand you an independently
checkable proof of whether a **very different** parameter fits your measurements
just as well. Twindex finds such *twins* and proves it: it writes an exact
certificate that a small checker, standard-library Python with no floating
point, replays and verifies. It proves the opposite too: that **every** fit lies
in a narrow range, or that **no** parameter of your model fits the data at all.

**Proved on real data**, each line a certificate replayed by two independent checkers:

| Data | Proved |
|---|---|
| 1978 school influenza, first five days | R₀ = 2.52 **and** R₀ = 20 both fit every count |
| The same outbreak, all 13 days, ±20 pupils | **none of five epidemic models fits**, with two to four free parameters |
| Tumour volumes of 20 animals | the Gompertz law **cannot fit 3** of them, the logistic law **6** |
| Theophylline in one patient, ±1 mg/L | absorption rates 1.37 and 4.37 per hour both fit, and **every fit lies in [1.36, 4.40]** |
| Lynx and hare pelts, 1900–1920 | lynx death rates 0.61 **and** 1.50 per year both fit; both solutions certified for **200 years** |

A separate validated integrator (TaylorModels.jl) confirms all 130 parameter sets
and rejects all 124 control parameters. [Results](#results) has the details and the assumptions.

**Try it in three commands:**

```console
$ pip install "twindex[ode]"
$ twindex template sir
$ twindex ode sir/model.json sir/data.csv --eps 1/100 --target R0 --output sir/out
VALID: proved that these data cannot pin down R0.
  These two parameter sets both fit every measurement within +-1/100:
    R0 = 1, gamma = 0.1
    R0 = 3, gamma = 0.1
  So any method that estimates R0 from these data can be off by at least 2 / 2 = 1 in the worst case (exact gap 2).
  This is a lower bound on the uncertainty; it does not say how large the uncertainty could be.
Files: sir/out/report.md (read this), sir/out/certificate.json
Re-check the proof anywhere: twindex check sir/out/certificate.json
```

**Or from Python**, with your equations as text and your data as lists or arrays:

```python
import twindex as tw

model = tw.Model("""
    S' = -beta*S*I/763
    I' =  beta*S*I/763 - gamma*I
    """, start={"S": 760, "I": 3}, ranges={"beta": (1, 4), "gamma": (0.1, 1)})

in_bed = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
print(model.twins(range(1, 14), {"I": in_bed}, noise=40, parameter="beta"))
```

```text
PROVED: these data cannot pin down beta. Both of these fit every measurement within the noise:
  beta = 1.60085, gamma = 0.418238
  beta = 1.7744, gamma = 0.45177
So any estimate of beta can be off by 0.08678 or more in the worst case (rounded).
```

[Python guide](docs/python.md)

**Prove between which values a parameter must lie**, here on the real 1978 outbreak with errors of up
to 40 pupils:

```console
$ twindex template flu
$ twindex range flu/model.json flu/data.csv --eps 40 --target beta
PROVED: if the model explains these data, beta is at least 1.60068 and at most 1.77459.
PROVED: the range cannot be narrower than 1.60086 to 1.77441 (rounded). Both of these fit:
  beta = 1.60086, gamma = 0.418241
  beta = 1.77441, gamma = 0.451771
```

Both sides are proved, and six digits need no more boxes than three ([guide](docs/range.md)).

**Prove how well your model can fit at best**, here on the real 1978 outbreak:

```console
$ twindex template flu
$ twindex best-fit flu/model.json flu/data.csv
PROVED: whatever the parameters in the box, the model misses some measurement by more than 24.835.
PROVED: some parameters keep every measurement within 24.861: beta = 1.68127, gamma = 0.452425 (rounded; exact in the file).
```

An optimiser reports the best fit it found. This proves that none better exists in the
ranges you give, and `--versus` proves which of two models can fit better ([guide](docs/best-fit.md)).

`twindex template` lists nine ready-made models (SIR, pharmacokinetics,
Michaelis–Menten, enzyme kinetics, predator–prey, gene repression). For your own
model, write it as JSON and your data as a CSV: see [Your ODE model](docs/ode.md).

It works on ODE models (epidemics, pharmacokinetics, chemical kinetics, ecology,
neuron models), on PDEs in one and two dimensions and in time, and, as a clearly
labelled numerical audit, on any simulator you can call from Python.

<p align="center">
  <a href="https://arnav-m10.github.io/Twindex/ode-gallery/"><img src="docs/assets/gallery/michaelis_menten.png" alt="Michaelis-Menten: Vmax = 0.643 and Vmax = 1.566 both fit every measurement (proved)" width="70%"></a><br>
  <sub><b><a href="https://arnav-m10.github.io/Twindex/ode-gallery/">Twins gallery</a>:</b> Michaelis–Menten, predator–prey, pharmacokinetics, enzyme kinetics and SIR, each a replayable certificate.</sub>
</p>

**Contents:**
[Why Twindex](#why-twindex) ·
[What it certifies](#what-twindex-certifies) ·
[Your ODE model](#quick-start) ·
[Why you can trust a VALID](#why-you-can-trust-a-valid) ·
[Installation](#installation) ·
[Quick start](#quick-start) ·
[Features](#features) ·
[Results](#results) ·
[Models that cannot fit](#models-that-cannot-fit) ·
[How it works](#how-it-works) ·
[Documentation](#documentation) ·
[Citing](#citing-twindex)

## Why Twindex

PINN libraries such as DeepXDE and PhysicsNeMo, Bayesian samplers and classical
least squares are built to **estimate** parameters. Twindex answers a different
question, *could any estimate be trusted?*, and it answers with a proof.

| | returns | uncertainty | exact, replayable certificate of ambiguity |
|---|---|---|---|
| least squares, PINNs | one estimate $`\hat\theta`$ | optional add-ons (linearised covariances, ensembles, bootstrap) | no |
| Bayesian inference | a posterior | probabilistic, depends on the prior, likelihood and sampler | no |
| **Twindex** | **certified twins** $`\theta, \theta'`$, certified ranges, certified misfits | **worst case, under bounded noise** | **yes** |

Twindex complements estimators rather than replacing them: run your solver, then
ask Twindex whether a very different answer fits the data just as well, how far
any fit can lie from yours, and whether the model can fit at all.

### Two tiers: any model, and certified backends

| tier | models | evidence |
|---|---|---|
| **Audit any model** | any Python callable: an ODE, FEM, finite differences, a surrogate | sensitivity, rank and numerical twins via [`audit_model`](docs/general.md), labeled **numerical evidence, not a proof** |
| **Certify** | polynomial ODE systems (epidemics, pharmacokinetics, chemical kinetics, ecology, neuron models); 1-D steady BVPs; 2-D elliptic on the unit square; 1-D heat equation | exact rational certificates that anyone can replay |

`certify_audit` connects the two tiers. It takes the twins found by a numerical
audit, replays them against an exact problem you declare, and records separately
whatever the checker proves. A numerical report is never upgraded silently.

## What Twindex certifies

<p align="center">
  <img src="docs/assets/hero.png" alt="Two very different coefficients q(x) give solutions that both fit the same sensor measurements within the noise" width="100%">
</p>

> [!IMPORTANT]
> The figure above is a real certificate (`examples/theta500_pair.json`). Two
> coefficient fields that differ by up to 1000 produce solutions that **both fit the
> same measurements** at all five sensors within the noise level $`\varepsilon = 10^{-3}`$. Therefore **no
> method** can recover $`\theta_0`$ from those data with worst-case error below 500.
> Anyone can re-check the claim with `twindex check`.

Given measurements $`y_i`$, a noise bound $`\varepsilon`$ and a prior $`\Theta`$,
the **data-compatible set** is

$$
\mathcal{C}_y = \Big\lbrace\, \theta \in \Theta \;:\; \max_i \big\vert \mathrm{obs}_i(u_\theta) - y_i \big\vert \le \varepsilon \,\Big\rbrace,
$$

where $`u_\theta`$ is the **true** solution and $`\mathrm{obs}_i`$ reads it at the
$`i`$-th sensor: a point, a time, or an affine combination of states. Twindex
proves statements about $`\mathcal{C}_y`$ for four problem classes:

| problem | equation | proof |
|---|---|---|
| ODE systems | $`u' = F(t, u; \theta)`$, $`u(0) = u_0(\theta)`$, with $`F`$ built from $`+, -, \times, \div`$, powers, $`\exp`$, $`\sin`$, $`\cos`$ | [Theorems 11–16](docs/THEORY.md#73-polynomial-ode-systems) |
| 1-D boundary value problem | $`-u'' + q(x;\theta) f(u) = g`$ on $`(0,1)`$ | [Theorems 1–8](docs/THEORY.md) |
| 2-D elliptic | $`-\Delta u + q(x,y;\theta) f(u) = g`$ on $`(0,1)^2`$ | [Theorem 9](docs/THEORY.md#71-two-space-dimensions-unit-square) |
| heat equation | $`u_t - u_{xx} + q(x;\theta) f(u) = g`$ on $`(0,1)\times(0,1]`$ | [Theorem 10](docs/THEORY.md#72-time-dependent-problems-heat-equation) |

| certificate | proves | problems |
|---|---|---|
| `witness` | one parameter $`\theta \in \mathcal{C}_y`$ | all |
| `pair` | twins $`\theta, \theta' \in \mathcal{C}_y`$, so every estimator $`T`$ satisfies $`\sup_{\vartheta \in \mathcal{C}_y} \lvert T(y) - \vartheta_k \rvert \ge \tfrac12 \lvert \theta_k - \theta'_k \rvert`$ | all |
| `box` | a whole box of parameters lies inside $`\mathcal{C}_y`$, or misses it entirely | 1-D, polynomial ODEs |
| `paving` | a covering of $`\Theta`$ that proves an upper bound $`\mathrm{diam}_k \mathcal{C}_y \le U`$; together with a pair, $`L \le \mathrm{diam}_k \mathcal{C}_y \le U`$ | 1-D, polynomial ODEs |
| `paving` with no box left | $`\mathcal{C}_y = \emptyset`$: no parameter in $`\Theta`$ fits the data | 1-D, polynomial and rational ODEs |

So Twindex proves all three answers. A pair proves that the data **cannot**
determine a parameter better than $`\pm L/2`$. A paving proves that they **do**
determine it to within $`U`$: certified identifiability, not just ambiguity. And
a paving that excludes every box proves that the model **cannot fit**, whatever
its parameters.

**ODE systems.** Right-hand sides are written as plain strings, with any signs
and any number of states:

- polynomials, as in mass-action kinetics, SIR/SEIR, compartment
  pharmacokinetics, Lotka–Volterra, FitzHugh–Nagumo and Lorenz;
- division, as in Michaelis–Menten, Hill, Monod and Holling responses, and
  frequency-dependent incidence $`\beta S I / N`$;
- $`\exp`$, as in Arrhenius rates;
- $`\sin`$ and $`\cos`$, as in seasonal and periodic forcing.

Non-polynomial terms are rewritten as an exactly equivalent polynomial system
with auxiliary states, and the checker proves the rewrite faithful
([Theorem 12](docs/THEORY.md#74-elementary-right-hand-sides-certified-polynomialization)).
Strings such as `"-Vmax*S/(Km + S)"` are parsed by a closed grammar in exact
arithmetic, so `0.1` means $`1/10`$. An unknown initial value is just another
parameter.

**The 1-D boundary value problem** is the most fully developed backend:

$$
-u''(x) + q(x;\theta)\, f\big(u(x)\big) = g(x), \qquad x \in (0,1), \qquad u(0)=\alpha,\quad u(1)=\beta,
$$

$$
q(x;\theta) = \sum_{j=0}^{d} \theta_j \binom{d}{j} x^j (1-x)^{d-j}, \qquad
f(u) = \sum_{m \text{ odd}} a_m u^m \quad (a_m \ge 0), \qquad \theta \in \Theta \subseteq [0,\infty)^{d+1}.
$$

Here $`g`$ is any polynomial, and the coefficient degree $`d`$, the nonlinearity
and the boundary values are yours to choose. The 2-D and heat backends use the
same coefficient and nonlinearity classes, with exact boundary and initial data.

## Why you can trust a VALID

Every verdict follows from a theorem proved in [docs/THEORY.md](docs/THEORY.md).
For the 1-D problem it reads: if a polynomial $`p`$ matches the boundary values
exactly and its residual is bounded,

$$
\rho \;\ge\; \max_{x \in [0,1]} \Big\vert -p''(x) + q(x;\theta)\, f\big(p(x)\big) - g(x) \Big\vert,
$$

then the **true** solution satisfies, for every $`x \in [0,1]`$,

$$
\big\vert u_\theta(x) - p(x) \big\vert \;\le\; \rho \, \frac{x(1-x)}{2}.
$$

<details>
<summary><b>Proof sketch</b> (complete proofs in <a href="docs/THEORY.md">docs/THEORY.md</a>)</summary>

<br>

Let $`e = u_\theta - p`$ and $`r = -p'' + q f(p) - g`$. Because $`f`$ is a sum of odd
powers with nonnegative coefficients, $`f(u) - f(p) = (u - p)\,H(u, p)`$ with
$`H \ge 0`$. Hence

```math
-e'' + c\,e = -r, \qquad c = q\,H(u_\theta, p) \ge 0, \qquad e(0) = e(1) = 0.
```

The barrier $`b(x) = \rho\,x(1-x)/2`$ satisfies $`-b'' + c\,b \ge \rho \ge \lvert r \rvert`$, so
$`w_\pm = b \mp e`$ satisfy $`-w_\pm'' + c\,w_\pm \ge 0`$ with zero boundary values.
A one-dimensional maximum principle gives $`w_\pm \ge 0`$, that is, $`\lvert e \rvert \le b`$.

</details>

The 2-D and heat backends use the same barrier argument with the maximum
principle (Theorems 9 and 10). For ODEs, a piecewise polynomial $`p`$ comes with a
tube of radius $`\delta`$. Exact bounds on the residual $`\rho`$ and on the
logarithmic norm $`\mu`$ of $`\partial F/\partial u`$ over the tube give

$$
\lvert u_\theta(t) - p(t) \rvert \;\le\; \frac{E}{1 - \mu s} + \frac{\rho\, s}{1 - \mu^+ s}
$$

on each segment. If this stays inside the tube, the true solution exists and obeys
it (Theorem 11), so blow-up can never be certified away.

Two sharper tests serve harder problems. A certificate may store its own error
bound, one polynomial per state, checked as a strict upper solution of the error
equation (Theorem 14). For rational models this test is complete: every parameter
that some measurement strictly refutes can be excluded by such a certificate
(Theorem 15). And for long horizons a certificate may store a *frame*, a matrix
that follows the error in moving coordinates, where the errors of the states
cancel instead of adding up cycle after cycle (Theorem 16).

There is no convergence assumption and no floating point. Residuals are bounded
from Bernstein coefficients with exact rational subdivision, and every sensor
inequality is decided in exact arithmetic. The checker, about 6,700 lines of
standard-library Python and type-checked with `mypy --strict`, gives one of
three verdicts:

* **VALID**: the claim is proved;
* **INVALID**: the certificate is malformed or its claim is false;
* **INCONCLUSIVE**: nothing was proved either way.

Every verdict also carries a machine-readable reason code, and
`twindex inspect certificate.json` prints the claim, its assumptions, the theorem
it uses and a fresh replay.

**How the checker is tested.**

- **Small trusted core.** Exactly which modules can say VALID is listed in a
  manifest. An import test keeps them free of numpy and search code
  ([architecture](docs/architecture.md)).
- **Adversarial corpus.** 91 attack and control certificates cover all 12
  certificate kinds, including equality at the noise boundary, forged paving
  trees and corrupted initial data. Property tests run alongside, and a
  mutation campaign checks that injected comparison bugs are caught.
- **Independent reference checker.** `twindex_ref` is a separate,
  deliberately different implementation for 1-D and ODE
  certificates that imports nothing from Twindex. It is cross-checked against the main checker on every
  shipped certificate and on 4,000 generated cases.
- **Resource budgets.** File size, JSON depth, duplicate keys and expression
  sizes are all bounded, so hostile inputs fail closed.

A soundness bug is treated as a security issue ([SECURITY.md](SECURITY.md)).
What a certificate does *not* show is listed in
[known limitations](docs/known-limitations.md).

## Does your PINN have a twin?

<a href="https://colab.research.google.com/github/Arnav-M10/Twindex/blob/main/notebooks/pinn_twin.ipynb"><img alt="Open In Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>

The [flagship notebook](notebooks/pinn_twin.ipynb) trains a small
physics-informed neural network to recover $`\theta`$ from five noisy sensors.
The PINN reports a plausible $`\hat\theta \approx (509, 533, 417, 599)`$ and
fits the data. Then Twindex **certifies** two twins on the same data, with
$`\theta_0 = 0`$ and $`\theta_0 = 1000`$. So no estimator, this PINN included,
can have worst-case error below 500 for $`\theta_0`$ on these data. The whole
notebook runs in seconds on a CPU.

> [!NOTE]
> This does not say the PINN is wrong about the true parameter. It says the data
> cannot certify *any* value of $`\theta_0`$ more precisely than that, whatever the method.

## Installation

```console
$ pip install "twindex[ode]"       # ODE workflow: fit, find twins, certify, report (most users)
$ pip install twindex              # exact checker + CLI only, zero dependencies
$ pip install "twindex[search]"    # + numerical search, audits and fitting (numpy)
$ pip install "twindex[general]"   # + any-model audits (numpy, scipy)
$ pip install "twindex[report]"    # + Markdown and PNG evidence reports
```

Twindex requires **Python 3.10 or newer**. If `pip install twindex` reports
"from versions: none", your `pip` belongs to an older Python. Use a newer one,
for example `python3.11 -m venv .venv && .venv/bin/pip install twindex`.

## Quick start

**Try a ready-made model in two commands.**

```console
$ twindex template michaelis_menten
Wrote michaelis_menten/model.json and michaelis_menten/data.csv: Michaelis-Menten substrate depletion (Vmax/Km ridge).
...
Prior ranges (the "prior" in model.json; override with --box NAME=LO,HI): Vmax in [1/10, 4], Km in [1, 20]
Next, run:
  twindex ode michaelis_menten/model.json michaelis_menten/data.csv --eps 1/500 --target Vmax --output michaelis_menten/out
```

`twindex template` with no name lists all seven (SIR, PK, enzyme, predator–prey, …).

**Replay a certificate.**

```console
$ twindex example theta500_pair > pair.json
$ twindex check pair.json
pair.json: VALID: both witnesses are data-compatible; D_Q(y) >= 1000, so every estimator of theta_0 has worst-case error >= 500 on these data
```

**Your ODE model, one command.** Write the model as JSON and the data as a
CSV with columns `t,observable,y`
([example files](examples/ode_quickstart/)):

```json
{
  "states": ["central", "peripheral"],
  "params": ["k10", "k12", "k21"],
  "rhs": ["k21*peripheral - (k10 + k12)*central", "k12*central - k21*peripheral"],
  "initial": ["1", "0"],
  "observables": {"central": "central"}
}
```

```console
$ twindex ode model.json data.csv --eps 1/100 --box k10=0,1 --box k12=0,1 --box k21=0,1 --target k10 --output out/
VALID: proved that these data cannot pin down k10.
  These two parameter sets both fit every measurement within +-1/100:
    k10 = 0.002907, k12 = 0.763, k21 = 0.4125
    k10 = 0.2907, k12 = 0.4102, k21 = 0.3792
  So any method that estimates k10 from these data can be off by at least 0.2878 / 2 = 0.1439 in the worst case (exact gap 287760532313/1000000000000).
  This is a lower bound on the uncertainty; it does not say how large the uncertainty could be.
Files: out/report.md (read this), out/certificate.json
Re-check the proof anywhere: twindex check out/certificate.json
```

The elimination rate of this two-compartment pharmacokinetic model cannot be
pinned down to better than about $`\pm 0.14`$ from early samples, and the
folder holds the certificate that proves it. The same workflow is available in
Python as `twindex.identify_ode`. See [ODE systems](https://arnav-m10.github.io/Twindex/ode/).

**Share an evidence report.**

```console
$ twindex report pair.json --output evidence/
```

The [report](docs/report.md) includes fresh exact replay, assumptions, prior,
target, observations, a figure and the certified lower bound. It explicitly
states that no upper bound is claimed. For ODEs the figure shows both twins'
trajectories against time with their proved error tubes. Reports support 1-D,
2-D, heat and ODE certificates.

**Audit your own measurements** (a CSV file with columns `x,y`):

```console
$ twindex audit --data measurements.csv --epsilon 1/1000 --prior 0,1000 --target 1 --output audit/
theta_1 cannot have a uniform absolute-error guarantee better than +/-500 from these data (certified).
```

**Check a PINN** (or any solver) as a black box:

```python
from twindex.fit import certify_callable

report = certify_callable(lambda x: my_pinn(x), problem, theta_hat)
print(report.verdict)   # VALID: theta_hat really is consistent with the data
```

## Features

* **Exact, replayable certificates.** Plain JSON that anyone can re-check with
  `twindex check`, on all cores for large proofs. Floats are rejected everywhere, even inside JSON.
* **ODE models.** Polynomial and elementary vector fields (division, powers,
  exp, sin, cos), any number of states, affine observables, per-measurement
  noise, exact model strings, and state scaling for mixed units. `twindex ode`
  and `identify_ode` run the whole workflow, and nine tested templates cover
  epidemics, pharmacokinetics, enzymes, gene circuits and ecology.
* **Certified identifiability.** `twindex ode-sivia` pavings prove upper bounds
  $`U`$ on polynomial ODE models. Paired with twins, they bracket how well the
  data determine a parameter.
* **Model rejection.** A paving that excludes every box proves that no parameter
  fits: a model is refuted by the data, with a file anyone can replay.
* **Long horizons.** Stored frames (`twindex.solver_frame`) keep the proved error
  of an oscillating solution small for hundreds of cycles instead of letting it
  grow with each one.
* **PDE models.** 1-D boundary value problems with Bernstein coefficients of any
  degree, polynomial sources, odd-power nonlinearities
  $`f(u) = \sum_m a_m u^m`$ and inhomogeneous boundary values, plus 2-D elliptic
  and time-dependent (heat) problems.
* **Any forward model.** `audit_model` and `twindex audit-model module:function`
  run numerical identifiability audits on arbitrary simulators. `certify_audit`
  hands their twins to the exact checker.
* **The best possible fit, proved.** `twindex best-fit` encloses the smallest worst-case
  misfit of a model between two certificates, to as many digits as you ask for.
* **Evidence reports.** `twindex report` writes Markdown and a figure around a
  fresh exact replay, ready to attach to a paper or a pull request.
* **Audits.** `twindex audit` turns measurements, a noise level and a prior into
  a certified statement about how well a parameter can be recovered.
* **Bring your own solver.** `twindex.fit` turns any callable (a PINN, scipy,
  FEM) into an exact candidate.
* **Two-sided bounds.** SIVIA-style and oriented pavings, with affine candidate
  families that certify whole parameter boxes at once.
* **Experiment design.** Certified sensor-layout rankings, and for ODEs a
  ranking of measurement times that would separate a certified twin pair.
* **Derived targets.** Certify a gap in any rational function of the
  parameters, such as $`R_0 = \beta/\gamma`$, not only in one coordinate.
* **Pluggable verified models.** One shared witness/pair verifier
  (`twindex.forward`) serves every certified backend. A new forward model only
  has to supply proved enclosures.
* **Honest by construction.** The search is a heuristic; the checker is the
  one that decides. INCONCLUSIVE is never reported as a disproof, and numerical
  evidence is typed so that it cannot be mistaken for a certificate.

## Results

### Real data: could anyone have known R₀ in 1978?

<p align="center">
  <a href="https://arnav-m10.github.io/Twindex/demo/"><img src="docs/assets/demo.png" alt="Live demo: after five days of counts, R0 = 2.52 and R0 = 20 both fit; the proof replays VALID in the browser" width="95%"></a>
</p>

In January 1978 influenza swept through an English boarding school with 763
pupils. The nurses' daily counts of boys confined to bed are a classic dataset
(BMJ 1978;1:587). Twindex treats R₀ as a model parameter and, for every prefix
of the outbreak, certifies two SIR explanations that both fit every count seen
so far. Each pair is searched for using only the counts available that day.
The counting-error allowance of $`3\sqrt{c} + 5`$ boys is a stated assumption.

| counts seen | two R₀ values certified to fit every count |
|---|---|
| 4 days (to 25 Jan) | 1.47 and 20 (20 is the prior's upper limit) |
| 6 days (to 27 Jan) | 3.19 and 6.10 |
| 10 days (to 31 Jan) | 3.23 and 4.70 |

Each row is a lower bound on the ambiguity, not the full range. The discovery
loop closes on real data. Using only the first five counts, R₀ = 2.52 and
R₀ = 20 both fit. Their certified curves for the next day are so far apart that
**any** count on 27 January, within a stated allowance, must rule out at least
one of them. That calculation uses no later data. The recorded count was 298,
and Twindex proves that it rules out both. Try it, and replay every certificate yourself, in the
[live demo](https://arnav-m10.github.io/Twindex/demo/)
([study](studies/flu_1978.py), [certificates](examples/study/flu_1978/)).

### More real data: COVID-19, HIV, pharmacokinetics, BioModels

| Data | Proved |
|---|---|
| Early COVID-19, California and New York (Bertozzi et al. 2020, via PEtab) | R0 near 1.5 **and** near 5 both fit the first days of cases, in both states |
| HIV-1 viral load (Perelson et al. 1996, via PEtab), ±0.35 log10 | infected-cell death rate 0.353/day **and** 1.005/day both fit |
| Same data, ±0.2 log10 | **no parameter in the box fits** |
| Oxygen demand (6 points), ±3.2 mg/L | rate 0.484 **and** 0.679 both fit, and **every fit lies in [0.481, 0.683]** |
| Theophylline, subject 3, ±1 mg/L | absorption 1.37/h **and** 4.37/h both fit, and **every fit lies in [1.36, 4.40]** |
| Lynx–hare pelts 1900–1920, ±10k | lynx death rate 0.61 **and** 1.50/yr both fit |
| Sphingolipid metabolism in zebrafish (Armistead et al. 2024, via PEtab), 2 σ | rate k00 = 0.0010 **and** 166.4 both fit |
| BIOMD0000000003 imported from SBML | VM1, VM3, Kc each across their whole box |

Every certificate was replayed by both independent checkers. For BOD at ±3.2
mg/L the proved twins reach the numerically estimated extremes to within 0.00013. PEtab
problems import with one command (`twindex import-petab`). The 20-year
lynx–hare twins use stored error envelopes, which follow the error where a log-norm bound
grows too fast. A separately developed validated integrator, TaylorModels.jl,
confirms all 130 certified parameter sets and rejects all 124 control parameters.
Details: [real data](https://arnav-m10.github.io/Twindex/real-data/).

### Models that cannot fit

A twin says that the data leave room. The opposite proof says that a model has
no room at all: every box of parameters is excluded, so nothing in the stated
ranges fits.

For the 1978 outbreak with a common bound of ±20 pupils on all 13 daily counts:

| Model | Free parameters | Smallest bound at which it could fit (numerical) | Boxes in the proof |
|---|---|---|---|
| SIR | 2 | 24.85 | 73 |
| SIR with a free number of first cases | 3 | 24.17 | 1,080 |
| SIR with saturated incidence | 3 | 24.85 | 360 |
| With a stage in bed | 3 | 23.86 | 1,598 |
| With a stage in bed and free first cases | 4 | 23.86 | 10,399 |

**None of the five fits.** The largest proof is about 0.4 GB compressed and
replays in 3.8 core-hours in the main checker and 28 in the second. At ±40 pupils
the SIR model does fit, and the same method pins its transmission rate from both
sides: twins at 1.6009 and 1.7744, and every fit inside [1.5999, 1.7753].

**Weighting the measurements makes sharp proofs short.** A proof cuts the parameter ranges into boxes and
refutes each box. Most methods refute a box by one measurement at a time; Twindex can also combine several,
with weights that vary over the box. Here is the flu model with a free number of first cases, and a proof that
no parameters keep every miss within 99.99% of the smallest possible one:

| Each box is refuted by | Boxes near the best fit | Boxes over the whole range |
|---|---:|---:|
| one measurement | 858 | 2,216 |
| several, with constant weights | 62 | 967 |
| several, with weights that vary over the box | **35** | **753** |

Near the best fit, in a region a tenth as wide in each parameter, it still takes 35 boxes at a precision 10,000 times
finer. Both checkers accept all six proofs. Near the best fit the weighted
proof takes about 22 minutes to find and check, against 93 with one measurement per box. Over the whole range one
measurement per box is faster (4.7 hours against 7.7), because most boxes lie far from the best fit and are easy. At a
precision of 1% or coarser it is often faster too.

For the two-parameter model, `twindex range` proves that every fit lies in [1.60077213, 1.77449732], with two
parameter sets that fit at 1.60077231 and 1.77449714, and it takes 50 boxes, the
same as for three digits; with one measurement per box our own search needs 97.
TaylorModels.jl, which shares no code with Twindex, confirms the same range ([its results](studies/results/external_sir_claims.json)).

<p align="center">
  <img src="docs/assets/sir_paving.png" alt="Left: the 1978 influenza counts with bounds of 40 pupils and the two certified SIR twins. Right: the certified paving of the parameter box; every white box is proved infeasible and the shaded band is kept" width="85%"><br>
  <sub><b>Both sides, proved.</b> Left: the two certified twins on the data. Right: every white box is proved to miss some count; only the shaded band of transmission rates survives.</sub>
</p>

On tumour volumes from 20 animals, with a published initial volume and error
model and nominal 95% bounds, the certificates settle all 40 cases of two growth
laws. The Gompertz law is infeasible for 3 animals and the logistic law for 6.
The size of one caliper error comes from the source's repeated readings:
its 0.21 is the spread of one reading minus the mean of two, so one reading has √2 times that.
The initial volume matters too: if it may vary tenfold either way, only one
animal stays infeasible for each law (numerical, not certified).
([flu study](studies/flu_models.py), [tumour study](studies/tumour_table.py))

<p align="center">
  <img src="docs/assets/tumour_growth.png" alt="For each of 20 animals: the certified range of the Gompertz and logistic growth parameters with the two certified twins inside it, or a cross where the law is proved infeasible; and the closest curves for one animal that neither law fits" width="80%"><br>
  <sub><b>Forty verdicts, forty certificates.</b> A bar is the certified range of fits with its two twins; a cross means the law is proved unable to fit that animal.</sub>
</p>

### Long horizons: 200 years of lynx and hares

Error bounds for oscillators usually grow with every cycle, because the errors
of the states are bounded one by one. A stored frame bounds them together
([Theorem 16](docs/THEORY.md#77-stored-frames-for-long-horizons)).

| Horizon | Decimal digits per coefficient | Proved error at most | Certificate (gzip) |
|---|---|---|---|
| 20 years | 12 | 7·10⁻⁷ | 46 kB |
| 40 years | 12 | 3·10⁻⁶ | 91 kB |
| 100 years | 14 | 2·10⁻⁶ | 296 kB |
| 200 years | 16 | 5·10⁻⁶ | 739 kB |

<p align="center">
  <img src="docs/assets/lynx_long_horizon.png" alt="Left: lynx pelt counts 1900 to 1920 with the two certified twins, which separate after the data end. Right: the proved error stays near one millionth of a thousand pelts out to 200 years" width="90%"><br>
  <sub><b>Same data, different futures.</b> Left: both twins fit all 21 years of counts, then drift apart. Right: the proved error of each solution stays more than a million times smaller than the measurement bound for 200 years.</sub>
</p>

Both checkers accept every row for both twins, and the 20-year twin certificate
rebuilt this way is 117 kB. There are no data after 1920, so the longer rows
certify the solutions, not a fit. Frames cover single parameter vectors so far,
not boxes ([study](studies/lynx_long_horizon.py)).

### Next to the standard 95% interval

<p align="center"><img src="docs/assets/profile_vs_twins.png" alt="95% profile-likelihood intervals and certified twins for ten real-data problems" width="80%"></p>

The two answers differ by design. The interval assumes independent Gaussian
errors; the certificate assumes only the bound, so it also covers calibration
bias, drift and correlated errors. In five of these ten problems a parameter
value that provably fits **every** measurement within its stated bound lies
outside the 95% profile-likelihood interval (σ = bound/2), and also
outside the joint 95% likelihood region; how many depends on how the bound is
turned into σ. In simulations where errors stay within the bound but drift with
amplitudes up to half the bound or more, the usual 95% interval contained the
true BOD rate in 24–61% of trials when the drift changes sign midway and 79–92%
when it starts at zero (a drift term restores coverage; on
theophylline drift does no harm). Under independent Gaussian errors, or with
the right error model, the interval is the sharper answer: the bounded-error
set is about twice as wide as the joint 95% likelihood region, and when the
bound is wrong it can exclude the truth silently. [Full comparison](https://arnav-m10.github.io/Twindex/vs-likelihood/).

### Certified identifiability: when the data *do* pin a parameter down

Twindex can also prove the positive direction. Take a Michaelis–Menten enzyme
assay, $`S' = -V_{max} S / (K_m + S)`$, with $`K_m = 1`$ known, substrate
$`S_0 = 10`$ well above $`K_m`$, four samples and noise $`10^{-2}`$. Over the
whole prior $`V_{max} \in [0, 2]`$, Twindex certifies

$$
\tfrac{1}{50} \;\le\; \mathrm{diam}\, \mathcal{C}_y(V_{max}) \;\le\; \tfrac{3}{128}.
$$

The lower bound comes from a twin pair. The upper bound comes from a 38-leaf
paving, which proves that every value of $`V_{max}`$ outside a band of width
$`3/128`$ is incompatible with the samples. That is certified identifiability, conditional on the stated $`K_m`$,
$`S_0`$ and noise ([study](studies/mm_localization.py), [proof](docs/ode-upper.md)).
Both certificates replay in the [live demo](https://arnav-m10.github.io/Twindex/demo/).

### Controlled studies on synthetic data

Five studies with known ground truth: twins in an SIR model, how sensors and
noise change the ambiguity of a PDE coefficient, two-sided bounds from oriented
pavings (101.69 ≤ diam ≤ 125.02 on a four-parameter prior), certified sensor
design and an identifiability phase diagram.

<details>
<summary><b>Show the five studies</b></summary>

<br>

#### Early-epidemic data cannot determine R₀ (synthetic)

<p align="center">
  <img src="docs/assets/sir_twins.png" alt="Two SIR parameter sets with R0 = 2.5 and about 1.72 both fit every infection measurement within the noise bound" width="90%">
</p>

In an SIR model the infected fraction $`I`$ is observed at $`t = 0.5, 1, \dots, 4`$
with noise $`\varepsilon = 10^{-3}`$. Twindex proves that both
$`(\beta, \gamma) = (0.5, 0.2)`$ and $`(0.72, 0.4178)`$ fit every measurement.
Their reproduction numbers are $`R_0 = 2.5`$ and $`\approx 1.72`$, so no method
can recover $`R_0`$ from these data. The 9 KB certificate
[`sir_pair.json`](examples/study/ode/sir_pair.json) replays with `twindex check`.
The same machinery certifies a two-compartment pharmacokinetic pair, a
FitzHugh–Nagumo neuron pair and a badly scaled reaction cascade, and it proves
an incompatible pharmacokinetic witness INVALID. See the
[ODE gallery](docs/ode-gallery.md).

#### 1-D coefficient inverse problem

<p align="center">
  <img src="docs/assets/results.png" alt="Certified ambiguity of theta_0 against sensor count and noise level" width="80%">
</p>

How much do more sensors and less noise buy? Certified lower bounds on the
ambiguity of $`\theta_0`$, for data generated at $`\bar\theta = (500, 500, 500, 500)`$
with prior $`[0, 1000]^4`$, rounded down ([full study](https://arnav-m10.github.io/Twindex/study/)):

| sensors | $`\varepsilon = 10^{-2}`$ | $`\varepsilon = 10^{-3}`$ | $`\varepsilon = 10^{-4}`$ | $`\varepsilon = 10^{-5}`$ |
|---:|---:|---:|---:|---:|
| 3  | 1000 | 1000 | 749 | 718 |
| 5  | 1000 | 1000 | 763 | 85 |
| 9  | 1000 | 1000 | 766 | 97 |
| 17 | 1000 | 1000 | 761 | 85 |

Even 17 sensors at noise $`10^{-3}`$ cannot narrow $`\theta_0`$ below its entire
prior range. These are certified lower bounds from a local search; they are
not optimal.

#### Certified two-sided bounds

With **oriented pavings** (THEORY Theorem 8), whose leaves are parallelotopes
aligned with the sensitivity directions of the data, Twindex pins the ambiguity
of $`\theta_0`$ for the cubic model on the full prior $`[0, 1000]^4`$ (17 sensors,
$`\varepsilon = 10^{-5}`$):

```math
101.69308 \;\le\; \mathrm{diam}_0\, \mathcal{C}_y \;\le\; 125.01258
```

The lower bound comes from a certified twin pair; the upper bound from a 1,024-leaf
oriented paving that proves everything else incompatible. Axis-aligned boxes
reached only 718.75 here. Both certificates replay VALID on the identical problem.

#### Certified sensor design

Two-sided bounds can rank experiments with a proof. With nine sensors at
$`\varepsilon = 10^{-5}`$, three layouts give pairwise disjoint certified intervals:

| layout | certified $`\theta_0`$ diameter |
|---|---|
| equispaced | $`109.51 \le D \le 204.47`$ |
| clustered near the boundary | $`667.10 \le D \le 804.86`$ |
| clustered at the centre | $`883.67 \le D \le 1000`$ |

So equispaced < boundary-clustered < centre-clustered is **proved** for these
instances, not just observed. For a linear coefficient the diameter is pinned to
within 0.6% ($`54.2907 \le D \le 54.5960`$); for a quadratic one to within 12%
($`26.30 \le D \le 29.46`$).

#### An identifiability phase diagram

<p align="center">
  <img src="docs/assets/phase_diagram.png" alt="Certified bounds on the theta_0 diameter against noise for coefficient degrees 0 to 3" width="85%">
</p>

For a constant coefficient ($`d = 0`$) Twindex certifies **identifiability**: lower
and upper bounds nearly coincide (for example $`0.0553 \le D \le 0.0763`$ at
$`\varepsilon = 10^{-6}`$) and shrink linearly with the noise. Each additional
degree of freedom in the coefficient raises the certified ambiguity by orders of
magnitude ([details](https://arnav-m10.github.io/Twindex/phase_diagram/)).

</details>

## How it works

1. **Search** (untrusted, floating point). A Chebyshev–Newton solver (PDEs) or
   a high-order Runge–Kutta integrator (ODEs), guided by a numerical audit,
   proposes twins. Each solution is rounded to an exact rational polynomial that
   matches the boundary or initial values exactly.
2. **Bound** (trusted, exact). Residuals, and for ODEs logarithmic norms, are
   bounded from Bernstein coefficients with exact de Casteljau subdivision.
3. **Transfer.** A barrier theorem (PDEs) or a tube theorem (ODEs) moves the
   bound from the candidate to the true solution. Harder ODE problems store the
   error bound itself (an envelope) or the coordinates in which it stays small
   (a frame), and the checker tests that instead.
4. **Decide.** With $`e_i`$ the transferred error bound at sensor $`i`$,
   $`\lvert \mathrm{obs}_i(p) - y_i \rvert + e_i \le \varepsilon`$ proves
   compatibility, and $`\lvert \mathrm{obs}_i(p) - y_i \rvert - e_i > \varepsilon`$
   proves incompatibility.

## Documentation

| | |
|---|---|
| [Getting started](https://arnav-m10.github.io/Twindex/getting-started/) | install, check, search |
| [Tutorial](https://arnav-m10.github.io/Twindex/tutorial/) | certify your own twins in five minutes |
| [ODE systems](https://arnav-m10.github.io/Twindex/ode/) | your ODE model and data in one command |
| [Use it on your own model](https://arnav-m10.github.io/Twindex/workflows/) | PEtab, SBML or equations in; choosing a noise bound; reading and sharing results |
| [Real data](https://arnav-m10.github.io/Twindex/real-data/) | COVID-19, HIV, BOD, theophylline, lynx–hare and BioModels, each certificate replayed by two checkers |
| [ODE gallery](https://arnav-m10.github.io/Twindex/ode-gallery/) | twins pictures for Michaelis–Menten, predator–prey, PK, enzyme, SIR; more certified pairs |
| [Evidence reports](https://arnav-m10.github.io/Twindex/report/) | shareable Markdown and figures |
| [Audit](https://arnav-m10.github.io/Twindex/audit/) | your data, your model, a certified answer |
| [Any model](https://arnav-m10.github.io/Twindex/general/) | numerical audits of arbitrary simulators |
| [Two dimensions](https://arnav-m10.github.io/Twindex/two-dimensions/) | certified twins for 2-D elliptic problems |
| [Time-dependent](https://arnav-m10.github.io/Twindex/time-dependent/) | certified twins for the heat equation |
| [Theory](docs/THEORY.md) | complete proofs of every step |
| [Certificate format](docs/DESIGN.md) | JSON schema and verdict rules |
| [Architecture and trust boundary](docs/architecture.md) | exactly which code can say VALID, and why |
| [Known limitations](docs/known-limitations.md) | what Twindex does not do or claim |
| [API reference](https://arnav-m10.github.io/Twindex/api/) | every public function |

## Scope

* Exact certificates cover polynomial ODE systems, 1-D steady problems, 2-D
  elliptic problems on the unit square and the 1-D heat equation. The PDE
  barrier argument needs $`q \ge 0`$ and a nondecreasing $`f`$. ODE right-hand
  sides may be any elementary expression in the supported grammar; logarithms,
  square roots and non-integer powers are not supported yet. Boxes and pavings
  cover 1-D problems and polynomial or lifted ODEs. Other models get numerical audits,
  not proofs.
* ODE certificates are proved on a finite horizon. Moderately stiff systems
  certify with graded meshes; classical Robertson kinetics and long Van der Pol
  horizons stay INCONCLUSIVE ([stiff benchmark](https://arnav-m10.github.io/Twindex/stiff/)).
  Two-sided ODE enclosures have been certified for up to three parameters, and
  proofs that nothing fits for up to four; the cost grows quickly with the
  number of parameters and as the bound nears the smallest feasible one. Frames
  for long horizons apply to single parameter vectors and polynomial models.
* Bounded (worst-case) noise, not a statistical model. A certificate speaks
  about the data $`y`$ it declares.
* The search is a heuristic. A VALID result is a proof; failing to find twins
  proves nothing.

## Related work

Twindex is a **certifying implementation of bounded-error (set-membership)
parameter analysis**, and its mathematics is not new. Set inversion and
guaranteed parameter estimation with validated ODE enclosures (Jaulin & Walter
1993; Raïssi, Ramdani & Candau 2004; Johnson & Tucker 2008; Kieffer & Walter
2011; Paulen, Villanueva & Chachuat 2016) already compute inner and outer
approximations of the parameters consistent with bounded-noise data, and
*set-membership identifiability* has a formal definition (Jauberthie,
Travé-Massuyès & Verdière 2016). Polynomial recasting of elementary ODEs goes
back to Savageau & Voit (1987). Structural tools (SIAN,
StructuralIdentifiability.jl, STRIKE-GOLDD) answer a different question:
identifiability from perfect, noise-free data. Profile likelihood (Raue et al.
2009; Simpson & Maclaren 2023) is the statistical counterpart, without rigorous
guarantees.

What Twindex adds is how results are delivered and checked: each claim is a
self-contained exact-rational certificate, re-verified by a small trusted
checker and by an independent second checker, without trusting the solver that
produced it. Twin certificates give lower bounds on the compatible range of a
parameter or of a derived quantity such as R₀ = β/γ; pavings give upper bounds.
We know of no earlier tool that issues independently checkable certificates for
bounded-error inverse problems. Certificate checking for *forward* ODE
reachability has appeared recently (Qian & Platzer 2026, with a Lean 4 checker),
and Twindex's checkers are not formally verified. Full references:
[THEORY §9](docs/THEORY.md#9-related-work).

## Contributing

Contributions are welcome; start with [CONTRIBUTING.md](CONTRIBUTING.md) and the
[design contract](docs/DESIGN.md). A soundness bug (VALID for a false claim) is
treated as a security issue; please report it privately ([SECURITY.md](SECURITY.md)).

## Citing Twindex

```bibtex
@software{twindex,
  author  = {Mittal, Arnav},
  title   = {Twindex: exact, replayable certificates of parameter ambiguity for ODE and PDE inverse problems},
  year    = {2026},
  url     = {https://github.com/Arnav-M10/Twindex}
}
```

## License

[MIT](LICENSE). Built by Arnav Mittal.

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
  <a href="https://colab.research.google.com/github/Arnav-M10/Twindex/blob/main/notebooks/pinn_twin.ipynb"><img alt="Open In Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
</p>

<p align="center">
  <b>Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.</b><br>
  <a href="https://arnav-m10.github.io/Twindex/">Documentation</a> ·
  <a href="https://arnav-m10.github.io/Twindex/tutorial/">Tutorial</a> ·
  <a href="https://arnav-m10.github.io/Twindex/audit/">Audit your data</a> ·
  <a href="docs/THEORY.md">Theory</a> ·
  <a href="examples/">Examples</a>
</p>

---

<p align="center">
  <img src="docs/assets/hero.png" alt="Two very different coefficients q(x) give solutions that both fit the same sensor measurements within the noise" width="100%">
</p>

Least squares, Bayesian inference and physics-informed neural networks will
always *return* a parameter. On their own, they do not hand you an independently
checkable proof of whether a **very different** parameter fits your measurements
just as well. Twindex finds such *twins* and proves it: it writes an exact
certificate that a small checker, standard-library Python with no floating
point, replays and verifies.

> [!IMPORTANT]
> The figure above is a real certificate (`examples/theta500_pair.json`). Two
> coefficient fields that differ by up to 1000 produce solutions that **both fit the
> same measurements** at all five sensors within the noise level $`\varepsilon = 10^{-3}`$. Therefore **no
> method** can recover $`\theta_0`$ from those data with worst-case error below 500.
> Anyone can re-check the claim with `twindex check`.

**Contents:**
[Why Twindex](#why-twindex) ·
[What it certifies](#what-twindex-certifies) ·
[Why you can trust a VALID](#why-you-can-trust-a-valid) ·
[Installation](#installation) ·
[Quick start](#quick-start) ·
[Features](#features) ·
[Results](#results) ·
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
| **Twindex** | **certified twins** $`\theta, \theta'`$ | **worst case, under bounded noise** | **yes** |

Twindex complements estimators rather than replacing them: run your solver, then
ask Twindex whether a very different answer fits the data just as well.

### Two tiers: any model, and certified backends

| tier | models | evidence |
|---|---|---|
| **Audit any model** | any Python callable: an ODE, FEM, finite differences, a surrogate | sensitivity, rank and numerical twins via [`audit_model`](docs/general.md), labeled **numerical evidence, not a proof** |
| **Certify** | polynomial ODE systems (epidemics, pharmacokinetics, chemical kinetics, ecology, neuron models); 1-D steady BVPs; 2-D elliptic on the unit square; 1-D heat equation | exact rational certificates that anyone can replay |

`certify_audit` connects the two tiers. It takes the twins found by a numerical
audit, replays them against an exact problem you declare, and records separately
whatever the checker proves. A numerical report is never upgraded silently.

## What Twindex certifies

Twindex works with the boundary value problem

$$
-u''(x) + q(x;\theta)\, f\big(u(x)\big) = g(x), \qquad x \in (0,1), \qquad u(0)=\alpha,\quad u(1)=\beta,
$$

$$
q(x;\theta) = \sum_{j=0}^{d} \theta_j \binom{d}{j} x^j (1-x)^{d-j}, \qquad
f(u) = \sum_{m \text{ odd}} a_m u^m \quad (a_m \ge 0), \qquad \theta \in \Theta \subseteq [0,\infty)^{d+1}.
$$

Here $`g`$ is any polynomial, and the coefficient degree $`d`$, the nonlinearity
and the boundary values are yours to choose. Given sensors $`x_i`$, measurements
$`y_i`$ and a noise bound $`\varepsilon`$, the **data-compatible set** is

$$
\mathcal{C}_y = \Big\lbrace\, \theta \in \Theta \;:\; \max_i \big\vert u_\theta(x_i) - y_i \big\vert \le \varepsilon \,\Big\rbrace.
$$

| certificate | proves |
|---|---|
| `witness` | one parameter $`\theta \in \mathcal{C}_y`$ |
| `pair` | twins $`\theta, \theta' \in \mathcal{C}_y`$, so every estimator $`T`$ satisfies $`\sup_{\vartheta \in \mathcal{C}_y} \lvert T(y) - \vartheta_k \rvert \ge \tfrac12 \lvert \theta_k - \theta'_k \rvert`$ |
| `box` | a whole box of parameters lies inside $`\mathcal{C}_y`$, or misses it entirely |
| `paving` | a covering of $`\Theta`$ with certified two-sided bounds $`L \le \mathrm{diam}_k \mathcal{C}_y \le U`$ |

The same witness and pair certificates exist for two further problems:

$$
-\Delta u + q(x,y;\theta)\, f(u) = g \ \text{ on } (0,1)^2,
\qquad
u_t - u_{xx} + q(x;\theta)\, f(u) = g \ \text{ on } (0,1)\times(0,1],
$$

each with exact boundary (and initial) data. Their proofs are Theorems 9 and 10 in [THEORY](docs/THEORY.md).

## Why you can trust a VALID

Every verdict follows from one theorem, proved in [docs/THEORY.md](docs/THEORY.md).
If a polynomial $`p`$ matches the boundary values exactly and its residual is
bounded,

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

$$
-e'' + c\,e = -r, \qquad c = q\,H(u_\theta, p) \ge 0, \qquad e(0) = e(1) = 0.
$$

The barrier $`b(x) = \rho\,x(1-x)/2`$ satisfies $`-b'' + c\,b \ge \rho \ge \lvert r \rvert`$, so
$`w_\pm = b \mp e`$ satisfy $`-w_\pm'' + c\,w_\pm \ge 0`$ with zero boundary values.
A one-dimensional maximum principle gives $`w_\pm \ge 0`$, that is, $`\lvert e \rvert \le b`$.

</details>

There is no convergence assumption and no floating point. $`\rho`$ is computed
from Bernstein coefficients with exact rational subdivision, and every sensor
inequality is decided in exact arithmetic. The checker, about 2,500 lines of
standard-library Python and type-checked with `mypy --strict`, gives one of
three verdicts:

* **VALID**: the claim is proved;
* **INVALID**: the certificate is malformed or its claim is false;
* **INCONCLUSIVE**: nothing was proved either way.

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
$ pip install twindex              # exact checker + CLI, zero dependencies
$ pip install "twindex[search]"    # + numerical search, audits and fitting (numpy)
$ pip install "twindex[report]"    # + Markdown and PNG evidence reports
```

Twindex requires **Python 3.10 or newer**. If `pip install twindex` reports
"from versions: none", your `pip` belongs to an older Python. Use a newer one,
for example `python3.11 -m venv .venv && .venv/bin/pip install twindex`.

## Quick start

**Replay a certificate.**

```console
$ twindex example theta500_pair > pair.json
$ twindex check pair.json
pair.json: VALID: both witnesses are data-compatible; D_Q(y) >= 1000, so every estimator of theta_0 has worst-case error >= 500 on these data
```

**Share an evidence report.**

```console
$ twindex report pair.json --output evidence/
```

The [report](docs/report.md) includes fresh exact replay, assumptions, prior,
target, observations, a PNG and the certified lower bound. It explicitly states
that no upper bound is claimed. Reports support 1-D, 2-D, heat and ODE pairs.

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
  `twindex check`. Floats are rejected everywhere, even inside JSON.
* **Your model.** Bernstein coefficients of any degree, polynomial sources,
  odd-power nonlinearities $`f(u) = \sum_m a_m u^m`$, and inhomogeneous boundary
  values.
* **Any forward model.** `audit_model` and `twindex audit-model module:function`
  run numerical identifiability audits on arbitrary simulators.
* **Beyond 1-D.** Certified twins for 2-D elliptic and time-dependent (heat)
  problems.
* **Audits.** `twindex audit` turns measurements, a noise level and a prior into
  a certified statement about how well a parameter can be recovered.
* **Bring your own solver.** `twindex.fit` turns any callable (a PINN, scipy,
  FEM) into an exact candidate.
* **Two-sided bounds.** SIVIA-style pavings, with affine candidate families that
  certify whole parameter boxes at once.
* **Honest by construction.** The search is a heuristic; the checker is the
  judge. INCONCLUSIVE is never reported as a disproof.

## Results

### Early-epidemic data cannot determine R₀ (certified)

<p align="center">
  <img src="docs/assets/sir_twins.png" alt="Two SIR parameter sets with R0 = 2.5 and about 1.72 both fit every infection measurement within the noise bound" width="90%">
</p>

In an SIR model the infected fraction $`I`$ is observed at $`t = 0.5, 1, \dots, 4`$
with noise $`\varepsilon = 10^{-3}`$. Twindex proves that both
$`(\beta, \gamma) = (0.5, 0.2)`$ and $`(0.72, 0.4178)`$ fit every measurement.
Their reproduction numbers are $`R_0 = 2.5`$ and $`\approx 1.72`$, so no method
can recover $`R_0`$ from these data. The 9 KB certificate
[`sir_pair.json`](examples/study/ode/sir_pair.json) replays with `twindex check`.
The same machinery certifies pharmacokinetic, FitzHugh–Nagumo and badly
scaled models; see the [ODE gallery](docs/ode-gallery.md).

### 1-D coefficient inverse problem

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

### Certified two-sided bounds

With **oriented pavings** (THEORY Theorem 8), whose leaves are parallelotopes
aligned with the sensitivity directions of the data, Twindex pins the ambiguity
of $`\theta_0`$ for the cubic model on the full prior $`[0, 1000]^4`$ (17 sensors,
$`\varepsilon = 10^{-5}`$):

$$
101.69308 \;\le\; \mathrm{diam}_0\, \mathcal{C}_y \;\le\; 125.01258
$$

The lower bound comes from a certified twin pair; the upper bound from a 1,024-leaf
oriented paving that proves everything else incompatible. Axis-aligned boxes
reached only 718.75 here. Both certificates replay VALID on the identical problem.

### Certified sensor design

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

### An identifiability phase diagram

<p align="center">
  <img src="docs/assets/phase_diagram.png" alt="Certified bounds on the theta_0 diameter against noise for coefficient degrees 0 to 3" width="85%">
</p>

For a constant coefficient ($`d = 0`$) Twindex certifies **identifiability**: lower
and upper bounds nearly coincide (for example $`0.0553 \le D \le 0.0763`$ at
$`\varepsilon = 10^{-6}`$) and shrink linearly with the noise. Each additional
degree of freedom in the coefficient raises the certified ambiguity by orders of
magnitude ([details](https://arnav-m10.github.io/Twindex/phase_diagram/)).

## How it works

1. **Search** (untrusted, floating point). A Chebyshev–Newton solver and a
   local search propose twins. Each solution is rounded to an exact rational
   polynomial that matches the boundary values exactly.
2. **Bound** (trusted, exact). The residual $`\rho`$ is bounded from Bernstein
   coefficients with exact de Casteljau subdivision.
3. **Transfer.** The barrier theorem moves the bound from the candidate to the
   true PDE solution.
4. **Decide.** At each sensor,
   $`\lvert p(x_i) - y_i \rvert + \rho\, x_i(1-x_i)/2 \le \varepsilon`$ proves
   compatibility, and $`\lvert p(x_i) - y_i \rvert - \rho\, x_i(1-x_i)/2 > \varepsilon`$
   proves incompatibility.

## Documentation

| | |
|---|---|
| [Getting started](https://arnav-m10.github.io/Twindex/getting-started/) | install, check, search |
| [Tutorial](https://arnav-m10.github.io/Twindex/tutorial/) | certify your own twins in five minutes |
| [Audit](https://arnav-m10.github.io/Twindex/audit/) | your data, your model, a certified answer |
| [Any model](https://arnav-m10.github.io/Twindex/general/) | numerical audits of arbitrary simulators |
| [ODE systems](https://arnav-m10.github.io/Twindex/ode/) | certified twins for polynomial ODE models |
| [Two dimensions](https://arnav-m10.github.io/Twindex/two-dimensions/) | certified twins for 2-D elliptic problems |
| [Time-dependent](https://arnav-m10.github.io/Twindex/time-dependent/) | certified twins for the heat equation |
| [Theory](docs/THEORY.md) | complete proofs of every step |
| [Certificate format](docs/DESIGN.md) | JSON schema and verdict rules |
| [API reference](https://arnav-m10.github.io/Twindex/api/) | every public function |

## Scope

* Exact certificates cover polynomial ODE systems, 1-D steady problems, 2-D
  elliptic problems on the unit square and the 1-D heat equation, all with a monotone nonlinearity. The barrier
  argument needs $`q \ge 0`$ and a nondecreasing $`f`$. Boxes and pavings are 1-D
  only. Other models get numerical audits, not proofs.
* Bounded (worst-case) noise, not a statistical model. A certificate speaks
  about the data $`y`$ it declares.
* The search is a heuristic. A VALID result is a proof; failing to find twins
  proves nothing.

## Related work

Twindex combines known ideas: optimal recovery (Micchelli–Rivlin; Foucart–Liao),
state and parameter estimation for parametric PDEs (Cohen, Dahmen, Mula,
Nichols), set inversion by interval analysis (Jaulin–Walter), certified
reduced-basis possibility regions (Patera and coauthors), and maximum-principle
a posteriori bounds (Nochetto et al.). What it adds is an exact, independently
replayable checker. See [THEORY §9](docs/THEORY.md#9-related-work).

## Contributing

Contributions are welcome; start with [CONTRIBUTING.md](CONTRIBUTING.md) and the
[design contract](docs/DESIGN.md). A soundness bug (VALID for a false claim) is
treated as a security issue; please report it privately ([SECURITY.md](SECURITY.md)).

## Citing Twindex

```bibtex
@software{twindex,
  author  = {Mittal, Arnav},
  title   = {Twindex: exact, replayable certificates of data-compatible ambiguity for a PDE inverse problem},
  year    = {2026},
  url     = {https://github.com/Arnav-M10/Twindex}
}
```

## License

[MIT](LICENSE). Built by Arnav Mittal with Claude Code and Codex.

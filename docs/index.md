<p align="center">
  <img src="assets/logo-light.svg#only-light" alt="Twindex" width="560">
  <img src="assets/logo-dark.svg#only-dark" alt="Twindex" width="560">
</p>

**Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.**

![Two very different coefficients give the same measurements](assets/hero.png)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Arnav-M10/Twindex/blob/main/notebooks/pinn_twin.ipynb)
**[Live demo: could anyone have known R₀ in 1978?](demo/)** Real outbreak
data, certified twins, and a "check this proof" button that runs the exact
checker in your browser.

**Does your PINN have a twin?** Train a small PINN, then let Twindex prove that
a very different parameter fits the same data. Runs in seconds.

**Twindex** produces exact, replayable proofs about what noisy measurements can
and cannot tell you about a model's parameters, for ODE models and for PDEs in
one and two dimensions and in time. It proves three kinds of statement: two very
different parameter sets both fit; every fit lies in a narrow range; or no
parameter of the model fits at all.

## Proved on real data

Each line is a certificate replayed by two independent checkers.

| Data | Proved |
|---|---|
| 1978 school influenza, first five days | R₀ = 2.52 **and** R₀ = 20 both fit every count |
| The same outbreak, all 13 days, ±20 pupils | **none of five epidemic models fits**, with two to four free parameters |
| Tumour volumes of 20 animals | the Gompertz law **cannot fit 3** of them, the logistic law **6** |
| Theophylline in one patient, ±1 mg/L | absorption rates 1.37 and 4.37 per hour both fit, and **every fit lies in [1.36, 4.40]** |
| Lynx and hare pelts, 1900–1920 | lynx death rates 0.61 **and** 1.50 per year both fit; both solutions certified for **200 years** |

A separate validated integrator (TaylorModels.jl) confirms all 110 parameter sets and
rejects all 104 control parameters. Details and assumptions: [Real data](real-data.md).

![The 1978 influenza counts with two certified twins, and the certified paving of the parameter box](assets/sir_paving.png)

*Both sides, proved. Left: two certified twins on the 1978 influenza counts
(±40 pupils). Right: every white box is proved to miss some count; only the
shaded band of transmission rates survives.*

## How it works in one paragraph

It searches for *twins*: two different parameter vectors whose **true**
solutions both fit the same noisy data. Each finding is written as a
certificate that a small exact checker replays using only the Python standard
library and rational arithmetic. A VALID pair certificate proves that **no
estimator** (least squares, Bayesian inference, a physics-informed neural
network, anything) can recover the parameter from those data with worst-case
error below half the certified gap.

```console
$ pip install twindex
$ twindex example theta500_pair > pair.json
$ twindex check pair.json
pair.json: VALID: both witnesses are data-compatible; D_Q(y) >= 1000, so every estimator of theta_0 has worst-case error >= 500 on these data
```

## What it covers

| problem | example applications | evidence |
|---|---|---|
| ODE systems (polynomial, rational, exp, sin, cos) | epidemics (SIR/SEIR), pharmacokinetics, chemical kinetics, ecology, neuron models | exact certificates: twins, two-sided ranges, proofs that nothing fits ([ODE systems](ode.md), [upper bounds](ode-upper.md)) |
| 1-D boundary value problems | coefficient inverse problems, sensor design | exact certificates, including two-sided bounds |
| 2-D elliptic, heat equation | steady and time-dependent diffusion–reaction | exact certificates ([2-D](two-dimensions.md), [heat](time-dependent.md)) |
| any Python simulator | FEM, finite differences, surrogates | numerical audit, labelled as such ([any model](general.md)) |

**Models that cannot fit.** On tumour volumes from 20 animals, the certificates
settle all 40 cases of two growth laws: a bar is the certified range of fits
with its two twins, and a cross means the law is proved unable to fit that animal.

![Certified ranges and proved misfits of two growth laws on 20 tumours](assets/tumour_growth.png)

**Long horizons.** Both lynx–hare twins fit all 21 years of counts and then
drift apart. Stored frames keep the proved error of each solution more than a
million times smaller than the measurement bound for 200 years
([how](ode-upper.md), [Theorem 16](THEORY.md)).

![Lynx-hare twins on the data and the proved error to 200 years](assets/lynx_long_horizon.png)

## Why trust it?

* **No floating point in the checker.** Every number is an exact `Fraction`;
  floats are rejected at every entry point, including JSON decoding.
* **A small trusted core.** About 6,700 lines of standard-library Python. The
  solver and search may use floats freely, because they only *propose*
  certificates.
* **Every step is proved.** Barrier theorems (PDEs) and a tube theorem (ODEs)
  turn a rigorously bounded residual into a pointwise error bound on the true
  solution, with no convergence assumptions. Harder problems store the error
  bound itself, and for rational models that test is complete: every parameter
  that a measurement strictly refutes can be excluded. See [Theory](THEORY.md).
* **Two checkers.** A separately written reference checker replays every
  shipped 1-D and ODE certificate.
* **Three honest verdicts.** VALID (proved), INVALID (malformed or disproved),
  INCONCLUSIVE (not decided). A failed sufficient condition is never reported
  as a disproof.

## Where to go next

* [Real data](real-data.md): influenza, COVID-19, HIV, tumours, pharmacokinetics, lynx and hares.
* [Getting started](getting-started.md): install, check certificates, run a search.
* [Tutorial](tutorial.md): certify your own twins in five minutes.
* [ODE systems](ode.md): your ODE model and data in one command.
* [Prove the range of a parameter](range.md): between which values must it lie?
* [Prove the best possible fit](best-fit.md): how well can your model fit at all?
* [Evidence reports](report.md): shareable Markdown and figures.
* [Audit your data](audit.md): your measurements, your model, a certified answer.
* [Examples](examples.md): the bundled certificates and what each one proves.
* [Theory](THEORY.md): complete proofs.
* [Certificate format and design](DESIGN.md): the JSON schema and verdict rules.
* [API reference](api.md).

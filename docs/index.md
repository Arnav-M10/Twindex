<p align="center">
  <img src="assets/logo-light.svg#only-light" alt="Twindex" width="560">
  <img src="assets/logo-dark.svg#only-dark" alt="Twindex" width="560">
</p>

**Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.**

![Two very different coefficients give the same measurements](assets/hero.png)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Arnav-M10/Twindex/blob/main/notebooks/pinn_twin.ipynb)
**Does your PINN have a twin?** Train a small PINN, then let Twindex prove that
a very different parameter fits the same data. Runs in seconds.

**Twindex** produces exact, replayable proofs that noisy measurements of a PDE
solution cannot tell two parameter sets apart.

It searches for *twins*: two different parameter vectors whose **true** PDE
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

## Why trust it?

* **No floating point in the checker.** Every number is an exact `Fraction`;
  floats are rejected at every entry point, including JSON decoding.
* **A small trusted core.** About 2,000 lines of standard-library Python. The
  solver and search may use floats freely, because they only *propose*
  certificates.
* **Every step is proved.** The barrier theorem turns a rigorously bounded
  residual into a pointwise error bound on the true solution, with no
  convergence assumptions. See [Theory](THEORY.md).
* **Three honest verdicts.** VALID (proved), INVALID (malformed or disproved),
  INCONCLUSIVE (not decided). A failed sufficient condition is never reported
  as a disproof.

## Where to go next

* [Getting started](getting-started.md): install, check certificates, run a search.
* [Tutorial](tutorial.md): certify your own twins in five minutes.
* [Audit your data](audit.md): your measurements, your model, a certified answer.
* [Examples](examples.md): the bundled certificates and what each one proves.
* [Theory](THEORY.md): complete proofs.
* [Certificate format and design](DESIGN.md): the JSON schema and verdict rules.
* [API reference](api.md).

<p align="center">
  <img alt="Twindex" src="https://raw.githubusercontent.com/Arnav-M10/Twindex/main/docs/assets/logo-light.svg" width="480">
</p>

**Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.**

[Live demo](https://arnav-m10.github.io/Twindex/demo/) ·
[Documentation](https://arnav-m10.github.io/Twindex/) ·
[Real-data results](https://arnav-m10.github.io/Twindex/real-data/) ·
[Theory](https://arnav-m10.github.io/Twindex/THEORY/) ·
[Source](https://github.com/Arnav-M10/Twindex)

Least squares, Bayesian inference and physics-informed neural networks always
*return* a parameter. They do not hand you a proof of whether a very different
parameter fits your measurements just as well. Twindex does. It writes an exact
certificate, plain JSON in rational arithmetic, that a small checker replays
using only the Python standard library and no floating point.

It proves three kinds of statement about bounded-noise data:

* **Twins.** Two very different parameter sets both fit every measurement, so no
  method can recover the parameter with worst-case error below half their gap.
* **Ranges.** Every parameter that fits lies in a stated interval.
* **Misfits.** No parameter of the model fits the data at all.

## Try it

```console
$ pip install "twindex[ode]"
$ twindex template sir
$ twindex ode sir/model.json sir/data.csv --eps 1/100 --target R0 --output sir/out
VALID: proved that these data cannot pin down R0.
  These two parameter sets both fit every measurement within +-1/100:
    R0 = 1, gamma = 0.1
    R0 = 3, gamma = 0.1
  So any method that estimates R0 from these data can be off by at least 2 / 2 = 1 in the worst case (exact gap 2).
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

[Python guide](https://arnav-m10.github.io/Twindex/python/)

Prove between which values a parameter must lie, here on the real 1978 school influenza counts with
errors of up to 40 pupils:

```console
$ twindex template flu
$ twindex range flu/model.json flu/data.csv --eps 40 --target beta
PROVED: if the model explains these data, beta is at least 1.60068 and at most 1.77459.
PROVED: the range cannot be narrower than 1.60086 to 1.77441 (rounded). Both of these fit:
  beta = 1.60086, gamma = 0.418241
  beta = 1.77441, gamma = 0.451771
```

[Guide to ranges](https://arnav-m10.github.io/Twindex/range/)

Prove how well a model can fit at best, here on the real 1978 school influenza counts:

```console
$ twindex template flu
$ twindex best-fit flu/model.json flu/data.csv
PROVED: whatever the parameters in the box, the model misses some measurement by more than 24.835.
PROVED: some parameters keep every measurement within 24.861: beta = 1.68127, gamma = 0.452425 (rounded; exact in the file).
```

An optimiser reports the best fit it found. This proves that none better exists in the ranges
you give, and `--versus` proves which of two models can fit better.

`twindex template` lists nine ready-made models. For your own, write the model
as JSON and the data as a CSV: see
[Your ODE model](https://arnav-m10.github.io/Twindex/ode/).

## Proved on real data

Each line is a certificate replayed by two independent checkers.

| Data | Proved |
|---|---|
| 1978 school influenza, first five days | R0 = 2.52 **and** R0 = 20 both fit every count |
| The same outbreak, all 13 days, ±20 pupils | **none of five epidemic models fits**, with two to four free parameters |
| Tumour volumes of 20 animals | the Gompertz law **cannot fit 3** of them, the logistic law **6** |
| Theophylline in one patient, ±1 mg/L | absorption rates 1.37 and 4.37 per hour both fit, and **every fit lies in [1.36, 4.40]** |
| HIV-1 viral load, ±0.2 log10 | **no parameter in the box fits** |
| Early COVID-19, California and New York | R0 near 1.5 **and** near 5 both fit the first days of cases |
| Lynx and hare pelts, 1900–1920 | lynx death rates 0.61 **and** 1.50 per year both fit; both solutions certified for **200 years** |

A separate validated integrator (TaylorModels.jl) confirms all 130 parameter sets and
rejects all 124 control parameters.

<p align="center">
  <img alt="Left: the 1978 influenza counts with two certified twins. Right: the certified paving of the parameter box; every white box is proved infeasible" src="https://raw.githubusercontent.com/Arnav-M10/Twindex/main/docs/assets/sir_paving.png" width="85%">
</p>

*Both sides, proved. Left: two certified twins on the 1978 influenza counts
(±40 pupils). Right: every white box is proved to miss some count; only the
shaded band of transmission rates survives.*

## Short proofs of sharp claims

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

## What it covers

| Problem | Equation | Certificates |
|---|---|---|
| ODE systems | `u' = F(t, u; theta)`, with `F` built from `+ - * /`, powers, `exp`, `sin`, `cos` | twins, ranges, misfits |
| 1-D boundary value problem | `-u'' + q(x; theta) f(u) = g` on (0, 1) | twins, ranges, misfits |
| 2-D elliptic | `-Laplace(u) + q(x, y; theta) f(u) = g` on the unit square | twins |
| Heat equation | `u_t - u_xx + q(x; theta) f(u) = g` | twins |
| Any Python simulator | FEM, finite differences, surrogates | a numerical audit, labelled as evidence and never as proof |

## Why you can trust a VALID

* **No floating point in the checker.** Every number is an exact fraction, and
  floats are rejected at every entry point, including inside JSON.
* **A small trusted core.** About 6,700 lines of standard-library Python,
  type-checked with `mypy --strict`. The search may use floats freely, because
  it only proposes certificates.
* **Two checkers.** A separately written reference checker, which imports
  nothing from Twindex, replays the 1-D and ODE certificates.
* **Every step is proved.** The theorems and their complete proofs are in the
  [theory document](https://arnav-m10.github.io/Twindex/THEORY/).
* **Tested as a verifier.** 91 adversarial certificates, mutation testing and
  resource budgets on every input.
* **Three verdicts.** VALID (proved), INVALID (malformed or false),
  INCONCLUSIVE (nothing proved). A failed test is never reported as a disproof.

## Install

```console
$ pip install "twindex[ode]"       # ODE workflow: fit, find twins, certify, report (most users)
$ pip install twindex              # exact checker and CLI only, zero dependencies
$ pip install "twindex[search]"    # + numerical search, audits and fitting (numpy)
$ pip install "twindex[general]"   # + any-model audits (numpy, scipy)
$ pip install "twindex[report]"    # + Markdown and PNG evidence reports
```

Python 3.10 or newer.

## Also in the box

* `twindex ode` and `identify_ode`: a model file and a CSV in, a certificate and
  a report out. PEtab problems import with `twindex import-petab`.
* `twindex ode-sivia`: certified ranges, and proofs that nothing fits.
* `twindex report`: a shareable Markdown report and figure around a fresh replay.
* `twindex.fit`: check any callable (a PINN, scipy, FEM) as an exact candidate.
* `audit_model` and `certify_audit`: numerical audits of any simulator, with
  certified replay where an exact model exists.
* Derived targets such as R0 = beta/gamma, and a ranking of measurement times
  that would separate a certified twin pair.
* Stored frames for long horizons: the proved error of an oscillating solution
  stays small for hundreds of cycles.

## Scope

Bounded (worst-case) noise, not a statistical model. A twin pair is a lower
bound on the ambiguity; failing to find twins proves nothing. Ranges and misfit
proofs have been certified for up to three and four parameters. Stiff systems
and what else is out of reach are listed under
[known limitations](https://arnav-m10.github.io/Twindex/known-limitations/).

MIT licence. [Changelog](https://arnav-m10.github.io/Twindex/changelog/) ·
[Issues](https://github.com/Arnav-M10/Twindex/issues)

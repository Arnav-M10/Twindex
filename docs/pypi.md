# Twindex

**Your inverse solver returned a parameter. Twindex proves whether the data could have determined it.**

Least squares, Bayesian inference and physics-informed neural networks always
*return* a parameter. On their own, they do not give an independently checkable
proof of whether a very different parameter fits your measurements just as well.
Twindex finds such *twins* and proves it: it writes a JSON certificate that a
small exact checker (standard-library Python, no floating point, type-checked
with mypy --strict) replays and verifies. A VALID pair certificate proves that
**no method** can recover the parameter from those data with worst-case error
below half the certified gap. Twindex also proves the opposite: that every fit
lies in a narrow range, or that no parameter of a model fits the data at all.

Proved on real data, each certificate replayed by two independent checkers:

* 1978 school influenza: R0 = 2.52 and R0 = 20 both fit the first five days;
  on all 13 days within 20 pupils, none of five epidemic models fits.
* Tumour volumes of 20 animals: the Gompertz law cannot fit 9 of them, the
  logistic law 11.
* Theophylline in one patient: every fitting absorption rate lies in [1.36, 4.40] per hour.
* Lynx and hare pelts 1900-1920: death rates 0.61 and 1.50 per year both fit,
  and both solutions are certified for 200 years.

Certified problem classes:

    ODE systems    u' = F(t, u; theta), u(0) = u0(theta), F built from + - * /,
                   powers, exp, sin, cos
                   (SIR/SEIR, pharmacokinetics, mass-action kinetics, Lotka-Volterra,
                    FitzHugh-Nagumo, ...)
    1-D BVP        -u'' + q(x; theta) f(u) = g on (0, 1)
    2-D elliptic   -Laplace(u) + q(x, y; theta) f(u) = g on (0, 1)^2
    heat equation  u_t - u_xx + q(x; theta) f(u) = g on (0, 1) x (0, 1]

Any other simulator you can call from Python gets a numerical audit, clearly
labelled as evidence rather than proof.

```console
$ pip install twindex                      # exact checker + CLI, zero dependencies
$ pip install "twindex[ode]"                # + ODE workflow, audits and evidence reports

$ twindex example theta500_pair > pair.json
$ twindex check pair.json
pair.json: VALID: ... every estimator of theta_0 has worst-case error >= 500 on these data

$ twindex ode model.json data.csv --eps 1/100 --box k10=0,1 --box k12=0,1 --box k21=0,1 --target k10 --output out/
VALID: proved that these data cannot pin down k10.
  These two parameter sets both fit every measurement within +-1/100:
  ...
  So any method that estimates k10 from these data can be off by at least 0.2878 / 2 = 0.1439 in the worst case

$ twindex report pair.json --output evidence/
```

* Certificates: witness and pair (twins) for every problem class; box and paving
  (two-sided bounds, and proofs that nothing fits) for the 1-D problem and ODEs.
* `twindex ode` / `identify_ode`: a model file and a CSV in, a certificate and a
  report out.
* `audit_model` / `certify_audit`: numerical audits of any simulator, with
  certified replay where an exact model exists.
* `twindex.fit`: check any callable (a PINN, scipy, FEM) as an exact candidate.
* Certified derived targets such as R0 = beta/gamma, and certified upper bounds
  (identifiability) for polynomial and elementary ODE models.
* A tested trust boundary: a small exact core, 91 adversarial certificates,
  mutation testing, an independent reference checker for 1-D and ODE certificates, and
  resource budgets on every input.
* Every step is proved: https://arnav-m10.github.io/Twindex/THEORY/

Documentation: https://arnav-m10.github.io/Twindex/ ·
Source: https://github.com/Arnav-M10/Twindex

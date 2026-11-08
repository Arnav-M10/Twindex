# ODE systems

Twindex certifies parameter ambiguity for any polynomial ODE system

$$
u'(t) = F(t, u; \theta), \qquad u(0) = u_0(\theta),
$$

with observations that are affine combinations of the states. Polynomial vector
fields cover a wide range of models:

- mass-action chemical kinetics;
- compartment models in epidemiology (SIR, SEIR) and pharmacokinetics;
- Lotka–Volterra ecology;
- FitzHugh–Nagumo neurons;
- the Lorenz system.

Signs are unrestricted, and an unknown initial value is simply another parameter.

## Early-epidemic data cannot determine R₀

```python
from fractions import Fraction as F

from twindex.checker import Verdict
from twindex.ode import ODEModel, ODEProblem, check_pair_ode, make_certificate_ode
from twindex.solver_ode import candidate_ode, fit_witness_ode

sir = ODEModel(states=["S", "I"], params=["beta", "gamma"],
               rhs=["-beta*S*I", "beta*S*I - gamma*I"],
               initial=["0.99", "0.01"], observables={"I": "I"})

# Synthetic data: infections at t = 0.5, 1, ..., 4 from beta = 0.5, gamma = 0.2.
truth = [F(1, 2), F(1, 5)]
p = candidate_ode(sir, truth, horizon=4, segments=4)
times = [F(k, 2) for k in range(1, 9)]
problem = ODEProblem(sir, tuple((t, "I", p(t)[1]) for t in times),
                     epsilon=F(1, 1000), box=((0, 2), (0, 1)), target=0)

# A twin with the same early growth rate beta*S0 - gamma but a different R0.
twin = [F(18, 25), F(18, 25) * F(99, 100) - (truth[0] * F(99, 100) - truth[1])]
q, _ = fit_witness_ode(problem, twin, segments=4)

report = check_pair_ode(problem, (truth, p), (twin, q), F(11, 50))
assert report.verdict is Verdict.VALID
print(report.reasons[0])   # beta differs by 11/50 across data-compatible parameters
certificate = make_certificate_ode(problem, [(truth, p), (twin, q)], F(11, 50))
```

The two parameter sets have reproduction numbers $R_0 = \beta/\gamma = 2.5$ and
about $1.72$. Both reproduce every measurement within $10^{-3}$, so no method can
recover $R_0$ from these data. The certificate proves this as an exact statement
under the bounded-noise model; it does not rely on a profile likelihood or a
linearisation. The saved certificate,
`examples/study/ode/sir_pair.json` (9 KB), replays with
`twindex check` and needs no numpy.

## How the proof works

The candidate is a piecewise polynomial with a tube of radius $\delta$ around it.
On each segment the checker bounds, in exact rational arithmetic:

- the residual $\rho \ge \sup|p' - F(t,p)|$;
- the logarithmic norm $\mu$ of $\partial F/\partial u$ over the tube.

From these it derives the error bound

$$
|u - p| \le \frac{E}{1 - \mu s} + \frac{\rho s}{1 - \mu^+ s}.
$$

If this bound stays inside the tube, the true solution exists and obeys it
(THEORY Theorem 11). For states with very different units, pass `scales`, which
switches to the weighted norm $\max_i |e_i|/w_i$.

Prior art covers related ground. Guaranteed bounded-error estimation with
validated integration and set inversion
(T. Raïssi, N. Ramdani and Y. Candau, [Automatica, 2004](https://www.sciencedirect.com/science/article/pii/S0005109804001529)) and structural
identifiability tools (DAISY, SIAN, StructuralIdentifiability.jl) both address
this area. Twindex's contribution is a portable, exact certificate of ambiguity
together with a small, independent checker that anyone can replay.

## Suggesting an additional measurement time

```python
from fractions import Fraction as Q
from twindex.ode import parse_certificate_ode
from twindex.certificate import read_certificate_json
from twindex.measurement import rank_measurement_times

_, problem, pair, _ = parse_certificate_ode(
    read_certificate_json('examples/study/ode/sir_pair.json'))
ranked = rank_measurement_times(problem, pair, [Q(k, 10) for k in range(41)])
```

This is a **heuristic ranking** of time/observable pairs by the absolute
candidate-polynomial difference divided by epsilon. It replays both witnesses
first and accepts exact times only within both candidate horizons; it does not
extrapolate or optimize over the compatible set. By default all model observables
are ranked; `observables=['I']` restricts the list. Rows contain exact Fraction
`time`, `score`, `difference`, the two `error_bounds`, and `separates_twins`.

The optional exact statement is deliberately narrow. If `separates_twins` is
true, the difference exceeds `2*epsilon + error1 + error2` strictly, using exact
observable bounds from fresh VALID witness replays. The two closed intervals of
possible noisy observations are disjoint. **Every future datum at that time,
for that observable and the same absolute noise bound, is incompatible with at
least one of these two fixed parameter vectors.** Equality does not suffice.
There is no conclusion about diameters, uniqueness, other parameters, or the
best experimental design. A high heuristic score alone proves no separation.

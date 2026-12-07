# Use it on your own model

Twindex answers one question about a model you have already fitted: **could
different parameter values explain your data just as well?** It answers with a
certificate that anyone can re-check, not with a confidence interval. This page
is the shortest route from the files you already have to that answer.

## 1. Get your model and data in

| You have | Do this |
|---|---|
| A PEtab problem (`problem.yaml`) | `twindex import-petab problem.yaml --sigmas 2 --output in` |
| An SBML model plus a CSV of measurements | `twindex import-sbml model.xml --output model.json`, then write `data.csv` |
| Equations you can type | write `model.json` by hand ([format](ode.md#your-ode-model-in-3-steps)) |
| A simulator you cannot rewrite (any code) | `twindex audit-model` ([numerical audit only](general.md)) |

The data file is one row per measurement:

```text
t,observable,y            or with a bound per row:   t,observable,y,noise
0.5,I,0.0215                                         0.5,I,0.0215,0.002
```

## 2. Choose a noise bound you can defend

A certificate says "every measurement is within ±ε of the model". It is only
as meaningful as ε, so pick it on purpose:

* **From the instrument:** assay precision, counting error, a stated
  measurement tolerance.
* **From a statistical model:** `--sigmas K` on `import-petab` uses K standard
  deviations. A standard deviation is not a hard bound; 2 or 3 is common.
* **From the data:** if the best possible fit misses some point by more than
  ε, nothing fits and Twindex says so: *"The best numerical fit found misses
  some measurement by 1.47 times the noise bound"*. That tells you the
  smallest ε worth trying.

Log-scale data (viral loads, titres) take ε in log units; `import-petab`
converts them to exact linear intervals.

## 3. Ask about one parameter, or all of them

```sh
twindex ode in/model.json in/data.csv --target R0_CA     # one parameter
twindex ode in/model.json in/data.csv --target all       # each in turn
```

Narrow any placeholder prior with `--box NAME=LO,HI`. Read the first lines
of the output:

| Output starts with | Meaning |
|---|---|
| `VALID: proved that these data cannot pin down X` | two parameter sets both fit; X is uncertain by **at least** the gap |
| `VALID: one parameter set provably fits ... but no twin was found` | consistent, but nothing is proved about uniqueness |
| `INVALID: no fit found` | the attempted parameters provably do **not** fit (only those) |
| `INCONCLUSIVE` | nothing proved either way; the reason and a fix are printed |

To prove a parameter **is** pinned down (an upper bound: every fit lies in
an interval), run `twindex ode-sivia out/certificate.json --output paving.json`
([details](ode-upper.md)). It covers the whole prior box, so it takes minutes,
not seconds.

## 4. Share and re-check

Every run writes `out/report.md` (plain-language summary, figures, exact
numbers) and `out/certificate.json`. Anyone can replay the proof with exact
rational arithmetic and without trusting your code or ours:

```sh
pip install twindex
twindex check out/certificate.json        # .json.gz works too
```

In continuous integration, a certificate checked into a repository can be
re-checked on every change; `twindex check` exits 0 for VALID, 1 for
INVALID and 2 for INCONCLUSIVE:

```yaml
- run: pip install twindex && twindex check results/certificate.json
```

## The same in Python

```python
import twindex as tw

spec, rows, notes = tw.petab_to_problem(
    'examples/petab/Bertozzi_PNAS2020/problem.yaml', condition='u_CA', sigmas=2)
model = tw.ODEModel(spec['states'], spec['params'], spec['rhs'], spec['initial'],
                    observables=spec['observables'])
measurements = [(t, name, y) for t, name, y, _ in rows]
noise = [bound for *_, bound in rows]
box = [tuple(spec['prior'][p]) for p in model.params]

result = tw.identify_ode(model, measurements, epsilon=max(noise), box=box,
                         target='R0_CA', noise=noise, output='out_ca')
print(result.status, round(float(result.lower), 1))  # certified_pair 3.5
print(tw.check('out_ca/certificate.json').verdict)  # Verdict.VALID
```

## What it will not do

Twindex certifies polynomial, rational and elementary (`exp`, `sin`, `cos`)
ODE models with affine observables over a bounded time horizon. It does not
yet handle events, dosing schedules, pre-equilibration, inputs that switch at given times
or observable scale factors, and long oscillatory horizons can stay
INCONCLUSIVE. Real examples, including failures, are in
[Real data](real-data.md); the full list is in
[Known limitations](known-limitations.md).

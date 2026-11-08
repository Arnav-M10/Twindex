# What do more sensors and less noise buy?

For this cubic PDE, **even 17 sensors at noise 10⁻³ cannot reduce the worst-case
uncertainty of θ₀ below its entire prior width of 1000**. Exact certificates
exhibit compatible parameters with θ₀ = 0 and θ₀ = 1000. At noise 10⁻⁵,
17 sensors still admit certified twins separated by more than 85 in θ₀.

These statements concern the rounded synthetic data generated near
θ̄ = (500,500,500,500), not every possible dataset. Sensors are equispaced at
i/(M+1), i = 1,…,M. The full prior is [0,1000]⁴ and the target is θ₀.
The noise bound applies simultaneously at all sensors in the sup norm.

![Certified diameter bounds against sensor noise](assets/sensor_sweep.png)

The table shows pair lower bounds L rounded **down** to two decimals. Every
full-prior paving upper bound U is 1000. Exact rational values, generation times,
and leaf counts are in `studies/results/summary.csv` in the repository.

| Sensors M | ε = 10⁻² | ε = 10⁻³ | ε = 10⁻⁴ | ε = 10⁻⁵ | U, all noise levels |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1000 | 1000 | 749.44 | 718.42 | 1000 |
| 5 | 1000 | 1000 | 763.03 | 85.13 | 1000 |
| 9 | 1000 | 1000 | 766.91 | 97.70 | 1000 |
| 17 | 1000 | 1000 | 761.82 | 85.58 | 1000 |

The local search does not optimize the gap globally. Its nonmonotone lower
bounds across sensor counts are not evidence that adding sensors hurts. These
sensor sets are also not nested. No tested configuration has a certified small
upper bound, so this experiment establishes ambiguity, not an identifiability
threshold. A pair gap L rules out a uniform absolute-error guarantee below L/2.

## Budgets and limitations

Each SIVIA run starts at the full prior and uses at most **16 leaves**, numerical
resolution n = 24, and exact Bernstein subdivision depth 4. All sixteen leaves
remain unresolved in every case. Consequently U = 1000 follows only from full
coverage and the prior. It is rigorous but supplies no new upper-bound
information. Each pair endpoint also passes the residual budget ρ/8 ≤ ε/10.

On the development machine, pair generation (including synthetic data) took
0.27–0.32 seconds per case and paving generation 2.23–2.37 seconds. These are
single-run wall times, not portable benchmarks. The exact replay is cheaper than
generation. Raising the leaf budget can be expensive in four dimensions and
is not guaranteed to tighten a bound. A diagnostic run at M = 17, ε = 10⁻⁵
with 128 leaves took 18.84 seconds and still left every leaf unresolved.

For comparison, `examples/study/m17_eps100000_local_paving.json` certifies
the entire local prior [499.99,500.01]⁴ as compatible with the same 17-sensor
data at ε = 10⁻⁵, using one inside leaf. Its diameter is exactly 0.02. This
answers a different question by assuming a smaller prior; it cannot improve
the global upper bound.

## Reproduce and inspect

From a source checkout with the search extra installed, run
`PYTHONPATH=. python studies/sensor_sweep.py --output studies/results`.
Add `--plot` after installing matplotlib to write a new plot alongside the CSV.
The script fails if an exact claim does not replay. Generation writes all 32
certificates; eight copies for the four sensor/noise corners and the local paving are kept in
`examples/study/` and replayed by the test suite. Run
`twindex check examples/study/*.json` to independently replay those corners.
The checker uses only the standard library and exact rational arithmetic.

See the [tutorial](tutorial.md) to construct a measured-data problem. Certificates
prove implications of a noise bound and model; they do not validate the noise
bound or establish that this PDE models a physical experiment.

## Interior coefficients: the same experiment

We repeated the **same full grid** for targets θ₁ and θ₂, with the same
16-leaf budget, n = 24, depth 4, two search rounds, rounded data and prior.
The two targets gave identical rational lower bounds in these runs (reflection
symmetry of the equation and sensor layout makes that plausible). All 32 pair
certificates and 32 full-prior paving certificates replay as VALID. Exact
values, timings and paths are recorded in `studies/results/target1/summary.csv`
and `studies/results/target2/summary.csv`.

| Sensors M | ε = 10⁻² | ε = 10⁻³ | ε = 10⁻⁴ | ε = 10⁻⁵ | U, all noise levels |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1000 | 1000 | 1000 | 1000 | 1000 |
| 5 | 1000 | 1000 | 1000 | 136.07 | 1000 |
| 9 | 1000 | 1000 | 1000 | 133.12 | 1000 |
| 17 | 1000 | 1000 | 1000 | 130.86 | 1000 |

Lower bounds are rounded down. At M = 17, ε = 10⁻⁵, the exact gap is
32715321/250000 = 130.861284, which is **larger** than the θ₀ gap found by this
heuristic. This does not rank the true diameters: a local search can find
unequally good pairs for different targets. Every leaf remains unresolved, so
none of these runs certifies an informative upper bound or identifiability.

A **heuristic**, not a theorem or demonstrated explanation of this table, is
that endpoint Bernstein basis functions concentrate near the boundary, where
u vanishes and q·u³ has weak effect. Interior basis functions overlap larger u.
That intuition concerns individual sensitivities; compensation between the
other unknown coefficients can still preserve sensor data. The certified
pairs show that interior parameters also remain highly ambiguous here. Testing
identifiability needs sharper upper bounds or different data, not just this
sensitivity argument.

Reproduce each target with:

```sh
PYTHONPATH=. python studies/sensor_sweep.py --target 1 --output studies/results/target1
PYTHONPATH=. python studies/sensor_sweep.py --target 2 --output studies/results/target2
```

Use [audit](audit.md) to perform the corresponding search on your own CSV data.

## Affine candidate families

With `mode="affine"`, SIVIA tries `p(θ) = p(c) + Σ_j (θ_j − c_j) s_j` after an undecided plain
box. Each `s_j` is a centred difference of exact candidate polynomials, with
step min(0.1, box half-width). Fixed coordinates use zero polynomials. Probes
stay in the prior. The checker expands the residual exactly; numerical
sensitivities are proposals and need no numerical accuracy assumption.
The generator shares and deduplicates all candidate polynomials. Failed probes
or expansion limits leave the box unresolved. `sivia(..., affine=False)` selects
the original method; `studies/sensor_sweep.py` keeps that setting to reproduce
the historical tables above.

The small example `examples/study/m17_eps1000_affine_local_paving.json` certifies
**every point of the local prior [475,525]⁴** at ε = 10⁻³ with one affine inside
leaf, hence L = U = 50. Plain SIVIA leaves this same box unresolved. This is
another local-prior result, and supplies no upper bound for [0,1000]⁴.

The larger affine experiment uses all 17 sensors, ε = 10⁻⁵, the full prior
[0,1000]⁴, targets θ₀ and θ₁, and budgets 256 and 1024. Synthetic data are
unchanged (n = 24); paving candidates use n = 16 and exact subdivision depth 4.
Large certificates and `summary.csv` live under `studies/results/affine`, outside
the examples replayed in CI. Reproduce with:

```sh
PYTHONPATH=. python studies/affine_sweep.py
```

Every full-prior paving replayed as VALID, with these results:

| Target | Leaf budget | Inside | Outside | Unresolved | U | Wall time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| θ₀ | 256 | 0 | 64 | 192 | 1000 | 110.15 |
| θ₀ | 1024 | 0 | 493 | 531 | 1000 | 636.47 |
| θ₁ | 256 | 0 | 74 | 182 | 1000 | 116.07 |
| θ₁ | 1024 | 0 | 477 | 547 | 1000 | 616.05 |

No tested full-prior upper bound falls below 1000. Combining these pavings
with the earlier pair certificates retains 85.588919 ≤ D_θ₀ ≤ 1000 and
130.861284 ≤ D_θ₁ ≤ 1000. All outside leaves in these runs use affine families.
For θ₀ at 1024 leaves, the excluded boxes cover exactly 1309/2048 (about 63.9%)
of the prior volume, yet the remaining outer boxes reach both target endpoints.
We stopped at 1024 leaves given the measured costs.

The remaining limitation is geometric as well as numerical. At c = (500,…,500)
with n = 16, a uniform half-width of 125 gives a midpoint affine prediction
spread of about 0.00407 and a residual barrier error about 0.00170, versus
ε = 0.00001. Even half-width 1 gives prediction spread about 0.0000326, so
that box cannot pass the inside test even with zero residual error. Thin,
correlated compatible regions can require much finer boxes than these budgets
produce. Excluding some boxes also need not remove every outer box touching
a target endpoint, which is necessary to improve U.

Wall times include generation and SIVIA's internal exact replay. The two targets
partly ran concurrently on the development machine; timings are observations
under shared load, not portable benchmarks. Every reported paving additionally
passed a separate exact check before being written.

See [the degree/noise phase diagram](phase_diagram.md) for the constant-coefficient
recoverability baseline and the degree 0–3 comparison. SIVIA now defaults to
`mode="auto"`: it uses monotone corner bounds when nonnegative source and
boundary values certify, otherwise affine bounds. Use `mode="plain"` or the
legacy `affine=False` for plain bounds, and `mode="affine"` to reproduce the
affine experiment. The CLI exposes the same choices as `twindex sivia --mode`.

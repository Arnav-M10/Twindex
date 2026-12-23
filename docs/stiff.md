# Stiff and long-horizon ODEs

Can Twindex certify a witness for a stiff ODE? This page answers that with a
benchmark, `studies/stiff_benchmark.py`, and states where certification stops.
A VALID witness at the true parameter is the first step of every twin pair or
upper bound, so a failure here limits everything built on it.

## Setup

Each case certifies the true parameter of one of three families:

* **Boundary layer** `x' = -lam (x - y)`, `y' = -y`, `x(0) = 0`, `y(0) = 1`.
  A layer of width `1/lam` at `t = 0`. Its max-norm log-norm is at most 0,
  so the only difficulty is resolving the fast transient. x is observed at
  t = 1/4, 1/2, 1 and 2.
* **Scaled Robertson kinetics**:
  * `y1' = -k1 y1 + k3 y2 y3`;
  * `y2' = k1 y1 - k3 y2 y3 - k2 y2^2`;
  * `y3' = k2 y2^2`.

  Here `k1 = 1/25`, and `(k2, k3)` grows to the classical stiff test
  `(3e7, 1e4)`. y1 and y3 are observed at t = 1, 2, 3 and 4.
* **Van der Pol** `x' = y`, `y' = mu (1 - x^2) y - x` on horizons
  T = 4, 12 and 24, with x observed at T/4, T/2, 3T/4 and T.

The data are the floating-point solution rounded to 12 significant digits, with
epsilon = 1e-3. `fit_witness_ode` runs with its default budget:

* uniform meshes of 8 to 128 segments;
* degree 14 to 26;
* tubes from 1e-8 to 1e-2;
* then the graded mesh of up to 512 segments (4 × the uniform budget).

Every certificate is replayed by the exact checker. The run used
Python 3.11.17 on arm64, with a 900 s
limit per case. Times are single runs on one machine.

| family | case | verdict | segments | degree | tube | search s | replay s | KB |
|---|---|---|---|---|---|---|---|---|
| layer | lam=1 | **VALID** | 8 | 14 | 1/100000000 | 0.03 | 0.01 | 7 |
| layer | lam=10 | **VALID** | 8 | 14 | 1/100000000 | 0.03 | 0.01 | 6 |
| layer | lam=100 | **VALID** | 16 | 18 | 1/100000 | 0.1 | 0.03 | 15 |
| layer | lam=1000 | **VALID** | 64 | 26 | 1/1000000 | 0.66 | 0.12 | 62 |
| layer | lam=10000 | **VALID** | 131 | 26 | 1/1000000 | 3.86 | 0.24 | 128 |
| layer | lam=100000 | **VALID** | 134 | 26 | 1/100000 | 8.62 | 0.26 | 133 |
| robertson | k2=30, k3=1 | **VALID** | 16 | 18 | 1/1000000 | 0.59 | 0.2 | 22 |
| robertson | k2=3000, k3=10 | **VALID** | 128 | 26 | 1/1000000 | 4.99 | 0.67 | 123 |
| robertson | k2=300000, k3=100 | **VALID** | 129 | 26 | 1/10000 | 13.39 | 2.88 | 231 |
| robertson | k2=30000000, k3=10000 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 8.01 | 0.05 | 241 |
| vdp | mu=1, T=4 | **VALID** | 32 | 22 | 1/10000 | 3.25 | 0.61 | 36 |
| vdp | mu=1, T=12 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 38.02 | 2.22 | 161 |
| vdp | mu=1, T=24 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 21.23 | 0.41 | 166 |
| vdp | mu=5, T=4 | **VALID** | 8 | 14 | 1/10000 | 0.17 | 0.06 | 7 |
| vdp | mu=5, T=12 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 35.68 | 1.49 | 158 |
| vdp | mu=5, T=24 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 20.71 | 0.73 | 162 |
| vdp | mu=20, T=4 | **VALID** | 16 | 18 | 1/100000 | 0.6 | 0.2 | 15 |
| vdp | mu=20, T=12 | **VALID** | 64 | 26 | 1/100000 | 6.38 | 1.49 | 74 |
| vdp | mu=20, T=24 | **INCONCLUSIVE** | 128 | 26 | 1/100 | 43.51 | 2.29 | 150 |

## What the results show

**Boundary layers certify across five orders of magnitude.** Uniform meshes
certify up to `lam = 1000`. At `lam = 1e4`, 128 uniform segments cannot
resolve the layer: segment 0 never fits inside the tube. The checker-guided
**graded mesh** splits only the segments whose tube test fails. It certifies
`lam = 1e4` and `lam = 1e5` with 131 and 134 segments, finest at `t = 0` and
coarsening away from the layer. Replay takes under half a second.

**Robertson certifies up to k2 = 3e5, but not the classical 3e7.** The
fallback also tries state-magnitude weights (`scales`). Without them, the
unweighted log-norm along the solution is 21 to 81, and bisection runs into
the 52-bit rounding of the candidate before `mu h < 1`. With them, every
segment validates for `k2` up to `3e5`. For the classical `(3e7, 1e4)`, the
weighted max-norm log-norm stays between 14 and 23 along the whole solution
(`python studies/stiff_benchmark.py --lognorm` recomputes this). Its integral
over [0, 4] is about 70, so Theorem 11's error bound grows by about `e^70`.
No mesh can fix that.

**Van der Pol is limited by horizon, not stiffness.** Its max-norm log-norm
is at least 1 everywhere, because the `x' = y` row contributes `|1|`. The
tube bound therefore grows at least like `e^T`. The window T = 4 certifies
for every `mu`. `mu = 20` still certifies on T = 12 because the slow branch is
strongly dissipative. No case certifies T = 24, which for `mu = 20` contains
a relaxation jump.

## What would go further

These limits come from the **max-norm log-norm with diagonal weights** in
Theorem 11, not from the exact arithmetic.

* A non-diagonal change of variables, for example to approximate
  eigenvectors per segment, would give a much smaller log-norm for Robertson.
  Van der Pol needs a norm adapted to its limit cycle.
* A longer horizon could be split into shorter, separately certified windows,
  with the state enclosure carried between them.

Neither is part of the built-in search, and nothing on this page claims
performance beyond the table. Since this benchmark was run, the checker has
gained a test of the first kind for single parameter vectors: a certificate may
store a *frame*, a matrix that follows the error in moving coordinates
([stored frames](ode-upper.md), THEORY Theorem 16). With frames, both lynx–hare
solutions are certified for 200 years (`studies/lynx_long_horizon.py`). Frames
have not been run on the cases in this table.

Reproduce with:

```console
$ PYTHONPATH=. python studies/stiff_benchmark.py --timeout 600
```

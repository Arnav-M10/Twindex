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
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
</p>

<p align="center">
  <b>Exact, replayable proofs that noisy PDE data cannot tell two parameter sets apart.</b><br>
  <a href="https://arnav-m10.github.io/Twindex/">Documentation</a> ·
  <a href="https://arnav-m10.github.io/Twindex/getting-started/">Getting started</a> ·
  <a href="docs/THEORY.md">Theory</a> ·
  <a href="examples/">Examples</a> ·
  <a href="CHANGELOG.md">Changelog</a>
</p>

---

Twindex searches for *twins*: two different parameter vectors whose true PDE
solutions both fit the same noisy measurements. It then writes a certificate
that a small exact checker, using only the standard library, replays with no
floating point at all. A VALID pair certificate is a mathematical proof that **no
method** (least squares, Bayesian inference, a physics-informed neural network,
anything) can recover the parameter from those data to better than half the
certified gap.

**Highlights**

* **Exact.** The checker never touches a float. Every number is a `Fraction`,
  and floats are rejected at every entry point.
* **Small trusted core.** About 1,500 lines of standard-library Python, with
  zero runtime dependencies.
* **Proved, not tested.** Each verdict follows from theorems proved in full in
  [docs/THEORY.md](docs/THEORY.md).
* **Two-sided bounds.** Pair certificates give lower bounds on non-identifiability,
  and SIVIA-style pavings give certified upper bounds as well.
* **Replayable.** Certificates are plain JSON that anyone can re-check with
  `twindex check`.

## Installation

Until the first PyPI release is published, install from source:

```console
$ pip install "git+https://github.com/Arnav-M10/Twindex.git"
$ pip install "twindex[search] @ git+https://github.com/Arnav-M10/Twindex.git"
```

After publication:

```console
$ pip install twindex             # checker + CLI, no dependencies
$ pip install "twindex[search]"   # + numerical search (numpy)
```

## Quick start

```console
$ twindex example theta500_pair > pair.json
$ twindex check pair.json
pair.json: VALID: both witnesses are data-compatible; D_Q(y) >= 1000, so every estimator of theta_0 has worst-case error >= 500 on these data
```

## The problem

```
−u''(x) + q(x; θ) u(x)³ = 1   on (0, 1),   u(0) = u(1) = 0,
q(x; θ) = θ₀(1−x)³ + 3θ₁x(1−x)² + 3θ₂x²(1−x) + θ₃x³,   θ ∈ Θ ⊆ [0, ∞)⁴
```

You observe `u` at sensors `x₁ … x_M` with bounded noise, `|noise| ≤ ε`. The
**data-compatible set** is `C_y = {θ ∈ Θ : max_i |u_θ(x_i) − y_i| ≤ ε}`.
Twindex certifies facts about `C_y`:

| certificate | proves |
|---|---|
| `witness` | one `θ ∈ C_y` |
| `pair` | `θ, θ' ∈ C_y`, hence `diam_k C_y ≥ |θ_k − θ'_k|`, and every estimator has worst-case error `≥ |θ_k − θ'_k| / 2` |
| `box` | a whole box of parameters lies inside `C_y`, or misses it entirely |
| `paving` | a covering of `Θ` by bisection: certified **two-sided** bounds `L ≤ diam_k C_y ≤ U` |

## Headline result

With five sensors at `x = 1/6, …, 5/6`, noise `ε = 10⁻³`, data generated at
`θ̄ = (500, 500, 500, 500)` and prior `Θ = [0, 1000]⁴`, Twindex certifies two
twins:

```
θ  = (0,    999.999999, 24.179257, 827.878564)
θ' = (1000,   0.000001, 975.820743, 172.121436)
```

Both fit every measurement to within `ε`, and each candidate solution is
certified with `ρ/8 < 3·10⁻¹⁶`. The certified diameter in `θ₀` is therefore the
full prior width of 1000. These data do not reduce the worst-case uncertainty in
`θ₀` below the prior bound: every estimator has worst-case error at least 500.
This is a prior-limited result. It does not claim that every intermediate
`θ₀` is compatible, and it says nothing about the other coordinates.

## How it works

1. **Search (untrusted, floating point).** A Chebyshev–Newton solver and a
   local search find candidate twins. Each candidate solution is rounded to an
   exact rational polynomial `p` with `p(0) = p(1) = 0`.
2. **Certify (trusted, exact).** For the exact residual
   `r = −p'' + q p³ − 1`, the checker computes a rigorous bound `ρ ≥ max|r|`
   from Bernstein coefficients and exact de Casteljau subdivision.
3. **Barrier theorem.** Because `q ≥ 0`, a maximum-principle argument gives
   `|u_θ(x) − p(x)| ≤ ρ·x(1 − x)/2` for the true solution, with no assumption
   about how `p` was found ([proof](docs/THEORY.md#4-the-barrier-bound-from-a-candidate-to-the-true-solution)).
4. **Decide.** At each sensor, `|p(x_i) − y_i| + ρ·x_i(1−x_i)/2 ≤ ε` proves
   compatibility, and `|p(x_i) − y_i| − ρ·x_i(1−x_i)/2 > ε` proves
   incompatibility. The residual is affine in `θ`, so one candidate certifies a
   whole parameter box, which is what makes pavings possible.

Every verdict is one of:

* **VALID**: every claimed inequality was proved in exact arithmetic.
* **INVALID**: the certificate is malformed, breaks a hypothesis, or its claim
  was proved false.
* **INCONCLUSIVE**: well formed and not disproved, but the sufficient
  inequalities did not close.

## Trust model

The trusted core is `rational`, `poly`, `model`, `certificate` and `checker`:
about 1,500 lines of standard-library Python using `fractions.Fraction`. Floats
are rejected at every entry point, including JSON decoding. Everything else
(solver, search, CLI) is untrusted, and a bug there can only produce a
certificate that fails to check. The mathematics is proved in full in
[docs/THEORY.md](docs/THEORY.md). The certificate format and verdict rules are
specified in [docs/DESIGN.md](docs/DESIGN.md).

## Usage

```console
$ twindex check examples/*.json            # exit 0 all VALID, 1 any INVALID, 2 any INCONCLUSIVE
$ twindex check cert.json --depth 10 --json
$ twindex example regression_pair          # print a bundled certificate
$ twindex search --output pair.json        # regenerate the theta = 500 twins (needs numpy)
$ twindex sivia examples/regression_pair.json --output paving.json --max-leaves 64
```

```python
from fractions import Fraction
from twindex.model import Problem
from twindex.poly import Poly
from twindex.checker import check_witness

x = Poly.x()
p = (x - x**2).scale(Fraction(1, 2))      # exact solution when theta = 0
sensors = [Fraction(i, 6) for i in range(1, 6)]
problem = Problem.build(sensors, [p(s) for s in sensors], "1/1000", [[0, 4]] * 4)
print(check_witness(problem, [4, 4, 4, 4], p).verdict)   # Verdict.VALID
```

## Examples

`examples/` holds checked-in certificates for every kind (witness, pair, box,
paving) and every verdict (VALID, INVALID, INCONCLUSIVE), replayed in CI on Python 3.10–3.13. They include two
pavings with certified two-sided bounds: `L = U = 4` on the analytic `[0,4]⁴`
case, and `L = U = 2` on a local `[499,501]⁴` prior around `θ̄ = 500`. See
[examples/README.md](examples/README.md).

## Scope and limitations

* One model problem: a monotone semilinear 1D elliptic equation with a cubic
  Bernstein coefficient. The barrier argument needs `q ≥ 0`.
* Bounded (worst-case) noise, not a statistical model. A certificate speaks
  about the data `y` it declares.
* Pair certificates give lower bounds. Upper bounds need pavings, whose cost
  grows with the dimension and with how thin `C_y` is.
* The search is a local heuristic. A VALID result is a proof; failing to find
  twins proves nothing.

## Related work

Twindex combines known ideas: optimal recovery (Micchelli–Rivlin; Foucart–Liao),
state and parameter estimation for parametric PDEs (Cohen, Dahmen, Mula,
Nichols), set inversion by interval analysis (Jaulin–Walter), certified
reduced-basis possibility regions (Patera and coauthors), and maximum-principle
a posteriori bounds (Nochetto et al.). What it adds is an exact, independently
replayable checker for a nonlinear PDE inverse problem. See
[docs/THEORY.md §9](docs/THEORY.md#9-related-work).

## Contributing

Contributions are welcome. Please read [CONTRIBUTING.md](CONTRIBUTING.md) and
the [design contract](docs/DESIGN.md) first. A soundness bug (VALID for a false
claim) is a security issue: report it privately as described in
[SECURITY.md](SECURITY.md).

```console
$ python -m venv .venv && .venv/bin/pip install -e ".[dev]"
$ .venv/bin/ruff check . && .venv/bin/pytest
```

## Citing Twindex

If Twindex helps your research, please cite it. GitHub's "Cite this
repository" button uses [CITATION.cff](CITATION.cff).

```bibtex
@software{twindex,
  author  = {Mittal, Arnav},
  title   = {Twindex: exact, replayable certificates of data-compatible ambiguity for a PDE inverse problem},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/Arnav-M10/Twindex}
}
```

## License

[MIT](LICENSE). Built by Arnav Mittal with Claude Code and Codex.

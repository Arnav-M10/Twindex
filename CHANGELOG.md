# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- **General models.** `Model(degree, source, nonlinearity)`: Bernstein
  coefficients of any degree up to 20, a polynomial source term, and
  nonlinearities `Σ a_m u^m` with odd `m` and `a_m ≥ 0`. The original problem is
  `V1_MODEL`. The theory is generalised accordingly (THEORY §1, §3–§5).
- **Certificate format v2** with an explicit `problem.model` block. Version 1
  certificates are still read and checked unchanged.
- **Affine candidate families** (THEORY Theorem 3′): a box certificate can carry
  sensitivity polynomials, so that one certificate covers a whole parameter box
  with residual bound `Σ_α h^α ‖R_α‖`. Around `θ̄ = 500` this certifies boxes with
  5× the half-width (625× the volume) of the plain bound.
- **`twindex audit`**: certify how well a parameter can be recovered from your
  own measurements (CSV), noise level, prior and model.
- Model-aware solver, twin search and SIVIA.
- Sensor/noise studies for targets θ₀, θ₁ and θ₂ with certified results, and an
  executable tutorial.
- `mypy --strict` on the trusted core, a 90% coverage gate, and CI on Linux
  (Python 3.10–3.13), macOS and Windows.

## [0.1.0] - 2026-11-07

First public release.

### Added
- Exact trusted core (standard library only, no floating point): rational
  parsing, exact polynomials, certified Bernstein sup-norm bounds, the model
  problem, a strict certificate format (v1), and the checker with VALID /
  INVALID / INCONCLUSIVE verdicts.
- Certificate kinds: `witness`, `pair`, `box` and `paving` (SIVIA-style
  two-sided bounds on the target diameter).
- Untrusted search side: a Chebyshev–Newton solver, exact candidate conversion,
  a local twin search and an adaptive SIVIA driver.
- `twindex` command line: `check`, `example`, `search`, `sivia`.
- Ten example certificates covering every kind and every verdict, replayed in
  CI on Python 3.10–3.13.
- Full proofs in `docs/THEORY.md`; interface contract in `docs/DESIGN.md`.

[0.1.0]: https://github.com/Arnav-M10/Twindex/releases/tag/v0.1.0

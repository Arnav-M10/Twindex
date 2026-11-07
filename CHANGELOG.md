# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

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

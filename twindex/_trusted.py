"""The trusted computing base: the only modules that can make a verdict VALID.

This manifest is the single source of truth for

* CI's ``mypy --strict`` list (``python -m twindex._trusted``),
* the import-boundary test (tests/test_trust_boundary.py): trusted modules import
  only the standard library and other trusted modules, never numpy, scipy,
  plotting, search or reporting code,
* docs/architecture.md, which maps every certificate kind to its theorem and
  the trusted modules that check it.

Adding a module here is a trust-boundary change and needs proof review.
"""

TRUSTED_MODULES = (
    "rational",      # exact rational parsing and formatting
    "poly",          # univariate exact polynomials, Bernstein enclosures
    "poly2",         # bivariate exact polynomials, tensor Bernstein enclosures
    "linalg",        # exact rational linear algebra (oriented pavings)
    "model",         # 1-D problem definition, residual, barrier
    "affine",        # affine candidate families over parameter boxes
    "certificate",   # 1-D certificate schema
    "checker",       # verdicts and dispatch for every certificate kind
    "elliptic2d",    # 2-D elliptic witnesses and pairs (Theorem 9)
    "parabolic",     # heat-equation witnesses and pairs (Theorem 10)
    "mpoly",         # multivariate exact polynomials, closed expression grammar
    "elementary",    # certified polynomialization (Theorem 12)
    "envelope",      # stored error envelopes, comparison test (Theorem 14)
    "quadratic",     # positivity on a cube, affine weights (Theorem 17)
    "frame",         # stored frames, long-horizon error test (Theorem 16)
    "ode",           # ODE witnesses and pairs, tube theorem (Theorem 11)
    "ode_bounds",    # ODE box exclusion and pavings (uniform Theorem 11)
    "ir",            # shared observation / enclosure / prior / target objects
    "forward",       # validated-forward interface and shared witness/pair verifier
)

# Standard-library modules the trusted core may import.
ALLOWED_STDLIB = frozenset({
    "__future__", "ast", "collections", "dataclasses", "enum", "fractions", "functools",
    "heapq", "itertools", "json", "keyword", "math", "pathlib", "re", "sys", "typing",
})


def paths() -> list[str]:
    return [f"twindex/{name}.py" for name in TRUSTED_MODULES]


if __name__ == "__main__":
    print(" ".join(paths()))

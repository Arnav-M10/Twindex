"""Bring your own solution: turn any callable into an exact candidate (untrusted; numpy).

A trained PINN, a scipy solver, a finite-element interpolant: anything that maps
an array of x in [0, 1] to u(x) can be checked by Twindex. ``candidate_from_callable``
interpolates it at Chebyshev points and returns an exact rational polynomial
that matches the model's boundary values exactly. ``certify_callable`` then asks
the exact checker whether the parameters are data-compatible.

Nothing here is trusted: a poor interpolant only makes the verdict INCONCLUSIVE.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .candidate import to_candidate
from .checker import DEFAULT_DEPTH, Report, check_witness
from .model import V1_MODEL, Model, Problem
from .poly import Poly

__all__ = ["candidate_from_callable", "certify_callable"]


def candidate_from_callable(
    func: Callable[[np.ndarray], np.ndarray],
    model: Model = V1_MODEL,
    *,
    n: int = 64,
    bits: int = 60,
) -> Poly:
    """Exact polynomial approximation of ``func`` on [0, 1] with exact boundary values.

    ``func`` receives a float array of x values and returns u(x) of the same shape.
    The boundary values are taken from ``model.boundary``, not from ``func``: the
    linear lift alpha (1 - x) + beta x is subtracted, the remainder is interpolated
    at n + 1 Chebyshev points and forced to vanish at both ends, then the lift is
    added back exactly.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n < 2:
        raise ValueError("n must be an integer >= 2")
    alpha, beta = model.boundary
    fa, fb = float(alpha), float(beta)
    t = np.cos(np.pi * np.arange(n + 1) / n)  # Chebyshev-Lobatto points on [-1, 1]
    x = (t + 1) / 2
    values = np.asarray(func(x), dtype=float).reshape(-1)
    if values.shape != x.shape or not np.all(np.isfinite(values)):
        raise ValueError("func must return one finite value per input point")
    remainder = values - (fa * (1 - x) + fb * x)
    coeffs = cheb.chebfit(t, remainder, n)
    core = Poly(to_candidate(coeffs, bits=bits))  # exact zero boundary values
    lift = Poly([alpha, beta - alpha])
    return core + lift


def certify_callable(
    func: Callable[[np.ndarray], np.ndarray],
    problem: Problem,
    theta: Sequence[Fraction | int | str],
    *,
    n: int = 64,
    depth: int = DEFAULT_DEPTH,
) -> Report:
    """Exact verdict on whether ``theta`` is data-compatible, using ``func`` as the candidate.

    VALID proves theta lies in C_y (the true solution, not ``func``, fits the data
    within epsilon). INCONCLUSIVE usually means ``func`` is not accurate enough.
    """
    p = candidate_from_callable(func, problem.model, n=n)
    return check_witness(problem, theta, p, depth)

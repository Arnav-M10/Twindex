"""Untrusted floating-point Chebyshev collocation for the model BVP.

Coefficients use numpy's convention: sum c[k] T_k(2*x-1). Numerical
convergence is only a diagnostic; only the exact checker can certify a solution.
"""

import operator

import numpy as np
from numpy.polynomial import chebyshev as cheb


def _theta(theta):
    values = np.asarray(theta, dtype=float)
    if values.shape != (4,) or not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("theta must contain four finite nonnegative values")
    return values


def _q(theta, x):
    return (theta[0] * (1 - x) ** 3 + 3 * theta[1] * x * (1 - x) ** 2
            + 3 * theta[2] * x**2 * (1 - x) + theta[3] * x**3)


def residual(coeffs, theta, x):
    """Evaluate -p'' + q*p**3 - 1 at physical points x (untrusted)."""
    theta = _theta(theta)
    x = np.asarray(x, dtype=float)
    t = 2 * x - 1
    return (-cheb.chebval(t, cheb.chebder(coeffs, 2, scl=2))
            + _q(theta, x) * cheb.chebval(t, coeffs) ** 3 - 1)


def solve_bvp(theta, n=48, tol=1e-13, max_iter=50):
    """Return n+1 Chebyshev coefficients, using n+1 Lobatto nodes.

    Newton's equations include both boundary conditions. A backtracking line
    search requires a decreasing equation residual. Raise RuntimeError when
    the iteration budget is exhausted; low degree can still underresolve the
    continuous equation, so check the residual off the collocation grid too.
    """
    theta = _theta(theta)
    n, max_iter = operator.index(n), operator.index(max_iter)
    if n < 2 or max_iter < 1 or not np.isfinite(tol) or tol <= 0:
        raise ValueError("require n >= 2, max_iter >= 1 and finite tol > 0")
    t = np.cos(np.pi * np.arange(n + 1) / n)
    x = (t + 1) / 2
    v = cheb.chebvander(t, n)
    d2 = np.column_stack([
        cheb.chebval(t, cheb.chebder(np.eye(n + 1)[k], 2, scl=2))
        for k in range(n + 1)
    ])
    q = _q(theta, x)
    c = np.zeros(n + 1)
    c[0], c[2] = 1 / 16, -1 / 16

    def equations(c):
        u = v @ c
        r = -d2 @ c + q * u**3 - 1
        r[0], r[-1] = u[0], u[-1]
        return r

    for _ in range(max_iter):
        r = equations(c)
        norm = np.max(np.abs(r))
        if norm <= tol:
            return c
        u = v @ c
        jac = -d2 + (3 * q * u**2)[:, None] * v
        jac[0], jac[-1] = v[0], v[-1]
        try:
            step = np.linalg.solve(jac, -r)
        except np.linalg.LinAlgError as exc:
            raise RuntimeError("singular Newton system") from exc
        for backtrack in range(30):
            trial = c + 2.0**(-backtrack) * step
            if np.all(np.isfinite(trial)) and np.max(np.abs(equations(trial))) < norm:
                c = trial
                break
        else:
            raise RuntimeError(f"Newton line search stalled (residual {norm:.3g})")
    if np.max(np.abs(equations(c))) <= tol:
        return c
    raise RuntimeError(f"Newton did not converge within {max_iter} iterations")

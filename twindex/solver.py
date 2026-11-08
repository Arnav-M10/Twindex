"""Untrusted floating-point Chebyshev collocation for the model BVP.

Coefficients use numpy's convention: sum c[k] T_k(2*x-1). Numerical
convergence is only a diagnostic; only the exact checker can certify a solution.
"""

import operator
from math import comb

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .model import V1_MODEL


def _theta(theta, model=V1_MODEL):
    values = np.asarray(theta, dtype=float)
    if values.shape != (model.num_params,) or not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("theta must contain model.num_params finite nonnegative values")
    return values


def _q(theta, x, model=V1_MODEL):
    d = model.degree
    return sum(theta[j] * comb(d, j) * x**j * (1 - x)**(d - j)
               for j in range(d + 1))


def _f(u, model, derivative=False):
    return sum(float(a) * (m * u**(m - 1) if derivative else u**m)
               for m, a in model.nonlinearity)


def _source(x, model):
    if not model.source.coeffs:
        return np.zeros_like(x)
    return np.polynomial.polynomial.polyval(x, [float(a) for a in model.source.coeffs])


def residual(coeffs, theta, x, model=V1_MODEL):
    """Evaluate -p'' + q*f(p) - g at physical points x (untrusted)."""
    theta = _theta(theta, model)
    x = np.asarray(x, dtype=float)
    t = 2 * x - 1
    return (-cheb.chebval(t, cheb.chebder(coeffs, 2, scl=2))
            + _q(theta, x, model) * _f(cheb.chebval(t, coeffs), model)
            - _source(x, model))


def solve_bvp(theta, n=48, tol=1e-13, max_iter=50, *, model=V1_MODEL):
    """Return n+1 Chebyshev coefficients, using n+1 Lobatto nodes.

    Newton's equations include both boundary conditions. A backtracking line
    search requires a decreasing equation residual. Raise RuntimeError when
    the iteration budget is exhausted; low degree can still underresolve the
    continuous equation, so check the residual off the collocation grid too.
    """
    theta = _theta(theta, model)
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
    q = _q(theta, x, model)
    g = _source(x, model)
    c = np.zeros(n + 1)
    alpha, beta = map(float, model.boundary)
    # Linear boundary lift plus the Poisson solution for the midpoint source.
    midpoint_source = float(_source(np.array(0.5), model))
    c[0] = (alpha + beta) / 2 + midpoint_source / 16
    c[1] = (beta - alpha) / 2
    c[2] = -midpoint_source / 16

    def equations(c):
        u = v @ c
        r = -d2 @ c + q * _f(u, model) - g
        r[0], r[-1] = u[0] - beta, u[-1] - alpha
        return r

    for _ in range(max_iter):
        r = equations(c)
        norm = np.max(np.abs(r))
        if norm <= tol:
            return c
        u = v @ c
        jac = -d2 + (q * _f(u, model, derivative=True))[:, None] * v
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

"""Untrusted space-time numerics for the time-dependent problem (numpy).

Space-time Chebyshev collocation on [0,1]_x x [0,1]_t with Newton, then exact
candidates p(x, t) = u0(x) + x(1-x) t s(x, t): p matches the boundary and initial
data EXACTLY whatever s is, and s is rounded to dyadic rationals.
"""

from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .parabolic import HeatModel
from .poly2 import Poly2
from .solver2 import _cheb_diff, _exact_shifted_cheb_to_monomial, _f

__all__ = ["solve_heat", "candidate_heat"]


def _q_x(model, theta, x):
    from math import comb

    d = model.degree
    return sum(float(theta[j]) * comb(d, j) * x**j * (1 - x) ** (d - j) for j in range(d + 1))


def solve_heat(theta, model=None, n=16, tol=1e-12, max_iter=40):
    """Grid values U[i, j] = u(x_i, t_j) at Lobatto points mapped to [0, 1]."""
    model = model or HeatModel()
    tt, d = _cheb_diff(n)
    x = (tt + 1) / 2
    d1 = 2 * d
    d2 = d1 @ d1
    eye = np.eye(n + 1)
    op = np.kron(eye, d1) - np.kron(d2, eye)          # u_t - u_xx, index (i_x, j_t)
    xx, ts = np.meshgrid(x, x, indexing="ij")
    q = _q_x(model, theta, xx).ravel()
    src = model.source
    c = (np.array([[float(v) for v in row] for row in src.coeffs]) if src.coeffs
         else np.zeros((1, 1)))
    g = np.polynomial.polynomial.polyval2d(xx, ts, c).ravel()
    u0 = np.polynomial.polynomial.polyval(x, [float(v) for v in model.initial.coeffs])
    fixed = np.zeros((n + 1, n + 1), dtype=bool)
    fixed[0, :] = fixed[-1, :] = True        # x = 1 and x = 0 (Lobatto order is descending)
    fixed[:, -1] = True                      # t = 0
    target = np.zeros((n + 1, n + 1))
    target[:, -1] = u0
    f = fixed.ravel()
    tv = target.ravel()
    u = np.tile(u0[:, None], (1, n + 1)).ravel()
    for _ in range(max_iter):
        r = op @ u + q * _f(u, model) - g
        r[f] = u[f] - tv[f]
        if np.max(np.abs(r)) < tol:
            break
        jac = op + np.diag(q * _f(u, model, derivative=True))
        jac[f] = 0
        jac[f, f] = 1
        u = u - np.linalg.solve(jac, r)
    else:
        raise RuntimeError("space-time Newton did not converge")
    return u.reshape(n + 1, n + 1)


def candidate_heat(theta, model=None, n=16, bits=52):
    """Exact Poly2 in (x, t) matching u(0,t) = u(1,t) = 0 and u(x,0) = u0 exactly."""
    model = model or HeatModel()
    values = solve_heat(theta, model, n)
    tt = np.cos(np.pi * np.arange(n + 1) / n)
    xx = (tt + 1) / 2
    u0 = np.polynomial.polynomial.polyval(xx, [float(v) for v in model.initial.coeffs])
    rem = values - u0[:, None]                       # vanishes at x = 0, 1 and t = 0
    co = cheb.chebfit(tt, rem, n)
    co = cheb.chebfit(tt, co.T, n).T                 # tensor Chebyshev coefficients
    fx = np.array([1 / 8, 0, -1 / 8])                # x(1-x) in t-variable
    ft = np.array([1 / 2, 1 / 2])                    # t = (tau + 1) / 2
    sx = np.array([cheb.chebdiv(co[:, j], fx)[0] for j in range(co.shape[1])]).T
    s = np.array([cheb.chebdiv(sx[i, :], ft)[0] for i in range(sx.shape[0])])
    scale = 1 << bits
    sq = [[Fraction(round(float(v) * scale), scale) for v in row] for row in s]
    mono_t = [_exact_shifted_cheb_to_monomial(row) for row in sq]
    cols = list(zip(*mono_t, strict=True))
    mono = [_exact_shifted_cheb_to_monomial(list(col)) for col in cols]
    grid = [[mono[j][i] for j in range(len(mono))] for i in range(len(mono[0]))]
    x, t = Poly2.x(), Poly2.y()
    return Poly2.from_x(model.initial) + Poly2(grid) * (x - x**2) * t



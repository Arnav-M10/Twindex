"""Untrusted 2-D numerics: Chebyshev collocation Newton and exact candidates (numpy).

Solves -Laplace(u) + q f(u) = g on (0,1)^2 with u = 0 on the boundary, then
rounds the solution to an exact Poly2 that vanishes on the boundary EXACTLY:
u ~ x(1-x) y(1-y) s(x, y) with s in a tensor Chebyshev basis, s rounded to
dyadic rationals and converted to monomials in exact arithmetic. Nothing here is
trusted; the exact checker (twindex.elliptic2d) decides.
"""

from fractions import Fraction
from functools import lru_cache
from math import gcd

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .elliptic2d import Model2
from .poly2 import Poly2

__all__ = ["solve_bvp2", "to_candidate2", "candidate2"]


def _cheb_diff(n):
    """Lobatto points t_k = cos(pi k / n) on [-1, 1] and the differentiation matrix."""
    t = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.ones(n + 1)
    c[0] = c[-1] = 2
    c *= (-1.0) ** np.arange(n + 1)
    dt = t[:, None] - t[None, :]
    d = np.outer(c, 1 / c) / (dt + np.eye(n + 1))
    d -= np.diag(d.sum(axis=1))
    return t, d


def _q_values(model, theta, x, y):
    from math import comb

    t = np.asarray(theta, dtype=float)
    dx, dy = model.degree_x, model.degree_y
    bx = np.stack([comb(dx, j) * x**j * (1 - x) ** (dx - j) for j in range(dx + 1)])
    by = np.stack([comb(dy, k) * y**k * (1 - y) ** (dy - k) for k in range(dy + 1)])
    return np.einsum("jk,j...,k...->...", t.reshape(dx + 1, dy + 1), bx, by)


def _poly2_values(p, x, y):
    c = np.array([[float(v) for v in row] for row in p.coeffs]) if p.coeffs else np.zeros((1, 1))
    return np.polynomial.polynomial.polyval2d(x, y, c)


def _f(u, model, derivative=False):
    out = np.zeros_like(u)
    for m, a in model.nonlinearity:
        out += float(a) * (m * u ** (m - 1) if derivative else u**m)
    return out


def solve_bvp2(theta, model=None, n=16, tol=1e-12, max_iter=40):
    """Grid values U[i, j] = u(x_i, y_j) at Lobatto points x_i = (t_i + 1) / 2."""
    model = model or Model2()
    t, d = _cheb_diff(n)
    x = (t + 1) / 2
    d2 = (2 * d) @ (2 * d)  # d^2/dx^2 on [0, 1]
    eye = np.eye(n + 1)
    lap = np.kron(d2, eye) + np.kron(eye, d2)
    xx, yy = np.meshgrid(x, x, indexing="ij")
    q = _q_values(model, theta, xx, yy).ravel()
    g = _poly2_values(model.source, xx, yy).ravel()
    boundary = np.zeros((n + 1, n + 1), dtype=bool)
    boundary[0, :] = boundary[-1, :] = boundary[:, 0] = boundary[:, -1] = True
    b = boundary.ravel()
    u = (xx * (1 - xx) * yy * (1 - yy)).ravel() * 4 * np.max(np.abs(g), initial=1)
    for _ in range(max_iter):
        r = -lap @ u + q * _f(u, model) - g
        r[b] = u[b]
        if np.max(np.abs(r)) < tol:
            break
        jac = -lap + np.diag(q * _f(u, model, derivative=True))
        jac[b] = 0
        jac[b, b] = 1
        u = u - np.linalg.solve(jac, r)
    else:
        raise RuntimeError("2-D Newton did not converge")
    return u.reshape(n + 1, n + 1)


@lru_cache(maxsize=64)
def _shifted_cheb_rows(n):
    """Integer monomial coefficients of T_k(2x - 1), k < n (one row per k)."""
    rows = [(1,), (-1, 2)][:n]
    while len(rows) < n:
        prev, cur = rows[-2], rows[-1]
        nxt = [0] * (len(cur) + 1)
        for i, v in enumerate(cur):
            nxt[i] -= 2 * v
            nxt[i + 1] += 4 * v
        for i, v in enumerate(prev):
            nxt[i] -= v
        rows.append(tuple(nxt))
    return tuple(rows)


def _exact_shifted_cheb_to_monomial(coeffs):
    """Exact monomial coefficients (in x on [0,1]) of sum_k c_k T_k(2x - 1).

    Integer arithmetic over the common denominator: the shifted Chebyshev
    polynomials have integer coefficients, and fitted coefficients are dyadic.
    """
    coeffs = [Fraction(c) for c in coeffs]
    if not coeffs:
        return []
    den = 1
    for c in coeffs:
        den = den * c.denominator // gcd(den, c.denominator)
    nums = [c.numerator * (den // c.denominator) for c in coeffs]
    out = [0] * len(coeffs)
    for ck, row in zip(nums, _shifted_cheb_rows(len(coeffs)), strict=True):
        if ck:
            for i, v in enumerate(row):
                out[i] += ck * v
    return [Fraction(v, den) for v in out]


def to_candidate2(values, bits=52):
    """Exact Poly2 vanishing on the boundary, from grid values at Lobatto points."""
    n = values.shape[0] - 1
    t = np.cos(np.pi * np.arange(n + 1) / n)
    # tensor Chebyshev interpolation coefficients
    c = cheb.chebfit(t, values, n)              # along x for each y column
    c = cheb.chebfit(t, c.T, n).T               # along y
    # divide by x(1-x) along x and by y(1-y) along y: factor (T0 - T2)/8 in t
    factor = np.array([1 / 8, 0, -1 / 8])
    sx = np.array([cheb.chebdiv(c[:, j], factor)[0] for j in range(c.shape[1])]).T
    s = np.array([cheb.chebdiv(sx[i, :], factor)[0] for i in range(sx.shape[0])])
    scale = 1 << bits
    sq = [[Fraction(round(float(v) * scale), scale) for v in row] for row in s]
    # exact monomial conversion: rows are x-index, columns y-index
    mono_y = [_exact_shifted_cheb_to_monomial(row) for row in sq]
    cols = list(zip(*mono_y, strict=True))
    mono = [_exact_shifted_cheb_to_monomial(list(col)) for col in cols]  # [y][x]
    grid = [[mono[j][i] for j in range(len(mono))] for i in range(len(mono[0]))]
    x, y = Poly2.x(), Poly2.y()
    return Poly2(grid) * (x - x**2) * (y - y**2)


def candidate2(theta, model=None, n=16):
    return to_candidate2(solve_bvp2(theta, model, n))

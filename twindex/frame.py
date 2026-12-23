"""Stored frames: the exact long-horizon error test of THEORY Theorem 16.

A stored envelope (Theorem 14) bounds every state error by itself, so cancellation between the
states is lost and the bound grows with every cycle of an oscillator. A *frame* is a stored
polynomial matrix ``W(t)`` near a solution of ``W' = -W dF/du(t, p)``. In the coordinates
``v = W (u - p)`` the linear part of the error equation nearly vanishes, so ``v`` moves only by
the defect of the candidate, the residual of the frame and a quadratic term. This module
decides, in exact rational arithmetic, whether that argument proves ``|u_m - p_m| < r_m`` for
given constant radii ``r``.
"""
from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction

from .envelope import ExpansionLimit, Form, compose
from .linalg import exact_inverse
from .mpoly import MPoly
from .poly import Poly, bernstein_coeffs, sup_abs_bound

__all__ = ["abs_integral", "frame_bound"]

_GRID = 1 << 128


def _up(q: Fraction) -> Fraction:
    """Round an upper bound up to a multiple of 2**-128 (bounds only get weaker)."""
    return Fraction(-((-q.numerator * _GRID) // q.denominator), _GRID)


def _half(p: Poly, right: bool) -> Poly:
    """p(x/2) or p((1+x)/2)."""
    out = Poly()
    inner = Poly([Fraction(int(right), 2), Fraction(1, 2)])
    for c in reversed(p.coeffs):
        out = out * inner + c
    return out


def abs_integral(p: Poly, depth: int) -> Fraction:
    """Upper bound on the integral of |p| over [0, 1].

    The Bernstein basis functions are nonnegative and each has integral 1/(n+1). So the
    integral of p is the mean of its coefficients b_i, and that of |p| is at most the mean
    of the |b_i|, with equality if the b_i have one sign. Otherwise the interval is halved,
    ``depth`` times at most.
    """
    if not p.coeffs:
        return Fraction(0)
    b = bernstein_coeffs(p)
    if min(b) >= 0 or max(b) <= 0:
        return abs(sum(b, Fraction(0))) / len(b)
    if depth <= 0:
        return sum((abs(c) for c in b), Fraction(0)) / len(b)
    return (abs_integral(_half(p, False), depth - 1)
            + abs_integral(_half(p, True), depth - 1)) / 2


def frame_bound(f: Sequence[MPoly], states: Sequence[str], breaks: Sequence[Fraction],
                pieces: Sequence[Sequence[Poly]],
                frame: Sequence[Sequence[Sequence[Poly]]], radius: Sequence[Fraction],
                decay: Sequence[Fraction], start: Sequence[tuple[Fraction, Fraction]],
                depth: int) -> tuple[str | None, Fraction]:
    """Prove |u_m - p_m| < radius[m] on every segment, for one parameter (Theorem 16).

    ``f`` are polynomial right-hand sides over (t, states), ``frame[k][j][m]`` is the entry
    (j, m) of W on segment k, ``decay[j] >= 0`` is minus the j-th diagonal entry of J, and
    ``start`` holds an interval containing the initial value of every state. Returns
    (None, s) if proved, where s < 1 is the largest proved error divided by its radius, or
    (what failed, s).
    """
    n = len(states)
    zero = (0,) * n
    unit = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    jac = [[f[m].diff(s) for s in states] for m in range(n)]
    # Second derivatives, upper triangle only: (a, b, [d2 F_m / du_a du_b for each m]).
    second = []
    for a in range(n):
        for b in range(a, n):
            col = [jac[m][a].diff(states[b]) for m in range(n)]
            if any(c.terms for c in col):
                second.append((a, b, col))
    moved = [Fraction(0)] * n         # proved bounds on |v_j| = |(W e)_j| so far
    worst = Fraction(0)
    for k, ps in enumerate(pieces):
        w = frame[k]
        h = breaks[k + 1] - breaks[k]
        tp = Poly([breaks[k], h])
        args = [tp, *ps]
        if k == 0:
            first = [max(abs(p(0) - v) for v in start[m]) for m, p in enumerate(ps)]
            for j in range(n):
                moved[j] = sum((abs(w[j][m](0)) * first[m] for m in range(n)), Fraction(0))
        else:
            # e jumps by -(p+ - p-) and W by (W+ - W-): v+ - v- = (W+ - W-) e- - W+ (p+ - p-).
            jump = [p(0) - pieces[k - 1][m](1) for m, p in enumerate(ps)]
            for j in range(n):
                moved[j] += sum((abs(w[j][m](0) - frame[k - 1][j][m](1)) * radius[m]
                                 for m in range(n)), Fraction(0))
                moved[j] += abs(sum((w[j][m](0) * jump[m] for m in range(n)), Fraction(0)))
        defect = [ps[m].deriv().scale(1 / h) - f[m].compose(args) for m in range(n)]
        a_of_p = [[jac[m][i].compose(args) for i in range(n)] for m in range(n)]
        forms: list[Form] = [{zero: tp}]
        for m, p in enumerate(ps):
            forms.append({zero: p, unit[m]: Poly.const(radius[m])})
        curved = []
        for a, b, col in second:
            try:
                curved.append((a, b, [compose(c, forms, n) if c.terms else {} for c in col]))
            except ExpansionLimit as err:
                return f"segment {k}: {err}", worst
        for j in range(n):
            total = Fraction(0)
            # |(W rho)_j|, with the signs of the defect kept inside the sum.
            lead = Poly()
            for m in range(n):
                lead = lead + w[j][m] * defect[m]
            total += abs_integral(lead, depth)
            # |(W' + W A - J W)_{ji}| r_i: the residual of the frame.
            for i in range(n):
                res = w[j][i].deriv().scale(1 / h) + w[j][i].scale(decay[j])
                for m in range(n):
                    res = res + w[j][m] * a_of_p[m][i]
                total += abs_integral(res, depth) * radius[i]
            # |(W N)_j| <= 1/2 sum_{a,b} sup_tube |sum_m W_jm d2F_m/du_a du_b| r_a r_b.
            for a, b, shapes in curved:
                mixed: Form = {}
                for m in range(n):
                    for e, q in shapes[m].items():
                        mixed[e] = mixed.get(e, Poly()) + w[j][m] * q
                size = sum((abs_integral(q, depth) for q in mixed.values()), Fraction(0))
                total += size * radius[a] * radius[b] / (2 if a == b else 1)
            moved[j] = _up(moved[j] + h * total)
        # e = W^{-1} v. With V = W(1/2)^{-1}: e = V v + (I - V W) e, and in the norm
        # max_m |e_m| / r_m the last matrix has norm at most kappa on the segment.
        try:
            inv = exact_inverse([[w[j][m](Fraction(1, 2)) for m in range(n)] for j in range(n)])
        except ValueError:
            return f"segment {k}: the frame is singular at its midpoint", worst
        kappa = Fraction(0)
        for m in range(n):
            row = Fraction(0)
            for i in range(n):
                d = Poly.const(int(m == i))
                for j in range(n):
                    d = d - w[j][i].scale(inv[m][j])
                row += sup_abs_bound(d, depth) * radius[i]
            kappa = max(kappa, row / radius[m])
        if kappa >= 1:
            return f"segment {k}: the frame changes too much to be inverted (shorten it)", worst
        for m in range(n):
            size = sum((abs(inv[m][j]) * moved[j] for j in range(n)), Fraction(0))
            share = size / ((1 - kappa) * radius[m])
            worst = max(worst, share)
            if share >= 1:
                return f"segment {k}: the error bound does not stay inside the radius", worst
    return None, worst

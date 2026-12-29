"""Untrusted search for box certificates with affine weights, and the best possible fit.

``best_fit`` encloses the smallest worst-case misfit that any parameter of the box attains,

    b* = min over theta of max_i |h_i(u_theta(t_i)) - y_i| / b_i,

between a paving certificate (no parameter fits at the lower level) and a witness (this parameter
fits at the upper level). ``refute`` looks for the paving at a given level. Nothing here is
trusted: a candidate is kept only if the exact checker accepts it.
"""
from __future__ import annotations

import itertools
import math
import time
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass, replace
from fractions import Fraction
from functools import cache
from typing import Any

import numpy as np
from scipy.optimize import linprog

from .ode import ODECandidate, ODEModel, ODEProblem, check_witness_ode, make_certificate_ode
from .ode_bounds import (
    EnvelopeCandidate,
    _candidate_dict,
    check_box_ode,
    make_certificate_bounds_ode,
)
from .poly import Poly

__all__ = ["BestFit", "best_fit", "numerical_best_fit", "refute"]

SUB = 4                       # float points per segment
# (order in the parameters, segments per unit time, degree in time, bits), cheap first
PLANS = ((2, 4, 6, 26), (2, 8, 8, 36), (3, 8, 8, 40), (3, 16, 11, 52), (3, 24, 14, 60))


@cache
def powers(npar: int, top: int) -> tuple[tuple[int, ...], ...]:
    return tuple(a for q in range(top + 1)
                 for a in sorted((a for a in itertools.product(range(q + 1), repeat=npar)
                                  if sum(a) == q), reverse=True))


@cache
def _pairs(npar: int, left: int, right: int, top: int) -> tuple[Any, ...]:
    a, b = powers(npar, left), powers(npar, right)
    where = {m: i for i, m in enumerate(powers(npar, top))}
    rows = sorted((where[m], i, j) for i, x in enumerate(a) for j, y in enumerate(b)
                  if (m := tuple(u + v for u, v in zip(x, y, strict=True))) in where)
    out, ii, jj = np.array(rows).T
    first = np.flatnonzero(np.r_[True, out[1:] != out[:-1]])
    return ii, jj, first, out[first], len(where)


def _product(a: Any, b: Any, npar: int, left: int, right: int, top: int) -> Any:
    """Product of parameter series at many times (columns), cut at total order top."""
    ii, jj, first, out, size = _pairs(npar, left, right, top)
    res = np.zeros((size, max(a.shape[1], b.shape[1])))
    res[out] = np.add.reduceat(a[ii] * b[jj], first, axis=0)
    return res


@cache
def _time_pairs(npar: int, order: int, degree: int) -> tuple[Any, ...]:
    ii, jj, _, _, size = _pairs(npar, order, order, order)
    where = {m: i for i, m in enumerate(powers(npar, order))}
    mono = powers(npar, order)
    out = np.array([where[tuple(u + v for u, v in zip(mono[i], mono[j], strict=True))]
                    for i, j in zip(ii, jj, strict=True)])
    s, t = np.array([(s, t) for s in range(degree + 1) for t in range(degree + 1 - s)]).T
    n = degree + 1
    return ((ii[:, None] * n + s).ravel(), (jj[:, None] * n + t).ravel(),
            (out[:, None] * n + s + t).ravel(), size * n)


class FloatModel:
    """Float evaluation of the exact polynomials of an ODEProblem on parameter series."""

    def __init__(self, problem: ODEProblem):
        m = problem.model
        if m.lifted is not None and m.rational is None:
            raise ValueError("this search needs a polynomial or rational right-hand side "
                             "(no exp, log, sin or non-integer powers)")
        self.problem, self.n, self.npar = problem, len(m.user_states), len(m.params)
        self.direct = m.rational is None

        def floats(f: Any) -> list[tuple[tuple[int, ...], float]]:
            return [(e, float(c)) for e, c in f.terms.items()]
        rates = m.rational or tuple((f, None) for f in m.rhs)
        self.rhs = [floats(f) for f, _ in rates]
        self.jac = [[floats(f.diff(s)) for s in m.user_states] for f, _ in rates]
        self.den = [None if d is None else floats(d) for _, d in rates]
        self.den_jac = [[None if d is None else floats(d.diff(s)) for s in m.user_states]
                        for _, d in rates]
        self.initial = [floats(f) for f in m.initial]
        self.times = sorted({t for t, _, _ in problem.measurements if t > 0})
        obs = [m.observable(name) for _, name, _ in problem.measurements]
        self.obs = np.array([[float(sum(c for e, c in o.terms.items()
                                        if any(e) and e.index(1) == i)) for i in range(self.n)]
                             for o in obs])
        self.shift = np.array([float(sum(c for e, c in o.terms.items() if not any(e)))
                               for o in obs])
        self.at = np.array([float(t) for t, _, _ in problem.measurements])
        self.y = np.array([float(v) for _, _, v in problem.measurements])
        self.b = np.array([float(problem.bound(i)) for i in range(len(self.y))])

    # Series in the parameters, at many times.
    def series(self, terms: Any, states: Any, t: Any, centre: Any, half: Any, order: int,
               top: int) -> Any:
        """The polynomial at states of the given order in the parameters, cut at order top."""
        out = np.zeros((len(powers(self.npar, top)), len(t)))
        cut = min(1, top)
        for e, c in terms:
            factors = [(states[i], order) for i in range(len(states)) for _ in range(e[1 + i])]
            for j in range(self.npar):
                p = np.zeros((len(powers(self.npar, cut)), 1))
                p[0] = centre[j]
                if cut:
                    p[1 + j] = half[j]
                factors += [(p, cut)] * e[1 + len(states) + j]
            value, have = np.full((1, 1), c), 0
            for f, o in factors:
                nxt = min(top, have + o)
                value, have = _product(value, f, self.npar, have, o, nxt), nxt
            out[:len(value)] += value * t ** e[0]
        return out

    def rate(self, i: int, states: Any, t: Any, centre: Any, half: Any, order: int) -> Any:
        num = self.series(self.rhs[i], states, t, centre, half, order, order)
        if self.den[i] is None:
            return num
        den = self.series(self.den[i], states, t, centre, half, order, order)
        tail = den.copy()
        tail[0] = 0
        out = num / den[0]
        for _ in range(order):
            out = (num - _product(tail, out, self.npar, order, order, order)) / den[0]
        return out

    def beyond(self, states: Any, t: Any, centre: Any, half: Any, order: int) -> list[Any]:
        """Sizes of the coefficients of N - p' D above the order, for the family p."""
        out = []
        for i, f in enumerate(self.rhs):
            d, n = self.den[i], self.n
            high = max(sum(e[1:n + 1]) * order + sum(e[n + 1:]) + order * (d is not None)
                       for g in (f, d) if g is not None for e, _ in g)
            high = max(high, order)
            value = self.series(f, states, t, centre, half, order, high)
            if d is not None:
                low = self.series(d, states, t, centre, half, order, high)
                value = value - _product(self.rate(i, states, t, centre, half, order), low,
                                         self.npar, order, high, high)
            value[:len(powers(self.npar, order))] = 0
            out.append(np.abs(value))
        return out

    # Taylor series in time and parameters.
    def flow(self, centre: Any, half: Any, order: int, breaks: list[Fraction], degree: int
             ) -> Any:
        """Taylor coefficients [segment, state, monomial, power of tau], one order extra."""
        size, top = len(powers(self.npar, order)), degree + 1
        left, right, out, total = _time_pairs(self.npar, order, top)

        def times(a: Any, b: Any) -> Any:
            return np.bincount(out, a.ravel()[left] * b.ravel()[right], minlength=total
                               ).reshape(size, top + 1)
        one = np.zeros((size, top + 1))
        one[0, 0] = 1
        params = []
        for j in range(self.npar):
            p = centre[j] * one
            if order:
                p[1 + j, 0] = half[j]
            params.append(p)

        def value(terms: Any, clock: Any, xs: Any) -> Any:
            res = np.zeros((size, top + 1))
            for e, c in terms:
                v = None
                for x, k in zip([clock, *xs, *params], e, strict=True):
                    for _ in range(k):
                        v = x if v is None else times(v, x)
                res = res + c * (one if v is None else v)
            return res

        start = np.stack([self.series(f, [], np.zeros(1), centre, half, 0, order)[:, 0]
                          for f in self._initial_terms])
        segments = []
        for a, b in itertools.pairwise(breaks):
            h = float(b - a)
            clock = float(a) * one
            clock[0, 1] = h
            xs = np.zeros((self.n, size, top + 1))
            xs[:, :, 0] = start
            for k in range(top):
                new = []
                for i, f in enumerate(self.rhs):
                    r = value(f, clock, xs)
                    if self.den[i] is not None:
                        d = value(self.den[i], clock, xs)
                        inv = one / d[0, 0]
                        for _ in range(math.ceil(math.log2(order + top + 1)) + 1):
                            inv = times(inv, 2 * one - times(d, inv))
                        r = times(r, inv)
                    new.append(r[:, k])
                xs[:, :, k + 1] = h * np.array(new) / (k + 1)
                if not np.isfinite(xs).all() or np.abs(xs).max() > 1e12:
                    return None
            segments.append(xs)
            start = xs[:, :, :-1].sum(2)
        return np.array(segments)

    @property
    def _initial_terms(self) -> list[Any]:
        return [[((0, *e), c) for e, c in f] for f in self.initial]

    def bounds(self, terms: Any, low: Any, high: Any) -> tuple[float, float]:
        lo, hi = 0.0, 0.0
        for e, c in terms:
            a = b = c
            for v, k in enumerate(e):
                for _ in range(k):
                    ends = a * low[v], a * high[v], b * low[v], b * high[v]
                    a, b = min(ends), max(ends)
            lo, hi = lo + min(a, b), hi + max(a, b)
        return lo, hi


def _mesh(times: list[Fraction], per_unit: int) -> list[Fraction]:
    breaks = [Fraction(0)]
    for t in times:
        a = breaks[-1]
        n = max(1, math.ceil((t - a) * per_unit))
        breaks += [a + (t - a) * Fraction(i, n) for i in range(1, n + 1)]
    return breaks


def _errors(model: FloatModel, flow: Any, breaks: list[Fraction], centre: Any, half: Any,
            order: int, bits: int, slack: float = .12) -> Any:
    """Float upper solutions of the graded error bound, or None.

    Returns the coefficients [segment, power of tau, 2, state] of polynomials of degree SUB.

    Row 0 bounds what comes from time truncation and rounding, row 1 the part that is of order
    above ``order`` in the parameters; both use the matrix of the tube around their sum.
    """
    n, degree = model.n, flow.shape[3] - 2
    b = np.array([float(x) for x in breaks[:len(flow) + 1]])
    h = np.diff(b)
    tau = np.arange(SUB + 1) / SUB
    grid = np.vander(tau, degree + 1, increasing=True)
    values = np.einsum("ksmd,td->ksmt", flow[..., :-1], grid)      # segment, state, mono, point
    size = np.abs(values).sum(2).max((0, 2)) + 1e-12
    terms = len(powers(model.npar, order))
    cut = 2 * (degree + 1) * np.abs(flow[..., -1]).sum(2) / h[:, None]
    cut += (terms * degree * (degree + 1) / 2 * 2. ** -(bits + 1) + 2e-15 * size) / h[:, None]
    noise = 2. ** (3 - bits) * terms + 4e-15 * size
    ends = [(c - r, c + r) for c, r in zip(centre, half, strict=True)]
    far = np.abs(values[:, :, 1:]).sum(2)
    out = np.zeros((len(flow), SUB + 1, 2, n))
    grid4 = np.vander(tau, SUB + 1, increasing=True)
    inverse = np.linalg.pinv(grid4[:, :SUB])
    steps = np.arange(1, SUB + 1)[:, None, None]
    e = None
    for k in range(len(flow)):
        t = b[k] + h[k] * tau
        states = list(values[k])
        high = np.array([v.sum(0) for v in model.beyond(states, t, centre, half, order)])
        rates = [model.rate(i, states, t, centre, half, order) if model.den[i] else None
                 for i in range(n)]
        tiny = 1e-4 * high.max() + 1e-15
        floor = np.stack([noise * np.ones(n), tiny * np.ones(n)])
        e = 2 * floor if e is None else np.maximum(e + np.stack([noise * np.ones(n),
                                                                0 * noise * np.ones(n)]), floor)

        def field(p: int, e: Any, k: int = k, t: Any = t, high: Any = high, rates: Any = rates,
                  floor: Any = floor) -> Any:
            tube = 1.02 * e.sum(0) + far[k, :, p]
            mid = values[k, :, 0, p]
            low = [t[p], *(mid - tube), *(a for a, _ in ends)]
            top = [t[p], *(mid + tube), *(a for _, a in ends)]
            rate, size = np.zeros((2, n)), np.zeros((2, n))
            for i in range(n):
                sign, d = 1, 1.0
                if model.den[i]:
                    least, most = model.bounds(model.den[i], low, top)
                    if least <= 0 <= most:
                        return None
                    sign, d = (1, least) if least > 0 else (-1, -most)
                    move = np.abs(rates[i][1:, p]).sum()
                    speed = rates[i][0, p] - move, rates[i][0, p] + move
                # The small multiples of the floor keep the stored curves strictly rising.
                own = np.array([cut[k, i], high[i, p]]) + .02 * floor[:, i] / h[k]
                rate[:, i] += own
                size[:, i] += own
                for j in range(n):
                    lo, hi = model.bounds(model.jac[i][j], low, top)
                    if model.den[i]:
                        pr = [a * q for a in speed
                              for q in model.bounds(model.den_jac[i][j], low, top)]
                        lo, hi = sorted((sign * (lo - max(pr)), sign * (hi - min(pr))))
                    a = hi if i == j else max(-lo, hi)
                    rate[:, i] += a * e[:, j]
                    size[:, i] += abs(a) * e[:, j]
                rate[:, i] /= d
                size[:, i] /= d
            return rate, size
        # The checker tests slopes, so the curve is the integral of a cubic that lies above the
        # rate at the points; the rate depends on the curve, hence the iteration.
        curve = np.zeros((SUB + 1, 2, n))
        curve[0] = e
        for _ in range(12):
            at = np.einsum("pd,dqs->pqs", grid4, curve)
            if not (at > 0).all() or not (at.sum(1) <= size).all():
                return None
            fields = [field(p, at[p]) for p in range(SUB + 1)]
            if any(f is None for f in fields):
                return None
            rate = h[k] * np.array([f[0] for f in fields])
            room = h[k] * np.array([f[1] for f in fields])
            slope = np.einsum("pd,dqs->pqs", grid4[:, :SUB], steps * curve[1:])
            if (slope >= rate + .4 * slack * room).all():
                break
            goal = rate + slack * room
            fit = np.einsum("dp,pqs->dqs", inverse, goal)
            fit[0] += np.maximum(0, goal - np.einsum("pd,dqs->pqs", grid4[:, :SUB], fit)).max(0)
            curve[1:] = fit / steps
        else:
            return None
        out[k] = curve
        e = curve.sum(0)
    return out


def _weights(value: Any, terms: Any, monos: tuple[tuple[int, ...], ...], e0: Any, e1: Any,
             affine: bool = True, stages: int = 4, rounds: int = 25,
             part: Any = None) -> tuple[float, Any]:
    """Weights, slopes and relaxation that make the matrix of the positivity test definite.

    ``value`` holds the residuals and ``terms`` their coefficients, both divided by the bounds.
    The condition is linear in the unknowns for each test vector: cutting planes by eigenvectors,
    with iterative refinement of the linear programs. Returns the smallest eigenvalue in scaled
    coordinates (positive on success) and the solution.
    """
    npar = len(monos[0])
    # A certificate has one weight per datum: use the side that the centre is closer to missing.
    use = [(i, 1 if value[i] >= 0 else -1) for i in range(len(value))]
    r = np.array([s * value[i] - 1 - e0[i] for i, s in use])
    keep = np.argsort(-r)[:min(len(use), max(8, 2 * npar + 4))]
    use, r = [use[k] for k in keep], r[keep]
    count = len(use)
    coeff = np.array([[s * terms[a, i] for a in range(len(monos))] for i, s in use])
    loss = np.array([e1[i] for i, _ in use])
    zero = (0,) * npar
    total: dict[tuple[int, ...], list[tuple[int, float]]] = {}
    for j in range(count):
        for a, c in [(zero, r[j]), *zip(monos, coeff[j], strict=True)]:
            if not c:
                continue
            total.setdefault(a, []).append((j, c))
            if affine:
                for q in range(npar):
                    up = tuple(x + (i == q) for i, x in enumerate(a))
                    at = count + 2 * (j * npar + q)
                    total.setdefault(up, []).extend([(at, c), (at + 1, -c)])
    big = [q for q in total if sum(q) >= 3]
    relax = count + 2 * count * npar
    extra = relax + npar
    goal = extra + len(big)
    width, dim = goal + 1, npar + 1
    form = np.zeros((dim, dim, width))
    rows = np.zeros((len(big), width))
    for k, q in enumerate(big):
        for v, c in total[q]:
            rows[k, v] += c
        for i in [i + 1 for i, x in enumerate(q) for _ in range(x)][:2]:
            form[i, i, extra + k] -= .5
    for q, items in total.items():
        if sum(q) <= 2:
            i, j = ([0, 0] + [i + 1 for i, x in enumerate(q) for _ in range(x)])[-2:]
            for v, c in items:
                form[i, j, v] += c / 2
                form[j, i, v] += c / 2
    for q in range(npar):
        lo, hi = (-1., 1.) if part is None else part[q]
        form[0, 0, relax + q] += lo * hi
        form[0, q + 1, relax + q] -= (lo + hi) / 2
        form[q + 1, 0, relax + q] -= (lo + hi) / 2
        form[q + 1, q + 1, relax + q] += 1
        form[q + 1, q + 1, :count] -= 2 * loss
    sides = []
    for k in range(len(big)):
        for s in (1, -1):
            z = s * rows[k]
            z[extra + k] -= 1
            sides.append(z)
    for j in range(count):
        z = np.zeros(width)
        z[j] = -1
        z[count + 2 * j * npar:count + 2 * (j + 1) * npar] = 1
        sides.append(z)
    fixed = np.array(sides)
    free = np.ones(width, bool)
    if not affine:
        free[count:relax] = False
    x0 = np.zeros(width)
    x0[int(np.argmax(r))] = 1
    x0[extra:goal] = np.abs(rows @ x0)
    scale, step = np.ones(dim), 1.0
    unit = np.eye(dim)
    tests = [*unit, *(unit[i] + s * unit[j] for i in range(dim) for j in range(i)
                      for s in (1, -1))]

    def spectrum(x: Any) -> Any:
        return np.linalg.eigh((form @ x) * scale[:, None] * scale)
    best = (float(spectrum(x0)[0][0]), x0)
    cost = np.zeros(width)
    cost[goal] = -1
    one = np.zeros((1, width))
    one[0, :count] = 1
    for stage in range(stages):
        for it in range(rounds):
            u = np.array(tests)
            w = u * scale
            cuts = np.einsum("ki,kj,ijv->kv", w, w, form) / (u ** 2).sum(1)[:, None]
            left = -cuts
            left[:, goal] = 1
            bounds: list[tuple[float | None, float | None]] = []
            for v in range(width):
                if v == goal:
                    bounds.append((None, 1 / step))
                elif not free[v]:
                    bounds.append((0, 0))
                elif stage and v < extra:
                    bounds.append((max(-x0[v] / step, -1.), 1.))
                else:
                    bounds.append((-x0[v] / step, None))
            s = linprog(cost, np.vstack([fixed, left]),
                        np.r_[-(fixed @ x0) / step, (cuts @ x0) / step],
                        one, [(1 - x0[:count].sum()) / step], bounds=bounds, method="highs")
            if s.status != 0:
                break
            x = x0 + step * s.x
            top = step * s.x[goal]
            x[goal] = 0
            x = np.maximum(x, 0)
            x[extra:goal] = np.abs(rows @ x)
            low, vectors = spectrum(x)
            if low[0] > best[0]:
                best = (float(low[0]), x)
            if low[0] > .3 * top > 0 or (top <= 0 and it > 4):
                break
            tests += [vectors[:, q] for q in range(dim) if low[q] < top]
            if top - low[0] < 1e-8 * step:
                break
        x0 = best[1].copy()
        matrix = form @ x0
        h = max(float(np.abs(np.diag(matrix)[1:]).max()), 1e-12 * abs(matrix[0, 0]), 1e-300)
        old, scale = scale, np.r_[1 / math.sqrt(max(matrix[0, 0], 1e-9 * h)),
                                  np.full(npar, 1 / math.sqrt(h))]
        tests = [t * old / scale for t in tests][-60:]
        tests = [t / np.linalg.norm(t) for t in tests] + list(unit)
        best = (float(spectrum(x0)[0][0]), x0)
        if best[0] > .02 or (matrix[0, 0] < -1e-6 and stage):
            break
        step *= 3e-3
    x = best[1]
    slopes = x[count:relax].reshape(count, npar, 2)
    slopes = slopes[..., 0] - slopes[..., 1]
    return best[0], ({i: (s * x[j], s * slopes[j]) for j, (i, s) in enumerate(use)
                      if x[j] > 1e-13}, x[relax:extra])


def _margin(value: Any, terms: Any) -> float:
    """Best margin of constant weights with every monomial bounded by one (THEORY 15)."""
    count, size = len(value), len(terms)
    s = linprog(np.r_[1 - value, 1 + value, np.ones(size)],
                np.block([[terms, -terms, -np.eye(size)], [-terms, terms, -np.eye(size)]]),
                np.zeros(2 * size), np.r_[np.ones(2 * count), np.zeros(size)][None], [1.],
                bounds=(0, None), method="highs")
    return -float(s.fun) if s.status == 0 else -math.inf


def _fraction(x: float, bits: int = 50) -> Fraction:
    return Fraction(round(float(x) * 2 ** bits), 2 ** bits)


def _family(model: FloatModel, flow: Any, breaks: list[Fraction], half: tuple[Fraction, ...],
            order: int, bits: int) -> Any:
    """Exact pieces of every monomial, rounded so that each error over the box is 2**-bits."""
    monos = powers(model.npar, order)
    size = [math.prod((r ** x for r, x in zip(half, a, strict=True)), start=Fraction(1))
            for a in monos]
    pieces: list[list[tuple[Poly, ...]]] = [[] for _ in monos]
    for xs in flow:
        for m, out in enumerate(pieces):
            if not size[m]:
                out.append((Poly(),) * model.n)
                continue
            fine = 2 ** max(0, round(bits + math.log2(size[m])))
            out.append(tuple(Poly([Fraction(round(Fraction(float(c)) / size[m] * fine), fine)
                                   for c in xs[s, m, :-1]]) for s in range(model.n)))
    return monos, size, pieces


def _bars(curves: Any, jumps: Any) -> tuple[tuple[Poly, ...], ...]:
    """Rational error curves, lifted to cover the entry of each segment."""
    out: list[tuple[Poly, ...]] = []
    for k, block in enumerate(curves):
        row = []
        for s in range(block.shape[1]):
            least = float(np.abs(block[:2, s]).min()) or float(np.abs(block[:, s]).max())
            fine = 2 ** max(0, 14 - math.floor(math.log2(least)))
            p = Poly([Fraction(round(float(c) * fine), fine) for c in block[:, s]])
            if k:
                lift = out[-1][s](1) + jumps(k, s) - p(0)
                if lift > 0:
                    grain = fine * 2 ** 12
                    p = p + Fraction(math.ceil(lift * grain), grain)
            row.append(p)
        out.append(tuple(row))
    return tuple(out)


def _candidate(model: FloatModel, flow: Any, breaks: list[Fraction],
               half: tuple[Fraction, ...], order: int, bits: int, errors: Any,
               solution: Any, domain: Any = None) -> EnvelopeCandidate | ODECandidate:
    monos, size, pieces = _family(model, flow, breaks, half, order, bits)
    used = len(flow)

    def jump(k: int, s: int) -> Fraction:
        return sum((r * abs(q[k][s](0) - q[k - 1][s](1))
                    for r, q in zip(size, pieces, strict=True)), Fraction(0))
    bars = _bars(errors[:, :, 0], jump)
    rest = _bars(errors[:, :, 1], lambda k, s: Fraction(0))
    breaks = list(breaks[:used + 1])
    end = max(model.times)
    if breaks[-1] < end:                       # never reached: the box is excluded before
        breaks.append(end)
        pieces[0].append(tuple(Poly.const(p(1)) for p in pieces[0][-1]))
        for q in pieces[1:]:
            q.append((Poly(),) * model.n)
        bars, rest = (*bars, (Poly.const(1),) * model.n), (*rest, (Poly.const(1),) * model.n)
    if solution is None:
        return ODECandidate(tuple(breaks), tuple(pieces[0]), envelope=bars)
    base = ODECandidate(tuple(breaks), tuple(pieces[0]), Fraction(1))
    chosen, relax = solution
    top = max(abs(a) for a, _ in chosen.values())
    weights, slopes = [], []
    for i, (a, m) in chosen.items():
        w, row = _fraction(a / top), [_fraction(v / top) for v in m]
        if not w:
            continue
        reach = sum(map(abs, row), Fraction(0))
        if reach > abs(w):
            row = [v * abs(w) / reach for v in row]
        # Problem units: the search divides every residual by its bound.
        bound = model.problem.bound(i)
        weights.append((i, w / bound))
        slopes.append(tuple(v / bound for v in row))
    return EnvelopeCandidate(base, tuple(zip(monos[1:], map(tuple, pieces[1:]), strict=True)),
                             bars, tuple(weights), rest, tuple(slopes),
                             tuple(max(Fraction(0), _fraction(v / top)) for v in relax), domain)


def _exclude(model: FloatModel, box: Any, plans: Any = PLANS, depth: int = 3,
             domain: Any = None) -> tuple[EnvelopeCandidate | None, int]:
    """Try to exclude a box: (candidate accepted by the exact checker or None, axis to split).

    With a domain the family of solutions lives on that larger box.
    """
    leaf, part = box, None
    if domain is not None:
        box = domain
        part = [(float((2 * lo - a - b) / (b - a)), float((2 * hi - a - b) / (b - a)))
                if a < b else (-1., 1.) for (lo, hi), (a, b) in zip(leaf, box, strict=True)]
    centre = [float(a + b) / 2 for a, b in box]
    half = tuple((b - a) / 2 for a, b in box)
    wide = [float(r) for r in half]
    whole = [float(b - a) or 1. for a, b in model.problem.box]
    zero = np.zeros(len(model.y))
    axis = first_cut = None
    for order, per_unit, degree, bits in plans:
        breaks = _mesh(model.times, per_unit)
        flow = model.flow(centre, wide, order, breaks, degree)
        if flow is None:
            break
        monos = powers(model.npar, order)
        where = [next(k for k in range(len(flow)) if float(breaks[k + 1]) >= t - 1e-12)
                 for t in model.at]
        x = np.array([(t - float(breaks[k])) / float(breaks[k + 1] - breaks[k])
                      for t, k in zip(model.at, where, strict=True)])
        v = np.array([np.einsum("s,smd,d->m", model.obs[i], flow[where[i]][:, :, :-1],
                                x[i] ** np.arange(degree + 1)) / model.b[i]
                      for i in range(len(model.y))]).T
        value = v[0] + (model.shift - model.y) / model.b

        def solve(shrink: Any, e0: Any, e1: Any, upto: float = np.inf, affine: bool = True,
                  v: Any = v, value: Any = value, monos: Any = monos) -> Any:
            keep = np.flatnonzero(model.at <= upto)
            factor = np.array([math.prod(s ** k for s, k in zip(shrink, a, strict=True))
                               for a in monos])[:, None]
            low, got = _weights(value[keep], (v * factor)[1:, keep], monos[1:], e0[keep],
                                e1[keep], affine, part=part)
            return low, ({int(keep[i]): w for i, w in got[0].items()}, got[1])
        full = np.ones(model.npar)
        low = solve(full, zero, zero)[0]
        if low <= 0 or axis is None:              # where to halve
            # The parameter that moves some datum most, in units of its bound. Data up to the first
            # one that the centre misses clearly count; later ones only follow from it.
            off, moves = np.abs(value), np.abs(v)
            last = int(np.argmax(off > 1.5)) if (off > 1.5).any() else len(off) - 1
            fat = max(r / w for r, w in zip(wide, whole, strict=True)) / 200
            share = [float(moves[[m for m, a in enumerate(monos) if a[j]], :last + 1].sum(0).max())
                     if wide[j] / whole[j] >= fat else -math.inf for j in range(model.npar)]
            axis = int(np.argmax(share))
        if low <= 0:
            if order < 3 and low > -.02 or _coarse(model, centre, value):
                continue                          # a higher order or finer mesh may still help
            return None, axis
        # The earliest time by which the data exclude the box shortens the proof.
        first = next(t for t in sorted(set(model.at)) if t >= model.at.max()
                     or solve(full, zero, zero, t)[0] > .002)
        count = 1 + max(where[i] for i in range(len(model.at)) if model.at[i] <= first)
        errors = _errors(model, flow[:count], breaks, centre, wide, order, bits)
        # If the error bound is what fails, split where the lowest omitted order is largest.
        if first_cut is None:
            top = powers(model.npar, order + 1)
            terms = np.zeros(len(top))
            for d in model.beyond(list(np.transpose(flow[:count, :, :, 0], (1, 2, 0))),
                                  np.array([float(b) for b in breaks[:count]]), centre, wide,
                                  order):
                terms[:len(d)] += d.sum(1)[:len(top)]
            first_cut = [sum(terms[m] for m, a in enumerate(top) if sum(a) == order + 1 and a[j])
                         for j in range(model.npar)]
            if max(first_cut) > 0 and (np.abs(value) - np.abs(v[1:]).sum(0) > 1).any():
                axis = int(np.argmax(first_cut))
        if errors is None:
            continue
        e = np.zeros((2, len(model.at)))
        for i, t in enumerate(model.at):
            if t <= first:
                e[:, i] = 1.03 * (np.einsum("d,dqs->qs", x[i] ** np.arange(SUB + 1),
                                            errors[where[i]])
                                  @ np.abs(model.obs[i])) / model.b[i]
        low, solution = solve(full, e[0], e[1], first)
        if low <= 0:
            continue
        candidate = _candidate(model, flow[:count], breaks, half, order, bits, errors, solution,
                               domain)
        assert isinstance(candidate, EnvelopeCandidate)
        if check_box_ode(model.problem, leaf, candidate, depth).verdict.value == "VALID":
            return candidate, axis
    return None, (int(np.argmax([r / w for r, w in zip(wide, whole, strict=True)]))
                  if axis is None else axis)


def _coarse(model: FloatModel, centre: Any, value: Any) -> bool:
    """Whether the residuals are too inexact to judge a box so close to the best possible fit."""
    gap = abs(float(np.abs(value).max()) - 1)
    if gap > 1e-3:
        return False
    fine = _misfit(model, centre, per_unit=24, degree=14)
    return fine is not None and float(np.abs(fine[:, 0] - value).max()) > .01 * gap


def _misfit(model: FloatModel, theta: Any, per_unit: int = 6, degree: int = 10,
            order: int = 0) -> Any:
    """Residuals over their bounds at theta, and their gradient if ``order`` is 1."""
    breaks = _mesh(model.times, per_unit)
    flow = model.flow(list(theta), [1.] * model.npar, order, breaks, degree)
    if flow is None:
        return None
    ends = np.array([float(b) for b in breaks])
    out = []
    for i, t in enumerate(model.at):
        k = max(0, int(np.searchsorted(ends, t - 1e-12)) - 1)
        tau = (t - ends[k]) / (ends[k + 1] - ends[k])
        out.append(np.einsum("s,smd,d->m", model.obs[i], flow[k][:, :, :-1],
                             tau ** np.arange(degree + 1)))
    v = np.array(out)
    v[:, 0] += model.shift - model.y
    return v / model.b[:, None]


def numerical_best_fit(problem: ODEProblem, samples: int = 60, starts: int = 4, seed: int = 0,
                       guess: Any = ()) -> tuple[float, tuple[float, ...]]:
    """Floating-point minimax fit: (largest residual over its bound, parameters). No proof."""
    model = FloatModel(problem)
    low, high = (np.array([float(ab[k]) for ab in problem.box]) for k in (0, 1))
    rng = np.random.default_rng(seed)

    def misfit(theta: Any) -> float:
        with np.errstate(all="ignore"):
            v = _misfit(model, theta)
        return float("inf") if v is None else float(np.abs(v[:, 0]).max())
    logs = (low > 0) & (high > 20 * low)
    pool = [np.clip(np.array(g, float), low, high) for g in guess]
    for u in rng.random((samples, model.npar)):
        safe = np.where(logs, low, 1.)
        pool.append(np.where(logs, safe * (np.where(logs, high, 1.) / safe) ** u,
                             low + u * (high - low)))
    ranked = sorted(((misfit(x), k) for k, x in enumerate(pool)))
    best = (float("inf"), pool[0])
    for now, k in ranked[:starts]:
        x, radius = pool[k], .25 * (high - low)
        if not math.isfinite(now):
            continue
        for _ in range(120):
            v = _misfit(model, x, order=1)
            if v is None:
                break
            g = v[:, 1:]
            one = np.ones((len(v), 1))
            a, b = np.maximum(-radius, low - x), np.minimum(radius, high - x)
            s = linprog(np.r_[np.zeros(model.npar), 1.],
                        np.block([[g * radius, -one], [-g * radius, -one]]),
                        np.r_[-v[:, 0], v[:, 0]],
                        bounds=[*zip(a / np.where(radius, radius, 1),
                                     b / np.where(radius, radius, 1), strict=True), (None, None)],
                        method="highs")
            if s.status != 0:
                break
            step = np.clip(x + s.x[:-1] * radius, low, high)
            new = misfit(step)
            if new < now:
                gain, x, now = now - new, step, new
                radius = np.minimum(radius * 1.5, high - low)
                if gain < 1e-14 * now:
                    break
            else:
                radius = radius / 3
            if (radius <= 1e-13 * (high - low)).all():
                break
        if now < best[0]:
            best = (now, x)
    return best[0], tuple(float(v) for v in best[1])


def _at_level(problem: ODEProblem, level: Fraction) -> ODEProblem:
    """The same problem with every bound multiplied by level."""
    noise = None if problem.noise is None else tuple(level * v for v in problem.noise)
    return replace(problem, epsilon=level * problem.epsilon, noise=noise)


_MODEL: FloatModel | None = None
_NEAR: tuple[float, ...] = ()


def _start(problem: dict[str, Any], noise: list[str] | None, near: tuple[float, ...]) -> None:
    global _MODEL, _NEAR
    _NEAR = near
    _MODEL = FloatModel(ODEProblem(
        ODEModel(**problem["model"]), tuple(tuple(x) for x in problem["measurements"]),
        problem["epsilon"], tuple(tuple(x) for x in problem["box"]), problem["target"],
        None if noise is None else tuple(noise)))


def _reflected(box: Any, prior: Any, near: tuple[float, ...]) -> Any:
    """The box doubled across the faces of the prior on which the best point ``near`` lies.

    None if the box does not hold that point. Near it a family centred on the face is needed
    (THEORY Theorem 20).
    """
    out, moved = [], False
    for (lo, hi), (a, b), v in zip(box, prior, near, strict=True):
        tol = 1e-7 * float(b - a)
        if not float(lo) - tol <= v <= float(hi) + tol:
            return None
        if lo == a and v <= float(a) + tol and hi > lo:
            out.append((2 * lo - hi, hi))
            moved = True
        elif hi == b and v >= float(b) - tol and hi > lo:
            out.append((lo, 2 * hi - lo))
            moved = True
        else:
            out.append((lo, hi))
    return tuple(out) if moved else None


def _centred(model: FloatModel, near: tuple[float, ...]) -> tuple[Any, Any] | None:
    """The largest tried box around the best point ``near`` that one candidate excludes.

    As in the proof of THEORY Theorem 20 the family is centred at the point itself, also when
    the point lies on a face of the prior: the box is then the part inside the prior.
    """
    prior, centre = model.problem.box, []
    for v, (a, b) in zip(near, prior, strict=True):
        tol = 1e-7 * float(b - a)
        centre.append(a if v <= float(a) + tol else b if v >= float(b) - tol else Fraction(v))
    for k in range(2, 13):
        domain = tuple((c - (b - a) / 2 ** k, c + (b - a) / 2 ** k)
                       for c, (a, b) in zip(centre, prior, strict=True))
        leaf = tuple((max(lo, a), min(hi, b)) for (lo, hi), (a, b) in
                     zip(domain, prior, strict=True))
        with np.errstate(all="ignore"):
            found, _ = _exclude(model, leaf, domain=domain)
        if found is not None:
            return leaf, _candidate_dict(found)
    return None


def _job(box: Any) -> tuple[dict[str, Any] | None, int, float, list[float]]:
    assert _MODEL is not None
    with np.errstate(all="ignore"):
        found, axis = _exclude(_MODEL, box)
        if found is None and _NEAR:
            domain = _reflected(box, _MODEL.problem.box, _NEAR)
            if domain is not None:
                found, _ = _exclude(_MODEL, box, domain=domain)
        if found is not None:
            return _candidate_dict(found), axis, math.inf, []
        centre = [float(a + b) / 2 for a, b in box]
        v = _misfit(_MODEL, centre)
    return None, axis, math.inf if v is None else float(np.abs(v[:, 0]).max()), centre


class _Later:
    """A call that runs when its result is asked for."""

    def __init__(self, call: Callable[[Any], Any], box: Any) -> None:
        self.call, self.box = call, box

    def result(self) -> Any:
        return self.call(self.box)


class _Here:
    """Stands in for a process pool in the current process."""

    def __enter__(self) -> _Here:
        return self

    def __exit__(self, *_: Any) -> None:
        pass

    def submit(self, call: Callable[[Any], Any], box: Any) -> _Later:
        return _Later(call, box)

    def shutdown(self, **_: Any) -> None:
        pass


@dataclass
class Refutation:
    """Result of ``refute``: a certificate, a better fit that stops the search, or neither."""

    certificate: dict[str, Any] | None
    boxes: int
    open_boxes: int
    seconds: float
    fit: tuple[float, ...] | None = None


def refute(problem: ODEProblem, *, workers: int = 1, max_seconds: float = 3600,
           max_boxes: int = 9000, progress: Callable[[str], None] | None = None,
           near: tuple[float, ...] = ()) -> Refutation:
    """Search for a certificate that no parameter of the box meets every bound.

    ``near`` may name the parameters that come closest to fitting; it only steers the search.
    """
    if problem.horizon <= 0:
        raise ValueError("the search needs a measurement after t = 0")
    begin, tree = time.time(), {"status": "unresolved"}
    base = make_certificate_bounds_ode(problem, [], tree, 0)
    noise = None if problem.noise is None else [str(v) for v in problem.noise]
    candidates: list[dict[str, Any]] = []
    waiting: dict[Any, tuple[dict[str, Any], Any]] = {}
    better = None
    with (_Here() if workers == 1 else ProcessPoolExecutor(workers, initializer=_start,
                                                           initargs=(base["problem"], noise, near))
          ) as pool:
        if workers == 1:                       # no processes: works in any script or notebook
            _start(base["problem"], noise, near)
        node, rest = tree, problem.box
        first = _centred(FloatModel(problem), near) if near else None
        if first is not None:                  # cut the prior along the faces of that box
            for j, ends in enumerate(first[0]):
                for low, at in zip((True, False), ends, strict=True):
                    lo, hi = rest[j]
                    if not lo < at < hi:
                        continue
                    children = [{"status": "unresolved"}, {"status": "unresolved"}]
                    node.clear()
                    node.update(split=j, at=str(at), children=children)
                    sides = [tuple(s if i == j else ab for i, ab in enumerate(rest))
                             for s in ((lo, at), (at, hi))]
                    out, keep = (0, 1) if low else (1, 0)
                    waiting[pool.submit(_job, sides[out])] = (children[out], sides[out])
                    node, rest = children[keep], sides[keep]
            node.update(status="outside", candidate=len(candidates))
            candidates.append(first[1])
        else:
            waiting[pool.submit(_job, rest)] = (tree, rest)
        shown = begin
        while waiting:
            for job in ([next(iter(waiting))] if workers == 1 else
                        wait(waiting, timeout=5, return_when=FIRST_COMPLETED).done):
                node, box = waiting.pop(job)
                found, axis, misfit, centre = job.result()
                if found is not None:
                    node.update(status="outside", candidate=len(candidates))
                    candidates.append(found)
                    continue
                if misfit < 1:
                    better = tuple(centre)
                lo, hi = box[axis]
                mid = (lo + hi) / 2
                children = [{"status": "unresolved"}, {"status": "unresolved"}]
                node.clear()
                node.update(split=axis, at=str(mid), children=children)
                for child, side in zip(children, ((lo, mid), (mid, hi)), strict=True):
                    part = tuple(side if j == axis else ab for j, ab in enumerate(box))
                    waiting[pool.submit(_job, part)] = (child, part)
            now = time.time()
            if progress and now - shown > 10:
                shown = now
                progress(f"{now - begin:.0f} s: {len(candidates)} boxes excluded, "
                         f"{len(waiting)} open")
            if better or now - begin > max_seconds or len(candidates) + len(waiting) > max_boxes:
                pool.shutdown(wait=False, cancel_futures=True)
                break
    seconds = time.time() - begin
    if waiting:
        return Refutation(None, len(candidates), len(waiting), seconds, better)
    return Refutation({**base, "candidates": candidates}, len(candidates), 0, seconds)


@dataclass
class BestFit:
    """Proved enclosure of the best worst-case misfit, in multiples of the given bounds."""

    lower: Fraction | None             # no parameter of the box fits at this level
    upper: Fraction | None             # ``theta`` fits at this level
    theta: tuple[Fraction, ...] | None
    numerical: float
    refutation: dict[str, Any] | None
    witness: dict[str, Any] | None
    boxes: int
    seconds: float


def _decimal(x: float, step: float, up: bool) -> Fraction:
    digits = max(0, math.ceil(-math.log10(step)) + 1)
    return Fraction((math.ceil if up else math.floor)(x * 10 ** digits), 10 ** digits)


def _witness_candidate(problem: ODEProblem, theta: tuple[Fraction, ...]) -> ODECandidate | None:
    """A candidate with which the exact checker accepts that ``theta`` fits, if one is found."""
    model = FloatModel(problem)
    centre, half = [float(v) for v in theta], (Fraction(0),) * model.npar
    for per_unit, degree, bits in ((4, 8, 40), (8, 11, 50), (16, 13, 56), (32, 14, 60)):
        breaks = _mesh(model.times, per_unit)
        flow = model.flow(centre, [0.] * model.npar, 0, breaks, degree)
        errors = None if flow is None else _errors(model, flow, breaks, centre,
                                                   [0.] * model.npar, 0, bits)
        if errors is None:
            continue
        candidate = _candidate(model, flow, breaks, half, 0, bits, errors, None)
        assert isinstance(candidate, ODECandidate)
        if check_witness_ode(problem, theta, candidate, 3).verdict.value == "VALID":
            return candidate
    return None


def _witness(problem: ODEProblem, theta: tuple[Fraction, ...]) -> dict[str, Any] | None:
    candidate = _witness_candidate(problem, theta)
    return None if candidate is None else make_certificate_ode(problem, [(theta, candidate)])


def best_fit(problem: ODEProblem, *, digits: int = 3, workers: int = 1,
             max_seconds: float = 3600, seed: int = 0,
             progress: Callable[[str], None] | None = None) -> BestFit:
    """Enclose the smallest worst-case misfit over the box to about ``digits`` digits.

    Misfits are multiples of the bounds of ``problem``: the model fits its data if and only if
    the value is at most one.
    """
    if problem.horizon <= 0:
        raise ValueError("the search needs a measurement after t = 0")
    begin, guess, boxes = time.time(), [], 0
    while True:
        value, x = numerical_best_fit(problem, seed=seed, guess=guess)
        if not math.isfinite(value):
            return BestFit(None, None, None, value, None, None, 0, time.time() - begin)
        if value < 1e-8:                       # the model reproduces the data
            theta = tuple(min(max(Fraction(v).limit_denominator(10 ** 12), lo), hi)
                          for v, (lo, hi) in zip(x, problem.box, strict=True))
            upper = Fraction(1, 10 ** 6)
            witness = _witness(_at_level(problem, upper), theta)
            return BestFit(Fraction(0), upper if witness else None, theta, value, None, witness,
                           0, time.time() - begin)
        step = value * 10. ** -digits
        lower, upper = _decimal(value - step / 2, step, False), _decimal(value + step / 2, step,
                                                                         True)
        theta = tuple(min(max(Fraction(v).limit_denominator(10 ** (digits + 6)), lo), hi)
                      for v, (lo, hi) in zip(x, problem.box, strict=True))
        if progress:
            progress(f"numerical best fit {value:.10g} at {', '.join(f'{v:.6g}' for v in x)}; "
                     f"proving that it lies in [{float(lower)}, {float(upper)}]")
        witness = _witness(_at_level(problem, upper), theta)
        left = max_seconds - (time.time() - begin)
        if lower <= 0:
            return BestFit(Fraction(0), upper if witness else None, theta, value, None, witness, 0,
                           time.time() - begin)
        found = refute(_at_level(problem, lower), workers=workers, max_seconds=left,
                       progress=progress, near=x)
        boxes += found.boxes
        if found.fit is not None and len(guess) < 5:
            guess.append(found.fit)            # the search met a better fit: start again there
            continue
        return BestFit(lower if found.certificate else None, upper if witness else None, theta,
                       value, found.certificate, witness, boxes, time.time() - begin)

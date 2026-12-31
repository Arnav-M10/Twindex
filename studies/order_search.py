"""Pavings by candidates of any order in the parameters, for ODE models with polynomial or
rational right-hand sides (used as N/D on the model's own states).

Untrusted search. On each box it integrates the Taylor coefficients in the parameters, up to
total order Q, of the solution at the centre; integrates the comparison system of the error in
floating point; and, where that envelope excludes the box, builds an EnvelopeCandidate and keeps
it only if the exact checker accepts it.
"""
import functools
import gzip
import itertools
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache

import numpy as np
from scipy.integrate import solve_ivp

from twindex.ode import ODECandidate
from twindex.ode_bounds import (
    EnvelopeCandidate,
    _candidate_dict,
    check_box_ode,
    make_certificate_bounds_ode,
)
from twindex.poly import Poly

SUB = 4                                                # preview points per segment
# Degree, bits and expected defect of the stored coefficients: cheap first.
FITS = ((5, 24), (8, 40), (14, 60))                      # degree in time, bits
MAX_DEPTH = 190                                        # the checkers accept 200 levels
SLACK = (.08, .25)                                     # inflation of the float envelope


@cache
def powers(npar, top):
    return tuple(a for q in range(top + 1)
                 for a in sorted((a for a in itertools.product(range(q + 1), repeat=npar)
                                  if sum(a) == q), reverse=True))


@cache
def table(npar, left, right, top):
    """Index pairs of a product cut at total order top, grouped by the result."""
    a, b = powers(npar, left), powers(npar, right)
    where = {m: i for i, m in enumerate(powers(npar, top))}
    rows = sorted((where[m], i, j) for i, x in enumerate(a) for j, y in enumerate(b)
                  if (m := tuple(u + v for u, v in zip(x, y, strict=True))) in where)
    out, ii, jj = np.array(rows).T
    first = np.flatnonzero(np.r_[True, out[1:] != out[:-1]])
    return ii, jj, first, out[first], len(where)


def product(a, b, npar, left, right, top):
    ii, jj, first, out, size = table(npar, left, right, top)
    res = np.zeros((size, max(a.shape[1], b.shape[1])))
    res[out] = np.add.reduceat(a[ii] * b[jj], first, axis=0)
    return res


class Model:
    """Float evaluation of the polynomials of an ODEProblem on truncated parameter series."""

    def __init__(self, problem):
        m = self.exact = problem.model
        if m.lifted is not None and m.rational is None:
            raise ValueError('polynomial or rational models only')
        self.problem, self.n, self.npar = problem, len(m.user_states), len(m.params)

        def floats(f):
            return [(e, float(c)) for e, c in f.terms.items()]
        rates = m.rational or [(f, None) for f in m.rhs]
        self.rhs = [floats(f) for f, _ in rates]
        self.jac = [[floats(f.diff(s)) for s in m.user_states] for f, _ in rates]
        self.den = [d and floats(d) for _, d in rates]
        self.den_jac = [[d and floats(d.diff(s)) for s in m.user_states] for _, d in rates]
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

    def parameter(self, centre, half, j, order):
        p = np.zeros((len(powers(self.npar, order)), 1))
        p[0] = centre[j]
        if order:
            unit = tuple(int(i == j) for i in range(self.npar))
            p[powers(self.npar, order).index(unit)] = half[j]
        return p

    def series(self, terms, states, centre, half, order, top):
        """The polynomial at the series states (of the given order), cut at order top."""
        size, width = len(powers(self.npar, top)), states[0].shape[1] if states else 1
        out = np.zeros((size, width))
        for e, c in terms:
            e = e[-(len(states) + self.npar):]
            factors = [(states[i], order) for i in range(len(states)) for _ in range(e[i])]
            factors += [(self.parameter(centre, half, j, min(1, top)), min(1, top))
                        for j in range(self.npar) for _ in range(e[len(states) + j])]
            value, have = np.full((1, 1), c), 0
            for f, o in factors:
                nxt = min(top, have + o)
                value, have = product(value, f, self.npar, have, o, nxt), nxt
            out[:len(value)] += value
        return out

    def rate(self, i, states, centre, half, order):
        """Right-hand side i at the series states, cut at their order."""
        num = self.series(self.rhs[i], states, centre, half, order, order)
        if self.den[i] is None:
            return num
        den = self.series(self.den[i], states, centre, half, order, order)
        tail = den.copy()
        tail[0] = 0
        out = num / den[0]
        for _ in range(order):
            out = (num - product(tail, out, self.npar, order, order, order)) / den[0]
        return out

    def defects(self, states, centre, half, order, top=None):
        """Coefficients above the order of N - p' D (or of f - p') for the family p, D ~ 1."""
        out = []
        for i, f in enumerate(self.rhs):
            d = self.den[i]
            high = top or max(sum(e[1:self.n + 1]) * order + sum(e[self.n + 1:]) + order * bool(g)
                              for g in (f, d) if g for e, _ in g)
            value = self.series(f, states, centre, half, order, high)
            if d:
                low = self.series(d, states, centre, half, order, high)
                value = value - product(self.rate(i, states, centre, half, order), low,
                                        self.npar, order, high, high)
            value[:len(powers(self.npar, order))] = 0
            out.append(np.abs(value))
        return out

    def jets(self, centre, half, order, max_step=np.inf):
        size = len(powers(self.npar, order))
        y0 = np.concatenate([self.series(f, [], centre, half, 0, order)[:, 0]
                             for f in self.initial])

        def field(_, y):
            s = [v[:, None] for v in y.reshape(self.n, size)]
            return np.concatenate([self.rate(i, s, centre, half, order)[:, 0]
                                   for i in range(self.n)])
        return solve_ivp(field, (0, float(self.times[-1])), y0, rtol=1e-12, atol=1e-15,
                         max_step=max_step, dense_output=True, method='DOP853').sol

    def bounds(self, terms, low, high):
        """Interval evaluation of a polynomial on arrays of state and parameter ranges."""
        lo, hi = 0.0, 0.0
        for e, c in terms:
            a, b = c, c
            for v, k in enumerate(e[1:]):
                for _ in range(k):
                    ends = a * low[v], a * high[v], b * low[v], b * high[v]
                    a, b = np.minimum.reduce(ends), np.maximum.reduce(ends)
            lo, hi = lo + np.minimum(a, b), hi + np.maximum(a, b)
        return lo, hi


def mesh(times, per_unit):
    """Breaks at every measurement time and at most 1/per_unit apart."""
    breaks = [Fraction(0)]
    for t in times:
        a = breaks[-1]
        n = max(1, math.ceil((t - a) * per_unit))
        breaks += [a + (t - a) * Fraction(i, n) for i in range(1, n + 1)]
    return breaks


def envelope(model, sol, centre, half, order, gap, per_unit, fit, slack, reserve=.001):
    """Float solution of the comparison system of the error, inflated by slack.

    Returns (segments needed, values at SUB + 1 points of each segment and state), or None if
    no datum with a positive gap excludes the box before the bound blows up. The gap must also
    exceed the share reserve of the bound, so sharper claims need a smaller one.
    """
    n = model.n
    b = np.array([float(x) for x in mesh(model.times, per_unit)])
    t = np.r_[(b[:-1, None] + np.diff(b)[:, None] * np.arange(SUB) / SUB).ravel(), b[-1]]
    y = sol(t).reshape(n, -1, len(t))
    states = list(y)
    cut = np.array([d.sum(0) for d in model.defects(states, centre, half, order)])
    errors = fit_error(model, sol, centre, half, order, b, *fit)
    cut += np.repeat(errors, SUB, 1)[:, np.minimum(np.arange(len(t)), len(t) - 2)]
    cut[:, SUB:-1:SUB] = np.maximum(cut[:, SUB:-1:SUB], cut[:, SUB - 1:-2:SUB])
    # Neither the bound nor its slope may fall below the rounding of the float solution.
    sizes = np.abs(y).sum(1).max(1) + 1e-9
    noise = max(2. ** (4 - fit[1]), 1e-14) * sizes
    cut += 4e-12 * slack * sizes[:, None]
    speed = [model.rate(i, states, centre, half, order) if d else None
             for i, d in enumerate(model.den)]
    mid, far = y[:, 0], np.abs(y[:, 1:]).sum(1)
    ends = [(c - r, c + r) for c, r in zip(centre, half, strict=True)]
    due = {}
    for i in np.flatnonzero(gap > 0):
        due.setdefault(int(np.argmin(np.abs(t - model.at[i]))), []).append(i)

    def field(k, e):
        low = [*(mid[:, k] - far[:, k] - e), *(a for a, _ in ends)]
        high = [*(mid[:, k] + far[:, k] + e), *(a for _, a in ends)]
        out = cut[:, k].copy()
        for i in range(n):
            sign = 1
            if model.den[i]:
                least, most = model.bounds(model.den[i], low, high)
                if least <= 0 <= most:
                    return np.full(n, np.inf)
                sign = 1 if least > 0 else -1
                size = min(abs(least), abs(most))
                move = np.abs(speed[i][1:, k]).sum()
                rate = speed[i][0, k] - move, speed[i][0, k] + move
            for j in range(n):
                lo, hi = model.bounds(model.jac[i][j], low, high)
                if model.den[i]:
                    prods = [a * b for a in rate
                             for b in model.bounds(model.den_jac[i][j], low, high)]
                    lo, hi = sorted((sign * (lo - max(prods)), sign * (hi - min(prods))))
                out[i] += (hi if i == j else max(-lo, hi)) * e[j]
            if model.den[i]:
                out[i] /= size
        return out
    scale = np.abs(mid).max(1) + 1e-9
    values = [2 * noise]
    for k, dt in enumerate(np.diff(t)):
        e = values[-1]
        f = field(k, e)
        if not np.isfinite(f).all():
            return None
        rate = np.maximum(f, field(k + 1, np.maximum(e + dt * f, noise)))
        e = np.maximum(e + dt * (rate + slack * np.abs(rate)), noise)
        if not (e <= scale).all():
            return None
        values.append(e)
        for i in due.get(k + 1, []):
            if gap[i] > 1.03 * (np.abs(model.obs[i]) @ e) + reserve * model.b[i]:
                segments = k // SUB + 1
                grid = np.array(values)
                return segments, np.array([grid[s * SUB:(s + 1) * SUB + 1]
                                           for s in range(segments)])
    return None


def fit_error(model, sol, centre, half, order, breaks, degree, bits):
    """Bound of the defect that candidate adds on each segment: fit error and rounding.

    Rounding every coefficient to 2**-bits changes the time derivative by at most
    sum_m m 2**-(bits + 1) / h for each monomial in the parameters.
    """
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 4))) / 2
    fine = np.linspace(0, 1, 2 * degree + 5)
    pinv = np.linalg.pinv(np.vander(nodes, degree, increasing=True))
    back = np.vander(fine, degree, increasing=True) @ pinv

    def slopes(at):
        times = (breaks[:-1, None] + np.diff(breaks)[:, None] * at).ravel()
        states = list(sol(times).reshape(model.n, -1, len(times)))
        return [model.rate(s, states, centre, half, order).reshape(-1, len(breaks) - 1, len(at))
                for s in range(model.n)]

    terms = len(powers(model.npar, order))
    rounding = terms * degree * (degree + 1) / 2 * 2. ** -(bits + 1) / np.diff(breaks)
    return np.array([1.5 * np.abs(f - g @ back.T).sum(0).max(1) + rounding
                     for f, g in zip(slopes(fine), slopes(nodes), strict=True)])


def fitted(values, pinv, bits):
    """Polynomial through the values, coefficients rounded to 2**-bits of their size."""
    size = float(np.abs(values).max())
    if size == 0:
        return Poly()
    fine = 2 ** max(0, bits - math.ceil(math.log2(size)))
    return Poly([Fraction(round(float(x) * fine), fine) for x in pinv @ values])


def candidate(model, sol, centre, half, order, per_unit, segments, bars, degree, bits):
    """Stored family and envelope on the first segments of the mesh.

    Each coefficient is the integral of a polynomial fit of the right-hand side, started at
    the end of the previous segment, so that neither the interpolation error of the float
    solution nor jumps enter the defect.
    """
    n, monos = model.n, powers(model.npar, order)
    breaks = mesh(model.times, per_unit)
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 4))) / 2
    pinv = np.linalg.pinv(np.vander(nodes, degree, increasing=True))
    pinv_bars = np.linalg.pinv(np.vander(np.linspace(0, 1, SUB + 1), 4, increasing=True))
    size = [math.prod(r ** x for r, x in zip(half, a, strict=True)) for a in monos]
    # Coefficients of (theta - c)^a are rounded so that the error over the box is 2**-bits.
    fine = [2 ** max(0, round(bits + math.log2(v))) if v else 1 for v in size]
    exact = [Fraction(1)] * len(monos)
    for m, a in enumerate(monos):
        for r, x in zip(half, a, strict=True):
            exact[m] *= Fraction(r) ** x
    pieces, tubes = [[] for _ in monos], []
    for k in range(segments):
        a, b = float(breaks[k]), float(breaks[k + 1])
        y = sol(a + (b - a) * nodes).reshape(n, len(monos), -1)
        if not k:
            end = y[:, :, 0]
        slopes = [model.rate(s, list(y), centre, half, order) for s in range(n)]
        coeffs = np.array([[np.r_[end[s, m], (b - a) * (pinv @ slopes[s][m])
                                  / np.arange(1, degree + 1)] for m in range(len(monos))]
                           for s in range(n)])
        end = coeffs.sum(2)
        for m, out in enumerate(pieces):
            out.append(tuple(Poly([Fraction(round(x * fine[m]), fine[m]) for x in
                                   coeffs[s, m] / size[m]]) if size[m] else Poly()
                             for s in range(n)))
        row = []
        for s in range(n):
            bar = fitted(bars[k][:, s], pinv_bars, 20)
            if k:                                      # lift to cover the previous exit and jump
                entry = tubes[-1][s](1) + sum(
                    (e * abs(out[k][s](0) - out[k - 1][s](1))
                     for e, out in zip(exact, pieces, strict=True)), Fraction(0))
            else:                                      # rounding of the initial values
                entry = Fraction(len(monos), 2 ** bits) + Fraction(
                    1e-15 * float(np.abs(y[s, :, 0]).sum()))
            lift = max(Fraction(0), entry - bar(0))
            if lift:
                bar = bar + Fraction(math.ceil(lift * 2 ** 60), 2 ** 60)
            row.append(bar)
        tubes.append(tuple(row))
    breaks = breaks[:segments + 1]
    if breaks[-1] < model.times[-1]:                   # never used: the box is excluded before
        breaks.append(model.times[-1])
        pieces[0].append(tuple(Poly.const(p(1)) for p in pieces[0][-1]))
        for out in pieces[1:]:
            out.append((Poly(),) * n)
        tubes.append((Poly.const(1),) * n)
    base = ODECandidate(breaks, pieces[0], Fraction(1))
    return EnvelopeCandidate(base, tuple(zip(monos[1:], map(tuple, pieces[1:]), strict=True)),
                             tuple(tubes))


@functools.cache
def load(make, args):
    """The problem make(*args), built once in each worker (its polynomials do not pickle)."""
    return Model(make(*args))


def settle(args):
    """Try to exclude a box: (candidate, True without check, 'missed' or None; axis to split)."""
    source, order, box, options = args
    model = load(*source)
    centre = [float(lo + hi) / 2 for lo, hi in box]
    half = [float(hi - lo) / 2 for lo, hi in box]
    sol = model.jets(centre, half, order)
    y = sol(model.at).reshape(model.n, -1, len(model.at))
    values = np.einsum('is,smi->mi', model.obs, y)     # coefficient m of datum i
    off, moves = np.abs(values[0] + model.shift - model.y), np.abs(values)
    gap = off - moves[1:].sum(0) - model.b
    found = exclude(model, model.problem, box, order, options, centre, half, sol, gap)
    if found is not None and found != 'missed':
        return found, None
    if (gap > 0).any():                                # clear of a datum: the tube failed
        t = np.linspace(0, model.at[np.argmax(gap > 0)], 60)
        states = list(sol(t).reshape(model.n, -1, len(t)))
        top = order + 1
        cut = sum(d.max(1) for d in model.defects(states, centre, half, order, top))
        monos = powers(model.npar, top)
        share = [sum(cut[m] for m, a in enumerate(monos) if sum(a) == top and a[j])
                 for j in range(model.npar)]
    elif options.get('missed_rule'):
        wide = off > model.b
        monos = powers(model.npar, order)
        share = [(moves[[m for m, a in enumerate(monos) if a[j]]] / model.b).sum(0)
                 [wide if wide.any() else slice(None)].max() for j in range(model.npar)]
    else:
        clear = off > 1.5 * model.b
        last = np.argmax(clear) if clear.any() else len(clear) - 1
        monos = powers(model.npar, order)
        share = [(moves[[m for m, a in enumerate(monos) if a[j]], :last + 1]
                  / model.b[:last + 1]).sum(0).max() for j in range(model.npar)]
    if options.get('widest'):                          # plain rule, for comparisons only
        share = [float((hi - lo) / (top - low)) for (lo, hi), (low, top)
                 in zip(box, model.problem.box, strict=True)]
    if options.get('guard'):                           # no slivers: they would never be settled
        wide = [float((hi - lo) / (top - low)) for (lo, hi), (low, top)
                in zip(box, model.problem.box, strict=True)]
        share = [s if w >= max(wide) / options['guard'] else -math.inf
                 for s, w in zip(share, wide, strict=True)]
    if options.get('slab') and found is None and not (gap > 0).any():
        at = slab(model, order, box, options, values)      # what one datum refutes at once
        if at:
            return found, at
    return found, int(np.argmax(share))


def slab(model, order, box, options, values):
    """(axis, cut) for a wide slab along a side that one datum refutes, or None.

    Slabs are proposed by samples of the expansion at the centre of the box, widest first, and
    confirmed by the float envelope of the slab itself; after a failure 0.7 of the width is
    tried. Slabs thinner than options['slab'] of the box, and slivers, are not used.
    """
    npar, monos = model.npar, powers(model.npar, order)
    grid = np.linspace(-1, 1, 7)
    sides = [float((hi - lo) / (top - low)) for (lo, hi), (low, top)
             in zip(box, model.problem.box, strict=True)]

    def allowed(j, width):
        return width >= options['slab'] and (
            sides[j] * min(width, 1 - width) >= max(sides) / options.get('thin', 20))

    def refuted(j, side, width):
        line = side * (1 - width * (1 - grid))
        pts = np.array(np.meshgrid(*[line if i == j else grid for i in range(npar)],
                                   indexing='ij')).reshape(npar, -1)
        terms = np.array([np.prod([pts[i] ** a[i] for i in range(npar)], 0) for a in monos])
        off = values.T @ terms + (model.shift - model.y)[:, None]
        b = model.b[:, None]
        return ((off > b).all(1) | (off < -b).all(1)).any()

    queue = []
    for j in range(npar):
        for side in (-1, 1):
            width = next((k / 20 for k in range(19, 0, -1) if refuted(j, side, k / 20)), 0)
            queue.append((width, j, side))
    for _ in range(options.get('tries', 5)):
        width, j, side = queue.pop(queue.index(max(queue)))
        queue.append((.7 * width, j, side))
        if not allowed(j, width):
            continue
        lo, hi = box[j]
        share = Fraction(round(width * 1024), 1024)
        cut = hi - share * (hi - lo) if side > 0 else lo + share * (hi - lo)
        part = [ab if i != j else ((cut, hi) if side > 0 else (lo, cut))
                for i, ab in enumerate(box)]
        centre = [float(a + b) / 2 for a, b in part]
        half = [float(b - a) / 2 for a, b in part]
        sol = model.jets(centre, half, order)
        y = sol(model.at).reshape(model.n, -1, len(model.at))
        v = np.einsum('is,smi->mi', model.obs, y)
        gap = np.abs(v[0] + model.shift - model.y) - np.abs(v[1:]).sum(0) - model.b
        fine = {**options, 'preview': True,
                'meshes': options.get('slab_meshes', options['meshes'][-2:]),
                'fits': options.get('fits', FITS)[-1:]}
        if exclude(model, model.problem, part, order, fine, centre, half, sol, gap):
            return j, cut
    return None


def exclude(model, problem, box, order, options, centre, half, sol, gap):
    if not (gap > 0).any():
        return None
    failed, reserve = None, options.get('reserve', .001)
    for degree, bits in options.get('fits', FITS):
        # Cheapest mesh first, by the number of segments that the exact checker must bound.
        plans = [(found[0], per_unit, found[1]) for per_unit in options['meshes']
                 if (found := envelope(model, sol, centre, half, order, gap, per_unit,
                                       (degree, bits), SLACK[0], reserve))]
        if plans and options.get('preview'):
            return True
        for segments, per_unit, bars in sorted(plans, key=lambda x: x[0])[:4]:
            for slack in SLACK:
                if slack != SLACK[0]:
                    again = envelope(model, sol, centre, half, order, gap, per_unit,
                                     (degree, bits), slack, reserve)
                    if again is None:
                        break
                    segments, bars = again
                cand = candidate(model, sol, centre, half, order, per_unit, segments, bars,
                                 degree, bits)
                if check_box_ode(problem, box, cand, 3).verdict.value == 'VALID':
                    return _candidate_dict(cand)
                failed = 'missed'
    return failed


def pave(make, args, order, options, workers, keep=None, limit=1e9, cap=10 ** 6):
    """Bisect until every box outside the slab keep = (lo, hi) of the target is excluded.

    The problem is make(*args); make must be importable by the worker processes.
    """
    problem = make(*args)
    start, tree, target = time.monotonic(), {'status': 'unresolved'}, problem.target
    level, cands, kept, missed, count, depth = (
        [(tree, problem.box)], [], [], 0, 0, 0)
    with ProcessPoolExecutor(workers) as pool:
        while level and time.monotonic() - start < limit and count + len(level) < cap:
            depth += 1
            if depth > MAX_DEPTH:
                stuck = [[float(v) for v in ab] for ab in level[0][1]]
                raise RuntimeError(f'{len(level)} boxes undecided, such as {stuck}')
            todo = []
            for node, box in level:
                if keep and keep[0] <= box[target][0] and box[target][1] <= keep[1]:
                    kept.append(box[target])
                else:
                    todo.append((node, box))
            level = []
            jobs = pool.map(settle, [((make, args), order, box, options) for _, box in todo],
                            chunksize=min(8, 1 + len(todo) // (8 * workers)))
            for i, ((node, box), (cand, axis)) in enumerate(zip(todo, jobs, strict=True)):
                if time.monotonic() - start > limit:
                    level += todo[i:]
                    pool.shutdown(wait=False, cancel_futures=True)
                    break
                if cand is True or isinstance(cand, dict):
                    node.update(status='outside', candidate=count)
                    count += 1
                    cands.append(cand)
                    continue
                missed += cand == 'missed'
                lo, hi = box[target]
                cut = next((v for v in keep or () if lo < v < hi), None)
                if cut:
                    axis, mid = target, cut
                elif isinstance(axis, tuple):
                    axis, mid = axis
                else:
                    mid = sum(box[axis]) / 2
                kids = [{'status': 'unresolved'}, {'status': 'unresolved'}]
                node.clear()
                node.update(split=axis, at=str(mid), children=kids)
                for kid, side in zip(kids, ((box[axis][0], mid), (mid, box[axis][1])),
                                     strict=True):
                    level.append((kid, tuple(side if j == axis else ab
                                             for j, ab in enumerate(box))))
            print(f'  {time.monotonic() - start:.0f} s: {count} excluded, {len(level)} open',
                  file=sys.stderr, flush=True)
    return {'tree': tree, 'candidates': cands, 'kept': kept, 'missed': missed,
            'open': len(level), 'seconds': time.monotonic() - start}


def save(problem, out, path):
    """Write the paving as a certificate; returns the outer hull of the target, or None."""
    kept = out['kept']
    hull = (min(lo for lo, _ in kept), max(hi for _, hi in kept)) if kept else None
    cert = {**make_certificate_bounds_ode(problem, [], out['tree'],
                                          hull[1] - hull[0] if hull else 0),
            'candidates': out['candidates']}
    raw = json.dumps(cert, separators=(',', ':')).encode()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(raw, 9, mtime=0))
    print(path.name, path.stat().st_size // 1024, 'KiB', hull and [float(v) for v in hull],
          flush=True)
    return hull


def summary(label, out):
    print(f'{label}: {len(out["candidates"])} excluded, {len(out["kept"])} kept,',
          f'{out["open"]} open, {out["missed"]} missed, {out["seconds"]:.0f} s', flush=True)

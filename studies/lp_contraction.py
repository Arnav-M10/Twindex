"""Boxes needed by linear programs with contraction, as the bound approaches the best fit.

The method of Paulen, Villanueva and Chachuat (IMA J. Math. Control Inform. 33, 2016), here on the
polynomial enclosures of this package: on a box all data are imposed at once on a polyhedral
relaxation of the polynomials (McCormick envelopes of products, chords and tangents of squares);
two linear programs for each parameter shrink the box, again as long as its volume falls by more
than 20 per cent; an infeasible program excludes the box; otherwise it is halved. Everything is in
floating point, without a certificate, which favours this method in the comparison. By duality each
infeasible program, and each slab that contraction cuts off, is an exclusion with constant weights,
so a paving in the format of this package would need ``boxes`` + ``slabs`` leaves.

    PYTHONPATH=.:studies python studies/lp_contraction.py MODEL SHARE GAP [MAX_BOXES] [SECONDS]

Arguments as in box_counts.py; SHIFT=0..3 in the environment places the box, see
one_datum_floor.py. With START=1 the first box is, as in the certified search, the largest of a list
of boxes around the best fit that can be excluded, and the rest is cut along its faces (box
centred, SHIFT=0). With RULE=B a box is halved as in the certified searches (search_limit.py): the
side whose parameter moves some datum most, among the data up to the first that the centre misses
clearly; otherwise the relatively longest side. All rows: results/lp_contraction.json.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as F

import flu_models
import numpy as np
from one_datum_floor import SHIFTS
from scipy.optimize import linprog

import twindex.search_limit as search
from twindex.ode import ODEProblem

TOLERANCE = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}
RULE = os.environ.get("RULE", "longest")
TANGENTS = (-1., -.5, 0., .5, 1.)


def relaxation(npar, order):
    """Rows (g, h) with g.w <= h, valid for all monomials w of x in [-1, 1]^npar."""
    monos = search.powers(npar, order)[1:]
    at, rows = {a: k for k, a in enumerate(monos)}, []

    def add(terms, h):
        g = np.zeros(len(monos))
        for a, c in terms:
            g[at[a]] += c
        rows.append((g, h))
    for a in monos:
        if sum(a) < 2:
            continue
        for j in range(npar):
            if not a[j]:
                continue
            one = tuple(int(i == j) for i in range(npar))
            rest = tuple(x - y for x, y in zip(a, one, strict=True))
            if rest == one:                                      # a square
                add([(a, 1.)], 1.)
                for z in TANGENTS:
                    add([(one, 2 * z), (a, -1.)], z * z)
                continue
            for s in (1, -1):                                    # (1 + s u)(1 + t x) >= 0
                for t in (1, -1):
                    add([(rest, -s), (one, -t), (a, -s * t)], 1.)
    return np.array([g for g, _ in rows]).reshape(-1, len(monos)), np.array([h for _, h in rows])


def enclosures(model, box):
    """For each order and mesh: coefficients of the residuals and their error bounds."""
    centre = [(a + b) / 2 for a, b in box]
    wide = [(b - a) / 2 for a, b in box]
    for order, per_unit, degree, bits in search.PLANS:
        breaks = search._mesh(model.times, per_unit)
        flow = model.flow(centre, wide, order, breaks, degree)
        if flow is None:
            continue
        errors = search._errors(model, flow, breaks, centre, wide, order, bits)
        if errors is None:
            continue
        value, slack = [], []
        for i, t in enumerate(model.at):
            k = next(k for k in range(len(flow)) if float(breaks[k + 1]) >= t - 1e-12)
            x = (t - float(breaks[k])) / float(breaks[k + 1] - breaks[k])
            v = np.einsum("s,smd,d->m", model.obs[i], flow[k][:, :, :-1],
                          x ** np.arange(degree + 1)) / model.b[i]
            v[0] += (model.shift[i] - model.y[i]) / model.b[i]
            e = np.einsum("d,dqs->qs", x ** np.arange(search.SUB + 1), errors[k])
            value.append(v)
            slack.append((e @ np.abs(model.obs[i])).sum() / model.b[i])
        yield order, np.array(value), np.array(slack)


def contract(model, box, programs):
    """The box shrunk by the linear programs, or None if one of them is infeasible."""
    best = box
    for order, value, slack in enclosures(model, box):
        g, h = relaxation(len(box), order)
        data = np.vstack([value[:, 1:], -value[:, 1:]])
        room = np.concatenate([1 + slack - value[:, 0], 1 + slack + value[:, 0]])
        size = np.abs(data).sum(1)
        if (room < -size).any():                                 # one datum refutes the box
            return None
        use = room < size                                        # the other rows are redundant
        if not use.any():                                        # a finer mesh may still help
            continue
        rows = np.vstack([g, data[use] / size[use, None]])       # scaled for the solver's tolerance
        right = np.concatenate([h, room[use] / size[use]])
        out = []
        for j, (lo, hi) in enumerate(box):
            ends = []
            for sign in (1, -1):
                cost = np.zeros(rows.shape[1])
                cost[j] = sign
                programs[0] += 1
                found = linprog(cost, A_ub=rows, b_ub=right, bounds=(-1, 1), method="highs",
                                options=TOLERANCE)
                if found.status == 2:
                    return None
                ends.append(sign * found.fun if found.status == 0 else -float(sign))
            mid, half = (lo + hi) / 2, (hi - lo) / 2
            out.append((max(lo, mid + half * ends[0] - 1e-9 * half),
                        min(hi, mid + half * ends[1] + 1e-9 * half)))
        best = [(max(a, c), min(b, d)) for (a, b), (c, d) in zip(best, out, strict=True)]
        if volume(best) < .8 * volume(box):
            break
    return best


def side(model, box, whole):
    """The side to halve."""
    share = [(b - a) / (d - c) for (a, b), (c, d) in zip(box, whole, strict=True)]
    if RULE == "B":                      # as in search_limit._exclude
        order, per_unit, degree, _ = search.PLANS[0]
        breaks = search._mesh(model.times, per_unit)
        flow = model.flow([(a + b) / 2 for a, b in box], [(b - a) / 2 for a, b in box], order,
                          breaks, degree)
        if flow is not None:
            v = []
            for i, t in enumerate(model.at):
                k = next(k for k in range(len(flow)) if float(breaks[k + 1]) >= t - 1e-12)
                x = (t - float(breaks[k])) / float(breaks[k + 1] - breaks[k])
                v.append(np.einsum("s,smd,d->m", model.obs[i], flow[k][:, :, :-1],
                                   x ** np.arange(degree + 1)) / model.b[i])
            v = np.array(v)
            off = np.abs(v[:, 0] + (model.shift - model.y) / model.b)
            last = int(np.argmax(off > 1.5)) if (off > 1.5).any() else len(off) - 1
            monos, fat = search.powers(len(box), order), max(share) / 200
            share = [np.abs(v[:last + 1][:, [m for m, a in enumerate(monos) if a[j]]]).sum(1).max()
                     if share[j] >= fat else -1. for j in range(len(box))]
    return int(np.argmax(share))


def cuts(box, new):
    return sum((c - a > 1e-6 * (b - a)) + (b - d > 1e-6 * (b - a))
               for (a, b), (c, d) in zip(box, new, strict=True))


def volume(box):
    return math.prod(hi - lo for lo, hi in box)


def shrink(model, box, programs):
    """Contraction repeated as long as it pays: (box or None if excluded, slabs, rounds)."""
    rounds = slabs = 0
    while True:
        rounds += 1
        new = contract(model, box, programs)
        if new is None:
            return None, slabs, rounds
        slabs += cuts(box, new)
        small, box = volume(new) > .8 * volume(box), new
        if small:
            return box, slabs, rounds


def around(model, whole, near, programs):
    """The first box of the certified search (search_limit._centred) for these programs."""
    rounds = 0
    for k in range(2, 13):
        box = [(max(a, x - (b - a) / 2 ** k), min(b, x + (b - a) / 2 ** k))
               for x, (a, b) in zip(near, whole, strict=True)]
        new, slabs, more = shrink(model, box, programs)
        rounds += more
        if new is None:
            rest, outside = list(whole), []
            for j, (lo, hi) in enumerate(box):
                a, b = rest[j]
                outside += [[side if i == j else ab for i, ab in enumerate(rest)]
                            for side in ((a, lo), (hi, b)) if side[1] > side[0]]
                rest[j] = (lo, hi)
            return outside, slabs, rounds
    return None, 0, rounds


def count(problem, limit, seconds, near=None):
    model, begin, programs = search.FloatModel(problem), time.time(), [0]
    whole = [(float(a), float(b)) for a, b in problem.box]
    todo, excluded, rounds, slabs = [whole], 0, 0, 0
    if near is not None:
        outside, slabs, rounds = around(model, whole, near, programs)
        if outside is not None:
            todo, excluded = outside, 1
    while todo and excluded + len(todo) <= limit and time.time() - begin < seconds:
        new, cut, more = shrink(model, todo.pop(), programs)
        slabs, rounds = slabs + cut, rounds + more
        if new is None:
            excluded += 1
            continue
        j = side(model, new, whole)
        mid = sum(new[j]) / 2
        for half in ((new[j][0], mid), (mid, new[j][1])):
            todo.append([half if i == j else ab for i, ab in enumerate(new)])
    return {"boxes": excluded, "slabs": slabs, "open": len(todo), "enclosures": rounds,
            "programs": programs[0], "seconds": round(time.time() - begin)}


def main():
    np.seterr(all="ignore")
    name, share, gap = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else 4000
    seconds = float(sys.argv[5]) if len(sys.argv) > 5 else 1800
    shift = int(os.environ.get("SHIFT", 1))
    p = flu_models.problem(name, 1)
    best, at = search.numerical_best_fit(p, samples=60, starts=4)
    if share:
        box = []
        for x, (lo, hi), move in zip(at, p.box, SHIFTS[shift], strict=False):
            h = share * float(hi - lo) / 2
            c, h = (F(round(v * 2 ** 30), 2 ** 30) for v in (x + move * h, h))
            box.append((max(lo, c - h), min(hi, c + h)))
        p = ODEProblem(p.model, p.measurements, p.epsilon, box, 0)
        best, at = search.numerical_best_fit(p, samples=40, starts=4, guess=[at])
    level = F(round(best * (1 - gap) * 10 ** 12), 10 ** 12)
    start = os.environ.get("START") == "1"
    row = count(search._at_level(p, level), limit, seconds, at if start else None)
    print(json.dumps({"model": name, "local": share, "shift": shift * (share > 0),
                      "first box at the best fit": start, "s": gap,
                      **({"cuts": RULE} if RULE != "longest" else {}), **row}), flush=True)


if __name__ == "__main__":
    main()

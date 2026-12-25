"""How few boxes could a test with one datum per box need, if its ranges were exact?

The parameter box is halved until one datum refutes each piece, across the relatively longest side
or across the side whose halves come closest to a refutation. A piece is halved only if, for every
datum, some sampled parameter of the piece meets the bound or two sampled parameters miss it on
different sides: then no test with one datum can exclude the piece, however tight its enclosures.
So the counts are what these ways of halving need with exact ranges (floating point: classical
Runge-Kutta, whose own best fit defines the gap). For the local boxes the count is repeated in a
parallelepiped of the same volume whose edges follow the gradients of the active data.

Run: PYTHONPATH=.:studies python studies/one_datum_floor.py model gap [gap ...]
Writes studies/results/one_datum_floor_MODEL.json.
"""
import itertools
import json
import os
import sys
from pathlib import Path

import flu_models
import numpy as np
from scipy.optimize import linprog
from weighted_audit import simulate

from twindex.ode_bounds import make_certificate_bounds_ode

CAP = 100_000
RESULTS = Path(__file__).resolve().parent / "results"


def best_fit(miss, start, box):
    """Minimise the worst miss by linear programs in a shrinking region around the best point."""
    x, wide = np.array(start, float), np.ptp(box, axis=1)
    worst, reach = np.abs(miss(x[None])).max(), .02
    for _ in range(200):
        step = 1e-6 * wide
        r = miss(x[None])[:, 0]
        slope = np.array([(miss((x + d)[None]) - miss((x - d)[None]))[:, 0] / 2e-6
                          for d in np.diag(step)]).T
        one = np.ones((len(r), 1))
        room = [(max(-reach, (lo - v) / w), min(reach, (hi - v) / w))
                for v, w, (lo, hi) in zip(x, wide, box, strict=True)]
        got = linprog([0] * len(x) + [1], A_ub=np.vstack([np.hstack([slope, -one]),
                                                          np.hstack([-slope, -one])]),
                      b_ub=np.r_[-r, r], bounds=[*room, (0, None)])
        new = np.clip(x + got.x[:-1] * wide, box[:, 0], box[:, 1])
        value = np.abs(miss(new[None])).max()
        if value < worst:
            x, worst = new, value
        else:
            reach /= 3
        if reach < 1e-12:
            break
    return worst, x


def count(miss, box, bound, side, rule="margin", basis=None, origin=0.):
    """Pieces needed; ``basis`` holds the edge directions of the pieces (default: the axes)."""
    npar, wide = len(box), np.ptp(box, axis=1)
    basis = np.eye(npar) if basis is None else basis
    grid = np.array(list(itertools.product(np.linspace(0, 1, side), repeat=npar)))
    halves = [[grid[:, k] <= .5, grid[:, k] >= .5] for k in range(npar)]
    low, high, done = box[None, :, 0], box[None, :, 1], 0
    while len(low):
        out, axes = [], []
        size = max(1, 40_000 // len(grid))
        for k in range(0, len(low), size):
            a, b = low[k:k + size], high[k:k + size]
            r = miss(origin + (a[:, None] + (b - a)[:, None] * grid).reshape(-1, npar) @ basis.T)
            r = r.reshape(len(r), len(a), len(grid))
            out.append(((r.min(2) > bound) | (r.max(2) < -bound)).any(0))
            if rule == "margin":                       # the halves closest to a refutation
                gain = np.array([sum(np.maximum(r[:, :, h].min(2), -r[:, :, h].max(2)).max(0)
                                     for h in pair) for pair in halves])
                share = ((b - a) / wide).T
                gain[share < share.max(0) / 200] = -np.inf          # no needles, as in the search
                axes.append(gain.argmax(0))
            else:
                axes.append(((b - a) / wide).argmax(1))
        out, axis = np.concatenate(out), np.concatenate(axes)
        done, low, high, axis = done + int(out.sum()), low[~out], high[~out], axis[~out]
        if done + len(low) > CAP:
            return done + len(low), False
        rows = np.arange(len(low))
        middle, left, right = (low[rows, axis] + high[rows, axis]) / 2, high.copy(), low.copy()
        left[rows, axis] = right[rows, axis] = middle
        low, high = np.vstack([low, right]), np.vstack([left, high])
    return done, True


def aligned(miss, box, at, best):
    """Edges along the kernel W of the active gradients, and dual to as many of them as needed.

    Returns the directions and a box of the same half-widths, in units of the parameter box.
    """
    wide = np.ptp(box, axis=1)
    slope = np.array([(miss((at + d)[None]) - miss((at - d)[None]))[:, 0]
                      for d in np.diag(1e-5 * wide)]).T / 2e-5
    active = np.flatnonzero(np.abs(np.abs(miss(at[None])[:, 0]) - best) < 1e-4 * best)
    unit = slope[active] / np.linalg.norm(slope[active], axis=1)[:, None]
    _, size, turn = np.linalg.svd(unit)
    rank = int((size > 1e-3).sum())
    print("active", active, "singular values", size, flush=True)
    rows = max(itertools.combinations(range(len(unit)), rank),
               key=lambda c: abs(np.linalg.det(np.vstack([unit[list(c)], turn[rank:]]))))
    edges = np.linalg.inv(np.vstack([unit[list(rows)], turn[rank:]]))
    edges /= np.linalg.norm(edges, axis=0)
    half = .5 * np.ones(len(at)) / abs(np.linalg.det(edges)) ** (1 / len(at))    # same volume
    return wide[:, None] * edges, np.c_[-half, half]


# Offsets of the box from the best fit, in half widths. With 0 the best fit lies on the cuts of
# every bisection, which is not typical and favours some tests; the others are arbitrary.
SHIFTS = ((0., 0., 0.), (.31, -.23, .17), (-.13, .37, -.29), (.41, .19, -.07))


def setting(name, shift=1):
    """Residuals over the bound, the box of Table 3, and the best fit of a model."""
    p = flu_models.problem(name, 1)
    model = make_certificate_bounds_ode(p, [], {"status": "unresolved"}, 0)["problem"]["model"]
    days = [int(t) for t, _, _ in p.measurements]
    data = np.array([float(v) for _, _, v in p.measurements])
    scale = float(p.epsilon if not isinstance(p.epsilon, tuple) else p.epsilon[0])

    def miss(theta):
        return (simulate(model, theta, days) - data[:, None]) / scale
    box = np.array([[float(a), float(b)] for a, b in p.box])
    rng = np.random.default_rng(0)
    start = box[:, 0] + rng.random((4000, len(box))) * np.ptp(box, axis=1)
    order = np.abs(miss(start)).max(0).argsort()[:6]
    best, at = min((best_fit(miss, start[k], box) for k in order), key=lambda g: g[0])
    if name != "sir":                                    # the box of Table 3: a tenth of each width
        half = np.ptp(box, axis=1) / 20
        mid = at + half * SHIFTS[shift]
        box = np.c_[np.maximum(box[:, 0], mid - half), np.minimum(box[:, 1], mid + half)]
    print(name, "best", best, at, flush=True)
    return miss, box, best, at


def main():
    name, rows = sys.argv[1], []
    shift = int(os.environ.get("SHIFT", 1))
    miss, box, best, at = setting(name, shift)
    side = 9 if len(box) == 2 else 5
    edges, around = aligned(miss, box, at, best)
    around = around * (1 + np.outer(SHIFTS[shift][:len(at)], [-1, 1]))
    for gap in map(float, sys.argv[2:]):
        level = (1 - gap) * best
        row = {"model": name, "s": gap, "longest side": count(miss, box, level, side, "longest"),
               "best side": count(miss, box, level, side)}
        row["aligned, best side"] = count(miss, around, level, side, basis=edges, origin=at)
        rows.append(row)
        print(row, flush=True)
    (RESULTS / f"one_datum_floor_{name}{'_centred' * (not shift)}.json").write_text(
        json.dumps({"best": best, "shift": shift, "at": list(at), "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()

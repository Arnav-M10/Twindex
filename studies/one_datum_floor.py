"""How few boxes could a test with one datum per box need, if its ranges were exact?

The parameter box is halved along its relatively widest side until one datum refutes each piece.
A piece is halved only if, for every datum, some sampled parameter of the piece meets the bound or
two sampled parameters miss it on different sides: then no test with one datum can exclude the
piece, however tight its enclosures. So the counts are lower estimates for this way of halving
(floating point: classical Runge-Kutta, whose own best fit defines the gap).

Run: PYTHONPATH=.:studies python studies/one_datum_floor.py model gap [gap ...]
Writes studies/results/one_datum_floor_MODEL.json.
"""
import itertools
import json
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


def count(miss, box, bound, side):
    npar, wide = len(box), np.ptp(box, axis=1)
    grid = np.array(list(itertools.product(np.linspace(0, 1, side), repeat=npar)))
    low, high, done = box[None, :, 0], box[None, :, 1], 0
    while len(low):
        out = []
        size = max(1, 40_000 // len(grid))
        for k in range(0, len(low), size):
            a, b = low[k:k + size], high[k:k + size]
            r = miss((a[:, None] + (b - a)[:, None] * grid).reshape(-1, npar))
            r = r.reshape(len(r), len(a), len(grid))
            out.append(((r.min(2) > bound) | (r.max(2) < -bound)).any(0))
        out = np.concatenate(out)
        done, low, high = done + int(out.sum()), low[~out], high[~out]
        if done + len(low) > CAP:
            return done + len(low), False
        rows, axis = np.arange(len(low)), ((high - low) / wide).argmax(1)
        middle, left, right = (low[rows, axis] + high[rows, axis]) / 2, high.copy(), low.copy()
        left[rows, axis] = right[rows, axis] = middle
        low, high = np.vstack([low, right]), np.vstack([left, high])
    return done, True


def main():
    name, rows = sys.argv[1], []
    p = flu_models.problem(name, 1)
    model = make_certificate_bounds_ode(p, [], {"status": "unresolved"}, 0)["problem"]["model"]
    days = [int(t) for t, _, _ in p.measurements]
    data = np.array([float(v) for _, _, v in p.measurements])
    scale = float(p.epsilon if not isinstance(p.epsilon, tuple) else p.epsilon[0])

    def miss(theta):
        return (simulate(model, theta, max(days))[np.array(days) - 1] - data[:, None]) / scale
    box = np.array([[float(a), float(b)] for a, b in p.box])
    rng = np.random.default_rng(0)
    start = box[:, 0] + rng.random((4000, len(box))) * np.ptp(box, axis=1)
    order = np.abs(miss(start)).max(0).argsort()[:6]
    best, at = min((best_fit(miss, start[k], box) for k in order), key=lambda g: g[0])
    if name != "sir":                                    # the box of Table 2: a tenth of each width
        half = np.ptp(box, axis=1) / 20
        box = np.c_[np.maximum(box[:, 0], at - half), np.minimum(box[:, 1], at + half)]
    print(name, "best", best, at, flush=True)
    for gap in sys.argv[2:]:
        boxes, finished = count(miss, box, (1 - float(gap)) * best, 9 if len(box) == 2 else 5)
        rows.append({"model": name, "s": float(gap), "boxes": boxes, "finished": finished})
        print(rows[-1], flush=True)
    (RESULTS / f"one_datum_floor_{name}.json").write_text(
        json.dumps({"best": best, "at": list(at), "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()

"""How few boxes could one datum per box need if boxes without an optimum may be discarded too?

As one_datum_floor.py (exact ranges on samples, floating point, no proof), with a second way to
drop a box: the first-order conditions fail in it. Data that can be active somewhere in the box are
those whose largest residual reaches the smallest worst misfit in the box. If one direction, which
points into the parameter box at its faces, lowers all of them at every sample, whatever the point,
the box holds no minimiser of the worst misfit. The minimum then lies in another box, so the
boxes together still prove the claim, but such a box is not shown to be infeasible by itself.

Run: PYTHONPATH=.:studies python studies/first_order_floor.py model gap [gap ...]
Writes studies/results/first_order_floor_MODEL.json.
"""
import itertools
import json
import os
import sys

import numpy as np
from one_datum_floor import RESULTS, setting
from scipy.optimize import linprog

CAP = 5_000


def descent(slopes, low, high, box):
    """Is there a direction, inward at the faces of the box, along which all slopes are negative?"""
    npar = len(box)
    size = np.linalg.norm(slopes, axis=1)
    if not size.all():
        return False
    room = [(0. if lo <= a else -1., 0. if hi >= b else 1.)
            for lo, hi, (a, b) in zip(low, high, box, strict=True)]
    got = linprog([0.] * npar + [1.], A_ub=np.c_[slopes / size[:, None], -np.ones(len(slopes))],
                  b_ub=np.zeros(len(slopes)), bounds=[*room, (-1, None)], method="highs")
    return got.status == 0 and got.fun < -1e-7


def count(miss, box, bound, side):
    """(boxes refuted by one datum, boxes without an optimum, finished)."""
    npar, wide = len(box), np.ptp(box, axis=1)
    grid = np.array(list(itertools.product(np.linspace(0, 1, side), repeat=npar)))
    halves = [[grid[:, k] <= .5, grid[:, k] >= .5] for k in range(npar)]
    todo, refuted, idle = [(box[:, 0], box[:, 1])], 0, 0
    while todo:
        if refuted + idle + len(todo) > CAP:
            return refuted, idle, False
        low, high = todo.pop()
        x = low + (high - low) * grid
        r = miss(x)
        if ((r.min(1) > bound) | (r.max(1) < -bound)).any():
            refuted += 1
            continue
        step = 1e-3 * (high - low)
        slope = np.stack([(miss(x + d) - miss(x - d)) / 2e-3 for d in np.diag(step)], 2)
        floor = np.abs(r).max(0).min()
        rows = np.concatenate([sign * slope[(sign * r).max(1) >= floor].reshape(-1, npar)
                               for sign in (1, -1)])
        if descent(rows, low, high, box):
            idle += 1
            continue
        gain = np.array([sum(np.maximum(r[:, h].min(1), -r[:, h].max(1)).max() for h in pair)
                         for pair in halves])
        share = (high - low) / wide
        gain[share < share.max() / 200] = -np.inf
        k = int(gain.argmax())
        middle = (low[k] + high[k]) / 2
        left, right = high.copy(), low.copy()
        left[k] = right[k] = middle
        todo += [(low, left), (right, high)]
    return refuted, idle, True


def main():
    name, rows = sys.argv[1], []
    miss, box, best, at = setting(name, int(os.environ.get("SHIFT", 1)))
    for gap in map(float, sys.argv[2:]):
        refuted, idle, done = count(miss, box, (1 - gap) * best, 9 if len(box) == 2 else 5)
        rows.append({"model": name, "s": gap, "refuted by one datum": refuted,
                     "without an optimum": idle, "finished": done})
        print(rows[-1], flush=True)
        (RESULTS / f"first_order_floor_{name}.json").write_text(
            json.dumps({"best": best, "at": list(at), "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()

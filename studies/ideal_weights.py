"""How many boxes would weighted sums of the data need, if the solutions were known exactly?

A box counts as excluded if a linear program finds weights with which the weighted residuals
are positive at every point of a grid on the box: constant weights, or weights that are affine on
the box and keep their sign. Other boxes are halved along the relatively longest side. Floating
point and sampled, so no proof; the difference from the certified counts is the price of
enclosures and of the sufficient test for positivity.

Run: PYTHONPATH=.:studies python studies/ideal_weights.py model gap [gap ...]
Writes studies/results/ideal_weights_MODEL.json.
"""
import itertools
import json
import sys

import numpy as np
from one_datum_floor import RESULTS, SHIFTS, setting
from scipy.optimize import linprog


def excluded(r, x, affine):
    """Whether weights make the sum positive at all points: r residual/bound - level, both signs."""
    rows, points = r.shape
    scale = np.abs(r).max(1)
    use = np.flatnonzero(r.max(1) > 0)               # other constraints can never help
    if not len(use):
        return False
    n, p = len(use), x.shape[1]
    base = (r[use] / scale[use, None]).T
    if affine:                                    # weight l_i + (u_i - v_i).x, l_i >= sum u + v
        slope = np.concatenate([base[:, i, None] * x for i in range(n)], 1)
        a = np.hstack([base, slope, -slope])
        keep = np.zeros((n, a.shape[1]))
        for i in range(n):
            keep[i, i] = -1
            keep[i, n + i * p:n + (i + 1) * p] = 1
            keep[i, n + (n + i) * p:n + (n + i + 1) * p] = 1
    else:
        a, keep = base, np.zeros((0, n))
    size = np.maximum(np.abs(a).max(1), 1e-300)        # each point in its own units
    width = a.shape[1]
    got = linprog(np.r_[np.zeros(width), -1],
                  A_ub=np.vstack([np.hstack([-a / size[:, None], np.ones((points, 1))]),
                                  np.hstack([keep, np.zeros((len(keep), 1))])]),
                  b_ub=np.zeros(points + len(keep)),
                  A_eq=[np.r_[np.ones(n), np.zeros(width - n + 1)]], b_eq=[1],
                  bounds=[(0, None)] * width + [(None, 1)], method="highs",
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    return got.status == 0 and (a @ got.x[:-1]).min() > 0


def count(miss, box, level, affine, side, near, cap=400):
    unit = np.array(list(itertools.product(np.linspace(-1, 1, side), repeat=len(box))))
    wide, todo, done = np.ptp(box, axis=1), [box], 0
    while todo:
        b = todo.pop()
        mid, half = b.mean(1), np.ptp(b, axis=1) / 2
        x = unit
        inside = (near - mid) / np.maximum(half, 1e-300)
        if np.abs(inside).max() <= 1:                  # finer samples around the best fit
            fine = [np.clip(inside + unit * h, -1, 1) for h in (.1, .01, .001)]
            x = np.vstack([unit, *fine, inside])
        v = miss(mid + half * x)
        if excluded(np.vstack([v - level, -v - level]), x, affine):
            done += 1
            continue
        k = int((np.ptp(b, axis=1) / wide).argmax())
        left, right = b.copy(), b.copy()
        left[k, 1] = right[k, 0] = mid[k]
        todo += [left, right]
        if done + len(todo) > cap:
            return done + len(todo), False
    return done, True


def main():
    name, rows = sys.argv[1], []
    for shift, gap in itertools.product(range(1 if name == "sir" else len(SHIFTS)), sys.argv[2:]):
        miss, box, best, at = setting(name, shift)
        side = 21 if len(box) == 2 else 9
        for affine in (False, True):
            boxes, finished = count(miss, box, (1 - float(gap)) * best, affine, side, at)
            rows.append({"model": name, "shift": shift, "s": float(gap), "boxes": boxes,
                         "finished": finished, "weights": "affine" if affine else "constant"})
            print(rows[-1], flush=True)
    (RESULTS / f"ideal_weights_{name}.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()

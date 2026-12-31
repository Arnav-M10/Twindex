"""Growth of the number of boxes with one datum per box and a first-order test, on two examples.

Example (3) of the article (two parameters, dim W = 1) and one with three parameters and dim W = 2,
with exact ranges on samples and exact gradients (floating point, no proof). A box is dropped if one
datum refutes it at all samples or if one direction lowers, at all samples, every datum that can be
the largest. Proposition 11 of the article: O(log(1/delta)) boxes suffice.

Run: PYTHONPATH=. python studies/first_order_examples.py
Writes studies/results/first_order_examples.json.
"""
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

CAP = 20_000


def plane(x):
    """Values minus one and gradients of the two data of example (3)."""
    n, d = x[:, 0] + x[:, 1], x[:, 0] - x[:, 1]
    dn, dd = np.array([1., 1.]), np.array([1., -1.])
    return (np.array([2 * (n - d ** 2) - 8 * n ** 2, -2 * (n - 4 * d ** 2) - 8 * n ** 2]),
            np.array([np.outer(2 - 16 * n, dn) - np.outer(4 * d, dd),
                      np.outer(-2 - 16 * n, dn) + np.outer(16 * d, dd)]))


def space(x):
    """The same with three parameters: only one direction is seen to first order."""
    g, a, b = np.array([1, 1.3, .7]), np.array([1.3, -1, 0]), np.array([.7, 0, -1])
    n, v, w = x @ g, x @ a, x @ b
    q, dq = v ** 2 + .5 * w ** 2, np.outer(2 * v, a) + np.outer(w, b)
    return (np.array([n - .5 * q - 2 * n ** 2, -n + 2 * q - 2 * n ** 2]),
            np.array([np.outer(1 - 4 * n, g) - .5 * dq, np.outer(-1 - 4 * n, g) + 2 * dq]))


def descent(slopes):
    """Is there a direction along which all slopes are negative? The one found is verified."""
    if slopes.shape[1] == 2:             # the plane: do all vectors lie in an open half plane?
        cross = np.outer(slopes[:, 0], slopes[:, 1])
        cross = cross - cross.T
        return bool(((cross > 0) | ((cross == 0) & (slopes @ slopes.T > 0))).all(1).any())
    for weight in 10. ** np.arange(0, -9, -1):
        system = np.r_[slopes.T, [np.full(len(slopes), weight)]]
        mix, _ = nnls(system, np.r_[np.zeros(slopes.shape[1]), weight])
        if (slopes @ (-system @ mix)[:-1] < 0).all():
            return True
    return False


def count(values, box, gap, side):
    """(boxes refuted by one datum, boxes without an optimum), or None above CAP boxes."""
    npar, refuted, idle = len(box), 0, 0
    grid = np.array(list(itertools.product(np.linspace(0, 1, side), repeat=npar)))
    halves = [[grid[:, k] <= .5, grid[:, k] >= .5] for k in range(npar)]
    todo = [(box[:, 0], box[:, 1])]
    while todo:
        if refuted + idle + len(todo) > CAP:
            return None
        low, high = todo.pop()
        f, slopes = values(low + (high - low) * grid)
        if (f.min(1) > -gap).any():
            refuted += 1
            continue
        if descent(slopes[f.max(1) >= f.max(0).min()].reshape(-1, npar)):
            idle += 1
            continue
        gain = np.array([sum(f[:, h].min(1).max() for h in pair) for pair in halves])
        share = (high - low) / np.ptp(box, axis=1)
        gain[share < share.max() / 200] = -np.inf
        k = int(gain.argmax())
        left, right = high.copy(), low.copy()
        left[k] = right[k] = (low[k] + high[k]) / 2
        todo += [(low, left), (right, high)]
    return refuted, idle


def main():
    rows = []
    for name, values, npar, gaps, side in (
            ("example (3)", plane, 2, (1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14), 9),
            ("three parameters", space, 3, (1e-3, 1e-4, 1e-5, 1e-6, 1e-7), 5)):
        # The optimum is not at the centre, where bisection would put it on the cuts.
        box = np.array([[-1 / 32 - .003 * k, 1 / 32 - .0028 * k] for k in range(npar)])
        for gap in gaps:
            got = count(values, box, gap, side)
            rows.append({"example": name, "dim W": npar - 1, "delta": gap,
                         "refuted by one datum": got and got[0], "without an optimum":
                         got and got[1], "boxes": got and sum(got)})
            print(rows[-1], flush=True)
    path = Path(__file__).resolve().parent / "results" / "first_order_examples.json"
    path.write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()

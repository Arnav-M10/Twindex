"""The counts of one_datum_floor.py and first_order_floor.py with free cuts instead of halving only.

As the certified search with SLAB=0.1 (single_counts.py): a box that no datum refutes is first
searched, along each side and from both ends, for the widest slab that one datum refutes at all
samples (11 layers across the slab). A slab of at least a tenth of the side, and not 20 times
thinner than the longest side of the box, is cut off and counts as a refuted box; otherwise the box
is halved. With "first" a box in which first-order conditions fail is dropped before that.
Exact ranges on samples, floating point, no proof.

Run: PYTHONPATH=.:studies python studies/free_cuts_floor.py MODEL one|first GAP [GAP ...]
All rows: results/free_cuts_floor.json.
"""
import itertools
import json
import os
import sys

import numpy as np
from first_order_floor import descent
from one_datum_floor import setting

CAP = int(os.environ.get("CAP", 100_000))
LAYERS = 11


def widest_slab(miss, low, high, bound, side, share):
    """(share of the side, axis, end) of the widest slab at an end of a side, or None."""
    npar, best = len(low), None
    grids = [np.array(list(itertools.product(*[np.linspace(0, 1, LAYERS if j == k else side)
                                               for j in range(npar)]))) for k in range(npar)]
    r = miss(low + (high - low) * np.vstack(grids))
    at = 0
    for k, grid in enumerate(grids):
        part = r[:, at:at + len(grid)]
        at += len(grid)
        layer = np.rint(grid[:, k] * (LAYERS - 1)).astype(int)
        cut = np.array([[(sign * part[:, layer == i] > bound).all(1) for sign in (1, -1)]
                        for i in range(LAYERS)])                      # layers, signs, data
        for end, seen in ((0, cut), (1, cut[::-1])):
            depth = int(np.logical_and.accumulate(seen, 0).sum(0).max()) - 1
            width = depth / (LAYERS - 1)
            if depth >= 1 and width * share[k] >= share.max() / 20 and (
                    best is None or width > best[0]):
                best = width, k, end
    return best


def count(miss, box, bound, side, first):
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
        if first:
            step = np.maximum(1e-3 * (high - low), 1e-6 * wide)  # smaller ones drown in rounding
            slope = np.stack([(miss(x + d) - miss(x - d)) * w / (2 * d.sum())
                              for d, w in zip(np.diag(step), high - low, strict=True)], 2)
            floor = np.abs(r).max(0).min()
            rows = np.concatenate([sign * slope[(sign * r).max(1) >= floor].reshape(-1, npar)
                                   for sign in (1, -1)])
            if descent(rows, low, high, box):
                idle += 1
                continue
        share = (high - low) / wide
        slab = widest_slab(miss, low, high, bound, side, share)
        if slab:
            width, k, end = slab
            low, high = low.copy(), high.copy()
            if end:
                high[k] -= width * (high[k] - low[k])
            else:
                low[k] += width * (high[k] - low[k])
            refuted += 1
            todo.append((low, high))
            continue
        gain = np.array([sum(np.maximum(r[:, h].min(1), -r[:, h].max(1)).max() for h in pair)
                         for pair in halves])
        gain[share < share.max() / 200] = -np.inf
        k = int(gain.argmax())
        left, right = high.copy(), low.copy()
        left[k] = right[k] = (low[k] + high[k]) / 2
        todo += [(low, left), (right, high)]
    return refuted, idle, True


def main():
    name, test = sys.argv[1:3]
    miss, box, best, _ = setting(name, int(os.environ.get("SHIFT", 1)))
    for gap in map(float, sys.argv[3:]):
        refuted, idle, done = count(miss, box, (1 - gap) * best, 9 if len(box) == 2 else 5,
                                    test == "first")
        print(json.dumps({"model": name, "s": gap, "test": test, "refuted by one datum": refuted,
                          "without an optimum": idle, "boxes": refuted + idle,
                          "finished": done}), flush=True)


if __name__ == "__main__":
    main()

"""Boxes needed by three tests of a leaf, as the bound approaches the best possible fit.

    python studies/box_counts.py MODEL SHARE GAP TEST [WORKERS]

MODEL is a name in flu_models.py (sir, sir_i0, sibr); SHARE is 0 for the whole parameter box or
the width of a box around the best fit, as a share of the whole; the bound is (1 - GAP) times the
best possible one; TEST is one (a single datum for each box), constant or affine. The search, the
candidates and the order of the plans are the same for the three tests. It stops after 4,000 boxes
or 40 minutes. Results of all runs: results/box_counts.json.
The search is built for weights; for one datum per box single_counts.py is much better.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as F

import flu_models
import numpy as np

import twindex.search_limit as search
from twindex.ode import ODEProblem

_affine = search._weights


def _weights(value, terms, monos, e0, e1, affine=True, stages=4, rounds=25, part=None):
    test = os.environ.get("BOX_TEST", "affine")
    if test == "affine":
        return _affine(value, terms, monos, e0, e1, affine, stages, rounds, part)
    if test == "constant":
        return _affine(value, terms, monos, e0, e1, False, stages, rounds, part)
    best = (-math.inf, ({}, np.zeros(len(monos[0]))))
    for i in np.argsort(-(np.abs(value) - e0))[:6]:
        low, (chosen, relax) = _affine(value[[i]], terms[:, [i]], monos, e0[[i]], e1[[i]], False,
                                       stages, rounds, part)
        if low > best[0]:
            best = (low, ({int(i): w for w in chosen.values()}, relax))
        if low > 0:
            break
    return best


search._weights = _weights            # also in the worker processes, which import this file


def main():
    name, share, gap = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    os.environ["BOX_TEST"] = sys.argv[4]
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    p = flu_models.problem(name, 1)
    best, at = search.numerical_best_fit(p, samples=60, starts=4)
    if share:
        box = []
        for x, (lo, hi) in zip(at, p.box, strict=True):
            c, h = (F(round(v * 2 ** 30), 2 ** 30) for v in (x, share * float(hi - lo) / 2))
            box.append((max(lo, c - h), min(hi, c + h)))
        p = ODEProblem(p.model, p.measurements, p.epsilon, box, 0)
        best, at = search.numerical_best_fit(p, samples=40, starts=4, guess=[at])
    level = F(round(best * (1 - gap) * 10 ** 12), 10 ** 12)
    begin = time.time()
    found = search.refute(search._at_level(p, level), workers=workers, max_seconds=2400,
                          max_boxes=4000, near=at)
    print(json.dumps({"model": name, "local": share, "s": gap, "test": sys.argv[4], "best": best,
                      "boxes": found.boxes, "open": found.open_boxes,
                      "proved": found.certificate is not None,
                      "seconds": round(time.time() - begin)}), flush=True)


if __name__ == "__main__":
    main()

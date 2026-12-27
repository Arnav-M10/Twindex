"""Boxes needed if each box is tried with one datum first and with weights only if that fails.

    PYTHONPATH=.:studies python studies/mixed_counts.py range MODEL BOUND TARGET DIGITS
    PYTHONPATH=.:studies python studies/mixed_counts.py fit MODEL SHARE GAP

Arguments as in range_counts.py and box_counts.py. The search is that of the package, with its
first box around the best point refuted by weights; on the others the test of single_counts.py
comes first. Two processes, at most LIMIT seconds (environment, default 2400). All rows:
results/mixed_counts.json. With FIRST_ONLY=1 in the environment weights are used on the first box
only, so that the effect of that box can be told from the effect of weights on the others.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as F

import numpy as np
import order_search
import range_counts
from single_counts import OPTIONS, at_level, fit

import twindex.search_limit as search
import twindex.search_range as ranges

_weighted = search._job
LIMIT = float(os.environ.get("LIMIT", 2400))
FIRST_ONLY = os.environ.get("FIRST_ONLY") == "1"


def _problem():
    return search._MODEL.problem


def job(box):
    """(candidate or None, axis to halve, misfit at the centre, centre), as search_limit._job."""
    with np.errstate(all="ignore"):
        found, axis = order_search.settle(((_problem, ()), 2, box, OPTIONS))
    if isinstance(found, dict):
        return found, axis, math.inf, []
    if FIRST_ONLY:
        centre = [float(a + b) / 2 for a, b in box]
        with np.errstate(all="ignore"):
            v = search._misfit(search._MODEL, centre)
        widths = [(b - a) / (d - c) for (a, b), (c, d) in zip(box, _problem().box, strict=True)]
        longest = widths.index(max(widths))
        misfit = math.inf if v is None else float(np.abs(v[:, 0]).max())
        return None, axis if axis is not None else longest, misfit, centre
    found, other, misfit, centre = _weighted(box)
    return found, axis if axis is not None else other, misfit, centre


search._job = job                     # also in the worker processes, which import this file


def main():
    kind, name = sys.argv[1:3]
    begin = time.monotonic()
    if kind == "range":
        bound, target, digits = F(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        r = ranges.parameter_range(range_counts.problem(name, bound, target), digits=digits,
                                   workers=2, max_seconds=LIMIT)
        row = {"model": name, "bound": str(bound), "target": target, "digits": digits,
               "boxes": r.boxes, "proved": r.outer is not None,
               "range": [float(r.lower), float(r.upper)]}
    else:
        share, gap = map(float, sys.argv[3:5])
        args = fit(name, share, gap)
        p = at_level(*args)
        near = search.numerical_best_fit(p, samples=40, starts=4)[1]
        begin = time.monotonic()
        r = search.refute(p, workers=2, max_seconds=LIMIT, near=near)
        row = {"model": name, "local": share, "s": gap, "boxes": r.boxes, "open": r.open_boxes,
               "proved": r.certificate is not None}
    row |= {"first_only": FIRST_ONLY, "seconds": round(time.monotonic() - begin)}
    print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()

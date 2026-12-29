"""Time to prove a parameter range that is given, for the searches with weights.

    TEST=affine PYTHONPATH=.:studies python studies/given_range.py MODEL BOUND TARGET LO HI

``parameter_range`` also finds the range; the search with one datum per box is given it. Here the
searches with weights (TEST affine, or mixed: one datum first) are given it too, as decimals LO
and HI. Two processes; the seconds include the exact check. All rows: results/given_range.json.
"""
import json
import os
import sys
import time
from fractions import Fraction as F

TEST = os.environ.get("TEST", "affine")
LIMIT = float(os.environ.get("LIMIT", 5400))
os.environ["BOX_TEST"] = "affine"

import range_counts  # noqa: E402

import twindex.search_limit as search  # noqa: E402
from twindex.search_range import _cut  # noqa: E402

if TEST == "mixed":
    import mixed_counts  # noqa: E402, F401  (replaces the test, also in the worker processes)


def main():
    name, bound, target = sys.argv[1], F(sys.argv[2]), int(sys.argv[3])
    problem = range_counts.problem(name, bound, target)
    begin, boxes, proved = time.monotonic(), 0, True
    for side, end in enumerate(sys.argv[4:6]):
        part = _cut(problem, F(end), side)
        near = search.numerical_best_fit(part)[1]
        found = search.refute(part, workers=2, max_seconds=LIMIT, near=near)
        boxes += found.boxes
        proved &= found.certificate is not None
    print(json.dumps({"model": name, "bound": str(bound), "target": target,
                      "range": sys.argv[4:6], "test": TEST, "boxes": boxes, "proved": proved,
                      "seconds": round(time.monotonic() - begin)}), flush=True)


if __name__ == "__main__":
    main()

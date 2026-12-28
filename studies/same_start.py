"""One datum per box after the cuts with which the search with weights begins.

    PYTHONPATH=.:studies python studies/same_start.py MODEL SHARE GAP
    PYTHONPATH=.:studies python studies/same_start.py sir LEVEL

The search with weights excludes a box around the best fit first and cuts the rest along its
faces. Here one datum per box has to refute each of these parts, that box included, so that the
two searches differ in the test and not in the start. The second form counts the boxes with one
datum, from the usual start, for a bound of LEVEL pupils. Prints one row; all rows:
results/same_start.json.
"""
import json
import os
import sys
from fractions import Fraction as F

os.environ["BOX_TEST"] = "affine"

import flu_models  # noqa: E402
from order_search import pave  # noqa: E402
from single_counts import OPTIONS, at_level, fit  # noqa: E402

import twindex.search_limit as search  # noqa: E402


def boxes(name, level, box):
    out = pave(at_level, (name, level, box), 2, OPTIONS, 2, None, limit=3600, cap=60_000)
    assert not out["open"]
    return len(out["candidates"])


def main():
    if len(sys.argv) == 3:
        name, level = sys.argv[1], F(sys.argv[2])
        count = boxes(name, level, tuple(flu_models.problem(name, 1).box))
        print(json.dumps({"model": name, "level": sys.argv[2], "one datum": count}), flush=True)
        return
    share, gap = float(sys.argv[2]), float(sys.argv[3])
    name, level, box = fit(sys.argv[1], share, gap)
    p = at_level(name, level, box)
    near = search.numerical_best_fit(p, samples=40, starts=4)[1]
    first = search._centred(search.FloatModel(p), near)[0]
    rest, parts = list(box), []
    for j, (low, high) in enumerate(first):
        lo, hi = rest[j]
        parts += [tuple(side if i == j else ab for i, ab in enumerate(rest))
                  for side in ((lo, low), (high, hi)) if side[0] < side[1]]
        rest[j] = (low, high)
    counts = [boxes(name, level, part) for part in (tuple(rest), *parts)]
    print(json.dumps({"model": name, "local": share, "s": gap, "one datum": sum(counts),
                      "in the first box": counts[0]}), flush=True)


if __name__ == "__main__":
    main()

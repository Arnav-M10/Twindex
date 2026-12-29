"""Is it the test or the choice of cuts that saves boxes?

    TEST=affine|mixed CUTS=weights|datum PYTHONPATH=.:studies python studies/ablation.py ...

Arguments as in mixed_counts.py. TEST=affine tries affine weights on every box, TEST=mixed one datum
first and weights where that fails. A box that is not refuted is halved across the side that the
search with weights proposes (CUTS=weights) or the one that the test with one datum proposes
(CUTS=datum), which is the rule of the package since 0.18.2; for CUTS=weights use the package
of release 0.18.1. The first box is the same in all four searches. All rows: results/ablation.json.
"""
import json
import math
import os

import mixed_counts
import numpy as np
import order_search
from single_counts import OPTIONS

import twindex.search_limit as search

TEST, CUTS = os.environ.get("TEST", "mixed"), os.environ.get("CUTS", "datum")
_weighted = mixed_counts._weighted


def job(box):
    found, axis = None, None
    if TEST == "mixed" or CUTS == "datum":
        with np.errstate(all="ignore"):
            found, axis = order_search.settle(((mixed_counts._problem, ()), 2, box, OPTIONS))
        if TEST == "mixed" and isinstance(found, dict):
            return found, axis, math.inf, []
    result, other, misfit, centre = _weighted(box)
    return result, axis if CUTS == "datum" and axis is not None else other, misfit, centre


search._job = job                     # also in the worker processes, which import this file


if __name__ == "__main__":
    print(json.dumps({"test": TEST, "cuts": CUTS}), end=" ", flush=True)
    mixed_counts.main()

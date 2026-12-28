"""Exact proofs from the linear programs with contraction of lp_contraction.py.

    PYTHONPATH=.:studies python studies/lp_certificate.py MODEL SHARE GAP [constant]

The programs (floating point) choose the boxes: each infeasible box and each slab that they cut
off becomes a leaf, which the exact test of the package then has to exclude, with affine weights
or, with the last argument, constant ones; a leaf that fails is halved. The first box lies around
the best fit, as in the certified search. Slabs thinner than 2 per cent of the box are not cut.
Two processes. Prints one row; all rows: results/lp_certificate.json.
"""
import gzip
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

os.environ["BOX_TEST"] = "constant" if "constant" in sys.argv[4:] else os.environ.get(
    "BOX_TEST", "affine")

import box_counts  # noqa: E402, F401  (selects the test, also in the worker processes)
import lp_contraction as lp  # noqa: E402
import numpy as np  # noqa: E402
from single_counts import at_level, fit  # noqa: E402

import twindex  # noqa: E402
import twindex.search_limit as search  # noqa: E402

THIN = 0.02


def split(node, box, axis, at):
    """Cut the box of a node; returns the two children with their boxes."""
    lo, hi = box[axis]
    kids = [{"status": "unresolved"}, {"status": "unresolved"}]
    node.clear()
    node.update(split=axis, at=str(at), children=kids)
    return [(kid, tuple(side if i == axis else ab for i, ab in enumerate(box)))
            for kid, side in zip(kids, ((lo, at), (at, hi)), strict=True)]


def rounded(x):
    return F(round(x * 2 ** 40), 2 ** 40)


def plan(model, whole, near):
    """The tree of the programs and its leaves, all still to be proved."""
    tree, leaves, programs = {"status": "unresolved"}, [], [0]
    size = [float(b - a) for a, b in whole]
    node, box, todo = tree, whole, []
    for k in range(2, 13):
        first = [(max(a, rounded(x) - (b - a) / 2 ** k), min(b, rounded(x) + (b - a) / 2 ** k))
                 for x, (a, b) in zip(near, whole, strict=True)]
        if lp.shrink(model, [tuple(map(float, ab)) for ab in first], programs)[0] is None:
            for j, (lo, hi) in enumerate(first):
                if box[j][0] < lo:
                    out, (node, box) = split(node, box, j, lo)
                    todo.append(out)
                if hi < box[j][1]:
                    (node, box), out = split(node, box, j, hi)
                    todo.append(out)
            break
    todo.append((node, box))
    while todo:
        node, box = todo.pop()
        new = lp.contract(model, [tuple(map(float, ab)) for ab in box], programs)
        if new is None:
            leaves.append((node, box))
            continue
        before = lp.volume([tuple(map(float, ab)) for ab in box])
        for j, (lo, hi) in enumerate(new):
            a, b = map(float, box[j])
            if lo - a > THIN * (b - a):                      # the leaf stops short of the cut
                out, (node, box) = split(node, box, j, rounded(lo - .02 * (lo - a)))
                leaves.append(out)
            if b - hi > THIN * (b - a):
                (node, box), out = split(node, box, j, rounded(hi + .02 * (b - hi)))
                leaves.append(out)
        if lp.volume([tuple(map(float, ab)) for ab in box]) > .8 * before:
            j = int(np.argmax([float(b - a) / s for (a, b), s in zip(box, size, strict=True)]))
            todo += split(node, box, j, sum(box[j]) / 2)
        else:
            todo.append((node, box))
    return tree, leaves, programs[0]


def main():
    np.seterr(all="ignore")
    name, share, gap = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    p = at_level(*fit(name, share, gap))
    near = search.numerical_best_fit(p, samples=40, starts=4)[1]
    begin = time.monotonic()
    tree, leaves, programs = plan(search.FloatModel(p), tuple(p.box), near)
    planned, found, halved = time.monotonic() - begin, [], 0
    first = len(leaves)
    base = search.make_certificate_bounds_ode(p, [], tree, 0)
    with ProcessPoolExecutor(2, initializer=search._start,
                             initargs=(base["problem"], None, near)) as pool:
        while leaves and time.monotonic() - begin < 3600:
            again = []
            for (node, box), (proof, axis, _, _) in zip(
                    leaves, pool.map(search._job, [b for _, b in leaves]), strict=True):
                if proof is None:
                    halved += 1
                    again += split(node, box, axis, sum(box[axis]) / 2)
                else:
                    node.update(status="outside", candidate=len(found))
                    found.append(proof)
            leaves = again
    seconds = time.monotonic() - begin
    row = {"model": name, "local": share, "s": gap, "test": os.environ["BOX_TEST"],
           "programs": programs, "planned": first, "halved": halved, "boxes": len(found),
           "open": len(leaves), "seconds of programs": round(planned, 1),
           "seconds": round(seconds, 1)}
    if not leaves:
        certificate = {**search.make_certificate_bounds_ode(p, [], tree, 0), "candidates": found}
        raw = json.dumps(certificate, separators=(",", ":")).encode()
        start = time.process_time()
        row |= {"verdict": twindex.check(certificate).verdict.name,
                "check": round(time.process_time() - start, 1),
                "kib": len(gzip.compress(raw, 9, mtime=0)) // 1024}
    print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()

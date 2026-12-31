"""Boxes needed if one datum must refute each box: parameter ranges and best possible fits.

    PYTHONPATH=.:studies python studies/single_counts.py range MODEL BOUND TARGET LO HI
    PYTHONPATH=.:studies python studies/single_counts.py fit MODEL SHARE GAP

The search of order_search.py (order two, two processes), which made the pavings of the article
that refute each box by one datum. It is better at this than box_counts.py and range_counts.py with
TEST=one, whose search is built for weights. Arguments as in these two; LO and HI are the ends of
the range to prove. No side is halved that is 200 times shorter, relative to the parameter box, than
another one. Stops after LIMIT seconds (environment, default 1800). All rows:
results/single_counts.json. With SLAB=0.1 it also cuts at other points:
see order_search.slab. OUT=FILE.json.gz stores the proof.
"""
import json
import os
import sys
from fractions import Fraction as F
from pathlib import Path

import flu_models
import range_counts
from order_search import pave, save

import twindex.search_limit as search
from twindex.ode import ODEProblem

# No side is halved below 1/200 of the longest; degree 14 would lose digits to rounding.
OPTIONS = {"meshes": (4, 8, 16, 32), "guard": 200, "reserve": 1e-12,
           "fits": ((5, 24), (8, 40), (6, 60), (8, 60))}
# SLAB=share: cut off the widest slab that one datum refutes, if at least this share of the box.
if os.environ.get("SLAB"):
    OPTIONS["slab"] = float(os.environ["SLAB"])
    OPTIONS["tries"] = int(os.environ.get("TRIES", 5))
    if OPTIONS["tries"] > 5:
        OPTIONS["slab_meshes"] = OPTIONS["meshes"]


def at_level(name, level, box):
    p = flu_models.problem(name, 1)
    return search._at_level(ODEProblem(p.model, p.measurements, p.epsilon, box, 0), level)


def fit(name, share, gap):
    """As in box_counts.py: the box around the best fit, and the bound to be refuted."""
    p = flu_models.problem(name, 1)
    best, at = search.numerical_best_fit(p, samples=60, starts=4)
    box = p.box
    if share:
        box = []
        for x, (lo, hi) in zip(at, p.box, strict=True):
            c, h = (F(round(v * 2 ** 30), 2 ** 30) for v in (x, share * float(hi - lo) / 2))
            box.append((max(lo, c - h), min(hi, c + h)))
        q = ODEProblem(p.model, p.measurements, p.epsilon, box, 0)
        best, at = search.numerical_best_fit(q, samples=40, starts=4, guess=[at])
    return name, F(round(best * (1 - gap) * 10 ** 12), 10 ** 12), tuple(box)


def main():
    kind, name = sys.argv[1:3]
    if kind == "range":
        bound, target, lo, hi = sys.argv[3:7]
        make, args = range_counts.problem, (name, F(bound), int(target))
        keep = F(lo), F(hi)
        row = {"model": name, "bound": bound, "target": int(target),
               "range": [float(lo), float(hi)]}
    else:
        share, gap = map(float, sys.argv[3:5])
        make, args, keep = at_level, fit(name, share, gap), None
        row = {"model": name, "local": share, "s": gap}
    out = pave(make, args, 2, OPTIONS, 2, keep,
               limit=float(os.environ.get("LIMIT", 1800)), cap=60_000)
    if os.environ.get("OUT") and not out["open"]:      # OUT=FILE.json.gz: keep the proof
        save(make(*args), out, Path(os.environ["OUT"]))
    print(json.dumps({**row, "boxes": len(out["candidates"]), "open": out["open"],
                      "proved": not out["open"], "seconds": round(out["seconds"]),
                      **({"slab": OPTIONS["slab"]} if "slab" in OPTIONS else {})}), flush=True)


if __name__ == "__main__":
    main()

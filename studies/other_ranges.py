"""Floating-point ranges of every parameter of three influenza models, and best fits in wide boxes.

No proof. The article proves the range of the infection rate, and for the SIR model of the recovery
rate; this fills in the others at the same bounds, and asks whether much wider boxes would let the
models come closer to the data. Results go to studies/results/other_ranges.json.

Run: PYTHONPATH=.:studies python studies/other_ranges.py
"""
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

import flu_models as fm
import numpy as np

from twindex.search_limit import numerical_best_fit
from twindex.search_range import _edge

OUT = Path(__file__).parent / "results" / "other_ranges.json"
WIDE = {"sir": ((F(1, 10), F(20)), (F(1, 100), F(10))),
        "sir_i0": ((F(1, 10), F(20)), (F(1, 100), F(10)), (F(1, 100), F(60))),
        "sibr4": ((F(1, 10), F(20)), (F(1, 100), F(10)), (F(1, 100), F(10)), (F(1, 100), F(60)))}


def main():
    np.seterr(all="ignore")
    rows = []
    for name, b in (("sir", 40), ("sir_i0", 40), ("sibr", 30)):
        p = fm.problem(name, b)
        _, best = numerical_best_fit(p, samples=80, starts=6)
        for k, param in enumerate(p.model.params):
            found = [_edge(replace(p, target=k), side, best, k) for side in (0, 1)]
            # None: the range reaches the end of the box
            ends = [f[0] if f else p.box[k][side] for side, f in enumerate(found)]
            rows.append({"model": name, "bound": b, "parameter": param,
                         "range": [float(e) for e in ends], "box": [float(v) for v in p.box[k]]})
            print(rows[-1], flush=True)
    for name, box in WIDE.items():
        p = replace(fm.problem(name, 1), box=box)
        value, x = numerical_best_fit(p, samples=400, starts=8)
        rows.append({"model": name, "wide_box": [[float(v) for v in ab] for ab in box],
                     "best_misfit": float(value), "at": [float(v) for v in x]})
        print(rows[-1], flush=True)
    OUT.write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()

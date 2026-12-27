"""Boxes needed to prove a parameter range, with constant and with affine weights.

    PYTHONPATH=.:studies python studies/range_counts.py MODEL BOUND TARGET DIGITS TEST [WORKERS]

MODEL is a name in flu_models.py, theophylline (subject 3) or bod (bounds in mg/L); TARGET is the
index of the parameter; DIGITS the accuracy asked of ``parameter_range``; TEST is one, constant or
affine, as in box_counts.py (for one datum single_counts.py is much better). Stops after 40 minutes.
Prints one row; all rows: results/range_counts.json.
"""
import json
import os
import sys
from fractions import Fraction as F
from pathlib import Path

import box_counts  # noqa: F401  (selects the test, also in the worker processes)
import flu_models
import numpy as np

from twindex.ode import ODEModel, ODEProblem
from twindex.search_range import parameter_range

DATA = Path(__file__).resolve().parent / "results/real_data_runs"


def problem(name, bound, target):
    if name not in ("theophylline", "bod"):
        p = flu_models.problem(name, bound, target)
        return ODEProblem(p.model, p.measurements, p.epsilon, p.box, target)
    raw = json.loads((DATA / name / "certificate.json").read_text())["problem"]
    m = raw["model"]
    model = ODEModel(m["states"], m["params"], m["rhs"], m["initial"], m["observables"])
    rows = [(F(t), n, F(y)) for t, n, y in raw["measurements"]]
    return ODEProblem(model, rows, bound, tuple(tuple(map(F, ab)) for ab in raw["box"]), target)


def main():
    np.seterr(all="ignore")
    name, bound, target, digits = sys.argv[1], F(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    os.environ["BOX_TEST"] = sys.argv[5]
    workers = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    r = parameter_range(problem(name, bound, target), digits=digits, workers=workers,
                        max_seconds=2400)
    print(json.dumps({"model": name, "bound": str(bound), "target": target, "digits": digits,
                      "test": sys.argv[5], "boxes": r.boxes, "proved": r.outer is not None,
                      "range": [float(r.lower), float(r.upper)], "seconds": round(r.seconds)}),
          flush=True)


if __name__ == "__main__":
    main()

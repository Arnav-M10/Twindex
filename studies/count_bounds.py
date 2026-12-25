"""Influenza with error bounds that grow with the count: 10 pupils plus a share of the count.

With a share of 20% no parameters of the SIR model fit; the smallest factor by which all the bounds
would have to grow is proved to three and six digits. With 30% the ranges of the infection rate and
of the recovery rate are proved to three and six digits. The certificates go to
studies/results/count_bounds/.

Run: PYTHONPATH=.:studies python studies/count_bounds.py [workers]
"""
import sys
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

import flu_models as fm
import numpy as np

from twindex.certificate_files import write_certificate_file
from twindex.search_limit import best_fit
from twindex.search_range import parameter_range

OUT = Path(__file__).parent / "results" / "count_bounds"


def problem(share, target=0):
    p = fm.problem("sir", 1, target)
    return replace(p, noise=tuple(F(10, 763) + share * y for _, _, y in p.measurements))


def main():
    np.seterr(all="ignore")
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    OUT.mkdir(parents=True, exist_ok=True)
    for digits in (3, 6):
        r = best_fit(problem(F(1, 5)), digits=digits, workers=workers)
        print("share 20%, best factor", digits, float(r.lower), float(r.upper), r.boxes, "boxes",
              flush=True)
        write_certificate_file(r.refutation, OUT / f"factor{digits}_paving.json.gz")
        write_certificate_file(r.witness, OUT / f"factor{digits}_witness.json.gz")
        for target, name in enumerate(("beta", "gamma")):
            r = parameter_range(problem(F(3, 10), target), digits=digits, workers=workers)
            print("share 30%,", name, digits, float(r.lower), float(r.upper), r.boxes, "boxes",
                  flush=True)
            write_certificate_file(r.outer, OUT / f"{name}{digits}_nothing-outside.json.gz")
            write_certificate_file(r.inner, OUT / f"{name}{digits}_both-fit.json.gz")


if __name__ == "__main__":
    main()

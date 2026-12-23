"""Boxes needed near the best fit of the stage-in-bed model, as the bound tends to b_min (float)."""

import sys
from fractions import Fraction as F

import combine_search as c
import flu_models as f

from twindex.ode import ODEProblem


def local(gap):
    p = f.problem("sibr", "20")
    b = F("23.864657") - F(gap)
    box = ((F("2.7356"), F("2.9356")), (F("0.8918"), F("1.0918")), (F("0.4260"), F("0.4660")))
    return ODEProblem(p.model, p.measurements, b / 763, box, 0)


if __name__ == "__main__":
    for g in sys.argv[2:]:
        r = c.count(local, (g,), 2, int(sys.argv[1]))
        print(g, "boxes", r[0], "open", r[1], "s", r[2], flush=True)

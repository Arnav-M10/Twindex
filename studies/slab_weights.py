"""Matched slab searches and adaptive branch selection. Exact replay decides."""

import json
import sys
import time
from fractions import Fraction as F

import combine_search as search
from audit_saved import audit
from envelope_twins import witness
from flu_models import problem
from order_search import Model
from prune_weights import root

from twindex.ode import ODEProblem, make_certificate_ode, parse_certificate_ode
from twindex.ode_bounds import make_certificate_bounds_ode


def setup(key):
    if key == "four":
        p = problem("sibr4", 40)
        box = tuple(
            (F(a), F(b))
            for a, b in [("2.6", "3.25"), (".991", ".993"), (".445", ".447"), (".99", "1.01")]
        )
        return ODEProblem(p.model, p.measurements, p.epsilon, box, 0), (F("2.76"), F("3.08"))
    if key in ("bod", "tight"):
        p = parse_certificate_ode(json.loads((root / "bod_eps32/certificate.json").read_text()))[1]
        if key == "tight":
            return p, (F(".481"), F(".683"))
        return p, (F(".449"), F(".752"))
    if key == "sir20":
        return problem("sir", 20), None
    raise ValueError(key)


def run(key, mode):
    start = time.process_time()
    p, keep = setup(key)
    m = Model(p)
    if mode == "pair":
        if key == "four":
            twins = [tuple(map(F, [v, ".992", ".446", "1"])) for v in ("2.78", "3.04")]
            obj = make_certificate_ode(
                p, [(th, witness(m, th, 8, 9)) for th in twins], gap=F(".26")
            )
        else:
            obj = json.loads((root / "bod_eps32/certificate.json").read_text())
        print("search_cpu", time.process_time() - start, flush=True)
        return audit(key + "-" + mode, obj)
    search.SINGLE = mode in ("single", "axis_single")
    search.TOL = 1e-5
    cs = []

    def visit(box, depth):
        if depth > 45 or len(cs) > 2400 or time.process_time() - start > 300:
            raise RuntimeError((len(cs), box))
        j = p.target
        lo, hi = box[j]
        if keep and keep[0] <= lo and hi <= keep[1]:
            return {"status": "unresolved"}
        cut = next((t for t in keep or () if lo < t < hi), None)
        if cut is None:
            ok, axis, c = search.decide(
                m, box, 2, (1, 2, 4, 8, 16, 32) if key in ("bod", "tight") else (4, 8, 16, 32), True
            )
            if ok:
                cs.append(c)
                print("closed", len(cs), round(time.process_time() - start, 2), flush=True)
                return dict(status="outside", candidate=len(cs) - 1)
            j = (
                axis
                if mode in ("adaptive", "axis_single")
                else max(
                    range(len(box)),
                    key=lambda i: (box[i][1] - box[i][0]) / (p.box[i][1] - p.box[i][0]),
                )
            )
            lo, hi = box[j]
            cut = (lo + hi) / 2
        return dict(
            split=j,
            at=str(cut),
            children=[
                visit(box[:j] + (side,) + box[j + 1 :], depth + 1)
                for side in ((lo, cut), (cut, hi))
            ],
        )

    tree = visit(p.box, 0)
    obj = make_certificate_bounds_ode(p, [], tree, keep[1] - keep[0] if keep else 0)
    obj["candidates"] = cs
    print("search_cpu", time.process_time() - start, flush=True)
    audit(key + "-" + mode, obj)


if __name__ == "__main__":
    run(*sys.argv[1:])

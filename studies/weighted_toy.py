"""Exact dyadic counts and full JSON replay for the two-output example."""

import gzip
import json
from fractions import Fraction as F
from pathlib import Path

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import EnvelopeCandidate, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex_ref import check_certificate as reference


def build(s, weighted):
    model = ODEModel(
        ["u", "v"], ["x", "y"], ["x+y+x*x+y*y", "-x-y+x*x+y*y"], ["0", "0"], {"U": "u", "V": "v"}
    )
    box = ((-F(1, 4), F(1, 4)),) * 2
    b = 1 / (1 + s)
    pr = ODEProblem(model, [(F(1), "U", F(-1)), (F(1), "V", F(-1))], b, box, 0)
    candidates = []

    def pair(a, b):
        return ((Poly([0, a]), Poly([0, b])),)

    def visit(x, y, r):
        d = x * x + y * y
        z = x + y
        e = (1 - b) / 4
        single = max(1 + d + a * z - r * (abs(2 * x + a) + abs(2 * y + a)) for a in (-1, 1))
        combo = 1 + d - 2 * r * (abs(x) + abs(y))
        use = weighted and combo > single
        if (combo if use else single) > b + e + 2 * r * r:
            terms = (
                ((1, 0), pair(2 * x + 1, 2 * x - 1)),
                ((0, 1), pair(2 * y + 1, 2 * y - 1)),
                ((2, 0), pair(1, 1)),
                ((0, 2), pair(1, 1)),
            )
            base = ODECandidate([F(0), F(1)], pair(d + z, d - z), F(1))
            weights = ((0, F(1)), (1, F(1))) if use else None
            candidates.append(EnvelopeCandidate(base, terms, pair(e, e), weights))
            return dict(status="outside", candidate=len(candidates) - 1)
        return dict(
            split=0,
            at=str(x),
            children=[
                dict(
                    split=1,
                    at=str(y),
                    children=[visit(x + i * r / 2, y + j * r / 2, r / 2) for j in (-1, 1)],
                )
                for i in (-1, 1)
            ],
        )

    tree = visit(F(0), F(0), F(1, 4))
    return make_certificate_bounds_ode(pr, candidates, tree, 0)


if __name__ == "__main__":
    for k in (2, 4, 6, 8, 10, 12, 14):
        for w in (False, True):
            cert = build(F(1, 2**k), w)
            path = Path("../certs") / f"toy_{k}_{'weighted' if w else 'single'}.json.gz"
            path.write_bytes(gzip.compress(json.dumps(cert).encode(), mtime=0))
            obj = json.loads(gzip.decompress(path.read_bytes()))
            a, b = check_certificate(obj), reference(obj)
            if a.verdict.value != "VALID" or b["verdict"] != "VALID" or b["unresolved_leaves"]:
                raise ValueError(str(a)[:300], str(b)[:300])
            print(k, w, len(cert["candidates"]), a.verdict.value, b["verdict"], flush=True)

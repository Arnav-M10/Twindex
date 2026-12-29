"""Size and checking time of the proofs that the three searches write for the same claim.

    export TEST=one PYTHONPATH=.:studies
    python studies/proof_sizes.py range MODEL BOUND TARGET DIGITS LO HI
    python studies/proof_sizes.py fit MODEL SHARE GAP

TEST is one (one datum per box), constant or affine (weights) or mixed (one datum, then weights);
LO and HI are the range, which one datum per box needs. Two processes search, one checks. Prints
one row; all rows: results/proof_sizes.json. With OUT=FILE in the environment the proof is saved.
"""
import gzip
import json
import os
import sys
import time
from fractions import Fraction as F

import order_search
import range_counts
from single_counts import OPTIONS, at_level, fit

import twindex
import twindex.search_limit as search
from twindex.search_range import parameter_range

TEST = os.environ.get("TEST", "one")
LIMIT = float(os.environ.get("LIMIT", 5400))
os.environ["BOX_TEST"] = "constant" if TEST == "constant" else "affine"
if TEST == "mixed":
    import mixed_counts  # noqa: F401  (replaces the test, also in the worker processes)


def prove(kind, name, *rest):
    """The certificate of the search TEST, and a label for the claim."""
    if kind == "range":
        bound, target, digits = F(rest[0]), int(rest[1]), int(rest[2])
        make, args, keep = range_counts.problem, (name, bound, target), (F(rest[3]), F(rest[4]))
        label = {"bound": rest[0], "target": target, "digits": digits}
    else:
        share, gap = map(float, rest)
        make, args, keep = at_level, fit(name, share, gap), None
        label = {"local": share, "s": gap}
    if TEST == "one":
        out = order_search.pave(make, args, 2, OPTIONS, 2, keep, limit=LIMIT, cap=60_000)
        assert not out["open"]
        ends = out["kept"]
        width = max(b for _, b in ends) - min(a for a, _ in ends) if ends else 0
        base = order_search.make_certificate_bounds_ode(make(*args), [], out["tree"], width)
        return {**base, "candidates": out["candidates"]}, label
    if kind == "range":
        found = parameter_range(make(*args), digits=digits, workers=2, max_seconds=LIMIT)
        return found.outer, label
    p = at_level(*args)
    near = search.numerical_best_fit(p, samples=40, starts=4)[1]
    return search.refute(p, workers=2, max_seconds=LIMIT, near=near).certificate, label


def main():
    begin = time.monotonic()
    certificate, label = prove(*sys.argv[1:])
    searched = time.monotonic() - begin
    raw = json.dumps(certificate, separators=(",", ":")).encode()
    if os.environ.get("OUT"):
        with open(os.environ["OUT"], "wb") as f:
            f.write(gzip.compress(raw, 9, mtime=0))
    begin = time.process_time()
    report = twindex.check(certificate)
    row = {"model": sys.argv[2], **label, "test": TEST, "boxes": len(certificate["candidates"]),
           "kib": len(gzip.compress(raw, 9, mtime=0)) // 1024, "verdict": report.verdict.name,
           "check": round(time.process_time() - begin, 1), "search": round(searched, 1)}
    print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()

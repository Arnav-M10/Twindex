"""An example whose error bound is known: simulated counts, rounded.

The SIR model of the article with beta = 1.7 and gamma = 0.45 per day gives the numbers in bed on
days 1 to 13. They are rounded to multiples of UNIT (10 or 1), so every error is at most UNIT/2,
whatever its distribution. Prints the certified range of each parameter to three digits, with the
verdicts of both checkers.

Run: PYTHONPATH=.:studies python studies/rounded_counts.py [UNIT ...]
Writes studies/results/rounded_counts.json; with OUT=DIRECTORY in the environment also the proofs.
"""
import gzip
import json
import os
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import flu_models
from scipy.integrate import solve_ivp

import twindex
from twindex.ode import ODEProblem
from twindex.search_range import parameter_range
from twindex_ref import check_certificate as second

TRUTH = (F(17, 10), F(9, 20))
PUPILS = 763


def counts(unit):
    beta, gamma = map(float, TRUTH)
    sol = solve_ivp(lambda t, u: (-beta * u[0] * u[1], beta * u[0] * u[1] - gamma * u[1]), (0, 13),
                    (760 / PUPILS, 3 / PUPILS), t_eval=range(1, 14), rtol=1e-12, atol=1e-14)
    exact = sol.y[1] * PUPILS
    rounded = [unit * round(v / unit) for v in exact]
    # No count is so close to a tie that the error of the integrator matters.
    assert all(abs(v - r) < unit / 2 - 1e-6 for v, r in zip(exact, rounded, strict=True))
    return rounded


def main():
    rows = []
    for unit in map(int, sys.argv[1:] or ("10", "1")):
        data = counts(unit)
        for target, name in enumerate(("beta", "gamma")):
            p = flu_models.problem("sir", 1)
            p = ODEProblem(p.model, [(F(t + 1), "I", F(v, PUPILS)) for t, v in enumerate(data)],
                           F(unit, 2 * PUPILS), p.box, target)
            begin = time.monotonic()
            got = parameter_range(p, digits=3, workers=2)
            seconds = round(time.monotonic() - begin)
            verdicts = [(twindex.check(c).verdict.name, second(json.loads(json.dumps(c)), 8)[
                "verdict"]) for c in (got.outer, got.inner)]
            if os.environ.get("OUT"):
                for kind, proof in (("range", got.outer), ("twins", got.inner)):
                    raw = json.dumps(proof, separators=(",", ":")).encode()
                    (Path(os.environ["OUT"]) / f"rounded-{unit}-{name}-{kind}.json.gz").write_bytes(
                        gzip.compress(raw, 9, mtime=0))
            low, high = float(got.lower), float(got.upper)
            assert low <= float(TRUTH[target]) <= high
            rows.append({"unit": unit, "counts": data, "parameter": name,
                         "truth": float(TRUTH[target]), "range": [low, high],
                         "twins": sorted(float(F(w["theta"][target]))
                                         for w in got.inner["witnesses"]),
                         "boxes": len(got.outer["candidates"]), "seconds": seconds,
                         "verdicts": verdicts})
            print(rows[-1], flush=True)
    path = Path(__file__).resolve().parent / "results" / "rounded_counts.json"
    path.write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()

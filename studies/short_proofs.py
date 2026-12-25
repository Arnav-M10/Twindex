"""One box and a short file at every accuracy, for a model whose solution is not a polynomial.

    u' = u/(2 - t),      u(0) = 1 + n - d^2 - 4 n^2,      n = p + q,
    v' = v/(2 - t),      v(0) = 1 - n + 4 d^2 - 4 n^2,    d = p - q,

on |p|, |q| <= 1/32, with both states measured at t = 1 as 1. The residuals are
1 + 2 (n - d^2) - 8 n^2 and 1 - 2 (n - 4 d^2) - 8 n^2, so the smallest bound that any parameter
meets is 1, only at p = q = 0. For each m a certificate with one leaf proves that nothing fits
within 1 - 2^-m, and a witness proves that p = q = 0 fits within 1 + 2^-m. With one datum each,
at least c 2^(m/2) boxes are needed, and at least m/14 - 1 convex pieces of any shape. Both checkers
replay every file; false claims next to the optimum must fail.
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

from twindex.checker import check_certificate
from twindex_ref import check_certificate as reference

R = F(1, 32)
SEGMENTS = 4


def certificates(m, below=None, above=None):
    s, top = F(1, 2 ** m), (m + 26) // 2 + 1
    start = ["1 + (p+q) - (p-q)**2 - 4*(p+q)**2", "1 - (p+q) + 4*(p-q)**2 - 4*(p+q)**2"]
    model = {"states": ["u", "v"], "params": ["p", "q"], "initial": start,
             "rhs": ["u/(2-t)", "v/(2-t)"], "observables": {"u": "u", "v": "v"}}
    problem = {"model": model, "box": [[str(-R), str(R)]] * 2, "target": 0,
               "measurements": [["1", "u", "1"], ["1", "v", "1"]]}
    head = {"format": "twindex-certificate", "version": 2}
    # 2/(2-t) on the segment [j/4, (j+1)/4], as a series in v = 4t - j, cut after degree top
    series = [[F(8, (8 - j) ** (i + 1)) for i in range(top + 1)] for j in range(SEGMENTS)]

    def pieces(pair):
        return [[[str(c * x) for x in row] if c else ["0"] for c in pair] for row in series]
    moves = {(1, 0): (1, -1), (0, 1): (1, -1), (2, 0): (-5, 0), (0, 2): (-5, 0),
             (1, 1): (-6, -16)}
    bars = [[[str(s / 2048 * 3 ** j)] * 2] * 2 for j in range(SEGMENTS)]
    family = {"breaks": [str(F(j, SEGMENTS)) for j in range(SEGMENTS + 1)],
              "pieces": pieces((1, 1))}
    leaf = {**family,
            "expansion": [{"powers": list(a), "pieces": pieces(c)} for a, c in moves.items()],
            "envelope": bars, "remainder": bars, "relax": ["0", "0"],
            "weights": [[0, "1/2"], [1, "1/2"]],
            "slopes": [[str(5 * R / 2)] * 2, [str(-5 * R / 2)] * 2]}
    outer = {**head, "kind": "paving_ode", "candidates": [leaf], "claim": {"upper": "0"},
             "paving": {"status": "outside", "candidate": 0},
             "problem": {**problem, "epsilon": str(1 - s if below is None else below)}}
    inner = {**head, "kind": "witness_ode",
             "witnesses": [{"theta": ["0", "0"], **family, "envelope": bars}],
             "problem": {**problem, "epsilon": str(1 + s if above is None else above)}}
    return outer, inner


def replay(certificate):
    text = json.dumps(certificate, separators=(",", ":"))
    t0 = time.perf_counter()
    first = check_certificate(json.loads(text)).verdict.value
    t1 = time.perf_counter()
    second = reference(json.loads(text), 1)["verdict"]
    return {"bits": 8 * len(text), "verdicts": [first, second],
            "seconds": [round(t1 - t0, 3), round(time.perf_counter() - t1, 3)]}


def main():
    rows = []
    for m in (10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200):
        outer, inner = (replay(c) for c in certificates(m))
        tiny = F(1, 2 ** (m + 3))
        false = [replay(c)["verdicts"] for c in certificates(m, 1 + tiny, 1 - tiny)]
        assert outer["verdicts"] == inner["verdicts"] == ["VALID"] * 2, m
        assert all("VALID" not in v for v in false), m
        rows.append({"m": m, "boxes": 1, "nothing_below": outer, "witness_above": inner})
        print(m, outer, inner, flush=True)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()

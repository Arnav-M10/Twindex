"""Sampling audit of the pavings behind the best possible fits and the parameter ranges.

Every excluded leaf is sampled at its corners, its centre and random points, 50 in all; a plain
floating-point simulation (vectorised Runge-Kutta, 64 steps per unit of time) must find no
sample that meets every bound. Independent of the tubes, the weights and both checkers.

Run: PYTHONPATH=.:studies python studies/weighted_audit.py paving.json.gz ...
Adds its rows to studies/results/weighted_audit.json.
"""
import gzip
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from paving_closed_form import leaves

OUT = Path(__file__).resolve().parent / "results/weighted_audit.json"
STEPS = 64


def simulate(model, theta, times):
    """The observable at the increasing ``times`` for many parameter vectors at once."""
    names = model["params"]
    fixed = {name: theta[:, k] for k, name in enumerate(names)}
    code = [compile(text.replace("^", "**"), "model", "eval") for text in model["rhs"]]
    see = compile(next(iter(model["observables"].values())), "observable", "eval")

    def at(expression, state):
        values = dict(zip(model["states"], state, strict=True))
        return eval(expression, {"__builtins__": {}}, {**fixed, **values})

    def slope(state):
        return [at(c, state) for c in code]
    y = [np.broadcast_to(np.asarray(eval(text, {"__builtins__": {}}, dict(fixed)), float),
                         len(theta)).copy() for text in model["initial"]]
    now, out = Fraction(0), []
    for time in times:
        steps = math.ceil((time - now) * STEPS)
        h = float((time - now) / steps) if steps else 0.0
        for _ in range(steps):
            a = slope(y)
            b = slope([u + h / 2 * k for u, k in zip(y, a, strict=True)])
            c = slope([u + h / 2 * k for u, k in zip(y, b, strict=True)])
            d = slope([u + h * k for u, k in zip(y, c, strict=True)])
            y = [u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                 for u, k1, k2, k3, k4 in zip(y, a, b, c, d, strict=True)]
        now = time
        out.append(np.asarray(at(see, y), float))
    return np.array(out)


def main():
    rng = np.random.default_rng(0)
    rows = {r["file"]: r for r in json.loads(OUT.read_text())} if OUT.exists() else {}
    for name in sys.argv[1:]:
        cert = json.loads(gzip.decompress(Path(name).read_bytes()))
        problem = cert["problem"]
        box = [[Fraction(v) for v in ab] for ab in problem["box"]]
        volume, points, count = Fraction(0), [], 0
        for status, leaf in leaves(cert["paving"], box):
            size = Fraction(1)
            for lo, hi in leaf:
                size *= hi - lo
            volume += size
            if status == "outside":
                count += 1
                corners = np.array(list(itertools.product((0, 1), repeat=len(leaf))), float)
                more = rng.random((50 - len(corners) - 1, len(leaf)))
                unit = np.vstack([corners, np.full((1, len(leaf)), .5), more])
                low = np.array([float(lo) for lo, _ in leaf])
                points.append(low + unit * (np.array([float(hi) for _, hi in leaf]) - low))
        whole = Fraction(1)
        for lo, hi in box:
            whole *= hi - lo
        assert volume == whole                               # the leaves tile the box exactly
        theta = np.concatenate(points)
        rows_in = problem["measurements"]
        bounds = problem.get("noise") or [problem["epsilon"]] * len(rows_in)
        data = sorted((Fraction(t), float(Fraction(v)), float(Fraction(b)))
                      for (t, _, v), b in zip(rows_in, bounds, strict=True))
        worst = np.zeros(len(theta))
        for k in range(0, len(theta), 20000):
            part = simulate(problem["model"], theta[k:k + 20000], [row[0] for row in data])
            errors = [np.abs(u - v) / b for u, (_, v, b) in zip(part, data, strict=True)]
            worst[k:k + 20000] = np.max(errors, axis=0)
        row = {"file": Path(name).name, "leaves": count, "samples": len(theta),
               "bound": None if problem.get("noise") else float(Fraction(problem["epsilon"])),
               "compatible": int((worst <= 1).sum()),
               "smallest_misfit_over_bound": float(worst.min())}
        rows[row["file"]] = row
        print(row, flush=True)
    OUT.write_text(json.dumps(list(rows.values()), indent=1) + "\n")


if __name__ == "__main__":
    main()

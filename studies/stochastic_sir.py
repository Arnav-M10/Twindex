"""How far from its best deterministic SIR curve does a random SIR epidemic of this size lie?

Simulates the Markov chain (Gillespie) with 763 pupils, 3 of them infectious on day 0 and the rates
of the best fit, keeps the runs that reach 100 pupils in bed, and finds the smallest worst miss of
the deterministic model in the parameter box, as for the real counts.

Run: PYTHONPATH=.:studies python studies/stochastic_sir.py [runs]
Writes studies/results/stochastic_sir.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
from one_datum_floor import best_fit
from sir_audit import infected

BOX = np.array([[1., 4.], [.1, 1.]])
RATES = 1.68126675, .45242486


def epidemic(rng, beta, gamma):
    s, i, t, day, out = 760, 3, 0., 1, []
    while day <= 13:
        total = i * (beta * s / 763 + gamma)
        t = t + rng.exponential(1 / total) if i else np.inf
        while day <= 13 and t > day:
            out.append(i)
            day += 1
        if day > 13:
            break
        if rng.random() * total < i * gamma:
            i -= 1
        else:
            s, i = s - 1, i + 1
    return np.array(out, float)


def main():
    rng, rows, died = np.random.default_rng(1), [], 0
    grid = np.array(np.meshgrid(np.linspace(1, 4, 61), np.linspace(.1, 1, 46))).reshape(2, -1).T
    curves = infected(grid[:, 0], grid[:, 1], steps=16)
    want = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    while len(rows) < want:
        y = epidemic(rng, *RATES)
        if y.max() < 100:
            died += 1
            continue

        def miss(theta, y=y):
            return infected(theta[:, 0], theta[:, 1], steps=16) - y[:, None]
        near = np.abs(curves - y[:, None]).max(0).argsort()[:2]
        rows.append(min(best_fit(miss, grid[k], BOX)[0] for k in near))
    r = np.array(rows)
    out = {"runs": want, "small": died, "above_20": float((r > 20).mean()),
           "above_24.85": float((r > 24.85).mean()),
           "quantiles_5_25_50_75_95": np.percentile(r, [5, 25, 50, 75, 95]).round(2).tolist()}
    print(out)
    (Path(__file__).resolve().parent / "results/stochastic_sir.json").write_text(
        json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()

"""Why pavings of an SIR model are out of reach of first-order tubes (floating point).

For s' = -beta s i, i' = beta s i - gamma i near the best fit to the 1978 school influenza
data (763 pupils, 3 initial cases), compares the first-order error bound of a small
parameter box, E' = mu E + rho in the best of several weighted max norms, with the true
change of i over the box's corners.

Run: python studies/sir_norm_loss.py   (writes studies/results/sir_norm_loss.json)
"""
import json
from pathlib import Path

import numpy as np

BETA, GAMMA, PER_DAY, HALF = 1.68, 0.45, 32, 1e-4


def solve(beta, gamma):
    def f(u):
        new = beta * u[0] * u[1]
        return np.array([-new, new - gamma * u[1]])
    u, h, out = np.array([760 / 763, 3 / 763]), 1 / PER_DAY, []
    for _ in range(13 * PER_DAY + 1):
        out.append(u)
        a = f(u)
        b = f(u + h / 2 * a)
        c = f(u + h / 2 * b)
        u = u + h / 6 * (a + 2 * b + 2 * c + f(u + h * c))
    return np.array(out)


def main():
    s, i = solve(BETA, GAMMA).T
    true = np.max([np.abs(solve(BETA + x * HALF, GAMMA + y * HALF)[:, 1] - i)
                   for x in (-1, 1) for y in (-1, 1)], axis=0)[PER_DAY::PER_DAY]
    best = np.full(13, np.inf)
    for r in np.geomspace(.02, 5, 60):           # weight of i relative to s
        e, bound = 0.0, []
        for k in range(13 * PER_DAY):
            rho = max(HALF * s[k] * i[k], HALF * (s[k] + 1) * i[k] / r)
            mu = max(-BETA * i[k] + BETA * s[k] * r, BETA * s[k] - GAMMA + BETA * i[k] / r)
            e = e * np.exp(mu / PER_DAY) + rho / PER_DAY
            bound.append(e * r)
        best = np.minimum(best, np.array(bound)[PER_DAY - 1::PER_DAY])
    loss = [round(float(v), 1) for v in best / true]
    out = Path(__file__).resolve().parent / 'results/sir_norm_loss.json'
    out.write_text(json.dumps({'day': list(range(1, 14)), 'bound_over_true': loss}) + '\n')
    print(loss)


if __name__ == '__main__':
    main()

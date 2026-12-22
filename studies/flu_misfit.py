"""Smallest largest misfit (pupils) of each model of flu_models.py in its box, in floats.

Differential evolution on an RK4 simulation, then Nelder-Mead. An upper estimate of the
smallest feasible bound; the certified pavings give lower bounds.

Run: PYTHONPATH=.:studies python studies/flu_misfit.py
Writes studies/results/flu_misfit.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import sir_paving as sir
from flu_models import MODELS, problem
from scipy.optimize import differential_evolution, minimize

from twindex.ode_bounds import make_certificate_bounds_ode

OUT = Path(__file__).resolve().parent / 'results/flu_misfit.json'
STEPS = 24


def best(name):
    box = MODELS[name][1]
    model = make_certificate_bounds_ode(problem(name, 20), [], {'status': 'unresolved'},
                                        5)['problem']['model']
    rhs = [compile(r, r, 'eval') for r in model['rhs']]
    start = [compile(v, v, 'eval') for v in model['initial']]
    seen = compile(model['observables']['I'], 'obs', 'eval')
    low, high = np.array([[float(v) for v in ab] for ab in box]).T

    def misfit(theta):
        """theta has shape (parameters, vectors)."""
        env = dict(zip(model['params'], theta, strict=True))

        def f(x):
            return np.array([eval(r, {}, {**env,
                                          **dict(zip(model['states'], x, strict=True))})
                             for r in rhs])

        x = np.array([np.broadcast_to(eval(v, {}, env), theta.shape[1:]) for v in start], float)
        worst, h = 0., 1 / STEPS
        for y in sir.DATA:
            for _ in range(STEPS):
                a = f(x)
                b = f(x + h / 2 * a)
                c = f(x + h / 2 * b)
                x = x + h / 6 * (a + 2 * b + 2 * c + f(x + h * c))
            got = eval(seen, {}, dict(zip(model['states'], x, strict=True)))
            worst = np.maximum(worst, np.abs(sir.PUPILS * got - y))
        return worst

    def one(v):
        return float(misfit(np.clip(v, low, high)[:, None])[0])

    runs = []
    for seed in (1, 2):
        got = differential_evolution(misfit, list(zip(low, high, strict=True)), seed=seed,
                                     vectorized=True, updating='deferred', popsize=30,
                                     maxiter=600, tol=1e-9, polish=False)
        end = minimize(one, got.x, method='Nelder-Mead',
                       options={'xatol': 1e-10, 'fatol': 1e-10, 'maxiter': 4000})
        runs.append((end.fun, np.clip(end.x, low, high).tolist()))
    value, theta = min(runs)
    return {'model': name, 'parameters': len(low), 'misfit': value, 'theta': theta,
            'runs': [r[0] for r in runs]}


def main():
    with ProcessPoolExecutor(3) as pool:
        rows = list(pool.map(best, MODELS))
    for r in rows:
        print(r['model'], round(r['misfit'], 3), [round(v, 4) for v in r['theta']], r['runs'])
    OUT.write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

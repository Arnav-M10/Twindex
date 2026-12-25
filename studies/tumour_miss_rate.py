"""How often a true parameter violates some bound, for the bounds of gompertz.py.

b_i = z_n sigma(y_i) uses the measured volume, so the level is not exactly 5%. For each
animal and law: truth = the curve of smallest worst-case misfit, independent Gaussian errors
of standard deviation sigma(V); counts trials with |y_i - V_i| > z_n sigma(y_i) for some i.
Also refits each case with sigma at the model volume, and the logistic law on its box and on
the wider box [0.1, 10] x [0, 0.1]. Floating point, about 30 s.

Run: PYTHONPATH=.:studies python studies/tumour_miss_rate.py
Writes studies/results/tumour_miss_rate.json.
"""
import json

import gompertz
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

TRIALS = 200_000
STARTS = {'gompertz': [(a, q) for a in (.4, .6, .8, 1.2) for q in (.03, .06, .1, .18)],
          'logistic': [(a, q) for a in (.4, .6, .8) for q in (3e-4, 6e-4, 1e-3, 2e-3)]}


def sigma(v):
    return gompertz.SIGMA * np.maximum(v, 83) ** .84


def curve(law, p, t):
    a, q = np.exp(p)
    if law == 'gompertz':
        return np.exp(a / q * -np.expm1(-q * t))
    q = min(q, .5)
    return 1 / (q + (1 - q) * np.exp(-a * t))


def best(law, t, loss):
    return min((minimize(lambda p: loss(curve(law, p, t)), np.log(s), method='Nelder-Mead',
                         options={'xatol': 1e-9, 'fatol': 1e-9, 'maxiter': 4000})
                for s in STARTS[law]), key=lambda r: r.fun)


def boxed(t, y, b, top):
    def loss(p):
        a, q = np.exp(p)
        if not .1 <= a <= top[0] or q > top[1]:
            return 1e6
        return np.max(np.abs(curve('logistic', p, t) - y) / b)
    return float(min(minimize(loss, np.log(s), method='Nelder-Mead',
                              options={'xatol': 1e-9, 'fatol': 1e-9, 'maxiter': 4000}).fun
                     for s in STARTS['logistic']))


def main():
    rng, out = np.random.default_rng(1), {}
    for law in STARTS:
        rows = []
        for k, data in gompertz.animals().items():
            t, y = np.array(data, float).T
            z = norm.ppf((1 + .95 ** (1 / len(t))) / 2)
            fit = best(law, t, lambda v, y=y, z=z: np.max(np.abs(v - y) / (z * sigma(y))))
            at_model = best(law, t, lambda v, y=y, z=z: np.max(np.abs(v - y) / (z * sigma(v))))
            v = curve(law, fit.x, t)
            sim = v + sigma(v) * rng.standard_normal((TRIALS, len(t)))
            miss = np.mean(np.any(np.abs(sim - v) > z * sigma(sim), axis=1))
            row = {'animal': k, 'miss_rate': round(float(miss), 4),
                         'misfit': round(float(fit.fun), 3),
                         'misfit_sigma_at_model': round(float(at_model.fun), 3)}
            if law == 'logistic':
                for name, top in (('box', (1, .004)), ('wide_box', (10, .1))):
                    row[f'misfit_{name}'] = round(boxed(t, y, z * sigma(y), top), 4)
                assert abs(row['misfit_box'] - row['misfit_wide_box']) < 5e-4
            rows.append(row)
        out[law] = rows
        rates = [r['miss_rate'] for r in rows]
        print(law, 'miss rate', min(rates), max(rates), 'infeasible',
              [r['animal'] for r in rows if r['misfit'] > 1], 'sigma at model volume',
              [r['animal'] for r in rows if r['misfit_sigma_at_model'] > 1])
    path = gompertz.ROOT / 'studies/results/tumour_miss_rate.json'
    path.write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()

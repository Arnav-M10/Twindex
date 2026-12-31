"""How often no parameter at all fits, if the law and the error model of gompertz.py are true.

As in tumour_miss_rate.py: truth = the curve of smallest worst-case misfit, independent Gaussian
errors of standard deviation sigma(V), bounds z_n sigma(y_i). A trial counts as empty if the
smallest worst-case misfit over the parameters exceeds one. Floating point, several minutes.

Run: PYTHONPATH=.:studies python studies/tumour_empty_rate.py [TRIALS]
Writes studies/results/tumour_empty_rate.json.
"""
import json
import sys

import gompertz
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from tumour_miss_rate import STARTS, best, curve, sigma


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    rng, out = np.random.default_rng(2), {}
    for law in STARTS:
        rows = []
        for k, data in gompertz.animals().items():
            t, y = np.array(data, float).T
            z = norm.ppf((1 + .95 ** (1 / len(t))) / 2)
            fit = best(law, t, lambda v, y=y, z=z: np.max(np.abs(v - y) / (z * sigma(y))))
            v = curve(law, fit.x, t)
            missed = empty = 0
            for sim in v + sigma(v) * rng.standard_normal((trials, len(t))):
                b = z * sigma(sim)
                if np.all(np.abs(sim - v) <= b):
                    continue                           # the truth itself fits
                missed += 1

                def loss(p, sim=sim, b=b, law=law, t=t):
                    return np.max(np.abs(curve(law, p, t) - sim) / b)
                # Restarts from the truth, then from all starts; stop at the first that fits.
                for start in [fit.x, *map(np.log, STARTS[law])]:
                    r = minimize(loss, start, method='Nelder-Mead',
                                 options={'xatol': 1e-8, 'fatol': 1e-8, 'maxiter': 2000})
                    r = minimize(loss, r.x, method='Nelder-Mead',
                                 options={'xatol': 1e-8, 'fatol': 1e-8, 'maxiter': 2000})
                    if r.fun <= 1:
                        break
                else:
                    empty += 1
            rows.append({'animal': k, 'trials': trials, 'missed': missed, 'empty': empty})
        out[law] = rows
        n = trials * len(rows)
        print(law, 'truth missed', sum(r['missed'] for r in rows) / n, 'empty',
              sum(r['empty'] for r in rows), 'of', n, flush=True)
    path = gompertz.ROOT / 'studies/results/tumour_empty_rate.json'
    path.write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()

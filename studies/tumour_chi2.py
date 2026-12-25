"""The usual chi-squared goodness-of-fit test on the 40 tumour cases (floating point).

Weighted least squares with the standard deviations of gompertz.py on the same boxes, n - 2
degrees of freedom, level 5%. For comparison with the certified verdicts, which ask that every
single measurement lie within its simultaneous 95% bound.

Run: PYTHONPATH=.:studies python studies/tumour_chi2.py
Writes studies/results/tumour_chi2.json.
"""
import json

import gompertz
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2, norm

BOX = {'gompertz': ((.1, .001), (3, 1)), 'logistic': ((.1, 0), (1, .004))}


def curve(law, a, q, t):
    if law == 'gompertz':
        return np.exp(a / q * -np.expm1(-q * t))
    return 1 / (q + (1 - q) * np.exp(-a * t))


def main():
    out = {}
    for law, (low, high) in BOX.items():
        rows = {}
        for k, data in gompertz.animals().items():
            t, y = np.array(data, float).T
            s = gompertz.SIGMA * np.maximum(y, 83) ** .84
            best = min((least_squares(lambda p, law=law, t=t, y=y, s=s: (curve(law, *p, t) - y) / s,
                                      (a, q), bounds=(low, high), x_scale=(1, high[1] / 10),
                                      xtol=1e-14, ftol=1e-14, gtol=1e-14)
                        for a in (.4, .6, .9)
                        for q in ((.03, .08, .2) if law == 'gompertz' else (3e-4, 1e-3, 2e-3))),
                       key=lambda r: r.cost)
            z = norm.ppf((1 + .95 ** (1 / len(y))) / 2)
            rows[k] = {'chi2': round(2 * best.cost, 3), 'n': len(y),
                       'p': float(f'{chi2.sf(2 * best.cost, len(y) - 2):.3g}'),
                       'largest_residual_over_bound': round(float(abs(best.fun).max() / z), 3)}
        rejected = [k for k, r in rows.items() if r['p'] < .05]
        out[law] = {'rejected': rejected, 'animals': rows}
        print(law, len(rejected), rejected, {k: r['p'] for k, r in rows.items()})
    path = gompertz.ROOT / 'studies/results/tumour_chi2.json'
    path.write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()

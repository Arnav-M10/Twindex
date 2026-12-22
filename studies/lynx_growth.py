"""Float growth factors of errors over 20 years along the certified lynx-hare twins.

Three factors in the max norm with the best constant weights: what the logarithmic norm
allows, what the comparison system of stored envelopes allows, and what perturbations do.

Run: PYTHONPATH=. python studies/lynx_growth.py
Writes studies/results/lynx_growth.json.
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

RESULTS = Path(__file__).resolve().parent / 'results'
SOURCE = RESULTS / 'real_data_runs/lynx_hare_1900_1920/pair_envelope.json'
YEARS, STEP = 20, 1e-30


def growth(model, theta):
    code = [compile(r, r, 'eval') for r in model['rhs']]
    env = dict(zip(model['params'], theta, strict=True))
    start = [float(eval(v, {}, env)) for v in model['initial']]

    def rate(y):
        return [eval(c, {}, {**env, **dict(zip(model['states'], y, strict=True))}) for c in code]

    def jacobian(y):
        """Complex-step derivative, exact to rounding."""
        cols = [rate([v + (1j * STEP if k == m else 0) for m, v in enumerate(y)])
                for k in range(2)]
        return np.array(cols).imag.T / STEP

    def comparison(a):
        return np.where(np.eye(2, dtype=bool), a, abs(a))

    def rhs(_, z):
        a = jacobian(z[:2])
        return np.r_[rate(z[:2]), (a @ z[2:6].reshape(2, 2)).ravel(),
                     (comparison(a) @ z[6:].reshape(2, 2)).ravel()]

    unit = np.eye(2).ravel()
    sol = solve_ivp(rhs, (0, YEARS), np.r_[start, unit, unit], method='DOP853',
                    rtol=1e-10, atol=1e-12, dense_output=True)
    times = np.linspace(0, YEARS, 8001)
    mats = np.array([comparison(jacobian(y)) for y in sol.sol(times)[:2].T])

    def exponent(ratio):
        mu = np.maximum(mats[:, 0, 0] + mats[:, 0, 1] * ratio,
                        mats[:, 1, 1] + mats[:, 1, 0] / ratio)
        return np.trapezoid(mu, times)

    ratio = min(np.logspace(-2, 2, 801), key=exponent)
    weigh = np.array([[1, ratio], [1 / ratio, 1]])

    def largest(z):
        return max(abs(weigh * m).sum(1).max() for m in z.T.reshape(-1, 2, 2))

    return {'log_norm': float(np.exp(exponent(ratio))), 'comparison': float(largest(sol.y[6:])),
            'perturbation': float(largest(sol.y[2:6]))}


def main():
    cert = json.loads(SOURCE.read_text())
    rows = []
    for w in cert['witnesses']:
        theta = [float(Fraction(v)) for v in w['theta']]
        rows.append({'theta': theta, **growth(cert['problem']['model'], theta)})
        print(rows[-1])
    (RESULTS / 'lynx_growth.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

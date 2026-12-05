"""Profile likelihood vs certified twins for R0 in the 1978 boarding-school flu.

For each prefix of N days this computes the usual Gaussian profile-likelihood 95%
interval for R0 (sigma = sqrt(count) boys, the Poisson approximation; chi-square
threshold 3.84 with one degree of freedom), using the same SIR model and prior box
as studies/flu_1978.py, and places it next to the certified twin pair from
examples/study/flu_1978/. The profile is ordinary floating-point optimisation
(multi-start, bounded); nothing about it is certified.

Run: PYTHONPATH=. python studies/flu_profile.py
Writes studies/results/flu_profile.json and docs/assets/flu_profile.png.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
N_BOYS = 763
IN_BED = np.array([3, 8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4], float)
GAMMA, I0 = (1 / 20, 2.0), (1e-6, 1 / 20)  # prior box of flu_1978.py (i0 > 0 here)
R0_GRID = np.geomspace(1.0, 20.0, 80)
TWIN_LABEL = ('Certified twins: both ends fit (proved); '
              'the compatible range is at least this wide')


def infected(r0, gamma, i0, days):
    def rhs(_, y):
        s, i = y
        return [-r0 * gamma * s * i, r0 * gamma * s * i - gamma * i]
    sol = solve_ivp(rhs, (0, max(days - 1, 1)), [1 - i0, i0], t_eval=np.arange(days),
                    method='LSODA', rtol=1e-9, atol=1e-12)
    return sol.y[1] * N_BOYS


def profile_point(r0, days):
    """Minimum Gaussian negative log-likelihood (up to a constant) at fixed R0."""
    counts = IN_BED[:days]
    sigma = np.sqrt(counts)
    best = np.inf
    for g0 in (0.1, 0.4, 1.0):
        for log_i0 in (-5.0, -3.5, -2.0):
            def res(z):
                return (infected(r0, z[0], 10 ** z[1], days) - counts) / sigma
            try:
                fit = least_squares(res, [g0, log_i0],
                                    bounds=([GAMMA[0], np.log10(I0[0])],
                                            [GAMMA[1], np.log10(I0[1])]), max_nfev=200)
            except (ValueError, FloatingPointError):
                continue
            best = min(best, float(fit.fun @ fit.fun) / 2)
    return best


def main():
    certified = json.loads((ROOT / 'examples/study/flu_1978/summary.json').read_text())
    rows = []
    for days in range(3, 15):
        nll = np.array([profile_point(r0, days) for r0 in R0_GRID])
        inside = R0_GRID[2 * (nll - nll.min()) <= 3.84]
        pair = next((s for s in certified['rows'] if s['days'] == days and 'r0_low' in s), None)
        rows.append({'days': days, 'profile_ci': [float(inside.min()), float(inside.max())],
                     'profile_best_r0': float(R0_GRID[nll.argmin()]),
                     'twins': None if pair is None else [pair['r0_low'], pair['r0_high']]})
        print(rows[-1])
    (ROOT / 'studies/results/flu_profile.json').write_text(json.dumps(rows, indent=1) + '\n')
    plot(rows)


def plot(rows):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig = Figure(figsize=(9, 4.6), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    for r in rows:
        d = r['days']
        lo, hi = r['profile_ci']
        ax.plot([d - .12, d - .12], [lo, hi], color='C0', lw=5, solid_capstyle='butt',
                label='Profile likelihood 95% interval (not proved)' if d == 3 else None)
        if r['twins']:
            a, b = r['twins']
            ax.plot([d + .12, d + .12], [a, b], color='C1', lw=5, solid_capstyle='butt',
                    label=TWIN_LABEL if d == 3 else None)
    ax.set(yscale='log', xlabel='Days of data available', ylabel='R0',
           title='1978 boarding-school flu: what each method says about R0, day by day')
    ax.set_xticks([r['days'] for r in rows])
    ax.legend(fontsize=8)
    fig.savefig(ROOT / 'docs/assets/flu_profile.png', dpi=150)


if __name__ == '__main__':
    main()

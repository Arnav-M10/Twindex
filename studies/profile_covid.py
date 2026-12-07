"""Profile likelihood of R0 for the Bertozzi et al. COVID-19 PEtab problem.

The standard statistical analysis next to Twindex's certified twins: fix R0 on
a grid, maximise the Gaussian likelihood over the other parameters (gamma, I0
and the noise standard deviation, all estimated in PEtab on log10 scale within
the PEtab bounds), and report the likelihood-ratio 95% interval
(threshold chi2(1, 0.95) / 2 = 1.92 in negative log-likelihood).

Numerical evidence only: floats, local optimisers with multistart. Nothing here
is certified; compare with studies/results/real_data_runs/covid_*/.

Run: PYTHONPATH=. python studies/profile_covid.py
Writes studies/results/profile_covid.json and profile_covid.png.
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
PETAB = ROOT / 'examples/petab/Bertozzi_PNAS2020'
OUT = ROOT / 'studies/results'
POP = {'CA': 39_560_000, 'NY': 19_450_000}
THRESHOLD = 1.920729410347062  # chi2.ppf(0.95, 1) / 2


def read_tsv(name):
    with open(PETAB / name) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def problem(state):
    bounds = {r['parameterId']: (float(r['lowerBound']), float(r['upperBound']))
              for r in read_tsv('parameters.tsv')}
    nominal = {r['parameterId']: float(r['nominalValue']) for r in read_tsv('parameters.tsv')}
    rows = [r for r in read_tsv('measurements.tsv') if r['observableId'] == f'y_I_{state}']
    t = np.array([float(r['time']) for r in rows])
    y = np.array([float(r['measurement']) for r in rows])
    return bounds, nominal, t, y


def infected(state, r0, gamma, i0, t):
    n = POP[state]

    def rhs(_, u):
        s, i = u
        new = r0 * gamma / n * i * s
        return [-new, new - gamma * i]
    sol = solve_ivp(rhs, (0, t[-1]), [n - i0, i0], t_eval=t, method='LSODA',
                    rtol=1e-10, atol=1e-8)
    return sol.y[1] if sol.success else np.full_like(t, np.inf)


def nll(state, r0, gamma, i0, sd, t, y):
    pred = infected(state, r0, gamma, i0, t)
    return float(0.5 * np.sum(((y - pred) / sd) ** 2) + len(y) * math.log(sd)
                 + 0.5 * len(y) * math.log(2 * math.pi))


def fit(state, bounds, t, y, r0=None, starts=None):
    """Minimise NLL over log10 parameters; R0 fixed when given."""
    names = (['R0'] if r0 is None else []) + ['gamma', 'I0', 'sd_I']
    box = [tuple(math.log10(v) for v in bounds[f'{n}_{state}']) for n in names]

    def f(z):
        v = dict(zip(names, (10 ** zi for zi in z), strict=True))
        return nll(state, v.get('R0', r0), v['gamma'], v['I0'], v['sd_I'], t, y)
    best = None
    for z0 in starts:
        res = minimize(f, z0[-len(names):], method='L-BFGS-B', bounds=box)
        if best is None or res.fun < best.fun:
            best = res
    return best.fun, dict(zip(names, (10 ** zi for zi in best.x), strict=True))


def profile(state, grid_size=36, seed=0):
    bounds, nominal, t, y = problem(state)
    rng = np.random.default_rng(seed)
    names = ['R0', 'gamma', 'I0', 'sd_I']
    box = [tuple(math.log10(v) for v in bounds[f'{n}_{state}']) for n in names]
    starts = [np.array([math.log10(nominal[f'{n}_{state}']) for n in names])]
    starts += [np.array([rng.uniform(lo, hi) for lo, hi in box]) for _ in range(20)]
    best, best_at = fit(state, bounds, t, y, starts=starts)
    lo, hi = bounds[f'R0_{state}']
    grid = np.geomspace(lo, hi, grid_size)
    rows, previous = [], None
    for r0 in grid:
        local = starts[:8] + ([previous] if previous is not None else [])
        value, at = fit(state, bounds, t, y, r0=r0, starts=local)
        best = min(best, value)
        previous = np.array([0.] + [math.log10(at[n]) for n in names[1:]])
        rows.append({'R0': float(r0), 'nll': value, **{k: float(v) for k, v in at.items()}})
    for r in rows:
        r['delta'] = r['nll'] - best
    inside = [r['R0'] for r in rows if r['delta'] <= THRESHOLD]
    return {
        'state': state, 'measurements': len(y), 'R0_bounds': [lo, hi],
        'best_nll': best, 'best_fit': {k: float(v) for k, v in best_at.items()},
        'max_delta_over_bounds': max(r['delta'] for r in rows),
        'interval_95': [min(inside), max(inside)] if inside else None,
        'profile': rows,
    }


def plot(results, path):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    twins = json.loads((OUT / 'real_data.json').read_text())
    fig = Figure(figsize=(10, 4), layout='constrained')
    FigureCanvasAgg(fig)
    for ax, res in zip(fig.subplots(1, len(results)), results, strict=True):
        p = res['profile']
        ax.plot([r['R0'] for r in p], [r['delta'] for r in p], 'k.-', label='profile likelihood')
        ax.axhline(THRESHOLD, color='grey', ls='--', label='95% threshold (1.92)')
        case = twins.get(f"covid_{'california' if res['state'] == 'CA' else 'new_york'}", {})
        for k, v in enumerate(_twin_values(case, f"R0_{res['state']}")):
            ax.axvline(v, color='C1', lw=2,
                       label='Twindex twins (proved to fit, 2σ)' if k == 0 else None)
        ax.set(xscale='log', xticks=[1.5, 2, 3, 4, 5], xticklabels=['1.5', '2', '3', '4', '5'],
               xlabel='R0', ylabel='−log L − min',
               title=f"{res['state']}: {res['measurements']} days, March 2020")
        ax.minorticks_off()
        ax.legend(fontsize=8)
    fig.savefig(path, dpi=130)


def _twin_values(case, name):
    """The twins' values of `name`, from the study summary lines."""
    import re
    return [float(m.group(1)) for line in case.get('summary', [])
            for m in [re.search(rf'\b{name} = ([0-9.eE+-]+)', line)] if m]


def main():
    results = [profile(s) for s in ('CA', 'NY')]
    for res in results:
        res['profile_note'] = ('numerical: float ODE solves, L-BFGS-B multistart; '
                               'not certified')
        print(res['state'], 'best -logL', round(res['best_nll'], 3),
              'fit', {k: round(v, 4) for k, v in res['best_fit'].items()},
              '| 95% interval for R0:', res['interval_95'],
              '| largest rise over the bounds:', round(res['max_delta_over_bounds'], 3))
    twins = json.loads((OUT / 'real_data.json').read_text())
    for res in results:
        case = twins.get(f"covid_{'california' if res['state'] == 'CA' else 'new_york'}", {})
        res['twindex_twins'] = _twin_values(case, f"R0_{res['state']}")
        print(res['state'], 'Twindex twins (R0):', res['twindex_twins'])
    (OUT / 'profile_covid.json').write_text(json.dumps(results, indent=1) + '\n')
    plot(results, OUT / 'profile_covid.png')


if __name__ == '__main__':
    main()

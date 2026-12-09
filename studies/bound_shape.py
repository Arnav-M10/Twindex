"""Two sensitivity analyses for the choice of error bound (referee requests).

* ``theophylline_relative``: a combined absolute + relative bound
  b_i = s (0.1 mg/L + 0.1 y_i), the usual pharmacometric error shape, with s
  set to 1.5, 2 and 3 times its smallest feasible value s_min (the minimax of
  max_i |residual_i| / (0.1 + 0.1 y_i), computed numerically here).
* ``hiv_without_t0``: the HIV-1 PEtab problem without its t = 0 datum, which
  the fixed initial viral load misses by 0.257 log10 for every parameter; the
  bound stays +-0.35 log10 (as linear intervals, like Table 1).

Each run is the ordinary workflow (`twindex ode`) with a per-row "noise"
column, and every certificate is replayed with both checkers.

Run: PYTHONPATH=. python studies/bound_shape.py
Writes studies/results/bound_shape.json and the runs under studies/results/bound_shape/.
"""
import csv
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from real_data import DATA, OUT, cli, replay  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/bound_shape'
FACTORS = ['3/2', '2', '3']


def theophylline_s_min():
    from scipy.integrate import solve_ivp
    from scipy.optimize import minimize
    rows = list(csv.DictReader(open(DATA / 'theophylline/data.csv')))
    t = np.array([float(r['t']) for r in rows])
    y = np.array([float(r['y']) for r in rows])
    w = 0.1 + 0.1 * y

    def worst(x):
        ka, ke, g0 = np.exp(x)
        sol = solve_ivp(lambda _, u: [-ka * u[0], ka * u[0] - ke * u[1]], (0, t[-1]),
                        [g0, 0.0], t_eval=t, method='LSODA', rtol=1e-10, atol=1e-12)
        return float(np.max(np.abs(sol.y[1] - y) / w)) if sol.success else 1e9

    best = min((worst(np.log([ka, ke, g0])), (ka, ke, g0))
               for ka in np.geomspace(0.3, 5, 12) for ke in np.geomspace(0.03, 0.3, 12)
               for g0 in np.linspace(5.3, 16, 8))
    res = minimize(worst, np.log(best[1]), method='Nelder-Mead',
                   options={'xatol': 1e-9, 'fatol': 1e-12, 'maxiter': 6000})
    return float(res.fun), [float(v) for v in np.exp(res.x)]


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as f:
        out = csv.writer(f)
        out.writerow(['t', 'observable', 'y', 'noise'])
        out.writerows(rows)


def run(name, model, data, target, extra=()):
    out = RUNS / name
    start = time.time()
    proc = cli('ode', model, data, '--target', target, '--output', out, *extra)
    row = {'case': name, 'target': target, 'seconds': round(time.time() - start, 1),
           'exit_code': proc.returncode,
           'summary': proc.stdout.replace(f'{ROOT}/', '').strip().splitlines()[:3]}
    certs = sorted(out.glob('**/certificate.json'))
    row['certificates'] = {str(c.relative_to(out)): replay(c) for c in certs}
    print(name, row['exit_code'], row['seconds'], 's',
          {k: (v['production'], v['reference'], v['claim']) for k, v in
           row['certificates'].items()}, flush=True)
    return row


def main():
    path = ROOT / 'studies/results/bound_shape.json'
    results = {}
    s_min, fit = theophylline_s_min()
    results['theophylline_relative'] = {'shape': '0.1 mg/L + 0.1 y_i', 's_min': s_min,
                                        'minimax_fit': fit, 'runs': []}
    rows = list(csv.DictReader(open(DATA / 'theophylline/data.csv')))
    for factor in FACTORS:
        s = Fraction(s_min).limit_denominator(10 ** 6) * Fraction(factor)
        data = RUNS / f'theophylline_relative_x{factor.replace("/", "_")}' / 'data.csv'
        write_rows(data, [(r['t'], r['observable'], r['y'],
                           str(s * (Fraction(1, 10) + Fraction(r['y']) / 10)))
                          for r in rows])
        row = run(data.parent.name, DATA / 'theophylline/model.json', data, 'ka')
        row['factor'], row['s'] = factor, str(s)
        results['theophylline_relative']['runs'].append(row)
        path.write_text(json.dumps(results, indent=1) + '\n')

    hiv_in = OUT / 'hiv_perelson/input'
    rows = list(csv.DictReader(open(hiv_in / 'data.csv')))
    kept = [r for r in rows if Fraction(r['t']) != 0]
    data = RUNS / 'hiv_without_t0' / 'data.csv'
    write_rows(data, [(r['t'], r['observable'], r['y'], r['noise']) for r in kept])
    results['hiv_without_t0'] = {'dropped': len(rows) - len(kept), 'runs': [
        run('hiv_without_t0', hiv_in / 'model.json', data, 'all',
            ['--box', 'c=1/10,100', '--box', 'delta=1/100,10'])]}
    path.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main()

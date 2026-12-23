"""How the tumour result depends on the fixed initial volume V(0) = 1 mm^3 (floating point).

With V(0) free, the data constraints are linear once the target is fixed: for x = ln V in the
Gompertz law, in (x(0), a); for 1/V in the logistic law, in (kappa, 1/V(0)). So feasibility is a
one-parameter family of linear programs.

Run: python studies/tumour_initial_volume.py
Writes studies/results/tumour_initial_volume.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

RES = Path(__file__).resolve().parent / 'results'
RANGES = ((1, 1), (.5, 2), (.1, 10))


def load(k):
    lines = (RES / f'real_data_runs/logistic/animal_{k}/data.csv').read_text().split()[1:]
    return np.array([[float(Fraction(v)) for v in np.array(r.split(','))[[0, 2, 3]]]
                     for r in lines]).T


def feasible(rows, lo, hi, bounds):
    """Is there z in the bounds with lo <= rows z <= hi? Maximises the common slack."""
    a = np.vstack([np.c_[rows, np.ones(len(rows))], np.c_[-rows, np.ones(len(rows))]])
    b = np.r_[hi, -lo]
    keep = np.isfinite(b)
    r = linprog([0, 0, -1], A_ub=a[keep], b_ub=b[keep], bounds=[*bounds, (None, 1)],
                method='highs')
    return r.status == 0 and r.x[2] >= 0


def animal(k):
    t, y, b = load(k)
    out = {'animal': k}
    pos = y > b
    low = np.where(pos, np.maximum(y - b, 1e-9), 1)
    for v0, v1 in RANGES:
        lo, hi = np.where(pos, np.log(low), -np.inf), np.log(y + b)
        gompertz = any(feasible(np.c_[np.exp(-s * t), (1 - np.exp(-s * t)) / s], lo, hi,
                                [(np.log(v0), np.log(v1)), (.1, 3)])
                       for s in np.geomspace(.001, 1, 600))
        scale = y + b                                  # 1/V in units of its lower bound
        top = np.where(pos, scale / low, np.inf)
        logistic = any(feasible(np.c_[1 - np.exp(-a * t), np.exp(-a * t)] * scale[:, None],
                                np.ones(len(t)), top, [(0, .01), (1 / v1, 1 / v0)])
                       for a in np.linspace(.1, 1.5, 1200))
        out[f'{v0}-{v1}'] = {'gompertz': gompertz, 'logistic': logistic}
    return out


def main():
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(animal, range(1, 21)))
    (RES / 'tumour_initial_volume.json').write_text(json.dumps(rows, indent=1) + '\n')
    for key in list(rows[0])[1:]:
        for law in ('gompertz', 'logistic'):
            empty = [r['animal'] for r in rows if not r[key][law]]
            print('V(0) in', key, law, 'infeasible:', len(empty), empty)


if __name__ == '__main__':
    main()

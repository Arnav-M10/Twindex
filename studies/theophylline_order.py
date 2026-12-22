"""Pavings for theophylline within +-b mg/L by candidates of any order in (k_a, k_e, G_0).

Run: PYTHONPATH=.:studies python studies/theophylline_order.py b order workers [lo hi | preview]
Keeps the range lo..hi of k_a; without it the paving tries to prove the feasible set empty.
Writes studies/results/real_data_runs/theophylline/paving_b<b>_order<Q>.json.gz.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from order_search import pave, save, summary

from twindex.ode import ODEModel, ODEProblem

OUT = Path(__file__).resolve().parent / 'results/real_data_runs/theophylline'


def problem(b):
    raw = json.loads((OUT / 'certificate.json').read_text())['problem']
    m = raw['model']
    model = ODEModel(m['states'], m['params'], m['rhs'], m['initial'], m['observables'])
    return ODEProblem(model, [(F(t), n, F(y)) for t, n, y in raw['measurements']], F(b),
                      tuple(tuple(F(v) for v in ab) for ab in raw['box']), 0)


def options(preview=False):
    return {'meshes': (F(1, 2), 1, 2, 4, 8, 16), 'preview': preview}


def main():
    b, order, workers = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    preview = 'preview' in sys.argv[4:]
    keep = tuple(F(v) for v in sys.argv[4:6]) if not preview else None
    out = pave(problem, (b,), order, options(preview), workers, keep or None,
               limit=95 if preview else 1e9)
    summary(f'theophylline b {b} order {order}', out)
    if not preview:
        save(problem(b), out, OUT / f'paving_b{b}_order{order}.json.gz')


if __name__ == '__main__':
    main()

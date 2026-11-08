"""Degree/sensor/noise phase diagram, with exact replay and deterministic starts.

Run from the repo root: PYTHONPATH=. python studies/phase_diagram.py.
Every lower bound comes from a pair certificate. Degree-zero upper bounds come
from full-prior affine SIVIA; other upper bounds are only the prior width.
The wall-time limit is checked between cells (an individual cell may overrun).
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import numpy as np

from twindex.certificate import dump_certificate
from twindex.checker import Verdict, check_certificate
from twindex.model import Model
from twindex.search import find_pair, make_problem, sivia


def run_case(degree, count, epsilon, output, *, n=24, depth=4, max_leaves=128):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    model = Model(degree=degree)
    problem = make_problem([500] * model.num_params,
                           [Fraction(i, count + 1) for i in range(1, count + 1)],
                           epsilon, [[0, 1000]] * model.num_params, model=model, n=n)
    # Small perturbations stay near the known feasible generating parameter.
    # Each search must independently establish feasibility and exact endpoints.
    rng = np.random.default_rng(20261107 + degree)
    scale = min(20, 100000 * float(problem.epsilon))
    starts = [[500] * model.num_params]
    starts.extend((500 + scale * rng.uniform(-1, 1, model.num_params)).tolist()
                  for _ in range(2))
    pairs, failures = [], []
    for seed in starts:
        try:
            pairs.append(find_pair(problem, seed=seed, n=n, rounds=3, depth=depth))
        except (RuntimeError, ValueError, ArithmeticError) as exc:
            failures.append(str(exc))
    if not pairs:
        raise RuntimeError(f'no certified pair: {failures}')
    pair = max(pairs, key=lambda c: Fraction(c['claim']['gap']))
    if check_certificate(pair, depth).verdict is not Verdict.VALID:
        raise RuntimeError('pair replay failed')
    pair_seconds = perf_counter() - start
    stem = f'd{degree}_m{count}_eps{Fraction(epsilon).denominator}'
    pair_path = f'{stem}_pair.json'
    dump_certificate(pair, output / pair_path)
    row = dict(degree=degree, sensors=count, epsilon=epsilon,
               lower=pair['claim']['gap'], upper='1000', upper_source='prior',
               attempts=len(starts), certified_starts=len(pairs), n=n, depth=depth,
               max_leaves=max_leaves if degree == 0 else 0,
               inside='', outside='', unresolved='', pair_seconds=f'{pair_seconds:.6f}',
               paving_seconds='', pair=pair_path, paving='')
    if degree == 0:
        start = perf_counter()
        paving = sivia(problem, max_leaves=max_leaves, n=n, depth=depth, mode="affine")
        report = check_certificate(paving, depth)
        if report.verdict is not Verdict.VALID:
            raise RuntimeError('paving replay failed')
        path = f'{stem}_paving.json'
        dump_certificate(paving, output / path)
        row.update(upper=paving['claim']['upper'], upper_source='full-prior paving',
                   **report.details['leaves'], paving=path,
                   paving_seconds=f'{perf_counter() - start:.6f}')
    if Fraction(row['lower']) > Fraction(row['upper']):
        raise RuntimeError('inconsistent diameter bounds')
    return row


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('studies/results/phase'))
    parser.add_argument('--degrees', nargs='+', type=int, choices=range(4), default=list(range(4)))
    parser.add_argument('--sensors', nargs='+', type=int, default=[3, 5, 9, 17])
    parser.add_argument('--noise', nargs='+', default=['1/100', '1/1000', '1/10000',
                                                   '1/100000', '1/1000000'])
    parser.add_argument('--max-leaves', type=int, default=128)
    parser.add_argument('--minutes', type=float, default=28)
    args = parser.parse_args(argv)
    start, rows = perf_counter(), []
    for degree in args.degrees:
        for count in args.sensors:
            for epsilon in args.noise:
                if perf_counter() - start > args.minutes * 60:
                    print('Time budget reached; summary contains completed cells only.', flush=True)
                    return 2
                row = run_case(degree, count, epsilon, args.output, max_leaves=args.max_leaves)
                rows.append(row)
                summary = args.output / 'summary.csv'
                with summary.open('w', newline='', encoding='utf-8') as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(row))
                    writer.writeheader()
                    writer.writerows(rows)
                print(row, flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

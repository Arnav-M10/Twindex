"""Replayable robustness study; LP seeds propose pairs, exact checks establish bounds.

Run with PYTHONPATH=. python studies/robustness.py. The time limit is checked
between cases; a paving can overrun it. Unfinished boxes always remain unresolved.
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import numpy as np

from studies.lp_seeded_pairs import certify, lp_extremes
from twindex.certificate import dump_certificate, make_pair_certificate
from twindex.checker import Verdict, check_certificate
from twindex.model import Model
from twindex.search import make_problem, sivia


def cases():
    uniform = tuple(Fraction(i, 18) for i in range(1, 18))
    rng = np.random.default_rng(20261107)
    generators = [('alternating', (200, 800, 300, 700)),
                  ('reversed', (800, 200, 700, 300)),
                  ('random', tuple(int(v) for v in rng.integers(100, 901, 4)))]
    for name, theta in generators:
        for eps in ('1/10000', '1/100000'):
            yield name, theta, uniform, eps
    # Exact rational positions, symmetric about 1/2, nine distinct sensors.
    layouts = [('centre', tuple(Fraction(i, 100) for i in range(42, 59, 2))),
               ('boundary', tuple(Fraction(i, 100) for i in (2, 4, 6, 8, 50, 92, 94, 96, 98))),
               ('uniform9', tuple(Fraction(i, 10) for i in range(1, 10)))]
    for name, xs in layouts:
        for eps in ('1/10000', '1/100000'):
            yield name, (500,) * 4, xs, eps
    for degree in (1, 2):
        for eps in ('1/10000', '1/100000'):
            yield f'degree{degree}', (500,) * (degree + 1), uniform, eps


def run_case(name, theta, sensors, epsilon, output, *, max_leaves=1024, n=16, depth=4):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    model = Model(degree=len(theta) - 1)
    problem = make_problem(theta, sensors, epsilon, [[0, 1000]] * len(theta),
                           model=model, n=32)
    # The generating point is also checked, giving a valid zero-gap fallback.
    anchor = certify(problem, theta)
    if anchor is None:
        raise RuntimeError('generator did not certify')
    best = (Fraction(0), anchor, anchor, 'generator fallback')
    for margin in (0.9, 0.7, 0.5, 0.3, 0.1):
        ext = lp_extremes(problem, theta, margin)
        if ext is None:
            continue
        a, b = certify(problem, ext[0]), certify(problem, ext[1])
        if a and b:
            gap = abs(a[0][problem.target] - b[0][problem.target])
            if gap > best[0]:
                best = (gap, a, b, str(margin))
    gap, a, b, margin = best
    pair = make_pair_certificate(problem, a, b, gap,
                                 {'generator': 'studies/robustness.py',
                                  'notes': f'LP margin {margin}; generator {theta}'})
    pair_report = check_certificate(pair, depth)
    if pair_report.verdict is not Verdict.VALID:
        raise RuntimeError(pair_report)
    pair_seconds = perf_counter() - start
    stem = f'{name}_eps{Fraction(epsilon).denominator}'
    pair_path, paving_path = f'{stem}_pair.json', f'{stem}_paving.json'
    dump_certificate(pair, output / pair_path)
    paving_start = perf_counter()
    paving = sivia(problem, max_leaves=max_leaves, n=n, depth=depth,
                   mode='monotone', priority='boundary')
    paving_seconds = perf_counter() - paving_start
    replay_start = perf_counter()
    report = check_certificate(paving, depth)
    if report.verdict is not Verdict.VALID:
        raise RuntimeError(report)
    upper = Fraction(paving['claim']['upper'])
    if not gap <= upper <= 1000:
        raise RuntimeError('inconsistent bounds')
    dump_certificate(paving, output / paving_path)
    return dict(case=name, degree=model.degree, sensors=len(sensors), epsilon=epsilon,
                generator=';'.join(map(str, theta)), lower=str(gap), upper=str(upper),
                lp_margin=margin, max_leaves=max_leaves, n=n, depth=depth,
                **report.details['leaves'], pair_seconds=f'{pair_seconds:.6f}',
                paving_seconds=f'{paving_seconds:.6f}',
                replay_seconds=f'{perf_counter() - replay_start:.6f}',
                pair=pair_path, paving=paving_path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('studies/results/robustness'))
    parser.add_argument('--max-leaves', type=int, default=1024)
    parser.add_argument('--minutes', type=float, default=40)
    parser.add_argument('--cases', nargs='+', help='case names; default: all')
    args = parser.parse_args(argv)
    start, rows = perf_counter(), []
    for name, theta, sensors, eps in cases():
        if args.cases and name not in args.cases:
            continue
        if perf_counter() - start > 60 * args.minutes:
            print('Time budget reached between cases.', flush=True)
            return 2
        row = run_case(name, theta, sensors, eps, args.output, max_leaves=args.max_leaves)
        rows.append(row)
        with (args.output / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader()
            writer.writerows(rows)
        print(row, flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

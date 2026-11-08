"""Full-prior affine SIVIA experiment at 17 sensors and noise 1e-5.

Run with PYTHONPATH=. python studies/affine_sweep.py. Large certificates stay
under studies/results; they are deliberately excluded from CI replay.
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from twindex.certificate import dump_certificate
from twindex.checker import Verdict, check_certificate
from twindex.search import make_problem, sivia


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('studies/results/affine'))
    parser.add_argument('--budgets', type=int, nargs='+', default=[256, 1024])
    parser.add_argument('--targets', type=int, nargs='+', default=[0, 1])
    parser.add_argument('--n', type=int, default=16)
    parser.add_argument('--depth', type=int, default=4)
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    for target in args.targets:
        problem = make_problem([500] * 4, [Fraction(i, 18) for i in range(1, 18)],
                               '1/100000', [[0, 1000]] * 4, target=target, n=24)
        for budget in args.budgets:
            start = perf_counter()
            cert = sivia(problem, max_leaves=budget, n=args.n, depth=args.depth,
                         mode="affine")
            seconds = perf_counter() - start
            report = check_certificate(cert, args.depth)
            if report.verdict is not Verdict.VALID:
                raise RuntimeError(report)
            path = f'target{target}_m17_eps100000_leaves{budget}.json'
            dump_certificate(cert, args.output / path)
            leaves = report.details['leaves']
            row = dict(target=target, sensors=17, epsilon='1/100000',
                       max_leaves=budget, n=args.n, depth=args.depth,
                       upper=cert['claim']['upper'], lower=cert['claim'].get('lower', ''),
                       **leaves, paving_seconds=f'{seconds:.6f}', paving=path)
            rows.append(row)
            with (args.output / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(rows)
            print(row, flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

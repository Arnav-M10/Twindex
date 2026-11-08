"""Full-prior monotone SIVIA; every artifact receives exact replay."""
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
    parser.add_argument('--output', type=Path, default=Path('studies/results/monotone'))
    parser.add_argument('--budgets', nargs='+', type=int, default=[1024, 10000])
    parser.add_argument('--noise', nargs='+', default=['1/100000', '1/10000', '1/1000000'])
    parser.add_argument('--priority', choices=['width', 'boundary'], default='width')
    parser.add_argument('--n', type=int, default=16)
    parser.add_argument('--depth', type=int, default=4)
    parser.add_argument('--minutes', type=float, default=25)
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    start, rows = perf_counter(), []
    for budget in args.budgets:
        for epsilon in args.noise:
            if perf_counter() - start > 60 * args.minutes:
                print('Time budget reached between cases.', flush=True)
                return 2
            problem = make_problem([500] * 4, [Fraction(i, 18) for i in range(1, 18)],
                                   epsilon, [[0, 1000]] * 4, n=24)
            case_start = perf_counter()
            cert = sivia(problem, max_leaves=budget, n=args.n, depth=args.depth,
                         mode='monotone', priority=args.priority)
            seconds = perf_counter() - case_start
            replay_start = perf_counter()
            report = check_certificate(cert, args.depth)
            if report.verdict is not Verdict.VALID:
                raise RuntimeError(report)
            path = f'm17_eps{Fraction(epsilon).denominator}_leaves{budget}.json'
            dump_certificate(cert, args.output / path)
            row = dict(epsilon=epsilon, sensors=17, target=0, max_leaves=budget,
                       n=args.n, depth=args.depth, priority=args.priority,
                       lower=cert['claim'].get('lower', ''),
                       upper=cert['claim']['upper'], **report.details['leaves'],
                       candidates=len(cert['candidates']), seconds=f'{seconds:.6f}',
                       replay_seconds=f'{perf_counter() - replay_start:.6f}', paving=path)
            rows.append(row)
            with (args.output / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(rows)
            print(row, flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

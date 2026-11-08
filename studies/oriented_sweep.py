"""Budgeted oriented follow-up on saved, unchanged study problems.

Each saved paving and its pair are replayed in a fresh Python process before
the CSV is checkpointed. The time budget is checked between complete cases.
"""
import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

from studies.oriented_sivia import ROOT, run
from twindex.certificate import dump_certificate, load_certificate


def cases():
    # Prioritise the controlled sensor-design comparison.
    for name, eps in [('uniform9', 100000), ('uniform9', 10000),
                      ('centre', 100000), ('centre', 10000),
                      ('degree2', 100000), ('degree2', 10000),
                      ('alternating', 100000), ('reversed', 100000),
                      ('random', 100000), ('boundary', 100000), ('boundary', 10000)]:
        yield ROOT / f'studies/results/robustness/{name}_eps{eps}_pair.json'
    for m in (17, 9, 5, 3):
        for eps in (1000000, 100000, 10000):
            if (m, eps) != (17, 100000):  # already certified by the headline run
                yield ROOT / f'studies/results/phase/d3_m{m}_eps{eps}_pair.json'


def phase_cases(final=False):
    """Priority phase cells, using the strongest saved pair on the same problem."""
    folder = ROOT / 'studies/results/phase'
    order = [(3, 17, 1000000)]
    order += [(3, m, eps) for m in (5, 9) for eps in (100000, 1000000)]
    order += [(d, m, eps) for d in (1, 2) for eps in (1000000, 100000, 10000)
              for m in (17, 9, 5, 3)]
    if final:
        # Continue the approved final round without repeating the first sweep.
        order = [(2, 5, 1000000), (2, 3, 1000000), (1, 3, 100000)]
        order += [(2, m, eps) for eps in (100000, 10000) for m in (9, 5, 3)]
        order += [(3, 3, eps) for eps in (1000000, 100000, 10000)]
        order += [(3, m, 10000) for m in (17, 9, 5)]
    for d, m, eps in order:
        stem = f'd{d}_m{m}_eps{eps}'
        original = folder / f'{stem}_pair.json'
        pair = load_certificate(original)
        seeded = folder / 'lp_seeded' / f'{stem}.json'
        if seeded.exists():
            candidate = load_certificate(seeded)
            if candidate.problem != pair.problem:
                raise ValueError(f'LP-seeded problem differs: {stem}')
            if candidate.gap > pair.gap:
                original, pair = seeded, candidate
        width = pair.problem.box[pair.problem.target][1] - pair.problem.box[pair.problem.target][0]
        if pair.gap < width:
            yield original


def replay(paving, pair, depth):
    """Only stdlib and the trusted core execute in this fresh interpreter."""
    script = '''
import json, sys
from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate
paving, pair = map(load_certificate, sys.argv[1:3])
if paving.problem != pair.problem:
    raise SystemExit('paving and pair problems differ')
reports = [check_certificate(c, int(sys.argv[3])) for c in (paving, pair)]
if not all(r.verdict is Verdict.VALID for r in reports):
    raise SystemExit(str(reports))
if pair.gap is None or paving.paving is None or pair.gap > paving.paving.upper:
    raise SystemExit('inconsistent lower and upper bounds')
print(json.dumps(dict(lower=str(pair.gap), upper=str(paving.paving.upper),
                     **reports[0].details)))
'''
    result = subprocess.run([sys.executable, '-c', script, str(paving), str(pair), str(depth)],
                            cwd=ROOT, check=True, capture_output=True, text=True)
    return json.loads(result.stdout)


def evidence_path(path):
    path = path.resolve()
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--leaves', type=int, default=512)
    parser.add_argument('--minutes', type=float, default=45)
    parser.add_argument('--output', type=Path,
                        help='defaults to oriented/phase with --phase, oriented/sweep otherwise')
    parser.add_argument('--cases', nargs='+', help='input filename stems to include')
    parser.add_argument('--phase', action='store_true',
                        help='prioritise remaining phase-grid cells')
    parser.add_argument('--phase-final', action='store_true',
                        help='continue with the final phase-grid priorities (implies --phase)')
    args = parser.parse_args(argv)
    if args.phase_final:
        args.phase = True
    if args.output is None:
        subdir = 'phase2' if args.phase_final else 'phase' if args.phase else 'sweep'
        args.output = ROOT / 'studies/results/oriented' / subdir
    args.output.mkdir(parents=True, exist_ok=True)
    start, rows = time.monotonic(), []
    summary = args.output / 'summary.csv'
    if summary.exists():
        with summary.open(encoding='utf-8') as stream:
            rows = list(csv.DictReader(stream))
    completed = {(r['pair'], int(r['max_leaves'])) for r in rows}
    for pair_path in phase_cases(args.phase_final) if args.phase else cases():
        if args.cases and pair_path.stem not in args.cases:
            continue
        if (evidence_path(pair_path), args.leaves) in completed:
            continue
        if time.monotonic() - start >= 60 * args.minutes:
            print('Budget reached between cases.', flush=True)
            break
        pair = load_certificate(pair_path)
        # A width-1000 pair already proves the exact diameter: no upper gap remains.
        width = pair.problem.box[pair.problem.target][1] - pair.problem.box[pair.problem.target][0]
        if pair.gap == width:
            print(f'{pair_path.stem}: diameter already exactly 1000; skipped', flush=True)
            continue
        print(f'Starting {pair_path.stem}', flush=True)
        tick = time.monotonic()
        cert, engine = run(pair.problem, args.leaves, depth=4)
        generation = time.monotonic() - tick
        paving_path = args.output / f'{pair_path.stem}_oriented_{args.leaves}.json'
        dump_certificate(cert, paving_path)
        tick = time.monotonic()
        report = replay(paving_path, pair_path, 4)
        row = dict(case=pair_path.stem, degree=pair.problem.model.degree,
                   sensors=len(pair.problem.sensors), epsilon=str(pair.problem.epsilon),
                   lower=report['lower'], upper=report['upper'], verdict='VALID',
                   max_leaves=args.leaves, depth=4, **report['leaves'],
                   generation_seconds=generation, replay_seconds=time.monotonic()-tick,
                   failures=engine.failures, candidates=len(engine.candidates),
                   pair=evidence_path(pair_path), paving=evidence_path(paving_path))
        rows.append(row)
        with (args.output / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader()
            writer.writerows(rows)
        print(json.dumps(row), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

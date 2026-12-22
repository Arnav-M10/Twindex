"""Extreme twins for each bound of bound_sweep.py, with stored error envelopes.

Starts from the parameter vectors certified there, searches the two ends of the target range
with SLSQP, keeps the widest certified pair and replays it with both checkers.

Run: PYTHONPATH=.:studies python studies/sweep_twins.py [workers]
Writes studies/results/bound_sweep/<case>/pair_envelope.json and results/bound_sweep_twins.json.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from envelope_twins import witness
from lynx_twins import extremes
from order_search import Model

from twindex.checker import check_certificate
from twindex.ode import make_certificate_ode, parse_certificate_ode

SWEEP = Path(__file__).resolve().parent / 'results/bound_sweep'
RUNS = SWEEP.parent / 'real_data_runs'
MESH = {'bod': (4, 10, 1e-7), 'theophylline': (16, 9, 1e-7),
        'lynx_hare_1900_1910': (16, 8, 1e-10)}             # segments per unit, degree, defect
MARGIN = .0005


def one(folder):
    from twindex_ref import check_certificate as ref_check
    case = next(c for c in MESH if folder.name.startswith(c))
    raw = json.loads((folder / 'certificate.json').read_text())
    problem = parse_certificate_ode(raw)[1]
    target = problem.target
    starts = [w['theta'] for w in raw['witnesses']]
    starts += [w['theta'] for w in json.loads((RUNS / case / 'certificate.json').read_text())
               ['witnesses']]
    found = [[Fraction(v) for v in w['theta']] for w in raw['witnesses']]
    for start in starts:
        lowest, ends = extremes(problem, [Fraction(v) for v in start], MARGIN)
        if lowest < 1:
            found += ends
    model, valid = Model(problem), []
    for theta in found:
        if theta in [v[0] for v in valid]:
            continue
        try:
            w = witness(model, theta, *MESH[case])
            cert = make_certificate_ode(problem, [(theta, w)], None)
        except (OverflowError, ValueError) as err:
            print(folder.name, float(theta[target]), err, flush=True)
            continue
        if check_certificate(cert).verdict.value == 'VALID':
            valid.append((theta, w))
    pair = [min(valid, key=lambda v: v[0][target]), max(valid, key=lambda v: v[0][target])]
    cert = make_certificate_ode(problem, pair, abs(pair[0][0][target] - pair[1][0][target]))
    best = folder / 'pair_envelope.json'
    best.write_text(json.dumps(cert, separators=(',', ':')) + '\n')
    cert = json.loads(best.read_text())
    second = next((g for g in (2, 4, 8, 16, 32, 64) if ref_check(cert, g)['verdict'] == 'VALID'), 0)
    return {'case': folder.name, 'target': problem.model.params[target],
            'bound': float(problem.epsilon),
            'twins': [float(v[0][target]) for v in pair],
            'before': sorted(float(Fraction(w['theta'][target])) for w in raw['witnesses']),
            'main': check_certificate(cert).verdict.value,
            'second': 'VALID' if second else 'INCONCLUSIVE', 'cells': second,
            'kib': round(best.stat().st_size / 1024)}


def main():
    folders = sorted(p for p in SWEEP.iterdir() if p.is_dir())
    with ProcessPoolExecutor(int(sys.argv[1]) if sys.argv[1:] else 6) as pool:
        rows = []
        for row in pool.map(one, folders):
            print(row, flush=True)
            rows.append(row)
    (SWEEP.parent / 'bound_sweep_twins.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

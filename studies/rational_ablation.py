"""Direct rational tubes (Theorem 13) versus lifting 1/D (Theorem 12) on the same twins.

For each twin of the Goldbeter (BIOMD0000000003) certificates, certify the
parameter twice with the same search budget: once as shipped (direct rational
tubes on the user's 3 states) and once with the direct path disabled, so the
search must certify the lifted polynomial system. Records verdict, time,
segments and state count.

Run: PYTHONPATH=. python studies/rational_ablation.py [fine]
Writes studies/results/rational_ablation.json.
"""
import json
import time
from fractions import Fraction
from pathlib import Path

from twindex import solver_ode
from twindex.ode import parse_certificate_ode

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs/biomd3'


def certify(problem, theta, direct, **budget):
    original = solver_ode._rational_candidates
    if not direct:
        solver_ode._rational_candidates = lambda *a, **k: None
    try:
        t0 = time.perf_counter()
        cand, rep = solver_ode.fit_witness_ode(problem, theta, **budget)
        dt = time.perf_counter() - t0
    finally:
        solver_ode._rational_candidates = original
    return {'verdict': rep.verdict.name, 'seconds': round(dt, 1),
            'segments': len(cand.pieces) if cand else None,
            'states_in_candidate': len(cand.pieces[0]) if cand else None,
            'reason': rep.reasons[0][:160] if rep.reasons else ''}


FINE = {'max_segments': 1024, 'adaptive_segments': 2000}


def main_fine():
    """Recast only, with more segments than the direct path ever used (512): uniform
    meshes up to 1024 segments, then the graded fallback up to 2000."""
    path = ROOT / 'studies/results/rational_ablation_fine.json'
    rows = json.loads(path.read_text()) if path.exists() else []
    done = {(r['target'], r['twin']) for r in rows}
    for target in ('Kc', 'VM1', 'VM3'):
        cert = json.loads((RUNS / target / 'certificate.json').read_text())
        _, problem, witnesses, _ = parse_certificate_ode(cert)
        for k, (theta, _) in enumerate(witnesses):
            if (target, k + 1) in done:
                continue
            row = {'target': target, 'twin': k + 1, 'budget': FINE,
                   'lifted': certify(problem, theta, False, **FINE)}
            print(json.dumps(row), flush=True)
            rows.append(row)
            path.write_text(json.dumps(rows, indent=1) + '\n')


def main():
    rows = []
    for target in ('Kc', 'VM1', 'VM3'):
        cert = json.loads((RUNS / target / 'certificate.json').read_text())
        _, problem, witnesses, _ = parse_certificate_ode(cert)
        for k, (theta, _) in enumerate(witnesses):
            row = {'target': target, 'twin': k + 1, 'theta': [str(Fraction(v)) for v in theta]}
            for mode in ('direct', 'lifted'):
                row[mode] = certify(problem, theta, mode == 'direct')
            print(json.dumps(row), flush=True)
            rows.append(row)
    (ROOT / 'studies/results/rational_ablation.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    import sys
    main_fine() if sys.argv[1:] == ['fine'] else main()

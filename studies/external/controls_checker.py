"""Run Twindex's own search and checker on the negative controls of run_all.py.

Each control is a twin with its target pushed outward by the factor recorded
in studies/results/external_taylormodels.json. A sound checker may return
INVALID or INCONCLUSIVE on it, never VALID; we record which.

Run: PYTHONPATH=. python studies/external/controls_checker.py
Writes studies/results/external_controls_checker.json.
"""
import json
import time
from fractions import Fraction
from pathlib import Path

from twindex.ode import parse_certificate_ode
from twindex.solver_ode import fit_witness_ode

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / 'studies/results/real_data_runs'


def main():
    rows = []
    for case in json.loads((ROOT / 'studies/results/external_taylormodels.json').read_text()):
        rel = case['dir']
        path = RUNS / rel if rel.endswith('.json') else RUNS / rel / 'certificate.json'
        cert = json.loads(path.read_text())
        _, problem, witnesses, _ = parse_certificate_ode(cert)
        target = problem.target
        for c in case['controls']:
            theta = list(witnesses[c['twin'] - 1][0])
            j = c.get('coordinate', target)
            theta[j] = theta[j] * Fraction(c['factor']) ** c['direction']
            t0 = time.perf_counter()
            _, rep = fit_witness_ode(problem, theta)
            row = {'case': case['case'], 'twin': c['twin'], 'coordinate': j, 'factor': c['factor'],
                   'direction': c['direction'], 'verdict': rep.verdict.name,
                   'seconds': round(time.perf_counter() - t0, 2)}
            print(json.dumps(row), flush=True)
            rows.append(row)
    (ROOT / 'studies/results/external_controls_checker.json').write_text(
        json.dumps(rows, indent=1) + '\n')
    print('VALID on a control:', sum(r['verdict'] == 'VALID' for r in rows),
          '| INVALID:', sum(r['verdict'] == 'INVALID' for r in rows), 'of', len(rows))


if __name__ == '__main__':
    main()

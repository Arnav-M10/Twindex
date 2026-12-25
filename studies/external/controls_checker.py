"""Run Twindex's own search and checker on the negative controls of run_all.py.

Each control is a twin with its target pushed outward by the factor recorded
in studies/results/external_taylormodels.json. A sound checker may return
INVALID or INCONCLUSIVE on it, never VALID; we record which. Where one tube radius does not
close, the control gets a stored error envelope.

Run: PYTHONPATH=.:studies python studies/external/controls_checker.py [case ...]
Writes studies/results/external_controls_checker.json.
"""
import gzip
import json
import sys
import time
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

from envelope_twins import witness
from order_search import Model

from twindex.ode import check_witness_ode, parse_certificate_ode
from twindex.solver_ode import fit_witness_ode

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / 'studies/results/real_data_runs'


def main():
    out = ROOT / 'studies/results/external_controls_checker.json'
    only = set(sys.argv[1:])
    rows = [r for r in json.loads(out.read_text()) if r['case'] not in only] if only else []
    for case in json.loads((ROOT / 'studies/results/external_taylormodels.json').read_text()):
        if only and case['case'] not in only:
            continue
        rel = case['dir']
        path = RUNS / rel if rel.endswith(('.json', '.gz')) else RUNS / rel / 'certificate.json'
        raw = path.read_bytes()
        cert = json.loads(gzip.decompress(raw) if rel.endswith('.gz') else raw)
        _, problem, witnesses, _ = parse_certificate_ode(cert)
        target = problem.target
        for c in case['controls']:
            theta = list(witnesses[c['twin'] - 1][0])
            j = c.get('coordinate', target)
            theta[j] = theta[j] * Fraction(c['factor']) ** c['direction']
            # A control outside the parameter box would be INVALID whatever the data say, so
            # the box is widened to contain it: the verdict then rests on the data.
            box = tuple((min(lo, v), max(hi, v)) for (lo, hi), v
                        in zip(problem.box, theta, strict=True))
            widened, problem_c = box != tuple(problem.box), replace(problem, box=box)
            t0 = time.perf_counter()
            _, rep = fit_witness_ode(problem_c, theta)
            if rep.verdict.name == 'INCONCLUSIVE':
                rep = check_witness_ode(problem_c, theta, witness(Model(problem_c), theta, 16, 8))
            row = {'case': case['case'], 'twin': c['twin'], 'coordinate': j, 'factor': c['factor'],
                   'direction': c['direction'], 'box_widened': widened, 'verdict': rep.verdict.name,
                   'seconds': round(time.perf_counter() - t0, 2)}
            print(json.dumps(row), flush=True)
            rows.append(row)
    out.write_text(json.dumps(rows, indent=1) + '\n')
    print('VALID on a control:', sum(r['verdict'] == 'VALID' for r in rows),
          '| INVALID:', sum(r['verdict'] == 'INVALID' for r in rows), 'of', len(rows))


if __name__ == '__main__':
    main()

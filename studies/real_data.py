"""Twindex on published datasets (examples/real_data/).

For each case this runs the ordinary user workflow (`twindex ode`), then replays
every certificate it wrote with both the production checker and the independent
reference checker (`twindex_ref`, which imports nothing from twindex). It also
records a numerical estimate of the data-compatible range of the target from the
workflow's own audit (floating point, not proved) for comparison with the proved
lower bound.

Run: PYTHONPATH=. python studies/real_data.py [case ...]
Writes studies/results/real_data.json.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'examples/real_data'
OUT = ROOT / 'studies/results/real_data_runs'

CASES = {
    'bod': ('bod', '46/10', 'theta2'),
    'bod_eps32': ('bod', '32/10', 'theta2'),
    'theophylline': ('theophylline', '1', 'ka'),
    'lynx_hare_1900_1910': ('lynx_hare', '10', 'c', 'data_1900_1910.csv'),
    'lynx_hare_1900_1920': ('lynx_hare', '10', 'c'),
    'biomd3': ('biomd3', '1/100', 'all'),
}


def replay(cert_path):
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    cert = json.loads(cert_path.read_text())
    production = check_certificate(cert)
    cells = 16
    reference = ref_check(cert, cells)
    if reference['verdict'] == 'INCONCLUSIVE':     # finer grid, still sound, slower
        cells = 64
        reference = ref_check(cert, cells)
    return {
        'reference_cells': cells,
        'kind': cert['kind'],
        'production': production.verdict.value,
        'production_reason': production.reasons[0] if production.reasons else '',
        'reference': reference['verdict'],
        'claim': cert.get('claim'),
        'twins': [[str(v) for v in w['theta']] for w in cert.get('witnesses', [])],
    }


def audit_range(out, folder, target):
    """Widest numerically separated samples for the target (floating point, not proved)."""
    path = out / 'numerical-audit.json'
    if not path.exists():
        return None
    params = json.loads((DATA / folder / 'model.json').read_text())['params']
    index = params.index(target)
    for row in json.loads(path.read_text()).get('parameters', []):
        if row['parameter'] == index and row.get('low') and row.get('high'):
            return [row['low']['theta'][index], row['high']['theta'][index]]
    return None


def run(name):
    folder, eps, target, *rest = CASES[name]
    data = rest[0] if rest else 'data.csv'
    out = OUT / name
    cmd = [sys.executable, '-m', 'twindex.cli', 'ode', str(DATA / folder / 'model.json'),
           str(DATA / folder / data), '--eps', eps, '--target', target,
           '--output', str(out)]
    start = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT,
                          env={'PYTHONPATH': str(ROOT), 'PATH': ''})
    row = {'case': name, 'data': folder, 'eps': eps, 'target': target,
           'seconds': round(time.time() - start, 1), 'exit_code': proc.returncode,
           'summary': proc.stdout.replace(f'{ROOT}/', '').strip().splitlines()[:8]}
    certs = sorted(out.glob('**/certificate.json'))
    row['certificates'] = {str(c.relative_to(out)): replay(c) for c in certs}
    if target != 'all':
        row['numerical_range_estimate'] = audit_range(out, folder, target)
    return row


def main(names):
    path = ROOT / 'studies/results/real_data.json'
    results = json.loads(path.read_text()) if path.exists() else {}
    for name in names or list(CASES):
        print(f'== {name}', flush=True)
        results[name] = run(name)
        for line in results[name]['summary']:
            print('  ', line)
        for cert, r in results[name]['certificates'].items():
            print(f'   {cert}: production {r["production"]}, reference {r["reference"]}')
        path.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])

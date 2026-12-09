"""Twindex on published datasets (examples/real_data/).

For each case this runs the ordinary user workflow (`twindex ode`), then replays
every certificate it wrote with both the production checker and the independent
reference checker (`twindex_ref`, which imports nothing from twindex). It also
records a numerical estimate of the data-compatible range of the target from the
workflow's own audit (floating point, not proved) for comparison with the proved
lower bound.

Run: PYTHONPATH=. python studies/real_data.py [case ...]
     PYTHONPATH=. python studies/real_data.py --pave [case ...]   (certified upper bounds)
Writes studies/results/real_data.json; pavings are stored gzipped next to the run.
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
# PEtab problems: (problem.yaml under examples/petab, condition, noise option, target, boxes)
PETAB = {
    'covid_california': ('Bertozzi_PNAS2020', 'u_CA', ['--sigmas', '2'], 'R0_CA', []),
    'covid_new_york': ('Bertozzi_PNAS2020', 'u_NY', ['--sigmas', '2'], 'R0_NY', []),
    'carotenoid_bruno': ('Bruno_JExpBot2016', 'model1_data1', ['--sigmas', '2'], 'init_b10_1', []),
    'sphingolipid_armistead': ('Armistead_CellDeathDis2024', 'wild_type', ['--sigmas', '3'],
                               'k00', []),
    'sphingolipid_armistead_2sigma': ('Armistead_CellDeathDis2024', 'wild_type',
                                      ['--sigmas', '2'], 'k00', []),
    'hiv_perelson': ('Perelson_Science1996', None, ['--eps', '35/100'], 'all',
                     ['c=1/10,100', 'delta=1/100,10']),
}


# Certified upper bounds (twindex ode-sivia) for cases where the data do constrain the target.
PAVE = {'bod_eps32': ['--max-leaves', '4000', '--branching-policy', 'target-weighted'],
        'theophylline': ['--max-leaves', '4000', '--branching-policy', 'target-weighted']}


def replay(cert_path):
    from twindex.certificate_files import read_certificate_file
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    cert = read_certificate_file(cert_path)
    production = check_certificate(cert)
    # The reference checker gets its own decode of the file (stdlib only), so the
    # two replays share nothing but the bytes on disk.
    import gzip
    raw = Path(cert_path).read_bytes()
    ref_cert = json.loads(gzip.decompress(raw) if raw[:2] == b'\x1f\x8b' else raw)
    cells = 16
    reference = ref_check(ref_cert, cells)
    if reference['verdict'] == 'INCONCLUSIVE':     # finer grid, still sound, slower
        cells = 64
        reference = ref_check(ref_cert, cells)
    return {
        'reference_cells': cells,
        'kind': cert['kind'],
        'production': production.verdict.value,
        'production_reason': production.reasons[0] if production.reasons else '',
        'reference': reference['verdict'],
        'claim': cert.get('claim'),
        'twins': [[str(v) for v in w['theta']] for w in cert.get('witnesses', [])],
    }


def audit_range(out, model_path, target):
    """Widest numerically separated samples for the target (floating point, not proved)."""
    path = out / 'numerical-audit.json'
    if not path.exists():
        return None
    params = json.loads(model_path.read_text())['params']
    index = params.index(target)
    for row in json.loads(path.read_text()).get('parameters', []):
        if row['parameter'] == index and row.get('low') and row.get('high'):
            return [row['low']['theta'][index], row['high']['theta'][index]]
    return None


def cli(*args):
    return subprocess.run([sys.executable, '-m', 'twindex.cli', *map(str, args)],
                          capture_output=True, text=True, cwd=ROOT,
                          env={'PYTHONPATH': str(ROOT), 'PATH': ''})


def run(name):
    out = OUT / name
    if name in PETAB:
        folder, condition, noise, target, boxes = PETAB[name]
        inputs = out / 'input'
        imported = cli('import-petab', ROOT / 'examples/petab' / folder / 'problem.yaml',
                       *(['--condition', condition] if condition else []), *noise,
                       '--output', inputs)
        if imported.returncode:
            raise RuntimeError(imported.stdout + imported.stderr)
        model_path, data_path, eps = inputs / 'model.json', inputs / 'data.csv', ' '.join(noise)
        extra = [x for b in boxes for x in ('--box', b)]
    else:
        folder, eps, target, *rest = CASES[name]
        model_path, data_path = DATA / folder / 'model.json', DATA / folder / (
            rest[0] if rest else 'data.csv')
        extra = ['--eps', eps]
    start = time.time()
    proc = cli('ode', model_path, data_path, *extra, '--target', target, '--output', out)
    row = {'case': name, 'data': folder, 'eps': eps, 'target': target,
           'seconds': round(time.time() - start, 1), 'exit_code': proc.returncode,
           'summary': proc.stdout.replace(f'{ROOT}/', '').strip().splitlines()[:8]}
    certs = sorted(out.glob('**/certificate.json'))
    row['certificates'] = {str(c.relative_to(out)): replay(c) for c in certs}
    if target != 'all':
        row['numerical_range_estimate'] = audit_range(out, model_path, target)
    return row


def pave(name, results):
    """Certify an upper bound from the case's certificate; store it gzipped."""
    import gzip
    import shutil
    out = OUT / name
    raw = out / 'paving.json'
    start = time.time()
    proc = cli('ode-sivia', out / 'certificate.json', '--output', raw, *PAVE[name])
    if proc.returncode or not raw.exists():
        raise RuntimeError(proc.stdout + proc.stderr)
    with open(raw, 'rb') as src, gzip.open(out / 'paving.json.gz', 'wb', 9) as dst:
        shutil.copyfileobj(src, dst)
    raw.unlink()
    cert = json.loads(gzip.decompress((out / 'paving.json.gz').read_bytes()))
    results[name]['paving'] = {
        'seconds': round(time.time() - start, 1),
        'summary': proc.stdout.strip().splitlines()[-1:],
        'claim': cert.get('claim'),
        **replay(out / 'paving.json.gz'),
    }


def main(names):
    path = ROOT / 'studies/results/real_data.json'
    results = json.loads(path.read_text()) if path.exists() else {}
    if names[:1] == ['--pave']:
        for name in names[1:] or list(PAVE):
            print(f'== paving {name}', flush=True)
            pave(name, results)
            print('  ', results[name]['paving']['summary'],
                  results[name]['paving']['production'], results[name]['paving']['reference'])
            path.write_text(json.dumps(results, indent=1) + '\n')
        return
    for name in names or [*CASES, *PETAB]:
        print(f'== {name}', flush=True)
        kept = results.get(name, {}).get('paving')
        results[name] = run(name)
        if kept is not None:      # a rerun of the case keeps its separately stored paving
            results[name]['paving'] = kept
        for line in results[name]['summary']:
            print('  ', line)
        for cert, r in results[name]['certificates'].items():
            print(f'   {cert}: production {r["production"]}, reference {r["reference"]}')
        path.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])

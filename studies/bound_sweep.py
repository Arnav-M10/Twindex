"""How does the certified gap depend on the bound?

The bounds in the paper's Table 1 were chosen by us, some after seeing the
data. This study removes that choice: for each case it sets the bound to fixed
multiples of b_min, the smallest bound any parameter in the box can meet (the
minimax misfit from the case's own numerical audit), runs the ordinary user
workflow (`twindex ode`) and replays every certificate with both checkers.

Run: PYTHONPATH=. python studies/bound_sweep.py [case ...]
Writes studies/results/bound_sweep.json and the runs under studies/results/bound_sweep/.
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from real_data import CASES, DATA, OUT, cli, replay  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SWEEP = ROOT / 'studies/results/bound_sweep'
FACTORS = ['11/10', '3/2', '2', '3']
SWEPT = ['bod', 'theophylline', 'lynx_hare_1900_1910']


def b_min(case):
    """Minimax misfit (in data units) from the Table 1 run's numerical audit, rounded up."""
    audit = json.loads((OUT / case / 'numerical-audit.json').read_text())
    eps = Fraction(CASES[case][1])
    scaled = Fraction(audit['local']['max_scaled_misfit'])
    return (eps * scaled).limit_denominator(10 ** 6) + Fraction(1, 10 ** 6)


def twins(cert_path, target):
    from twindex.certificate_files import read_certificate_file
    cert = read_certificate_file(cert_path)
    params = cert['problem']['model']['params']
    j = params.index(target)
    return sorted(float(Fraction(w['theta'][j])) for w in cert['witnesses'])


def run(case, factor):
    folder, _, target, *rest = CASES[case]
    eps = b_min(case) * Fraction(factor)
    eps_str = f'{float(eps):.6g}'
    out = SWEEP / f'{case}_x{factor.replace("/", "_")}'
    model = DATA / folder / 'model.json'
    data = DATA / folder / (rest[0] if rest else 'data.csv')
    start = time.time()
    proc = cli('ode', model, data, '--eps', eps_str, '--target', target, '--output', out)
    row = {'case': case, 'factor': factor, 'eps': eps_str, 'target': target,
           'seconds': round(time.time() - start, 1), 'exit_code': proc.returncode}
    cert = out / 'certificate.json'
    if cert.exists():
        row['replay'] = replay(cert)
        row['twins'] = twins(cert, target)
        row['certified_gap'] = row['replay']['claim'].get('gap') if row['replay']['claim'] else None
    return row


def main(names):
    path = ROOT / 'studies/results/bound_sweep.json'
    results = json.loads(path.read_text()) if path.exists() else {}
    for case in names or SWEPT:
        results[case] = {'b_min': f'{float(b_min(case)):.6g}', 'runs': []}
        for factor in FACTORS:
            row = run(case, factor)
            results[case]['runs'].append(row)
            print(case, factor, row.get('eps'), row.get('twins'), row.get('replay'),
                  row['seconds'], 's', flush=True)
            path.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])

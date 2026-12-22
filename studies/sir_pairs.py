"""Certified twins, or an infeasible best fit, for sir_paving.py at the bound b.

Run: PYTHONPATH=. python studies/sir_pairs.py b
"""
import json
import subprocess
import sys

import sir_paving as sir

if __name__ == '__main__':
    out = sir.OUT / f'b{sys.argv[1]}'
    out.mkdir(parents=True, exist_ok=True)
    m = sir.MODEL
    (out / 'model.json').write_text(json.dumps({
        'states': list(m.states), 'params': list(m.params),
        'rhs': ['-beta*S*I', 'beta*S*I - gamma*I'], 'initial': ['760/763', '3/763'],
        'observables': {'I': 'I'}, 'prior': {'beta': ['1', '4'], 'gamma': ['1/10', '1']}}) + '\n')
    (out / 'data.csv').write_text('t,observable,y,noise\n' + ''.join(
        f'{t + 1},I,{v}/763,{sys.argv[1]}/763\n' for t, v in enumerate(sir.DATA)))
    proc = subprocess.run([sys.executable, '-m', 'twindex.cli', 'ode', str(out / 'model.json'),
                           str(out / 'data.csv'), '--target', 'beta', '--output',
                           str(out / 'pair')], capture_output=True, text=True)
    path = out / 'pair/certificate.json'
    if not path.exists():
        sys.exit(proc.stdout[-500:] + proc.stderr[-1500:])
    cert = json.loads(path.read_text())
    print(sys.argv[1], proc.returncode, cert['kind'],
          [[float(sir.Fraction(v)) for v in w['theta']] for w in cert['witnesses']])

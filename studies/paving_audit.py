"""Float audit of ODE pavings, independent of the tubes and of both checkers.

Samples every excluded leaf at its corners, its centre and random points (50 in all),
integrates the model with RK4 straight from the strings in the file, and counts samples that
fit every datum: there must be none. Also checks in exact arithmetic that the leaves tile the
parameter box.

Run: PYTHONPATH=.:studies python studies/paving_audit.py out.json file.json.gz ...
"""
import gzip
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from paving_closed_form import leaves

STEPS = 64                                             # per unit of time


def compiled(text):
    return compile(text, text, 'eval')


def worst_misfit(problem, theta):
    """Largest |h_i - y_i| / b_i over the data, for each row of theta."""
    m, rows = problem['model'], sorted((float(Fraction(t)), n, float(Fraction(y)), i)
                                       for i, (t, n, y) in enumerate(problem['measurements']))
    noise = problem.get('noise') or [problem['epsilon']] * len(rows)
    names = dict(zip(m['params'], theta.T, strict=True))
    rhs = [compiled(r) for r in m['rhs']]
    obs = {k: compiled(v) for k, v in m['observables'].items()}
    x = np.array([np.broadcast_to(eval(compiled(v), {}, names), len(theta))
                  for v in m['initial']], float)

    def f(t, x):
        env = {**names, 't': t, **dict(zip(m['states'], x, strict=True))}
        return np.array([np.broadcast_to(eval(r, {}, env), len(theta)) for r in rhs])
    t, worst = 0.0, np.zeros(len(theta))
    for end, name, y, i in rows:
        n = math.ceil((end - t) * STEPS)
        h = (end - t) / max(n, 1)
        for _ in range(n):
            a = f(t, x)
            b = f(t + h / 2, x + h / 2 * a)
            c = f(t + h / 2, x + h / 2 * b)
            d = f(t + h, x + h * c)
            x, t = x + h / 6 * (a + 2 * b + 2 * c + d), t + h
        t = end
        value = eval(obs[name], {}, dict(zip(m['states'], x, strict=True)))
        worst = np.maximum(worst, np.abs(value - y) / float(Fraction(noise[i])))
    return worst


def main():
    out, rng = Path(sys.argv[1]), np.random.default_rng(0)
    rows = {r['file']: r for r in json.loads(out.read_text())} if out.exists() else {}
    for name in sys.argv[2:]:
        cert = json.loads(gzip.decompress(Path(name).read_bytes()))
        box = [[Fraction(v) for v in ab] for ab in cert['problem']['box']]
        fixed = np.array([*itertools.product((0, 1), repeat=len(box)), [.5] * len(box)])
        volume, points, count = Fraction(0), [], 0
        for status, leaf in leaves(cert['paving'], box):
            volume += math.prod(hi - lo for lo, hi in leaf)
            if status == 'outside':
                count += 1
                u = np.r_[fixed, rng.random((50 - len(fixed), len(box)))]
                points.append([float(lo) for lo, _ in leaf]
                              + u * [float(hi - lo) for lo, hi in leaf])
        assert volume == math.prod(hi - lo for lo, hi in box)
        worst = np.concatenate([worst_misfit(cert['problem'], p) for p in
                                np.array_split(np.concatenate(points), 1 + count // 400)])
        path = Path(name)
        row = {'file': f'{path.parent.name}/{path.name}', 'leaves': count,
               'samples': len(worst), 'compatible': int((worst <= 1).sum()),
               'smallest_misfit_over_bound': round(float(worst.min()), 4)}
        rows[row['file']] = row
        print(row, flush=True)
    out.write_text(json.dumps([rows[k] for k in sorted(rows)], indent=1) + '\n')


if __name__ == '__main__':
    main()

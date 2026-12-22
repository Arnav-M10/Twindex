"""Float audit of the SIR pavings, independent of the tubes and of both checkers.

Samples each excluded leaf at its corners, centre and random points, integrates the SIR model
with DOP853 and counts samples that fit every datum: there must be none. Also checks that the
leaves tile the box (areas in exact arithmetic).

Run: PYTHONPATH=.:studies python studies/sir_audit.py b [b ...]
"""
import gzip
import json
import sys
from fractions import Fraction

import numpy as np
import sir_paving as sir
from paving_closed_form import leaves


def infected(beta, gamma, steps=64):
    """Vectorised RK4 for many parameters; values of I in pupils on days 1 to 13."""
    s, i, h = np.full_like(beta, 760 / 763), np.full_like(beta, 3 / 763), 1 / steps

    def f(s, i):
        new = beta * s * i
        return -new, new - gamma * i
    out = []
    for n in range(13 * steps):
        a = f(s, i)
        b = f(s + h / 2 * a[0], i + h / 2 * a[1])
        c = f(s + h / 2 * b[0], i + h / 2 * b[1])
        d = f(s + h * c[0], i + h * c[1])
        s = s + h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
        i = i + h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        if (n + 1) % steps == 0:
            out.append(i * sir.PUPILS)
    return np.array(out)


def main():
    rng, rows = np.random.default_rng(0), []
    for b in sys.argv[1:]:
        cert = json.loads(gzip.decompress((sir.OUT / f'b{b}.json.gz').read_bytes()))
        box = [[Fraction(v) for v in ab] for ab in cert['problem']['box']]
        area, points, count = Fraction(0), [], 0
        for status, leaf in leaves(cert['paving'], box):
            (x0, x1), (y0, y1) = leaf
            area += (x1 - x0) * (y1 - y0)
            if status == 'outside':
                count += 1
                u = np.r_[[[0, 0], [0, 1], [1, 0], [1, 1], [.5, .5]], rng.random((45, 2))]
                points.append([float(x0), float(y0)] + u * [float(x1 - x0), float(y1 - y0)])
        assert area == (box[0][1] - box[0][0]) * (box[1][1] - box[1][0])
        p = np.concatenate(points)
        worst = np.abs(infected(p[:, 0], p[:, 1]) - np.array(sir.DATA)[:, None]).max(0)
        rows.append({'b': b, 'leaves': count, 'samples': len(p),
                     'compatible': int((worst <= float(Fraction(b))).sum()),
                     'smallest_misfit': round(float(worst.min()), 3)})
        print(f'b = {b}: {count} excluded leaves, {len(p)} samples, '
              f'{int((worst <= float(Fraction(b))).sum())} compatible; '
              f'smallest misfit in an excluded leaf {worst.min():.2f}')
    (sir.OUT.parents[1] / 'sir_audit.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

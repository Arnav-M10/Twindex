"""Closed-form audit of the theophylline pavings: 50 parameters per excluded leaf, none may fit.

Run: PYTHONPATH=.:studies python studies/theophylline_audit.py
"""
import gzip
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from paving_closed_form import leaves

RUN = Path(__file__).resolve().parent / 'results/real_data_runs/theophylline'


def audit(name):
    cert = json.loads(gzip.decompress((RUN / name).read_bytes()))
    prob = cert['problem']
    t = np.array([float(Fraction(m[0])) for m in prob['measurements']])
    y = np.array([float(Fraction(m[2])) for m in prob['measurements']])
    b = float(Fraction(prob['epsilon']))
    rng, points, volume, count = np.random.default_rng(0), [], Fraction(0), 0
    box = [[Fraction(v) for v in ab] for ab in prob['box']]
    corners = np.array([[i & 1, i >> 1 & 1, i >> 2 & 1] for i in range(8)])
    for status, leaf in leaves(cert['paving'], box):
        size = [hi - lo for lo, hi in leaf]
        volume += size[0] * size[1] * size[2]
        if status == 'outside':
            count += 1
            u = np.r_[corners, [[.5] * 3], rng.random((41, 3))]
            points.append([float(lo) for lo, _ in leaf] + u * [float(s) for s in size])
    whole = [hi - lo for lo, hi in box]
    assert volume == whole[0] * whole[1] * whole[2]
    ka, ke, dose = np.concatenate(points).T[:, :, None]
    gap = ka - ke
    x = -gap * t
    # (e^{-ke t} - e^{-ka t}) / (ka - ke), stable when the two rates nearly coincide
    kernel = np.where(np.abs(x) < 1e-9, t, -np.expm1(x) / np.where(gap == 0, 1, gap))
    worst = np.abs(dose * ka * np.exp(-ke * t) * kernel - y).max(1)
    print(f'{count} excluded leaves, {len(ka)} samples, {int((worst <= b).sum())} compatible; '
          f'smallest misfit {worst.min():.3f} against the bound {b}')
    return {'file': name, 'b': b, 'leaves': count, 'samples': len(ka),
            'compatible': int((worst <= b).sum()), 'smallest_misfit': round(float(worst.min()), 4)}


def main():
    rows = [audit(f'paving_b{b}_order2.json.gz') for b in ('0.4', '1')]
    (RUN.parents[1] / 'theophylline_audit.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

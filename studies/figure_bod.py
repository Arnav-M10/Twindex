"""Publication figure: what Twindex computes, on the BOD data at +-3.2 mg/L.

Draws, in the (theta1, theta2) plane: the unresolved leaves of the certified
paving (every compatible parameter lies in them), the bounded-error set C_y
on a fine grid (floating point, for display), the two certified twins, and the
joint 95% likelihood region with sigma = b/2 (chi-square with 2 degrees of
freedom). Only the paving and the twins are certified.

Run: PYTHONPATH=.:studies python studies/figure_bod.py
Writes studies/results/figure_bod.pdf and .png.
"""
import gzip
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from figure_style import WIDTH

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / 'studies/results/real_data_runs/bod_eps32'
OUT = ROOT / 'studies/results/figure_bod'
T = np.array([1, 2, 3, 4, 5, 7.0])
Y = np.array([8.3, 10.3, 19, 16, 15.6, 19.8])
B = 3.2
CHI2_2 = 5.991464547107979        # chi2.ppf(0.95, 2)


def leaves(node, box):
    if 'status' in node:
        yield node['status'], box
        return
    k, at = node['split'], float(Fraction(node['at']))
    lo, hi = [list(b) for b in box], [list(b) for b in box]
    lo[k][1] = at
    hi[k][0] = at
    yield from leaves(node['children'][0], lo)
    yield from leaves(node['children'][1], hi)


def main():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle

    paving = json.loads(gzip.decompress((RUN / 'paving_tight.json.gz').read_bytes()))
    box = [[float(Fraction(a)), float(Fraction(b))] for a, b in paving['problem']['box']]
    unresolved = [b for s, b in leaves(paving['paving'], box) if s != 'outside']
    cert = json.loads((RUN / 'certificate.json').read_text())
    twins = [[float(Fraction(v)) for v in w['theta']] for w in cert['witnesses']]

    th1 = np.linspace(14, 27, 700)
    th2 = np.linspace(0.25, 1.0, 700)
    A, K = np.meshgrid(th1, th2)
    pred = A[..., None] * (1 - np.exp(-K[..., None] * T))
    resid = pred - Y
    worst = np.abs(resid).max(axis=-1)
    nll = (resid ** 2).sum(axis=-1) / (2 * (B / 2) ** 2)

    fig = Figure(figsize=(WIDTH, 3.2), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    for (a0, a1), (k0, k1) in unresolved:
        ax.add_patch(Rectangle((a0, k0), a1 - a0, k1 - k0, facecolor='#dfe8f3',
                               edgecolor='#9fb6d3', lw=0.3, zorder=1))
    ax.contourf(A, K, worst <= B, levels=[0.5, 1.5], colors=['#1f6fb4'], alpha=0.85, zorder=2)
    ax.contour(A, K, nll - nll.min(), levels=[CHI2_2 / 2], colors='#c0392b', linewidths=1.3,
               linestyles='--', zorder=3)
    for k, (a, kk) in enumerate(twins):
        ax.plot(a, kk, 'o', color='#d9661f', ms=7, mec='black', mew=0.6, zorder=4,
                label='certified twins' if k == 0 else None)
    ax.plot([], [], 's', color='#dfe8f3', mec='#9fb6d3', ms=9,
            label='unresolved leaves (certified enclosure)')
    ax.plot([], [], 's', color='#1f6fb4', ms=9, label='feasible set (grid, display only)')
    ax.plot([], [], '--', color='#c0392b', label='joint 95% likelihood region, $\\sigma=b/2$')
    ax.set(xlim=(th1[0], th1[-1]), ylim=(th2[0], th2[-1]),
           xlabel='asymptote $\\theta_1$ (mg/L)', ylabel='rate $\\theta_2$ (1/day)')
    for v in (0.481, 0.683):
        ax.axhline(v, color='#5b7fa8', lw=0.8, ls=':', zorder=0)
    ax.legend(loc='upper right', frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUT.with_suffix('.pdf'))
    fig.savefig(OUT.with_suffix('.png'), dpi=200)


if __name__ == '__main__':
    main()

"""Publication figure: SIR and the 1978 school influenza data, within +-40 pupils.

(a) the data and the two certified twins (trajectories from a float simulation, for display);
(b) the certified paving behind the range of beta (affine weights), and the feasible set on a grid.

Run: PYTHONPATH=.:studies python studies/figure_sir.py
Writes studies/results/figure_sir.pdf and .png.
"""
import gzip
import json
from fractions import Fraction

import numpy as np
import sir_paving as sir
from figure_style import WIDTH
from paving_closed_form import leaves
from sir_audit import infected

B = 40
OUT = sir.OUT.parents[1] / 'figure_sir'
BLUE, ORANGE = '#1f6fb4', '#c4541a'


def main():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.collections import PolyCollection
    from matplotlib.figure import Figure
    ranges = sir.OUT.parents[1] / 'ranges'
    pair = json.loads(gzip.decompress((ranges / 'sir_beta3_both-fit.json.gz').read_bytes()))
    twins = [[float(Fraction(v)) for v in w['theta']] for w in pair['witnesses']]
    paving = ranges / 'sir_beta3_nothing-outside.json.gz'
    cert = json.loads(gzip.decompress(paving.read_bytes()))
    box = [[Fraction(v) for v in ab] for ab in cert['problem']['box']]
    fig = Figure(figsize=(WIDTH, 2.6), layout='constrained')
    FigureCanvasAgg(fig)
    a, b = fig.subplots(1, 2, width_ratios=[1, 1.1])
    day = np.linspace(0, 13.3, 300)
    a.errorbar(range(1, 14), sir.DATA, yerr=B, fmt='o', color='black', ms=2.8, capsize=2, lw=.8,
               label=f'data $\\pm{B}$', zorder=3)
    for t, c, ls in zip(twins, (BLUE, ORANGE), ('-', '--'), strict=True):
        a.plot(day, sir.PUPILS * sir.trajectory(t, 14)(day)[1], ls, color=c, lw=1.4,
               label=f'$\\beta={t[0]:.2f}$')
    a.set(xlabel='day', ylabel='pupils in bed', xlim=(0, 13.6), ylim=(-45, 360))
    a.legend(frameon=False, borderaxespad=0, handlelength=1.6, loc='upper right')
    out, kept = [], []
    for status, ((x0, x1), (y0, y1)) in leaves(cert['paving'], box):
        x0, x1, y0, y1 = map(float, (x0, x1, y0, y1))
        (out if status == 'outside' else kept).append([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    b.add_collection(PolyCollection(out, facecolor='white', edgecolor='0.6', lw=.25))
    b.add_collection(PolyCollection(kept, facecolor='#cfe0f1', edgecolor='#7fa6cc', lw=.4))
    x, y = np.meshgrid(np.linspace(1.5, 1.9, 260), np.linspace(.35, .55, 200))
    worst = np.abs(infected(x.ravel(), y.ravel(), 32) - np.array(sir.DATA)[:, None]).max(0)
    b.contourf(x, y, worst.reshape(x.shape) <= B, levels=[.5, 1.5], colors=[BLUE])
    for t, m in zip(twins, 'os', strict=True):
        b.plot(*t, m, color=ORANGE, ms=4, mec='black', mew=.5, zorder=4)
    b.set(xlabel='transmission rate $\\beta$ (1/day)', ylabel='recovery rate $\\gamma$ (1/day)',
          xlim=(1, 4), ylim=(.1, 1))
    z = b.inset_axes([.52, .06, .46, .42])
    z.add_collection(PolyCollection(out, facecolor='white', edgecolor='0.6', lw=.3))
    z.add_collection(PolyCollection(kept, facecolor='#cfe0f1', edgecolor='#7fa6cc', lw=.4))
    z.contourf(x, y, worst.reshape(x.shape) <= B, levels=[.5, 1.5], colors=[BLUE])
    for t, m in zip(twins, 'os', strict=True):
        z.plot(*t, m, color=ORANGE, ms=4, mec='black', mew=.5, zorder=4)
    z.set(xlim=(1.55, 1.82), ylim=(.38, .5), xticks=[], yticks=[])
    b.indicate_inset_zoom(z, edgecolor='black', lw=.6)
    for ax, letter in ((a, 'a'), (b, 'b')):
        ax.text(-0.2, 1.02, letter, transform=ax.transAxes, fontweight='bold')
    a.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUT.with_suffix('.pdf'))
    fig.savefig(OUT.with_suffix('.png'), dpi=220)


if __name__ == '__main__':
    main()

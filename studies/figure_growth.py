"""Publication figure: Gompertz and logistic growth on 20 tumours.

(a, b) certified range of the target for every animal under each model; (c) one animal
infeasible for both, with the closest curve of each model (floating point, for display).

Run: PYTHONPATH=.:studies python studies/figure_growth.py
Needs results/gompertz.json and logistic.json; writes results/figure_growth.pdf and .png.
"""
import json
from fractions import Fraction

import gompertz
import numpy as np
from figure_style import WIDTH
from scipy.optimize import minimize
from tumour_table import misfit

OUT = gompertz.ROOT / 'studies/results/figure_growth'
BLUE, LIGHT, RED, GREEN = '#1f6fb4', '#a9c6e3', '#c0392b', '#d9861f'
SHOW = 4                                    # the animal with the most measurements


def ranges(ax, rows, scale, low):
    for r in rows:
        k = r['animal']
        if r['empty']:
            ax.plot(k, low, 'x', color=RED, ms=5, mew=1.5,
                    label='proved infeasible' if k == 3 else None)
            continue
        lo, hi = [scale * float(Fraction(v)) for v in r['hull']]
        tw = sorted(scale * float(Fraction(w[1])) for w in r['twins'])
        ax.plot([k, k], [lo, hi], color=LIGHT, lw=6, solid_capstyle='butt',
                label='certified enclosure' if k == 1 else None)
        ax.plot([k, k], tw, 'o-', color=BLUE, ms=2.8, lw=1.2,
                label='certified twins' if k == 1 else None)
    ax.axhline(0, color='0.6', lw=.6, zorder=0)         # infeasible animals sit below the axis
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_xticks(range(1, 21), minor=True)


def closest(model, data, starts):
    best = min((minimize(lambda p: misfit(model, data, *np.exp(p)), np.log(s),
                         method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-9})
                for s in starts), key=lambda s: s.fun)
    return np.exp(best.x), best.fun


def main():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    res = gompertz.ROOT / 'studies/results'
    fig = Figure(figsize=(WIDTH, 3.9), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplot_mosaic([['a', 'c'], ['b', 'c']], width_ratios=[1.15, 1])
    ranges(ax['a'], json.loads((res / 'gompertz.json').read_text()), 1, -.03)
    ranges(ax['b'], json.loads((res / 'logistic.json').read_text()), 1000, -.23)
    ax['a'].set(ylabel='Gompertz $\\beta$ (1/day)', ylim=(-.06, .40), xlabel='animal',
                yticks=[0, .1, .2, .3, .4])
    ax['b'].set(ylabel='logistic $10^3\\kappa$ (1/mm$^3$)', ylim=(-.46, 3.1), xlabel='animal',
                yticks=[0, 1, 2, 3])
    ax['a'].legend(frameon=False, loc='upper center', borderaxespad=0, labelspacing=.2)

    data = gompertz.animals()[SHOW]
    t, y = np.array(data, float).T
    b = np.array([float(v) for v in gompertz.bounds(data)])
    fine = np.linspace(5, 22.4, 300)
    c = ax['c']
    c.errorbar(t, y, yerr=b, fmt='o', color='black', ms=3.5, capsize=2.5, lw=1,
               label=f'animal {SHOW} and bounds', zorder=3)
    (a, q), m1 = closest('gompertz', data, [(x, z) for x in (.5, .7, .9) for z in (.05, .1)])
    c.plot(fine, np.exp(a / q * -np.expm1(-q * fine)), color=BLUE, lw=1.6,
           label='closest Gompertz')
    (a, q), m2 = closest('logistic', data, [(x, z) for x in (.4, .5) for z in (5e-4, 1e-3)])
    c.plot(fine, 1 / (q + (1 - q) * np.exp(-a * fine)), color=GREEN, lw=1.6, ls='--',
           label='closest logistic')
    c.set(xlabel='time (days)', ylabel='tumour volume (mm$^3$)', xlim=(5, 23), yscale='log',
          yticks=[10, 30, 100, 300, 1000], yticklabels=['10', '30', '100', '300', '1000'],
          ylim=(7, 2500))
    c.minorticks_off()
    c.legend(frameon=False, loc='lower right', borderaxespad=0, labelspacing=.3)
    for k, p in ax.items():
        p.text(-0.2, 1.02, k, transform=p.transAxes, fontweight='bold')
        p.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUT.with_suffix('.pdf'))
    fig.savefig(OUT.with_suffix('.png'), dpi=200)
    print('misfits', m1, m2)


if __name__ == '__main__':
    main()

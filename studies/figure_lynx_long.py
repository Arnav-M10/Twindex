"""README figure: the lynx-hare twins on the data, and their certified error for 200 years.

(a) lynx pelts 1900-1920 within +-10 thousand and the two certified twins, continued to 1960
    (trajectories from a float simulation, for display);
(b) the error proved by stored frames (THEORY Theorem 16) at each horizon, both twins.

Run: PYTHONPATH=.:studies python studies/figure_lynx_long.py
Writes docs/assets/lynx_long_horizon.png.
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from figure_style import WIDTH
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / 'studies/results/real_data_runs/lynx_hare_1900_1920'
OUT = ROOT / 'docs/assets/lynx_long_horizon.png'
BLUE, ORANGE = '#1f6fb4', '#c4541a'


def main():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    pair = json.loads((RUN / 'pair_envelope.json').read_text())
    problem = pair['problem']
    twins = [[float(Fraction(v)) for v in w['theta']] for w in pair['witnesses']]
    lynx = [(float(Fraction(t)), float(Fraction(y))) for t, o, y in problem['measurements']
            if o == 'L']
    bound = float(Fraction(problem['epsilon']))
    rows = json.loads((ROOT / 'studies/results/lynx_long_horizon.json').read_text())['rows']
    fig = Figure(figsize=(WIDTH * 1.5, 2.7), layout='constrained')
    FigureCanvasAgg(fig)
    a, b = fig.subplots(1, 2, width_ratios=[1.6, 1])
    year = np.linspace(0, 60, 2400)
    a.axvspan(1920, 1960, color='0.94', lw=0)
    a.errorbar([1900 + t for t, _ in lynx], [y for _, y in lynx], yerr=bound, fmt='o',
               color='black', ms=2.6, capsize=1.8, lw=.7, label=f'lynx pelts $\\pm{bound:g}$k',
               zorder=3)
    for th, colour, style in zip(twins, (BLUE, ORANGE), ('-', '--'), strict=True):
        al, be, c, d, h0, l0 = th
        sol = solve_ivp(lambda t, u: [u[0] * (al - be * u[1]), u[1] * (d * u[0] - c)],  # noqa: B023
                        (0, 60), [h0, l0], t_eval=year, rtol=1e-10, atol=1e-10, method='DOP853')
        a.plot(1900 + year, sol.y[1], style, color=colour, lw=1.2,
               label=f'death rate {c:.3g}/yr')
    a.text(40.5 + 1900, 92, 'no data: the twins drift apart', ha='center', color='0.35')
    a.set(xlabel='year', ylabel='lynx (thousands)', xlim=(1899, 1960), ylim=(-12, 100))
    a.legend(frameon=False, loc='upper left', borderaxespad=0, handlelength=1.6)
    frames = [r for r in rows if r.get('method') == 'frame'
              and r.get('main') == r.get('second') == 'VALID']
    for twin, colour, marker in ((0, BLUE, 'o'), (1, ORANGE, 's')):
        pts = sorted((r['years'], r['proved_error']) for r in frames if r['twin'] == twin)
        b.semilogy([p[0] for p in pts], [p[1] for p in pts], '-' + marker, color=colour, ms=3.5,
                   lw=1.1, label=f'twin {twin + 1}')
    b.axhline(bound, color='0.4', lw=.7, ls=':')
    b.text(200, bound * 1.6, 'measurement bound', ha='right', color='0.35')
    b.set(xlabel='horizon (years)', ylabel='proved error (thousands)', ylim=(1e-8, 1e3),
          xlim=(0, 210))
    b.legend(frameon=False, loc='center right', handlelength=1.6)
    for ax in (a, b):
        ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUT, dpi=220, facecolor='white')
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()

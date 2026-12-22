"""Publication figure: the two certified theophylline twins against the data.

Reads the twins from the checked-in certificate and draws their trajectories
(float simulation, for display only; the certificate is what proves the fit).

Run: PYTHONPATH=.:studies python studies/figure_theophylline.py
Writes studies/results/figure_theophylline.pdf and .png.
"""
import csv
import json
from pathlib import Path

import numpy as np
from figure_style import WIDTH
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / 'studies/results/real_data_runs/theophylline/certificate.json'
DATA = ROOT / 'examples/real_data/theophylline/data.csv'
OUT = ROOT / 'studies/results/figure_theophylline'


def twins():
    from twindex.ode import parse_certificate_ode
    _, problem, witnesses, _ = parse_certificate_ode(json.loads(CERT.read_text()))
    names = problem.model.params
    return [dict(zip(names, map(float, theta), strict=True)) for theta, _ in witnesses]


def concentration(p, t):
    def rhs(_, u):
        g, c = u
        return [-p['ka'] * g, p['ka'] * g - p['ke'] * c]
    sol = solve_ivp(rhs, (0, t[-1]), [p['G0'], 0.0], t_eval=t, method='LSODA',
                    rtol=1e-10, atol=1e-12)
    return sol.y[1]


def main():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    with open(DATA) as f:
        rows = list(csv.DictReader(f))
    t = np.array([float(r['t']) for r in rows])
    y = np.array([float(r['y']) for r in rows])
    fig = Figure(figsize=(WIDTH, 2.5), layout='constrained')
    FigureCanvasAgg(fig)
    ax, bx = fig.subplots(1, 2, width_ratios=[1.6, 1])
    fine = np.linspace(0, 25, 600)
    colours = ['#1f6fb4', '#d9661f']
    ax.errorbar(t, y, yerr=1.0, fmt='o', color='black', ms=3.5, capsize=2.5, lw=1,
                label='data $\\pm1$ mg/L', zorder=3)
    for k, (p, c) in enumerate(zip(twins(), colours, strict=True)):
        label = f"$k_a={p['ka']:.2f}$, $k_e={p['ke']:.3f}$"
        ax.plot(fine, concentration(p, fine), ('-', '--')[k], color=c, lw=1.4, label=label)
        bx.plot(t, y - concentration(p, t), 'os'[k], color=c, ms=3.6, clip_on=False)
    ax.set(xlabel='time (h)', ylabel='concentration (mg/L)', xlim=(-0.5, 25))
    ax.legend(frameon=False, borderaxespad=0)
    bx.axhspan(-1, 1, color='0.9', zorder=0)
    bx.axhline(0, color='0.6', lw=0.6)
    bx.set(xlabel='time (h)', ylabel='data $-$ twin (mg/L)', ylim=(-1.3, 1.3),
           xscale='symlog', xlim=(-.25, 32), xticks=[0, 1, 5, 24],
           xticklabels=['0', '1', '5', '24'])
    bx.set_xticks([], minor=True)
    for a, letter in ((ax, 'a'), (bx, 'b')):
        a.text(-0.15, 1.02, letter, transform=a.transAxes, fontweight='bold')
        a.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUT.with_suffix('.pdf'))
    fig.savefig(OUT.with_suffix('.png'), dpi=200)


if __name__ == '__main__':
    main()

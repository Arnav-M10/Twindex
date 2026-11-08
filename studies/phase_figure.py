"""Plot exact-replayed phase bounds; requires matplotlib only for rendering."""
import csv
from fractions import Fraction
from pathlib import Path


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    root = Path(__file__).resolve().parents[1]
    with (root / 'studies/results/phase/summary.csv').open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 80:
        raise ValueError('render only the completed 80-cell grid')
    # Best certified lower bound per cell: the original pair or, if better, the
    # LP-seeded pair (exact gap read from its certificate, never from the CSV).
    best = {}
    seeded = root / 'studies/results/phase/lp_seeded.csv'
    if seeded.exists():
        from twindex.certificate import load_certificate
        with seeded.open(encoding='utf-8') as stream:
            for r in csv.DictReader(stream):
                if r.get('certificate'):
                    folder = root / 'studies/results/phase/lp_seeded'
                    cert = load_certificate(folder / r['certificate'])
                    best[(r['degree'], r['sensors'], r['epsilon'])] = cert.gap

    def lower(r):
        base = Fraction(r['lower'])
        return max(base, best.get((r['degree'], r['sensors'], r['epsilon']), base))
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    colors = ('#0072B2', '#E69F00', '#009E73', '#CC79A7')
    for ax, count in zip(axes.flat, (3, 5, 9, 17), strict=True):
        for degree, color in enumerate(colors):
            group = [r for r in rows if int(r['sensors']) == count
                     and int(r['degree']) == degree]
            group.sort(key=lambda r: Fraction(r['epsilon']))
            xs = [float(Fraction(r['epsilon'])) for r in group]
            ax.plot(xs, [float(lower(r)) for r in group], 'o-',
                    color=color, label=f'd = {degree}: lower')
            if degree == 0:
                ax.plot(xs, [float(Fraction(r['upper'])) for r in group], '--',
                        color=color, label='d = 0: upper')
        ax.axhline(1000, color='0.6', ls=':', lw=1)
        ax.set(xscale='log', yscale='log', title=f'{count} sensors', ylim=(0.02, 1600))
        ax.grid(alpha=0.2)
    axes[0, 0].legend(fontsize=8)
    fig.supxlabel('Sensor noise bound ε')
    fig.supylabel('Certified bounds on diameter of θ₀ (prior width 1000)')
    fig.suptitle('Higher coefficient degree increases certified ambiguity')
    fig.tight_layout()
    fig.savefig(root / 'docs/assets/phase_diagram.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()

"""Plot sensor positions and replayed diameter enclosures from the robustness CSVs."""
import csv
from fractions import Fraction
from pathlib import Path


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    root = Path(__file__).resolve().parents[1]
    results = root / 'studies/results/robustness'
    with (results / 'summary.csv').open(encoding='utf-8') as stream:
        baseline = list(csv.DictReader(stream))
    with (results / 'budget10000/summary.csv').open(encoding='utf-8') as stream:
        larger = list(csv.DictReader(stream))
    if len(baseline) != 16 or len(larger) != 2:
        raise ValueError('render only completed runs')
    oriented = []
    sweep = root / 'studies/results/oriented/sweep/summary.csv'
    if sweep.exists():
        with sweep.open(encoding='utf-8') as stream:
            for row in csv.DictReader(stream):
                if row['verdict'] != 'VALID':
                    raise ValueError('oriented CSV contains an unverified row')
                oriented.append(dict(row, case=row['case'].split('_eps')[0]))
    colors = ('#0072B2', '#E69F00', '#009E73')
    layouts = ('centre', 'boundary', 'uniform9')
    labels = ('Centre cluster', 'Boundary cluster', 'Uniform')
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), gridspec_kw={'width_ratios': [1, 2, 2]})
    positions = ([i / 100 for i in range(42, 59, 2)],
                 [i / 100 for i in (2, 4, 6, 8, 50, 92, 94, 96, 98)],
                 [i / 10 for i in range(1, 10)])
    for y, xs, color in zip(range(3), positions, colors, strict=True):
        axes[0].scatter(xs, [y] * 9, color=color, s=22)
    axes[0].set(xlim=(0, 1), xlabel='Position x', title='Nine sensors',
                yticks=range(3), yticklabels=labels)
    for ax, eps in zip(axes[1:], ('1/10000', '1/100000'), strict=True):
        for y, (layout, color) in enumerate(zip(layouts, colors, strict=True)):
            matches = [r for r in baseline + larger + oriented
                       if r['case'] == layout and r['epsilon'] == eps]
            lo = max(Fraction(r['lower']) for r in matches)
            hi = min(Fraction(r['upper']) for r in matches)
            if lo > hi:
                raise ValueError('inconsistent enclosure')
            ax.plot([float(lo), float(hi)], [y, y], color=color, lw=5, solid_capstyle='round')
            ax.plot([float(lo), float(hi)], [y, y], '|', color=color, ms=12)
            ax.annotate(f'≈ [{float(lo):.2f}, {float(hi):.2f}]',
                        ((float(lo) + float(hi)) / 2, y), xytext=(0, 11),
                        textcoords='offset points', ha='center', fontsize=8)
        ax.set(xlim=(0, 1070), xlabel='Certified interval containing D',
               title=f'ε = {float(Fraction(eps)):g}', yticks=[])
        ax.axvline(1000, color='0.65', ls=':', lw=1)
        ax.grid(axis='x', alpha=0.2)
    for ax in axes:
        ax.set_ylim(2.6, -0.6)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Same cubic generator θ = (500, 500, 500, 500), full prior [0, 1000]⁴')
    fig.tight_layout()
    fig.savefig(root / 'docs/assets/robustness.png', dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    main()

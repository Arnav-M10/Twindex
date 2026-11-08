"""Plot exact-replayed phase bounds; requires matplotlib only for rendering."""
import csv
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate


def certified_bounds(root, rows):
    """Read exact claims from completed evidence, matched by the entire Problem.

    Summary files only locate previously replayed certificates. CSV bound fields
    are never used; an interrupted run's uncheckpointed JSON is not evidence.
    Rendering does not repeat the expensive study replays.
    """
    results = root / 'studies/results'
    phase = results / 'phase'
    bounds = {}
    for row in rows:
        pair = load_certificate(phase / row['pair'])
        if pair.gap is None:
            raise ValueError('phase lower bound requires a pair')
        problem = pair.problem
        width = problem.box[problem.target][1] - problem.box[problem.target][0]
        bounds[problem] = [pair.gap, width]

    paths = set()
    # LP-seeded manifests name certificates separately from the paving sweeps.
    seeded = phase / 'lp_seeded.csv'
    if seeded.exists():
        with seeded.open(encoding='utf-8') as stream:
            paths.update(phase / 'lp_seeded' / r['certificate']
                         for r in csv.DictReader(stream) if r.get('certificate'))
    for summary in results.rglob('summary.csv'):
        with summary.open(encoding='utf-8') as stream:
            for row in csv.DictReader(stream):
                if row.get('verdict', 'VALID') != 'VALID':
                    raise ValueError(f'unverified result in {summary}')
                for field in ('pair', 'paving'):
                    if row.get(field):
                        path = Path(row[field])
                        paths.add(root / path if path.parts[0] == 'studies'
                                  else summary.parent / path)
    # The headline oriented study predates the sweep CSV format.
    for summary in (results / 'oriented').glob('*.summary.json'):
        import json
        metadata = json.loads(summary.read_text(encoding='utf-8'))
        path = summary.with_name(summary.name.replace('.summary.json', '.json'))
        if metadata['verdict'] == 'VALID' and path.exists():
            paths.add(path)
    for path in sorted(paths):
        if not path.exists():  # discarded large, uninformative trials
            continue
        cert = load_certificate(path)
        if cert.problem not in bounds:
            continue
        lo, hi = bounds[cert.problem]
        if cert.gap is not None:
            lo = max(lo, cert.gap)
        if cert.paving is not None:
            hi = min(hi, cert.paving.upper)
            if cert.paving.lower is not None:
                lo = max(lo, cert.paving.lower)
        if lo > hi:
            raise ValueError(f'inconsistent certified enclosure: {path}')
        bounds[cert.problem] = [lo, hi]
    return [bounds[load_certificate(phase / row['pair']).problem] for row in rows]


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    root = Path(__file__).resolve().parents[1]
    with (root / 'studies/results/phase/summary.csv').open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 80:
        raise ValueError('render only the completed 80-cell grid')
    for row, (lo, hi) in zip(rows, certified_bounds(root, rows), strict=True):
        row['certified_lower'], row['certified_upper'] = lo, hi
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    colors = ('#0072B2', '#E69F00', '#009E73', '#CC79A7')
    for ax, count in zip(axes.flat, (3, 5, 9, 17), strict=True):
        for degree, color in enumerate(colors):
            group = [r for r in rows if int(r['sensors']) == count
                     and int(r['degree']) == degree]
            group.sort(key=lambda r: Fraction(r['epsilon']))
            xs = [float(Fraction(r['epsilon'])) for r in group]
            ax.plot(xs, [float(r['certified_lower']) for r in group], 'o-',
                    color=color, label=f'd = {degree}: lower')
            ax.plot(xs, [float(r['certified_upper']) for r in group], '--',
                    color=color, label=f'd = {degree}: upper')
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

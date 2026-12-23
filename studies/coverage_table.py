"""LaTeX rows of the paper's coverage table, generated from studies/results/coverage.json.

Run: python studies/coverage_table.py          (LaTeX rows for the paper)
     python studies/coverage_table.py --md     (Markdown tables for docs/vs-likelihood.md)
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LABELS = [
    ('gaussian, truncated at 2 sigma', r'Gaussian, $\sigma=b/2$, truncated at $b$'),
    ('gaussian, untruncated (bound can fail)', r'Gaussian, $\sigma=b/2$, untruncated$^*$'),
    ('gaussian, sigma calibrated (bound holds w.p. 95%)', r'Gaussian, $\sigma$ calibrated$^*$'),
    ('uniform on [-b, b]', r'Uniform on $[-b,b]$'),
    ('constant bias + small noise', r'Constant bias + noise'),
    ('gain error + small noise', r'Gain error + noise'),
    ('linear drift ±0.3b', r'Centred drift $\pm0.3b$ + noise'),
    ('linear drift ±0.5b', r'Centred drift $\pm0.5b$ + noise'),
    ('linear drift ±0.7b', r'Centred drift $\pm0.7b$ + noise'),
    ('drift from zero ±0.3b', r'Drift from zero $\pm0.3b$ + noise'),
    ('drift from zero ±0.5b', r'Drift from zero $\pm0.5b$ + noise'),
    ('drift from zero ±0.7b', r'Drift from zero $\pm0.7b$ + noise'),
    ('AR(1), rho 0.8, clipped at b', r'AR(1), $\phi=0.8$'),
]
HEADS = {
    'bod': r'BOD, 6 points, $b=3.2$~\textup{mg/L}, target $\theta_2=0.531$ (\textup{1/day})',
    'bod_n12': r'BOD model, 12 points, $b=3.2$~\textup{mg/L}, target $\theta_2=0.531$ '
               r'(\textup{1/day})',
    'theophylline': r'Theophylline, 11 points, $b=1$~\textup{mg/L}, target $k_a=2.47$ '
                    r'(\textup{1/h})',
}


def pct(x):
    v = 100 * x
    text = '100' if x == 1 else f'{min(round(v, 1), 99.9):.1f}'
    return rf'\textbf{{{text}}}' if v < 90 else text


MD_LABELS = {
    'gaussian, truncated at 2 sigma': 'Gaussian σ = b/2, truncated at b',
    'gaussian, untruncated (bound can fail)': 'Gaussian σ = b/2, untruncated (bound can fail)',
    'gaussian, sigma calibrated (bound holds w.p. 95%)':
        'Gaussian, σ calibrated (bound holds with prob. 95%)',
    'uniform on [-b, b]': 'Uniform on [−b, b]',
    'constant bias + small noise': 'Constant bias + noise',
    'gain error + small noise': 'Gain error + noise',
    'linear drift ±0.3b': 'Centred drift ±0.3b + noise',
    'linear drift ±0.5b': 'Centred drift ±0.5b + noise',
    'linear drift ±0.7b': 'Centred drift ±0.7b + noise',
    'drift from zero ±0.3b': 'Drift from zero ±0.3b + noise',
    'drift from zero ±0.5b': 'Drift from zero ±0.5b + noise',
    'drift from zero ±0.7b': 'Drift from zero ±0.7b + noise',
    'AR(1), rho 0.8, clipped at b': 'AR(1), φ = 0.8',
}
MD_HEADS = {
    'bod': '**BOD model, 6 points (the real design), b = 3.2 mg/L, true θ₂ = 0.531**',
    'bod_n12': '**BOD model, 12 points, b = 3.2 mg/L**',
    'theophylline': '**Theophylline, 11 points (the real design), b = 1 mg/L, true ka = 2.47**',
}


def markdown():
    res = json.loads((ROOT / 'studies/results/coverage.json').read_text())
    out = []
    for name, head in MD_HEADS.items():
        out += [head, '', '| Errors | σ known | σ estimated + F | drift term | AR(1) | '
                'compatible set | width: F | width: joint region | width: drift term | '
                'width: set |',
                '|---|---|---|---|---|---|---|---|---|---|']
        for key, label in MD_LABELS.items():
            r = res[name]['results'][key]
            cov = [r[f'coverage_{c}'] for c in ('known', 'F', 'drift_term', 'ar1')]
            cov.append(r['compatible_set_coverage'])
            cells = ['100%' if x == 1 else f'{min(round(100 * x, 1), 99.9):.1f}%' for x in cov]
            cells += [f"{r[f'median_width_{c}']:.2f}" for c in ('F', 'joint', 'drift_term')]
            cells.append(f"{r['median_compatible_set_width']:.2f}")
            out.append(f"| {label} | {' | '.join(cells)} |")
        out.append('')
    print('\n'.join(out))


def main():
    if sys.argv[1:] == ['--md']:
        return markdown()
    res = json.loads((ROOT / 'studies/results/coverage.json').read_text())
    out = []
    for k, (name, head) in enumerate(HEADS.items()):
        if k:
            out.append(r'\midrule')
        out.append(rf'\multicolumn{{10}}{{@{{}}l}}{{\emph{{{head}}}}} \\')
        for key, label in LABELS:
            r = res[name]['results'][key]
            cells = [pct(r[f'coverage_{c}']) for c in ('known', 'F', 'drift_term', 'ar1')]
            cells.append(pct(r['compatible_set_coverage']))
            cells += [f"{r[f'median_width_{c}']:.2f}" for c in ('F', 'joint', 'drift_term')]
            cells.append(f"{r['median_compatible_set_width']:.2f}")
            out.append(f"{label} & {' & '.join(cells)} \\\\")
    print('\n'.join(out))


if __name__ == '__main__':
    main()

"""Write the JAMC paper's generated tables from results files.

Run: python studies/paper_tables.py
Reads studies/results/{external_taylormodels,rational_ablation,gompertz,logistic}.json;
writes paper/jamc/tab_growth_esm.tex and prints the tables on which the supplement's
TaylorModels.jl and recasting tables are based.
"""
import json
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / 'studies/results'
OUT = ROOT / 'paper/jamc'


def sci(x):
    m, e = f'{x:.1e}'.split('e')
    return rf'${m}\times10^{{{int(e)}}}$'


def external():
    rows = json.loads((RES / 'external_taylormodels.json').read_text())
    lines = [r'\begin{table}[t]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{4pt}',
             r'\caption{Independent confirmation with TaylorModels.jl. Each twin is '
             r'integrated from its initial values and accepted only if every enclosure lies in '
             r'its data interval. Width: the largest enclosure width at a measurement time. '
             r'Controls: the target of each twin pushed outward (or, where the data '
             r'barely constrain it, another parameter pushed up or down) until a float '
             r'simulation misses some datum by $1.2$ bounds; a control counts as rejected only '
             r'if TaylorModels.jl proves some enclosure disjoint from its data interval. Times '
             r'include Julia compilation for the first twin; $^*$range over the second twins}'
             r'\label{tab:external}',
             r'\begin{tabular}{@{}lcrcc@{}}', r'\toprule',
             r'Pair & twins confirmed & time (s) & max width & controls rejected \\', r'\midrule']
    n_ok = n_ctrl = n_rej = 0
    merged = {m: {'case': f'{m.capitalize()}, {n} animals', 'twins': [], 'controls': []}
              for m, n in (('gompertz', 17), ('logistic', 14))}
    single = []
    for r in rows:
        m = r['dir'].split('/')[0]
        if m in merged:
            merged[m]['twins'] += r['twins']
            merged[m]['controls'] += r['controls']
        else:
            single.append(r)
    pretty = {'Lynx-hare 1900-1910': 'Lynx--hare 1900--1910', 'HIV-1, c': 'HIV-1, $c$',
              'HIV-1, delta': r'HIV-1, $\delta$', 'BOD, b = 4.6': 'BOD, $b=4.6$',
              'BOD, b = 3.2': 'BOD, $b=3.2$', 'Goldbeter, Kc (rational)': 'Goldbeter, $K_c$',
              'Goldbeter, VM1 (rational)': r'Goldbeter, $V_{\mathrm{M1}}$',
              'Goldbeter, VM3 (rational)': r'Goldbeter, $V_{\mathrm{M3}}$',
              'SIR influenza, b = 25': 'SIR influenza, $b=25$',
              'SIR influenza, b = 40': 'SIR influenza, $b=40$',
              'Theophylline, b = 0.4': 'Theophylline, $b=0.4$'}
    for r in single + list(merged.values()):
        twins = r['twins']
        ok = sum(1 for t in twins if t.get('all_ok'))
        n_ok += ok
        ctrls = r['controls']
        n_ctrl += len(ctrls)
        secs = ', '.join(f"{t['seconds']:.1f}" for t in twins if 'seconds' in t)
        if len(twins) > 2:      # one Julia session per animal: first twin compiles
            later = [t['seconds'] for t in twins[1::2]]
            secs = f'{min(later):.1f}--{max(later):.1f}$^*$'
        width = max(t['max_enclosure_width'] for t in twins if 'max_enclosure_width' in t)
        rej = sum(bool(c.get('excluded')) and not c.get('all_ok') for c in ctrls)
        n_rej += rej
        name = pretty.get(r['case'], r['case'])
        lines.append(f"{name} & {ok}/{len(twins)} & {secs} & {sci(width)} & "
                     f"{f'{rej}/{len(ctrls)}' if ctrls else '--'} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    print('\n'.join(lines))
    print(f'external: {n_ok} twins confirmed; {n_rej}/{n_ctrl} controls rejected')


def ablation():
    rows = json.loads((RES / 'rational_ablation.json').read_text())
    fine_path = RES / 'rational_ablation_fine.json'
    fine = {(r['target'], r['twin']): r['lifted'] for r in
            (json.loads(fine_path.read_text()) if fine_path.exists() else [])}
    names = {'Kc': r'$K_c$', 'VM1': r'$V_{\mathrm{M1}}$', 'VM3': r'$V_{\mathrm{M3}}$'}
    lines = [r'\begin{table}[t]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{3.5pt}',
             r'\caption{Direct rational tubes (Theorem~6 of the article, 3 states) against '
             r'recasting '
             r'(Theorem~7, 9 states) on the same twin parameters of '
             r'the Goldbeter oscillator. Default budget: uniform meshes up to 512 '
             r'segments for direct tubes, 128 for recasting, then a graded mesh. Fine budget: '
             r'recasting with uniform meshes up to 1{,}024 segments. Times are search plus '
             r'checking. Every recast attempt stops '
             r'because $\mu_0\tau_0\ge1$ on the first segment}\label{tab:ablation}',
             r'\begin{tabular}{@{}llcrcrcr@{}}', r'\toprule',
             r' & & \multicolumn{2}{c}{direct} & \multicolumn{2}{c}{recast} & '
             r'\multicolumn{2}{c}{recast, fine} \\',
             r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}',
             r'Target & value & verdict & s & verdict & s & verdict & s \\', r'\midrule']
    order = {'Kc': 2, 'VM1': 0, 'VM3': 1}
    short = {'VALID': 'VALID', 'INCONCLUSIVE': 'INCONCL.', 'INVALID': 'INVALID'}
    for r in rows:
        value = r['theta'][order[r['target']]]
        num, _, den = value.partition('/')
        shown = f'{int(num) / int(den):.4g}' if den else value
        d, li = r['direct'], r['lifted']
        f = fine.get((r['target'], r['twin']))
        fcells = f"{short[f['verdict']]} & {f['seconds']:.0f}" if f else '-- & --'
        lines.append(f"{names[r['target']]} & {shown} & {d['verdict']} & {d['seconds']:.0f} & "
                     f"{short[li['verdict']]} & {li['seconds']:.0f} & {fcells} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    print('\n'.join(lines))
    print('ablation:', [(r['target'], r['direct']['verdict'], r['lifted']['verdict'])
                        for r in rows], 'fine:', [v['verdict'] for v in fine.values()])


def growth_cells(r, scale, digits):
    """(smallest misfit, twins, certified enclosure) for one animal."""
    m = r['min_misfit']
    m = f'{m:.3f}' if .995 <= m < 1 else f'{m:.2f}'
    if r['empty']:
        assert r['pair_main'] == r['pair_second'] == 'INVALID'
        return f"{m} & \\multicolumn{{2}}{{c}}{{$\\emptyset$}}"
    assert r['pair_main'] == r['pair_second'] == 'VALID'
    unit = 10 ** digits
    a, b = (Fraction(w[1]) * scale for w in r['twins'])
    a, b = min(a, b), max(a, b)
    lo, hi = (Fraction(v) * scale for v in r['hull'])
    assert hi - lo <= Fraction(106, 100) * (b - a)              # stated in the caption
    return (f"{m} & {math.ceil(a * unit) / unit:.{digits}f}, "
            f"{math.floor(b * unit) / unit:.{digits}f} & "
            f"[{math.floor(lo * unit) / unit:.{digits}f}, "
            f"{math.ceil(hi * unit) / unit:.{digits}f}]")


def growth():
    models = {m: json.loads((RES / f'{m}.json').read_text()) for m in ('gompertz', 'logistic')}
    lines = [r'\begin{table}[htbp]', r'\centering', r'\setlength{\tabcolsep}{3pt}',
             r'\caption{Certified results for tumour growth ($n$ measurements per animal). Misfit: '
             r'smallest worst-case misfit over the box, as a multiple of the bound (floating '
             r'point). Twins: two '
             r'feasible values, rounded inward. Enclosure: every feasible value, rounded outward. '
             r'Its extent is at most 1.05 times the gap of the twins (computed before rounding). '
             r'$\emptyset$: proved infeasible; there the numerically best parameter is also '
             r'proved incompatible. For animal 18 the box limits both intervals from below. '
             r'All certificates are VALID under both checkers. '
             r'Data: Benzekry et al.\ (2019), Zenodo, see the article}',
             r'\begin{tabular}{@{}rrcccccc@{}}', r'\toprule',
             r' & & \multicolumn{3}{c}{Gompertz, $\beta$ (1/day)} & '
             r'\multicolumn{3}{c}{logistic, $10^3\kappa$ (1/mm$^3$)} \\',
             r'\cmidrule(lr){3-5}\cmidrule(l){6-8}',
             r'Animal & $n$ & misfit & twins & enclosure & '
             r'misfit & twins & enclosure \\',
             r'\midrule']
    for g, q in zip(models['gompertz'], models['logistic'], strict=True):
        assert g['animal'] == q['animal']
        assert {r[c] for r in (g, q) for c in ('paving_main', 'paving_second')} == {'VALID'}
        lines.append(f"{g['animal']} & {g['n']} & {growth_cells(g, 1, 4)} & "
                     f"{growth_cells(q, 1000, 4)} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    (OUT / 'tab_growth_esm.tex').write_text('\n'.join(lines) + '\n')
    for m, rows in models.items():
        good = [r for r in rows if not r['empty']]
        ratios = [float((Fraction(r['hull'][1]) - Fraction(r['hull'][0]))
                        / abs(Fraction(r['twins'][0][1]) - Fraction(r['twins'][1][1])))
                  for r in good]
        print(m, len(good), 'feasible; largest ratio', max(ratios), '; leaves',
              min(r['leaves'] for r in rows), max(r['leaves'] for r in rows), '; seconds',
              max(r['pair_seconds'] for r in good), max(r['pair_second_seconds'] for r in good),
              max(r['paving_seconds'] for r in rows), max(r['paving_second_seconds'] for r in rows))


if __name__ == '__main__':
    external()
    ablation()
    growth()

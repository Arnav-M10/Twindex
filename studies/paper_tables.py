"""Write the JAMC paper's generated tables from results files.

Run: python studies/paper_tables.py
Reads studies/results/external_taylormodels.json and rational_ablation.json;
writes paper/jamc/tab_external.tex and paper/jamc/tab_ablation.tex.
"""
import json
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
             r'Controls: each twin\textquotesingle s target pushed outward until a float '
             r'simulation misses some datum by $1.2$ bounds; a control counts as rejected only '
             r'if TaylorModels.jl proves some enclosure disjoint from its data interval. '
             r'$^\ddagger$The lower sphingolipid twin lies on the edge of $\Theta$ and smaller '
             r'values still fit the data, so it has no outward control. Times include Julia '
             r'compilation for the first twin.}\label{tab:external}',
             r'\begin{tabular}{@{}lcrcc@{}}', r'\toprule',
             r'Pair & twins confirmed & time (s) & max width & controls rejected \\', r'\midrule']
    n_ok = n_ctrl = n_rej = 0
    for r in rows:
        twins = r['twins']
        ok = sum(1 for t in twins if t.get('all_ok'))
        n_ok += ok
        ctrls = r['controls']
        n_ctrl += len(ctrls)
        secs = ', '.join(f"{t['seconds']:.1f}" for t in twins if 'seconds' in t)
        width = max(t['max_enclosure_width'] for t in twins if 'max_enclosure_width' in t)
        rej = sum(bool(c.get('excluded')) and not c.get('all_ok') for c in ctrls)
        n_rej += rej
        mark = '$^\\ddagger$' if r.get('twins_without_control') else ''
        lines.append(f"{r['case']} & {ok}/{len(twins)} & {secs} & {sci(width)} & "
                     f"{rej}/{len(ctrls)}{mark} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    (OUT / 'tab_external.tex').write_text('\n'.join(lines) + '\n')
    print(f'external: {n_ok} twins confirmed; {n_rej}/{n_ctrl} controls rejected')


def ablation():
    rows = json.loads((RES / 'rational_ablation.json').read_text())
    names = {'Kc': r'$K_c$', 'VM1': r'$V_{\mathrm{M1}}$', 'VM3': r'$V_{\mathrm{M3}}$'}
    lines = [r'\begin{table}[t]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{4pt}',
             r'\caption{Direct rational tubes (\cref{thm:rational}, 3 states) against recasting '
             r'(\cref{thm:lift}, 9 states) on the same twin parameters of '
             r'Goldbeter\textquotesingle s '
             r'oscillator, with the same search budget (search and checking time).}'
             r'\label{tab:ablation}',
             r'\begin{tabular}{@{}llcrcr@{}}', r'\toprule',
             r' & & \multicolumn{2}{c}{direct} & \multicolumn{2}{c}{recast} \\',
             r'\cmidrule(lr){3-4}\cmidrule(l){5-6}',
             r'Target & twin value & verdict & time (s) & verdict & time (s) \\', r'\midrule']
    order = {'Kc': 2, 'VM1': 0, 'VM3': 1}
    for r in rows:
        value = r['theta'][order[r['target']]]
        num, _, den = value.partition('/')
        shown = f'{int(num) / int(den):.4g}' if den else value
        d, li = r['direct'], r['lifted']
        lines.append(f"{names[r['target']]} & {shown} & {d['verdict']} & {d['seconds']:.0f} & "
                     f"{li['verdict']} & {li['seconds']:.0f} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    (OUT / 'tab_ablation.tex').write_text('\n'.join(lines) + '\n')
    print('ablation:', [(r['target'], r['direct']['verdict'], r['lifted']['verdict'])
                        for r in rows])


if __name__ == '__main__':
    external()
    ablation()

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
             r'Controls: each twin\textquotesingle s target pushed outward (or, where the data '
             r'barely constrain it, another parameter pushed up or down) until a float '
             r'simulation misses some datum by $1.2$ bounds; a control counts as rejected only '
             r'if TaylorModels.jl proves some enclosure disjoint from its data interval. Times '
             r'include Julia compilation for the first twin.}\label{tab:external}',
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
        lines.append(f"{r['case']} & {ok}/{len(twins)} & {secs} & {sci(width)} & "
                     f"{f'{rej}/{len(ctrls)}' if ctrls else '--'} \\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    (OUT / 'tab_external.tex').write_text('\n'.join(lines) + '\n')
    print(f'external: {n_ok} twins confirmed; {n_rej}/{n_ctrl} controls rejected')


def ablation():
    rows = json.loads((RES / 'rational_ablation.json').read_text())
    fine_path = RES / 'rational_ablation_fine.json'
    fine = {(r['target'], r['twin']): r['lifted'] for r in
            (json.loads(fine_path.read_text()) if fine_path.exists() else [])}
    names = {'Kc': r'$K_c$', 'VM1': r'$V_{\mathrm{M1}}$', 'VM3': r'$V_{\mathrm{M3}}$'}
    lines = [r'\begin{table}[t]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{3.5pt}',
             r'\caption{Direct rational tubes (\cref{thm:rational}, 3 states) against recasting '
             r'(\cref{thm:lift}, 9 states) on the same twin parameters of '
             r'Goldbeter\textquotesingle s oscillator. Default budget: uniform meshes up to 512 '
             r'segments for direct tubes, 128 for recasting, then a graded mesh. Fine budget: '
             r'recasting with uniform meshes up to 1{,}024 segments, then a graded mesh of at '
             r'most 2{,}000. Times are search plus checking. Every recast attempt stops '
             r'because $\mu_0\tau_0\ge1$ on the first segment.}\label{tab:ablation}',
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
    (OUT / 'tab_ablation.tex').write_text('\n'.join(lines) + '\n')
    print('ablation:', [(r['target'], r['direct']['verdict'], r['lifted']['verdict'])
                        for r in rows], 'fine:', [v['verdict'] for v in fine.values()])


if __name__ == '__main__':
    external()
    ablation()

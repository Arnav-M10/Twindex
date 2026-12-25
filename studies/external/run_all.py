"""Replay every twin pair of the paper with TaylorModels.jl (an independent validated
integrator), plus negative controls: nearby perturbed parameters it must prove infeasible.

Run from the repository root: python studies/external/run_all.py
Needs `julia` with TaylorModels, IntervalArithmetic and JSON3 installed.
Writes studies/results/external_taylormodels.json.
"""
import copy
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from export_problem import export  # noqa: E402

RUNS = ROOT / 'studies/results/real_data_runs'
CASES = [
    ('BOD, b = 4.6', 'bod'), ('BOD, b = 3.2', 'bod_eps32'), ('Theophylline', 'theophylline'),
    ('Lynx-hare 1900-1910', 'lynx_hare_1900_1910'),
    ('Lynx-hare 1900-1920', 'lynx_hare_1900_1920/pair_envelope.json'),
    ('HIV-1, c', 'hiv_perelson/c/certificate_inward.json'),
    ('HIV-1, delta', 'hiv_perelson/delta/certificate_inward.json'),
    ('COVID-19 CA', 'covid_california'),
    ('COVID-19 NY', 'covid_new_york'), ('Carotenoids', 'carotenoid_bruno'),
    ('Sphingolipids', 'sphingolipid_armistead_state'),
    ('Goldbeter, Kc (rational)', 'biomd3/Kc'), ('Goldbeter, VM1 (rational)', 'biomd3/VM1'),
    ('Goldbeter, VM3 (rational)', 'biomd3/VM3'),
    *((f'Gompertz, animal {k} (exp)', f'gompertz/animal_{k}/pair')
      for k in range(1, 21) if k not in (3, 5, 11)),
    *((f'Logistic, animal {k}', f'logistic/animal_{k}/pair')
      for k in range(1, 21) if k not in (2, 3, 4, 5, 7, 9)),
    ('SIR influenza, b = 25', 'flu_sir/b25/pair'), ('SIR influenza, b = 40', 'flu_sir/b40/pair'),
    ('Theophylline, b = 0.4', 'theophylline_b04/pair'),
    *((f'SIR influenza, range of {name}, {digits} digits',
       f'../ranges/sir_{name}{digits}_both-fit.json.gz')
      for name in ('beta', 'gamma') for digits in (3, 6)),
    ('SIR with free I(0), b = 40, range of beta',
     '../ranges/sir_i0_b40_beta3_both-fit.json.gz'),
    ('SIR with free I(0), b = 40, range of beta, 6 digits',
     '../ranges/sir_i0_b40_beta6_both-fit.json.gz'),
    ('Stage in bed, b = 30, range of beta', '../ranges/sibr_b30_beta3_both-fit.json.gz'),
    ('Stage in bed, b = 30, range of beta, 6 digits', '../ranges/sibr_b30_beta6_both-fit.json.gz'),
    *((f'SIR, bounds 10 + 30%, range of {name}, {digits} digits',
       f'../count_bounds/{name}{digits}_both-fit.json.gz')
      for name in ('beta', 'gamma') for digits in (3, 6)),
    *((f'SIR, bounds 10 + 20%, smallest factor, {digits} digits',
       f'../count_bounds/factor{digits}_witness.json.gz') for digits in (3, 6)),
    ('Theophylline, b = 0.4, range of k_a',
     '../ranges/theophylline_b04_ka6_both-fit.json.gz'),
    *((f'Best fit, {model}, {digits} digits', f'../best_fit/{file}_{digits}_witness.json.gz')
      for model, file, digits in (('SIR', 'sir', 3), ('SIR', 'sir', 5),
                                  ('free I(0)', 'sir_i0', 3), ('free I(0)', 'sir_i0', 6),
                                  ('stage in bed', 'sibr', 3), ('stage in bed', 'sibr', 6))),
]
JULIA = shutil.which('julia') or '/opt/homebrew/bin/julia'


def plain(cert):
    """The same problem with observables c*state replaced by the state, in exact arithmetic."""
    cert, scale = copy.deepcopy(cert), {}
    problem = cert['problem']
    seen = problem['model']['observables']
    for name, text in seen.items():
        match = re.fullmatch(r'(\d+)\*(\w+)', text)
        if match and match[2] in problem['model']['states']:
            scale[name], seen[name] = int(match[1]), match[2]
    if scale:
        if len(set(scale.values())) > 1 or set(scale) != set(seen):
            raise ValueError('one common factor is needed')
        c = scale.popitem()[1]
        problem['measurements'] = [[t, k, str(Fraction(v) / c)]
                                   for t, k, v in problem['measurements']]
        problem['epsilon'] = str(Fraction(problem['epsilon']) / c)
    return cert


def control_theta(cert, k, target, outward):
    """First outward factor whose float simulation misses some datum by >= 1.2 bounds.

    The target is tried first. If no factor up to 5 moves it far enough (a twin at
    the edge of a direction the data barely constrain), the other coordinates are
    tried, up and down. Returns (factor, theta, misfit, coordinate, direction)."""
    import numpy as np

    from twindex.ode import parse_certificate_ode
    from twindex.solver_ode import ode_forward
    _, problem, witnesses, _ = parse_certificate_ode(cert)
    forward = ode_forward(problem)
    y = np.array([float(m[2]) for m in problem.measurements])
    b = np.array([float(problem.bound(i)) for i in range(len(y))])
    base = list(witnesses[k][0])
    others = [(j, d) for j in range(len(base)) if j != target for d in (1, -1)]
    for coord, direction in [(target, outward)] + others:
        for factor in (1.05, 1.1, 1.2, 1.35, 1.5, 2, 3, 5):
            theta = list(base)
            theta[coord] = base[coord] * Fraction(factor) ** direction
            misfit = float(np.max(np.abs(forward([float(x) for x in theta]) - y) / b))
            if misfit >= 1.2:
                return factor, theta, misfit, coord, direction
    return None


def run(problems):
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as f:
        json.dump(problems, f)
    out = subprocess.run([JULIA, str(HERE / 'validate.jl'), f.name], capture_output=True,
                         text=True, timeout=7200)
    lines = [json.loads(x) for x in out.stdout.splitlines() if x.startswith('{')]
    if len(lines) != len(problems):
        raise RuntimeError(out.stderr[-2000:])
    return lines


CONTROLS_ONLY = '--controls-only' in sys.argv


def main():
    only = set(sys.argv[1:]) - {'--controls-only'}
    saved = ROOT / 'studies/results/external_taylormodels.json'
    prior = {r['dir']: r for r in json.loads(saved.read_text())} if saved.exists() else {}
    rows = []
    for label, rel in CASES:
        if only and rel not in only:
            continue
        path = RUNS / rel if rel.endswith(('.json', '.gz')) else RUNS / rel / 'certificate.json'
        raw = path.read_bytes()
        cert = json.loads(gzip.decompress(raw) if rel.endswith('.gz') else raw)
        if 'noise' not in cert['problem']:
            cert = plain(cert)
        # Negative controls: each twin's target pushed outward (lower twin down, upper
        # twin up) by the first factor at which a float simulation misses some datum by
        # at least 1.2 bounds. TaylorModels.jl must then prove the control infeasible on
        # its own: some enclosure disjoint from its data interval.
        target = cert['problem']['target']
        problems = export(cert)
        values = [Fraction(w['theta'][target]) for w in cert['witnesses']]
        controls, labels, skipped = [], [], []
        for k, v in enumerate(values):
            outward = 1 if v >= max(values) else -1
            choice = control_theta(cert, k, target, outward)
            if choice is None:
                # e.g. a twin on the boundary of the parameter box whose data never
                # exclude more extreme values: no outward control exists.
                skipped.append(k + 1)
                continue
            factor, theta, misfit, coord, direction = choice
            bad = copy.deepcopy(cert)
            bad['witnesses'][k]['theta'] = [str(x) for x in theta]
            prob = export(bad)[k]
            labels.append({'twin': k + 1, 'factor': factor, 'direction': direction,
                           'coordinate': coord,
                           'float_misfit_over_bound': round(misfit, 3)})
            controls.append(prob)
        if CONTROLS_ONLY and prior.get(rel):
            twins = prior[rel]['twins']        # reuse the confirmed twins
            results = twins + run(controls)
        else:
            results = run(problems + controls)
            twins = results[:len(problems)]
        controls = [{**lab, **res} for lab, res in zip(labels, results[len(problems):],
                                                        strict=True)]
        row = {'case': label, 'dir': rel, 'twins': twins, 'controls': controls,
               'twins_without_control': skipped,
               'twins_confirmed': all(t.get('all_ok') for t in twins),
               'controls_rejected': bool(controls) and all(
                   c.get('excluded') and not c.get('all_ok') for c in controls)}
        print(json.dumps({k: row[k] for k in ('case', 'twins_confirmed', 'controls_rejected')},
                         ), [t.get('seconds', t.get('error')) for t in twins], flush=True)
        rows.append(row)
    path = Path(os.environ.get('EXTERNAL_OUT', saved))      # parallel parts, merged later
    old = json.loads(path.read_text()) if path.exists() and only else []
    done = {x['dir'] for x in rows}
    keep = [r for r in old if 'case' in r and r['dir'] not in done]
    order = [rel for _, rel in CASES]
    path.write_text(json.dumps(sorted(keep + rows, key=lambda r: order.index(r['dir'])),
                               indent=1) + '\n')


if __name__ == '__main__':
    main()

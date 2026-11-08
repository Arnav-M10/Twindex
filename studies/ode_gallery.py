"""Rebuild exact ODE acceptance examples and a small, reproducible benchmark.

Run: PYTHONPATH=. python studies/ode_gallery.py
Generation needs numpy/scipy; certificate replay uses only the standard library.
"""
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODEModel, ODEProblem, make_certificate_ode
from twindex.solver_ode import candidate_ode, fit_witness_ode

OUTPUT = Path(__file__).resolve().parents[1] / 'examples' / 'study' / 'ode'


def models():
    sir = ODEModel(['S', 'I'], ['beta', 'gamma'],
                   ['-beta*S*I', 'beta*S*I-gamma*I'], ['0.99', '0.01'], {'I': 'I'})
    pk = ODEModel(['central', 'peripheral'], ['k10', 'k12', 'k21'],
                  ['-(k10+k12)*central+k21*peripheral', 'k12*central-k21*peripheral'],
                  [1, 0], {'central': 'central'})
    return (
        ('sir', sir, (Q(1, 2), Q(1, 5)), (Q(18, 25), Q(2089, 5000)),
         ((0, 2), (0, 1)), 'I', 1, 4, Q(1, 1000)),
        ('pk', pk, (Q(1, 5), Q(1, 2), Q(3, 10)), (Q(3, 10), Q(2, 5), Q(3, 10)),
         ((0, 1), (0, 1), (0, 1)), 'central', 0, 1, Q(1, 100)),
    )


def build():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table = []
    for name, model, theta, twin, box, obs, index, horizon, epsilon in models():
        start = perf_counter()
        reference = candidate_ode(model, theta, horizon, segments=4, degree=10)
        times = [Q(horizon * k, 8) for k in range(1, 9)]
        # Exact synthetic data: rounded reference samples, not asserted exact ODE values.
        measurements = tuple((t, obs, Q(round(reference(t)[index] * 10**10), 10**10))
                             for t in times)
        problem = ODEProblem(model, measurements, epsilon, box)
        witnesses = []
        for th in (theta, twin):
            c, r = fit_witness_ode(problem, th, segments=4, degree=10,
                                   max_segments=32, max_degree=18, scales='auto')
            assert r.verdict is Verdict.VALID, r.reasons
            witnesses.append((th, c))
        gap = abs(theta[0] - twin[0])
        cert = make_certificate_ode(problem, witnesses, gap,
                                    {'generator': 'studies/ode_gallery.py',
                                     'data': 'synthetic, rounded to 10 decimal places'})
        assert check_certificate(cert).verdict is Verdict.VALID
        elapsed = perf_counter() - start
        (OUTPUT / f'{name}_pair.json').write_text(json.dumps(cert, indent=2) + '\n')
        table.append({'case': name, 'horizon': horizon, 'degree': 10,
                      'segments_per_witness': [len(c.pieces) for _, c in witnesses],
                      'seconds_generation_and_replay': elapsed, 'verdict': 'VALID',
                      'gap': str(gap)})
        if name == 'pk':
            # Same parameters and noise, later observations: the proposed twin fails.
            reference = candidate_ode(model, theta, 4, segments=4, degree=10)
            failure_problem = ODEProblem(
                model, tuple((Q(k, 2), obs,
                              Q(round(reference(Q(k, 2))[index] * 10**10), 10**10))
                             for k in range(1, 9)), epsilon, box)
            c, r = fit_witness_ode(failure_problem, twin, segments=4, degree=10,
                                   max_segments=32, max_degree=18)
            assert r.verdict is Verdict.INVALID
            failed = make_certificate_ode(failure_problem, [(twin, c)], provenance={
                'notes': 'Intentional incompatible witness; no identifiability claim'})
            assert check_certificate(failed).verdict is Verdict.INVALID
            (OUTPUT / 'pk_incompatible.json').write_text(json.dumps(failed, indent=2) + '\n')
            table.append({'case': 'pk_later_observations', 'horizon': 4, 'degree': 10,
                          'segments_per_witness': [len(c.pieces)], 'verdict': 'INVALID'})
    (OUTPUT / 'benchmark.json').write_text(json.dumps(table, indent=2) + '\n')
    print(json.dumps(table, indent=2))


if __name__ == '__main__':
    build()

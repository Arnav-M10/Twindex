"""Reproduce a positive Michaelis–Menten practical-localization certificate.

Synthetic rounded data, known Km=1 and S0=10, unknown Vmax in [0,2].
Generation needs scipy/numpy; both saved proofs replay with the standard library.
Run: PYTHONPATH=. python studies/mm_localization.py
"""
import json
from fractions import Fraction as F
from pathlib import Path

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODEModel, ODEProblem, make_certificate_ode
from twindex.search_ode_bounds import sivia_ode
from twindex.solver_ode import candidate_ode, fit_witness_ode

OUTPUT = Path(__file__).resolve().parents[1] / 'examples' / 'study' / 'ode'


def build():
    model = ODEModel(['S'], ['Vmax'], ['-Vmax*S/(1+S)'], ['10'])
    reference = candidate_ode(model, [F(1)], 1, segments=2, degree=6)
    measurements = tuple((F(i, 4), 'S',
                          F(round(float(reference(F(i, 4))[0])*10**8), 10**8))
                         for i in range(1, 5))
    problem = ODEProblem(model, measurements, F(1, 100), ((F(0), F(2)),))
    upper, report = sivia_ode(
        problem, max_leaves=96, min_width='1/1000', depth=2,
        fit_options={'segments':4, 'degree':6, 'scales':['10', '1/10']})
    witnesses = []
    for vmax in (F(99, 100), F(101, 100)):
        candidate, replay = fit_witness_ode(problem, [vmax], segments=2, degree=6,
                                            max_segments=8, max_degree=10)
        assert replay.verdict is Verdict.VALID, replay
        witnesses.append(([vmax], candidate))
    provenance = {'generator':'studies/mm_localization.py',
                  'data':'synthetic rounded reference; Km=1 and S0=10 fixed'}
    pair = make_certificate_ode(problem, witnesses, '1/50', provenance)
    upper['provenance'] = provenance
    assert pair['problem'] == upper['problem']
    for suffix, obj in [('pair', pair), ('upper', upper)]:
        assert check_certificate(obj).verdict is Verdict.VALID
        (OUTPUT / f'mm_localization_{suffix}.json').write_text(json.dumps(obj, indent=1)+'\n')
    print('L=1/50; U='+report.details['upper']+'; hull='+str(report.details['hull']))


if __name__ == '__main__':
    build()

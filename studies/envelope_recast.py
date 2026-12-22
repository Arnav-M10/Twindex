"""Stored envelopes on the recast polynomial system of Goldbeter's oscillator, for comparison.

The same twins as studies/envelope_twins.py, the same construction, but on the nine states of
the system in which every 1/D is a new state.

Run: PYTHONPATH=.:studies python studies/envelope_recast.py seconds
Writes studies/results/envelope_recast.json.
"""
import itertools
import json
import signal
import sys
import time
from pathlib import Path

import numpy as np
from envelope_twins import witness
from order_search import Model

from twindex.ode import ODEModel, ODEProblem, check_witness_ode, parse_certificate_ode

RUNS = Path(__file__).resolve().parent / 'results/real_data_runs/biomd3'


def recast(problem, theta):
    """The lifted polynomial system at theta as a problem with an unused parameter."""
    m = problem.model
    f, u0 = m.specialise(theta)
    names = [s.strip('_') for s in m.states]           # the auxiliary names are reserved
    model = ODEModel(names, ['unused'],
                     [g.to_string().replace('__', '') for g in f], [str(v) for v in u0],
                     {k: v.to_string() for k, v in m.observables})
    return ODEProblem(model, problem.measurements, problem.epsilon, ((0, 0),), 0)


def main():
    def stop(*_):
        raise TimeoutError
    signal.signal(signal.SIGALRM, stop)
    rows = []
    for target, twin in itertools.product(('Kc', 'VM1', 'VM3'), (0, 1)):
        cert = json.loads((RUNS / target / 'certificate.json').read_text())
        _, problem, witnesses, _ = parse_certificate_ode(cert)
        theta, start = witnesses[twin][0], time.time()
        signal.alarm(int(sys.argv[1]))
        try:
            pr = recast(problem, theta)
            cand = witness(Model(pr), [0], 16, 9)
            result = check_witness_ode(pr, [0], cand).verdict.value
        except TimeoutError:
            result = 'no candidate in the time allowed'
        except (OverflowError, ValueError, FloatingPointError) as err:
            result = f'{type(err).__name__}: {err}'
        signal.alarm(0)
        rows.append({'target': target, 'value': str(theta[problem.target]), 'result': result,
                     'seconds': round(time.time() - start, 1)})
        print(rows[-1], flush=True)
    (RUNS.parents[1] / 'envelope_recast.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    np.seterr(over='raise', invalid='raise')
    main()

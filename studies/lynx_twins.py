"""Twins for the lynx death rate c on all of 1900-1920, with stored error envelopes.

Minimises the worst misfit, then pushes c down and up subject to every misfit staying within
the bound less a margin (SLSQP on the float model), and certifies the two ends.

Run: PYTHONPATH=.:studies python studies/lynx_twins.py [per_unit degree]
Writes studies/results/real_data_runs/lynx_hare_1900_1920/pair_envelope.json.
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from envelope_twins import witness
from order_search import Model
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

from twindex.checker import check_certificate
from twindex.ode import make_certificate_ode, parse_certificate_ode

RUN = Path(__file__).resolve().parent / 'results/real_data_runs/lynx_hare_1900_1920'
MARGIN = .003                                          # of the bound, left for the proof


def extremes(problem, start, margin=MARGIN):
    """Lowest misfit over the bound, and the two parameter vectors with extreme target."""
    model, target = Model(problem), problem.target
    start = np.array([float(v) for v in start])
    low, high = (np.array([float(ab[i]) for ab in problem.box]) for i in (0, 1))
    rhs = [compile(r.to_string(), 'rhs', 'eval') for r in problem.model.rhs]
    init = [compile(r.to_string(), 'initial', 'eval') for r in problem.model.initial]
    params, states = problem.model.params, problem.model.user_states
    times, index = np.unique(model.at, return_inverse=True)

    def misfits(x):
        env = dict(zip(params, x * start, strict=True))
        sol = solve_ivp(lambda t, u: [eval(r, {}, {**env, **dict(zip(states, u, strict=True))})
                                      for r in rhs], (0, times[-1]),
                        [eval(v, {}, env) for v in init], t_eval=times, rtol=1e-9, atol=1e-9)
        if sol.y.shape[1] < len(times):
            return np.full(len(index), 1e3)
        return (np.einsum('is,si->i', model.obs, sol.y[:, index]) - model.y) / model.b

    def slack(z):
        r = misfits(z[:-1])
        return np.r_[z[-1] - r, z[-1] + r]
    bounds = [*zip(low / start, high / start, strict=True)]
    x = np.ones(len(start))
    best = minimize(lambda z: z[-1], np.r_[x, 1.0], method='SLSQP', bounds=[*bounds, (0, 9)],
                    constraints={'type': 'ineq', 'fun': slack}, options={'maxiter': 120})
    lowest = float(np.abs(misfits(best.x[:-1])).max())
    print('smallest misfit / bound', round(lowest, 4), flush=True)
    ends = []
    for sign in (1, -1):
        x = best.x[:-1]
        for _ in range(4):
            res = minimize(lambda z, s=sign: s * z[target], x, method='SLSQP', bounds=bounds,
                           constraints={'type': 'ineq', 'fun': lambda z: np.r_[
                               1 - margin - misfits(z), 1 - margin + misfits(z)]},
                           options={'maxiter': 80, 'ftol': 1e-9})
            if np.abs(misfits(res.x)).max() < 1 - margin / 2:
                x = res.x
        ends.append([F(round(float(v) * 10 ** 9), 10 ** 9) for v in x * start])
        print('end', [round(float(v), 5) for v in ends[-1]],
              round(float(np.abs(misfits(x)).max()), 5), flush=True)
    return lowest, ends


def main():
    from twindex_ref import check_certificate as ref_check
    per_unit, degree = [int(v) for v in sys.argv[1:3]] or (16, 8)
    _, problem, seed, _ = parse_certificate_ode(json.loads((RUN / 'certificate.json').read_text()))
    model, target = Model(problem), problem.target
    _, ends = extremes(problem, seed[0][0])
    gap = abs(ends[0][target] - ends[1][target])
    cert = make_certificate_ode(problem, [(e, witness(model, e, per_unit, degree)) for e in ends],
                                gap)
    path = RUN / 'pair_envelope.json'
    path.write_text(json.dumps(cert, separators=(',', ':')) + '\n')
    for name, check in (('main', lambda c: check_certificate(c).verdict.value),
                        ('second', lambda c: ref_check(c, 2)['verdict'])):
        begin = time.time()
        print(name, check(json.loads(path.read_text())), round(time.time() - begin, 1), 's')
    print('gap', float(gap), problem.model.params[target], path.stat().st_size // 1024, 'KiB')


if __name__ == '__main__':
    main()

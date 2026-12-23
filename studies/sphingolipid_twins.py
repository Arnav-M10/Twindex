"""Twins for the sphingolipid rate k00 when the noise is proportional to the state.

The PEtab problem sets sigma = s x (state), so |h - y| <= 2 sigma means y/(1+2s) <= h <= y/(1-2s),
an exact linear interval. The model is linear in the state, so the untrusted search uses the
matrix exponential.

Run: PYTHONPATH=.:studies python studies/sphingolipid_twins.py
Writes studies/results/real_data_runs/sphingolipid_armistead_state/{data.csv,certificate.json}.
"""
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from order_search import Model
from scipy.linalg import expm
from scipy.optimize import minimize

from twindex.checker import check_certificate
from twindex.ode import ODEProblem, make_certificate_ode, parse_certificate_ode
from twindex.solver_ode import fit_witness_ode

RUNS = Path(__file__).resolve().parent / 'results/real_data_runs'
OUT = RUNS / 'sphingolipid_armistead_state'
MARGIN = .002


def problem():
    """The stored problem with each bound 2 s x (initial state) replaced by its interval."""
    raw = json.loads((RUNS / 'sphingolipid_armistead_2sigma/certificate.json').read_text())
    _, old, seeds, _ = parse_certificate_ode(raw)
    start = {name: v for name, v in zip(old.model.user_states,
                                       (F(247, 250), F(79, 200000), F(1551, 1000), F(183, 250000)),
                                       strict=True)}
    data, noise = [], []
    for i, (t, name, y) in enumerate(old.measurements):
        s2 = old.bound(i) / start[name.removesuffix('_obs')]
        lo, hi = y / (1 + s2), y / (1 - s2)
        data.append((t, name, (lo + hi) / 2))
        noise.append((hi - lo) / 2)
    new = ODEProblem(old.model, data, max(noise), old.box, old.target, noise=noise)
    return new, [[float(v) for v in th] for th, _ in seeds]


def main():
    from twindex_ref import check_certificate as ref_check
    pr, seeds = problem()
    model = Model(pr)
    low, high = (np.array([float(ab[i]) for ab in pr.box]) for i in (0, 1))
    late = model.at > 0
    u0 = np.array([.988, .000395, 1.551, .000732])

    def misfits(z):
        k00, k0, kd, k1, k2, k3, k4, k5, ah, ac = [*np.exp(z[:8]), *z[8:]]
        a = np.zeros((5, 5))
        a[0, :4] = -k1 - kd, k2, 0, k0
        a[1, :3] = k1, -k3 * (1 - ah) - k2, k4
        a[2, 1:3] = k3 * (1 - ah), -k5 - k4
        a[3, 3], a[3, 4] = -k0, k00 * (1 + ac)
        u = (expm(2 * a) @ np.r_[u0, 1])[:4]
        return ((model.obs @ u - model.y) / model.b)[late]
    first = np.abs((model.obs @ u0 - model.y) / model.b)[~late].max()
    bounds = [*zip(np.log(low[:8]), np.log(high[:8]), strict=True),
              *zip(low[8:], high[8:], strict=True)]
    rng, best = np.random.default_rng(2), {}
    lowest = np.inf
    for trial in range(60):
        z = np.array(seeds[trial % 2])
        z[:8] = np.log(z[:8])
        z += rng.normal(size=10) * np.r_[np.ones(8), .1, .2] * (trial > 1)
        z = np.clip(z, *np.array(bounds).T)
        r = minimize(lambda q: q[-1], np.r_[z, 2.], method='SLSQP', bounds=[*bounds, (0, 99)],
                     constraints={'type': 'ineq', 'fun': lambda q: np.r_[
                         q[-1] - misfits(q[:-1]), q[-1] + misfits(q[:-1])]},
                     options={'maxiter': 300})
        worst = np.abs(misfits(r.x[:-1])).max()
        lowest = min(lowest, worst)
        if worst > 1 - MARGIN:
            continue
        for sign in (1, -1):
            q = minimize(lambda z, s=sign: s * z[0], r.x[:-1], method='SLSQP', bounds=bounds,
                         constraints={'type': 'ineq', 'fun': lambda z: np.r_[
                             1 - MARGIN - misfits(z), 1 - MARGIN + misfits(z)]},
                         options={'maxiter': 400})
            if np.abs(misfits(q.x)).max() < 1 - MARGIN / 2 and (
                    sign not in best or sign * q.x[0] < sign * best[sign][0]):
                best[sign] = q.x
    print('smallest misfit', max(lowest, first), 'at t = 0', first)
    ends = []
    for sign in (1, -1):
        th = [*np.exp(best[sign][:8]), *best[sign][8:]]
        ends.append([min(max(F(round(float(v) * 10 ** 12), 10 ** 12), lo), hi)
                     for v, (lo, hi) in zip(th, pr.box, strict=True)])
        print([round(float(v), 6) for v in ends[-1]], np.abs(misfits(best[sign])).max())
    gap = abs(ends[0][0] - ends[1][0])
    begin = time.time()
    pair = []
    for e in ends:
        cand, rep = fit_witness_ode(pr, e, segments=64, degree=26)
        print(rep.verdict.value, rep.reasons[:1], round(time.time() - begin, 1), 's', flush=True)
        pair.append((e, cand))
    cert = make_certificate_ode(pr, pair, gap)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'certificate.json').write_text(json.dumps(cert, separators=(',', ':')) + '\n')
    lines = ['t,observable,y,noise'] + [f'{t},{n},{y},{pr.bound(i)}'
                                        for i, (t, n, y) in enumerate(pr.measurements)]
    (OUT / 'data.csv').write_text('\n'.join(lines) + '\n')
    print('built', round(time.time() - begin, 1), 's',
          [len(w['breaks']) - 1 for w in cert['witnesses']])
    raw = json.loads((OUT / 'certificate.json').read_text())
    for name, check in (('main', lambda c: check_certificate(c).verdict.value),
                        ('second', lambda c: ref_check(c, 64)['verdict'])):
        begin = time.time()
        print(name, check(raw), round(time.time() - begin, 1), 's', flush=True)


if __name__ == '__main__':
    main()

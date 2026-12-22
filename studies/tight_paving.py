"""Pavings for the published-data problems, searched with data tested on validated prefixes.

bod:           BOD at +-3.2 mg/L, target theta2.
hiv:           HIV-1 at +-0.2 log10: is any parameter feasible at all?
theophylline:  +-1 mg/L, target ka, three parameters.

The search (floating point, untrusted) samples each box's trajectories to see whether one
datum excludes the whole box, proposes one candidate per box, and lets the exact checker
decide. A box whose target range lies inside the range already known to be feasible is not
refined. Run: PYTHONPATH=. python studies/tight_paving.py bod|hiv|theophylline [max_leaves]
Writes studies/results/real_data_runs/<case>/paving_tight.json.gz and a .json summary.
"""
import gzip
import heapq
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs'


def rat(x, digits=9):
    return Fraction(round(x * 10 ** digits), 10 ** digits)


def bod(th, t):
    return (th[0] * -np.expm1(-th[1] * t),)


def theophylline(th, t):
    ka, ke, g = th
    d = ka - ke
    # g ka e^{-ke t} (1 - e^{-(ka-ke) t}) / (ka - ke), stable through ka = ke
    frac = t if abs(d) < 1e-9 else -np.expm1(-d * t) / d
    return g * np.exp(-ka * t), g * ka * np.exp(-ke * t) * frac


def pave(problem, solution, observed, weights, known, budget, step, degree=6, slack=400):
    from twindex.ode import ODECandidate
    from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
    from twindex.poly import Poly
    ts = np.array([float(t) for t, _, _ in problem.measurements])
    y = np.array([float(v) for _, _, v in problem.measurements])
    b = np.array([float(problem.bound(i)) for i in range(len(ts))])
    horizon, target, nodes = problem.horizon, problem.target, (
        1 - np.cos(np.linspace(0, np.pi, 9))) / 2

    def candidate(theta, t, w):
        n = max(1, math.ceil(float(t) / step(theta)))
        breaks, pieces = [Fraction(t) * j / n for j in range(n + 1)], []
        for j in range(n):
            tt = float(breaks[j]) + nodes * float(t) / n
            pieces.append(tuple(Poly([rat(c) for c in np.polynomial.polynomial.polyfit(
                nodes, v, degree)]) for v in solution(theta, tt)))
        if breaks[-1] < horizon:
            pieces.append(tuple(Poly.const(p(1)) for p in pieces[-1]))
            breaks.append(horizon)
        return ODECandidate(breaks, pieces, Fraction(1000), w)   # linear in the state

    def exclude(box):
        fl = [[float(v) for v in ab] for ab in box]
        corners = [solution(th, ts)[observed] for th in itertools.product(*fl)]
        mid = [sum(ab) / 2 for ab in fl]
        centre = solution(mid, ts)[observed]
        low, high = np.min(corners, 0), np.max(corners, 0)
        margin = np.maximum(low - y, y - high) - b
        ranked = [i for i in np.argsort(-margin / b) if margin[i] > 0][:3]
        for i in ranked:
            for w in weights:
                cand = candidate(mid, problem.measurements[i][0], w)
                if check_box_ode(problem, box, cand).verdict.value == 'VALID':
                    return cand, 0
        return None, float(np.max(np.abs(centre - y) / b))

    tree = {'status': 'unresolved'}
    heap, tick, cands, leaves, kept = [(0.0, 0, tree, tuple(problem.box))], 1, [], 1, []
    full = [float(hi - lo) for lo, hi in problem.box]
    while heap:
        _, _, node, box = heapq.heappop(heap)
        lo, hi = map(float, box[target])
        if known and known[0] <= lo and hi <= known[1]:
            kept.append(box[target])
            continue
        cand, _ = exclude(box) if len(cands) < 10000 else (None, 0)
        if cand is not None:
            node.update(status='outside', candidate=len(cands))
            cands.append(cand)
            continue
        if leaves >= budget or (known and hi - lo < (known[1] - known[0]) / slack):
            kept.append(box[target])
            continue
        # Split the axis whose range moves the predicted data most, in bounds.
        fl = [[float(v) for v in ab] for ab in box]
        mid = [sum(ab) / 2 for ab in fl]
        spread = []
        for j, ab in enumerate(fl):
            ends = [solution([*mid[:j], v, *mid[j + 1:]], ts)[observed] for v in ab]
            spread.append(np.max(np.abs(ends[1] - ends[0]) / b) + 1e-3 * (ab[1] - ab[0]) / full[j])
        axis = int(np.argmax(spread))
        at = sum(box[axis]) / 2
        children = [{'status': 'unresolved'}, {'status': 'unresolved'}]
        node.clear()
        node.update(split=axis, at=str(at), children=children)
        for c, side in zip(children, ((box[axis][0], at), (at, box[axis][1])), strict=True):
            sub = tuple(side if j == axis else box[j] for j in range(len(box)))
            # Farthest from the known feasible range first: that is what bounds the hull.
            far = (max(known[0] - float(sub[target][0]), float(sub[target][1]) - known[1], 0)
                   if known else 0)
            heapq.heappush(heap, (-far, tick, c, sub))
            tick += 1
        leaves += 1
    upper = max(v for _, v in kept) - min(v for v, _ in kept) if kept else Fraction(0)
    return make_certificate_bounds_ode(problem, cands, tree, upper), leaves, len(kept)


def hiv_problem():
    """HIV-1 with every log10 interval +-0.2, rounded outward as the PEtab importer does."""
    from twindex.ode import ODEProblem, parse_certificate_ode
    from twindex.petab import _power
    cert = json.loads((RUNS / 'hiv_perelson/c/certificate.json').read_text())
    _, pr, _, _ = parse_certificate_ode(cert)
    down35, down, up = (_power(10, -Fraction(35, 100), up=False),
                        _power(10, -Fraction(2, 10), up=False),
                        _power(10, Fraction(2, 10), up=True))
    meas, noise = [], []
    for i, (t, name, y) in enumerate(pr.measurements):
        raw = (y - pr.bound(i)) / down35
        meas.append((t, name, raw * (down + up) / 2))
        noise.append(raw * (up - down) / 2)
    return ODEProblem(pr.model, meas, max(noise), pr.box, pr.target, noise=noise)


def main(case, budget):
    from twindex.checker import check_certificate
    from twindex.ode import ODECandidate, parse_certificate_ode
    from twindex.ode_bounds import make_certificate_bounds_ode
    from twindex.poly import Poly
    from twindex_ref import check_certificate as ref_check
    folder = {'bod': 'bod_eps32', 'hiv': 'hiv_perelson', 'theophylline': 'theophylline'}[case]
    start = time.time()
    if case == 'hiv':
        problem = hiv_problem()
        # The initial state is fixed, and the datum at t = 0 already misses it.
        zeros = [Poly.const(0)] * len(problem.model.params)
        point = [p.compose(zeros)(0) for p in problem.model.initial]
        cand = ODECandidate((Fraction(0), problem.horizon),
                            (tuple(Poly.const(v) for v in point),), Fraction(1))
        cert, leaves, kept = make_certificate_bounds_ode(
            problem, [cand], {'status': 'outside', 'candidate': 0}, 0), 1, 0
    else:
        cert0 = json.loads((RUNS / folder / 'certificate.json').read_text())
        _, problem, wit, _ = parse_certificate_ode(cert0)
        ends = sorted(float(w[0][problem.target]) for w in wit)
        if case == 'bod':
            cert, leaves, kept = pave(problem, bod, 0, [None], ends, budget,
                                      lambda th: min(1, 1.5 / th[1]))
        else:
            ws = [(Fraction(1), Fraction(k)) for k in (1, 2, 4)]
            cert, leaves, kept = pave(problem, theophylline, 1, ws, ends, budget,
                                      lambda th: min(2, 1.5 / max(th[:2])), slack=40)
    search = time.time() - start
    raw = json.dumps(cert, separators=(',', ':')).encode()
    path = RUNS / folder / 'paving_tight.json.gz'
    path.write_bytes(gzip.compress(raw, 9, mtime=0))
    start = time.time()
    rep = check_certificate(json.loads(raw))
    main_s, start = time.time() - start, time.time()
    second = ref_check(json.loads(raw), 4)
    hull = rep.details.get('hull')
    row = {'case': case, 'leaves': leaves, 'unresolved': kept, 'main': rep.verdict.value,
           'main_seconds': round(main_s, 2), 'second': second['verdict'],
           'second_seconds': round(time.time() - start, 2), 'empty': rep.details.get('empty'),
           'hull': hull, 'hull_float': [float(Fraction(v)) for v in hull] if hull else None,
           'search_seconds': round(search, 1), 'gzip_kib': round(path.stat().st_size / 1024)}
    (RUNS / folder / 'paving_tight_result.json').write_text(json.dumps(row, indent=1) + '\n')
    print(json.dumps(row), rep.reasons, flush=True)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4000)

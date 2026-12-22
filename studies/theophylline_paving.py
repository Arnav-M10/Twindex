"""Pavings for a three-parameter model: theophylline within +-b mg/L.

Encloses the feasible absorption rates k_a with candidates affine in (k_a, k_e, G_0): the
solution at the centre of a leaf and its three parameter sensitivities. The range
lo..hi of k_a is kept; without it the paving tries to prove the feasible set empty.

Run: PYTHONPATH=. python studies/theophylline_paving.py b workers [lo hi]
Writes real_data_runs/theophylline/paving_affine_b<b>.json.gz and prints both checkers' verdicts.
"""
import gzip
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import (
    AffineCandidate,
    _candidate_dict,
    check_box_ode,
    make_certificate_bounds_ode,
)
from twindex.poly import Poly

OUT = Path(__file__).resolve().parent / 'results/real_data_runs/theophylline'
PAIR = json.loads((OUT / 'certificate.json').read_text())
RAW = PAIR['problem']
BOX = tuple(tuple(Fraction(v) for v in ab) for ab in RAW['box'])
ROWS = [(Fraction(t), n, Fraction(y)) for t, n, y in RAW['measurements']]
T = np.array([float(t) for t, _, _ in ROWS])
Y = np.array([float(y) for _, _, y in ROWS])
CAP = 30000
BOUND = Fraction(sys.argv[1])               # also read by the worker processes
WEIGHTS = [Fraction(1, 50), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(1)]


def problem():
    m = RAW['model']
    model = ODEModel(m['states'], m['params'], m['rhs'], m['initial'], m['observables'])
    return ODEProblem(model, ROWS, BOUND, BOX, 0)


def variational(_, u, ka, ke):
    g, c = u[:2]
    dg, dc = u[2:5], u[5:]
    return np.r_[-ka * g, ka * g - ke * c, -ka * dg - [g, 0, 0], ka * dg - ke * dc + [g, -c, 0]]


def trajectory(centre):
    ka, ke, dose = centre
    return solve_ivp(variational, (0, T[-1]), np.r_[dose, 0, 0, 0, 1, 0, 0, 0], args=(ka, ke),
                     rtol=1e-10, atol=1e-12, dense_output=True, method='DOP853').sol


def mesh(ka, ke, end, fine):
    """Breaks (multiples of 1/64) graded with the fast transient, then with elimination."""
    out = [Fraction(0)]
    while out[-1] < end:
        t = float(out[-1])
        step = min(.6 / ka + .5 * t, .8 / ke, 3.) / fine
        out.append(min(end, out[-1] + Fraction(max(1, round(step * 64)), 64)))
    return out


def predict(sol, breaks, centre, half, w):
    """Floating-point preview of the tube: the bound on |C - p_C| at the last break."""
    (ka, ke, _), (hka, hke, _) = centre, half
    a = np.array([float(x) for x in breaks])
    grid = a[:-1, None] + np.diff(a)[:, None] * np.linspace(0, 1, 5)
    u = np.abs(sol(grid.ravel())).reshape(8, *grid.shape)
    dg = np.tensordot(half, u[2:5], 1).max(1)
    dc = np.tensordot(half, u[5:], 1).max(1)
    rho = np.maximum(hka * dg / w, hka * dg + hke * dc) + 2e-5
    mu = max(-(ka - hka), -(ke - hke) + (ka + hka) * w)
    e = 0.
    for r, h in zip(rho, np.diff(a), strict=True):
        if mu * h >= .9:
            return math.inf
        e = e / (1 - mu * h) + r * h / (1 - max(mu, 0) * h)
    return e


def candidate(sol, breaks, w, degree, unit):
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 4))) / 2
    base, slopes = [], ([], [], [])
    for lo, hi in zip(breaks, breaks[1:], strict=False):
        fit = np.polynomial.polynomial.polyfit(
            nodes, sol(float(lo) + nodes * float(hi - lo)).T, degree)
        p = [Poly([Fraction(round(x * unit), unit) for x in fit[:, i]]) for i in range(8)]
        base.append((p[0], p[1]))
        for j in range(3):
            slopes[j].append((p[2 + j], p[5 + j]))
    breaks = list(breaks)
    if breaks[-1] < ROWS[-1][0]:                   # never used: the leaf is excluded before
        breaks.append(ROWS[-1][0])
        base.append(tuple(Poly.const(q(1)) for q in base[-1]))
        for q in slopes:
            q.append((Poly(), Poly()))
    return AffineCandidate(ODECandidate(breaks, base, Fraction(100), (w, Fraction(1))),
                           tuple(map(tuple, slopes)))


def settle(box):
    pr = problem()
    lo, hi = np.array([[float(v) for v in ab] for ab in box]).T
    centre, half = (lo + hi) / 2, (hi - lo) / 2
    sol = trajectory(centre)
    at = sol(T)
    moves = np.abs(at[5:]) * half[:, None]
    miss = np.abs(at[1] - Y)
    gap = miss - moves.sum(0) - float(BOUND)
    best = None
    for i in np.flatnonzero(gap > 0):
        for fine in (1, 2, 4):
            breaks = mesh(centre[0], centre[1], ROWS[i][0], fine)
            if best is not None and len(breaks) >= len(best[1]):
                break
            for w in WEIGHTS:
                if predict(sol, breaks, centre, half, float(w)) < .95 * gap[i]:
                    best = i, breaks, w
                    break
            if best is not None and best[1] is breaks:
                break
    if best is not None:
        for degree, unit in ((6, 2 ** 24), (10, 2 ** 36)):
            cand = candidate(sol, best[1], best[2], degree, unit)
            if check_box_ode(pr, box, cand, 2).verdict.value == 'VALID':
                return _candidate_dict(cand), 0
        return 'missed', int((moves.max(1)).argmax())
    wide = miss > float(BOUND)
    return None, int((moves[:, wide] if wide.any() else moves).max(1).argmax())


def main():
    from twindex_ref import check_certificate as ref_check
    workers = int(sys.argv[2])
    keep = tuple(Fraction(v) for v in sys.argv[3:5])
    start, tree = time.time(), {'status': 'unresolved'}
    level, cands, kept, missed = [(tree, BOX)], [], [], 0
    with ProcessPoolExecutor(workers) as pool:
        while level:
            todo = []
            for node, box in level:
                inside = keep and keep[0] <= box[0][0] and box[0][1] <= keep[1]
                (kept if inside or len(cands) + len(level) > CAP else todo).append((node, box))
            results = list(pool.map(settle, [box for _, box in todo], chunksize=8))
            level = []
            for (node, box), (cand, axis) in zip(todo, results, strict=True):
                missed += cand == 'missed'
                if isinstance(cand, dict):
                    node.update(status='outside', candidate=len(cands))
                    cands.append(cand)
                    continue
                at = sum(box[axis]) / 2
                for edge in keep:
                    if box[0][0] < edge < box[0][1]:
                        axis, at = 0, edge
                kids = [{'status': 'unresolved'}, {'status': 'unresolved'}]
                node.clear()
                node.update(split=axis, at=str(at), children=kids)
                for kid, side in zip(kids, ((box[axis][0], at), (at, box[axis][1])), strict=True):
                    level.append((kid, tuple(side if j == axis else box[j] for j in range(3))))
            print(len(level), 'open;', len(cands), 'excluded;', missed, 'missed;',
                  round(time.time() - start), 's', flush=True)
    upper = max(b[0][1] for _, b in kept) - min(b[0][0] for _, b in kept) if kept else 0
    cert = {**make_certificate_bounds_ode(problem(), [], tree, upper), 'candidates': cands}
    raw = json.dumps(cert, separators=(',', ':')).encode()
    path = OUT / f'paving_affine_b{sys.argv[1]}.json.gz'
    path.write_bytes(gzip.compress(raw, 9, mtime=0))
    print(len(cands), 'excluded', len(kept), 'kept', path.stat().st_size // 1024, 'KiB',
          flush=True)
    start = time.time()
    rep = check_certificate(json.loads(raw))
    print(rep.verdict.value, rep.details.get('empty'), rep.details.get('hull'),
          round(time.time() - start, 1), 's', flush=True)
    for cells in (8, 32):
        start = time.time()
        verdict = ref_check(json.loads(raw), cells)['verdict']
        print(verdict, cells, 'cells', round(time.time() - start, 1), 's', flush=True)
        if verdict != 'INCONCLUSIVE':
            break


if __name__ == '__main__':
    main()

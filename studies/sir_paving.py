"""Two-sided certificates for a coupled nonlinear model: SIR and the 1978 school influenza data.

S' = -beta S I, I' = beta S I - gamma I in fractions of 763 pupils, (S, I)(0) = (760, 3)/763,
(beta, gamma) in [1, 4] x [1/10, 1]; data: pupils confined to bed on days 1 to 13, within
+-b pupils. Leaves use candidates affine in the parameters (AffineCandidate): the solution at
the centre of the leaf and its two parameter sensitivities.

Run: PYTHONPATH=. python studies/sir_paving.py b [workers]
Writes studies/results/real_data_runs/flu_sir/b<b>.json.gz and prints both checkers' verdicts.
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

OUT = Path(__file__).resolve().parent / 'results/real_data_runs/flu_sir'
PUPILS = 763
# 23 January to 4 February 1978, influenza_england_1978_school in the R package outbreaks 1.9.0;
# 3 pupils were in bed on day 0.
DATA = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
BOX = ((Fraction(1), Fraction(4)), (Fraction(1, 10), Fraction(1)))
MODEL = ODEModel(['S', 'I'], ['beta', 'gamma'], ['-beta*S*I', 'beta*S*I - gamma*I'],
                 ['760/763', '3/763'], {'I': 'I'})


def problem(b, target=0):
    return ODEProblem(MODEL, [(Fraction(t + 1), 'I', Fraction(v, PUPILS))
                              for t, v in enumerate(DATA)], Fraction(b) / PUPILS, BOX, target)


def variational(_, u, b, g):
    s, i = u[:2]
    jac = np.array([[-b * i, -b * s], [b * i, b * s - g]])
    force = np.array([[-s * i, 0], [s * i, -i]])
    return np.r_[-b * s * i, b * s * i - g * i, (jac @ u[2:].reshape(2, 2) + force).ravel()]


def trajectory(centre, end=13):
    return solve_ivp(variational, (0, end), np.r_[760 / 763, 3 / 763, 0, 0, 0, 0], args=centre,
                     rtol=1e-10, atol=1e-12, dense_output=True, method='DOP853').sol


def candidate(sol, days, per_day, delta, scales, degree, unit):
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 4))) / 2
    base, slopes = [], ([], [])
    for j in range(days * per_day):
        fit = np.polynomial.polynomial.polyfit(nodes, sol((j + nodes) / per_day).T, degree)
        p = [Poly([Fraction(round(x * unit), unit) for x in fit[:, i]]) for i in range(6)]
        base.append((p[0], p[1]))
        slopes[0].append((p[2], p[4]))
        slopes[1].append((p[3], p[5]))
    breaks = [Fraction(j, per_day) for j in range(days * per_day + 1)]
    if days < 13:                                  # never used: the leaf is excluded before
        zero = (Poly(), Poly())
        breaks.append(Fraction(13))
        base.append((Poly.const(base[-1][0](1)), Poly.const(base[-1][1](1))))
        for q in slopes:
            q.append(zero)
    return AffineCandidate(ODECandidate(breaks, base, delta, scales), tuple(map(tuple, slopes)))


def predict(sol, centre, half, per_day, weight, delta):
    """Floating-point preview of the tube: error of I in pupils on days 1, 2, ... it reaches."""
    h, sub = 1 / per_day, 4
    v = np.abs(sol(np.arange(13 * per_day * sub + 1) / (per_day * sub)))
    s, i, moves = v[0], v[1], (v[2:].reshape(2, 2, -1) * np.array(half)[None, :, None]).sum(1)
    (b, g), (db, dg) = centre, half
    ds, di = moves
    top = b + db
    second = db * (s * di + i * ds) + top * ds * di
    rho = np.maximum(second, (second + dg * di) / weight)
    s1, i0, i1 = s + ds + delta, i - di - weight * delta, i + di + weight * delta
    mu = np.maximum(-(b - db) * i0 + top * s1 * weight, top * s1 - g + dg + top * i1 / weight)
    seg = np.arange(13 * per_day)[:, None] * sub + np.arange(sub + 1)
    e, out = 0.0, []
    for k, (r, m) in enumerate(zip(rho[seg].max(1), mu[seg].max(1), strict=True)):
        r += 2e-6
        den = 1 - max(m, 0) * h
        if den <= 0 or e + r * h >= .97 * delta * den:
            break
        e = e / (1 - m * h) + r * h / den
        if (k + 1) % per_day == 0:
            out.append(e * weight * PUPILS)
    return np.array(out)


def settle(args):
    """Try to exclude one box. Returns (candidate or None, axis to split)."""
    b, box = args
    pr = problem(b)
    centre = [float(lo + hi) / 2 for lo, hi in box]
    half = [float(hi - lo) / 2 for lo, hi in box]
    sol = trajectory(centre)
    at = sol(np.arange(1, 14))
    moves = np.abs(at[[4, 5]] * np.array(half)[:, None])
    gap = PUPILS * (np.abs(at[1] - np.array(DATA) / PUPILS) - moves.sum(0)) - float(b)
    clear = np.abs(at[1] * PUPILS - DATA) > 1.5 * float(b)
    last = np.argmax(clear) if clear.any() else 12
    axis = int(np.argmax(moves[:, :last + 1].max(1)))
    best = None
    for per_day in (max(4, math.ceil(3 * centre[0])), max(8, math.ceil(6 * centre[0]))):
        for weight in (.3, .5, .75, 1.1):
            for delta in (.003, .01, .03, .06, .12):
                error = predict(sol, centre, half, per_day, weight, delta)
                wins = np.flatnonzero(gap[:len(error)] > 1.05 * error + .02)
                if len(wins) and (best is None or (wins[0] + 1) * per_day < best[0]):
                    best = ((wins[0] + 1) * per_day, int(wins[0]) + 1, per_day, weight, delta)
    if best is not None:
        _, days, per_day, weight, delta = best
        for degree, unit in ((5, 2 ** 24), (8, 2 ** 36)):
            cand = candidate(sol, days, per_day, Fraction(delta).limit_denominator(1000),
                             (Fraction(1), Fraction(weight).limit_denominator(100)), degree, unit)
            if check_box_ode(pr, box, cand, 2).verdict.value == 'VALID':
                return _candidate_dict(cand), axis
        return 'missed', axis
    return None, axis


def main():
    from twindex_ref import check_certificate as ref_check
    b, workers = Fraction(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 5
    # Certified twins (sir_pairs.py), if any, give the range to keep, widened by a tenth.
    pair = OUT / f'b{sys.argv[1]}/pair/certificate.json'
    keep = None
    if pair.exists():
        ends = sorted(Fraction(w['theta'][0]) for w in json.loads(pair.read_text())['witnesses'])
        if len(ends) == 2:
            pad = (ends[1] - ends[0]) / 10
            keep = [Fraction(math.floor((ends[0] - pad) * 10 ** 5), 10 ** 5),
                    Fraction(math.ceil((ends[1] + pad) * 10 ** 5), 10 ** 5)]
    print('twins', [float(v) for v in ends] if keep else None, flush=True)
    start, tree = time.time(), {'status': 'unresolved'}
    level, cands, kept, leaves, missed = [(tree, BOX)], [], [], 0, 0
    with ProcessPoolExecutor(workers) as pool:
        while level:
            todo = []
            for node, box in level:
                if (keep and keep[0] <= box[0][0] and box[0][1] <= keep[1]) or (
                        leaves + len(level) > 20000):
                    kept.append(box)
                else:
                    todo.append((node, box))
            results = pool.map(settle, [(b, box) for _, box in todo], chunksize=4)
            level = []
            for (node, box), (cand, axis) in zip(todo, results, strict=True):
                missed += cand == 'missed'
                if isinstance(cand, dict):
                    node.update(status='outside', candidate=len(cands))
                    cands.append(cand)
                    leaves += 1
                    continue
                mid = sum(box[axis]) / 2
                for edge in keep or ():        # first cut exactly at the range to keep
                    if box[0][0] < edge < box[0][1]:
                        axis, mid = 0, edge
                kids = [{'status': 'unresolved'}, {'status': 'unresolved'}]
                node.clear()
                node.update(split=axis, at=str(mid), children=kids)
                for kid, side in zip(kids, ((box[axis][0], mid), (mid, box[axis][1])),
                                     strict=True):
                    level.append((kid, tuple(side if j == axis else box[j] for j in (0, 1))))
            print(len(level), 'open;', leaves, 'excluded;', missed, 'missed', flush=True)
    upper = max(h for (_, h), _ in kept) - min(lo for (lo, _), _ in kept) if kept else 0
    cert = make_certificate_bounds_ode(problem(b), [], tree, upper)
    raw = json.dumps({**cert, 'candidates': cands}, separators=(',', ':')).encode()
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f'b{sys.argv[1].replace("/", "_")}.json.gz'
    path.write_bytes(gzip.compress(raw, 9, mtime=0))
    print('search', round(time.time() - start), 's', len(cands), 'excluded', len(kept), 'kept',
          path.stat().st_size // 1024, 'KiB', flush=True)
    start = time.time()
    rep = check_certificate(json.loads(raw))
    print(rep.verdict.value, rep.details.get('empty'), rep.details.get('hull'),
          round(time.time() - start, 1), 's', flush=True)
    start = time.time()
    print(ref_check(json.loads(raw), 4)['verdict'], round(time.time() - start, 1), 's')


if __name__ == '__main__':
    main()

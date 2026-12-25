"""Gompertz tumour growth on all 20 animals of the Lewis lung data (examples/real_data/gompertz).

Model and initial volume as in the source (Benzekry et al. 2014, eq. 4):
V' = a exp(-beta t) V, V(0) = 1 mm^3. The size of the error comes from the source's repeated
caliper readings (eq. 22 and Fig. 1): 0.21 max(V, 83)^0.84 is the standard deviation of
y1 - (y1 + y2)/2, one reading minus the mean of two. If the two errors are independent, that
is the standard deviation of one reading divided by sqrt(2), so one reading has
SIGMA max(V, 83)^0.84 with SIGMA = 0.21 sqrt(2) = 0.297. b_i is that value at the measured
volume times the two-sided normal quantile at which all n points of an animal lie within
their bounds with probability 95% (Sidak), rounded up to 0.01 mm^3.
(Results before December 2026 used 0.21 itself, which is too small by sqrt(2).)

pairs:   the ordinary `twindex ode` workflow on the model as written.
pavings: on x = ln V, which solves x' = a - beta x, x(0) = 0 (both forms have the solution
         x = a (1 - exp(-beta t)) / beta), with the same parameters. Each data interval
         [y - b, y + b] becomes [ln(y - b), ln(y + b)] rounded OUTWARD (a nonpositive lower
         end becomes ln V >= -20, implied by the model since x >= 0), so an excluded box is
         excluded for the original problem.

Run: PYTHONPATH=. python studies/gompertz.py pairs|pave [animal ...]
"""
import csv
import gzip
import json
import math
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'examples/real_data/gompertz'
OUT = ROOT / 'studies/results/real_data_runs/gompertz'
SIGMA = 0.297


def animals():
    rows = {}
    with open(DATA / 'LLC_sc_CCSB.csv') as f:
        for r in csv.DictReader(f):
            rows.setdefault(int(r['ID']), []).append((r['Time'], r['Vol']))
    return rows


def bounds(rows):
    z = NormalDist().inv_cdf((1 + 0.95 ** (1 / len(rows))) / 2)
    return [Fraction(math.ceil(100 * z * SIGMA * max(float(v), 83.0) ** 0.84), 100)
            for _, v in rows]


def misfit(rows, a, beta):
    """max |V - y| / b in floating point."""
    return max(abs(math.exp(min(50, a / beta * -math.expm1(-beta * float(t)))) - float(v))
               / float(b) for (t, v), b in zip(rows, bounds(rows), strict=True))


def pairs(k, rows):
    out = OUT / f'animal_{k}'
    out.mkdir(parents=True, exist_ok=True)
    data = out / 'data.csv'
    data.write_text('t,observable,y,noise\n' + ''.join(
        f'{t},V,{v},{b}\n' for (t, v), b in zip(rows, bounds(rows), strict=True)))
    start = time.time()
    proc = subprocess.run([sys.executable, '-m', 'twindex.cli', 'ode', str(DATA / 'model.json'),
                           str(data), '--target', 'beta', '--output', str(out / 'pair')],
                          capture_output=True, text=True, cwd=ROOT,
                          env={'PYTHONPATH': str(ROOT), 'PATH': ''})
    print(k, proc.returncode, round(time.time() - start, 1), proc.stdout.strip()[-300:],
          proc.stderr[-300:], flush=True)


def log_problem(rows):
    """The exact outward problem in x = ln V."""
    from twindex.ode import ODEModel, ODEProblem
    model = ODEModel(['x'], ['a', 'beta'], ['a - beta*x'], ['0'], {'x': 'x'})
    scale, meas, noise = 10 ** 9, [], []
    for (t, v), b in zip(rows, bounds(rows), strict=True):
        lo, hi = Fraction(v) - b, Fraction(v) + b
        # one unit of 1e-9 outward is far more than the error of math.log
        lower = (Fraction(math.floor(math.log(lo) * scale) - 1, scale) if lo > 0
                 else Fraction(-20))
        upper = Fraction(math.ceil(math.log(hi) * scale) + 1, scale)
        meas.append((Fraction(t), 'x', (lower + upper) / 2))
        noise.append((upper - lower) / 2)
    box = json.loads((DATA / 'model.json').read_text())['prior']
    box = [tuple(Fraction(v) for v in box[p]) for p in ('a', 'beta')]
    return ODEProblem(model, meas, max(noise), box, 1, noise=noise)


def pave(k, rows, budget=4000):
    import numpy as np

    from twindex.checker import check_certificate
    from twindex.ode import ODECandidate
    from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
    from twindex.poly import Poly
    from twindex_ref import check_certificate as ref_check
    problem = log_problem(rows)
    ts = np.array([float(t) for t, _, _ in problem.measurements])
    mid = np.array([float(y) for _, _, y in problem.measurements])
    half = np.array([float(problem.bound(i)) for i in range(len(ts))])
    horizon = problem.horizon

    def x(a, b, t):
        return a / b * -np.expm1(-b * t)

    # Floating-point feasible range of beta: only steers the search.
    A, K = np.meshgrid(np.linspace(.1, 3, 5801), np.geomspace(.001, 1, 3000))
    ok = np.ones_like(A, bool)
    for t, m, h in zip(ts, mid, half, strict=True):
        ok &= np.abs(x(A, K, t) - m) <= h
    seen = (K[ok].min(), K[ok].max()) if ok.any() else None

    def propose(box):
        """A candidate predicted to exclude the box, or None (floating point)."""
        (a0, a1), (b0, b1) = [[float(v) for v in ab] for ab in box]
        low, high = x(a0, b1, ts), x(a1, b0, ts)
        out = np.flatnonzero((low > mid + half) | (high < mid - half))
        if not len(out):
            return None
        ac, bc, ha, hb = (a0 + a1) / 2, (b0 + b1) / 2, (a1 - a0) / 2, (b1 - b0) / 2
        gap = np.abs(x(ac, bc, ts) - mid) - half
        for i in out[np.argsort(-gap[out])][:3]:
            n = max(1, math.ceil(ts[i] / 2))
            h, e = ts[i] / n, 0.0
            for j in range(n):              # defect ha + hb |x|, log-norm -b0
                rho = ha + hb * x(ac, bc, (j + 1) * h) + 1e-6
                e = e / (1 + b0 * h) + rho * h
            if e < .98 * gap[i]:
                return candidate(ac, bc, problem.measurements[i][0], n)
        return None

    def candidate(a, b, t, n):
        """Piecewise polynomials up to t, then constant: later data are not needed."""
        breaks, pieces = [Fraction(t) * j / n for j in range(n + 1)], []
        s = (1 - np.cos(np.linspace(0, np.pi, 9))) / 2
        for j in range(n):
            tt = float(breaks[j]) + s * float(t) / n
            fit = np.polynomial.polynomial.polyfit(s, x(a, b, tt), 4)
            pieces.append((Poly([Fraction(round(c * 10 ** 9), 10 ** 9) for c in fit]),))
        if breaks[-1] < horizon:
            pieces.append(tuple(Poly.const(p(1)) for p in pieces[-1]))
            breaks.append(horizon)
        # Linear in x: the log-norm does not depend on the radius, so a wide tube is free.
        return ODECandidate(breaks, pieces, Fraction(1000))

    start = time.time()
    tree = {'status': 'unresolved'}
    queue, cands, leaves, kept = [(tree, tuple(problem.box))], [], 1, []
    while queue:
        node, box = queue.pop(0)
        cand = propose(box)
        if cand is not None and check_box_ode(problem, box, cand).verdict.value == 'VALID':
            node.update(status='outside', candidate=len(cands))
            cands.append(cand)
            continue
        (a0, a1), (b0, b1) = box
        inside = seen and seen[0] <= b0 and b1 <= seen[1]
        if inside or leaves >= budget or (seen and b1 - b0 < (seen[1] - seen[0]) / 400):
            kept.append(box[1])
            continue
        # Split the side that contributes more to the spread of x at the last datum.
        T, ac, bc = ts[-1], float(a0 + a1) / 2, float(b0 + b1) / 2
        by_a = float(a1 - a0) * x(1, bc, T)
        by_b = ac * (x(1, float(b0), T) - x(1, float(b1), T))
        axis = 0 if by_a >= by_b else 1
        at = sum(box[axis]) / 2
        sides = [(box[axis][0], at), (at, box[axis][1])]
        children = [{'status': 'unresolved'}, {'status': 'unresolved'}]
        node.clear()
        node.update(split=axis, at=str(at), children=children)
        queue += [(c, tuple(s if j == axis else box[j] for j in (0, 1)))
                  for c, s in zip(children, sides, strict=True)]
        leaves += 1
    upper = max(b for _, b in kept) - min(a for a, _ in kept) if kept else Fraction(0)
    cert = make_certificate_bounds_ode(problem, cands, tree, upper)
    search = time.time() - start
    raw = json.dumps(cert, separators=(',', ':')).encode()
    out = OUT / f'animal_{k}'
    out.mkdir(parents=True, exist_ok=True)
    (out / 'paving.json.gz').write_bytes(gzip.compress(raw, 9, mtime=0))
    start = time.time()
    report = check_certificate(json.loads(raw))
    main_s, start = time.time() - start, time.time()
    second = ref_check(json.loads(raw), 4)
    row = {'animal': k, 'n': len(rows), 'leaves': leaves, 'unresolved': len(kept),
           'main': report.verdict.value, 'main_seconds': round(main_s, 1),
           'second': second['verdict'], 'second_seconds': round(time.time() - start, 1),
           'empty': report.details.get('empty'), 'hull': report.details.get('hull'),
           'float_range': [round(float(v), 5) for v in seen] if seen else None,
           'search_seconds': round(search, 1), 'gzip_kib': round(
               (out / 'paving.json.gz').stat().st_size / 1024)}
    (out / 'paving_result.json').write_text(json.dumps(row, indent=1) + '\n')
    print(json.dumps(row), flush=True)


if __name__ == '__main__':
    mode, wanted = sys.argv[1], {int(x) for x in sys.argv[2:]}
    for k, rows in animals().items():
        if not wanted or k in wanted:
            {'pairs': pairs, 'pave': pave}[mode](k, rows)

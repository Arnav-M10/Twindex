"""Logistic growth on the 20 animals of gompertz.py: a model nonlinear in the state.

V' = a V (1 - kappa V), V(0) = 1 mm^3 (Benzekry et al. 2014, eq. 2, with kappa = 1/K), and
(a, kappa) in [1/10, 1] x [0, 1/250], a capacity of at least 250 mm^3; kappa = 0 is
exponential growth. Bounds as in gompertz.py. Pairs and pavings are both certified on
the equation as written.

Run: PYTHONPATH=.:studies python studies/logistic.py pairs|pave [animal ...]
"""
import gzip
import json
import math
import subprocess
import sys
import time
from fractions import Fraction

import gompertz
import numpy as np

OUT = gompertz.ROOT / 'studies/results/real_data_runs/logistic'
MODEL = gompertz.DATA / 'logistic.json'


def volume(a, kappa, t):
    return 1 / (kappa + (1 - kappa) * np.exp(-a * t))


def problem(rows):
    from twindex.ode import ODEModel, ODEProblem
    m = json.loads(MODEL.read_text())
    model = ODEModel(m['states'], m['params'], m['rhs'], m['initial'], m['observables'])
    b = gompertz.bounds(rows)
    box = [tuple(Fraction(v) for v in m['prior'][p]) for p in m['params']]
    return ODEProblem(model, [(Fraction(t), 'V', Fraction(v)) for t, v in rows], max(b), box, 1,
                      noise=b)


def pairs(k, rows):
    out = OUT / f'animal_{k}'
    out.mkdir(parents=True, exist_ok=True)
    data = out / 'data.csv'
    data.write_text('t,observable,y,noise\n' + ''.join(
        f'{t},V,{v},{b}\n' for (t, v), b in zip(rows, gompertz.bounds(rows), strict=True)))
    proc = subprocess.run([sys.executable, '-m', 'twindex.cli', 'ode', str(MODEL), str(data),
                           '--target', 'kappa', '--output', str(out / 'pair')],
                          capture_output=True, text=True, cwd=gompertz.ROOT,
                          env={'PYTHONPATH': str(gompertz.ROOT), 'PATH': ''})
    cert = json.loads((out / 'pair/certificate.json').read_text())
    print(k, proc.returncode, cert['kind'],
          [[float(Fraction(v)) for v in w['theta']] for w in cert['witnesses']], flush=True)


def pave(k, rows, budget=9000):
    from twindex.checker import check_certificate
    from twindex.ode import ODECandidate
    from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
    from twindex.poly import Poly
    from twindex_ref import check_certificate as ref_check
    pr = problem(rows)
    ts = np.array([float(t) for t, _ in rows])
    y = np.array([float(v) for _, v in rows])
    b = np.array([float(v) for v in gompertz.bounds(rows)])

    # The certified twins (run `pairs` first) only steer the search.
    pair = json.loads((OUT / f'animal_{k}/pair/certificate.json').read_text())
    seen = None
    if pair['kind'] == 'pair_ode':
        seen = sorted(Fraction(w['theta'][1]) for w in pair['witnesses'])

    def error(box, t, n, delta):
        """Predicted error bound at t for n segments, and the radius it needs."""
        (a0, a1), (k0, k1) = box
        ac, kc, ha, hk = (a0 + a1) / 2, (k0 + k1) / 2, (a1 - a0) / 2, (k1 - k0) / 2
        h, e, top = t / n, 0.0, 0.0
        grid = volume(ac, kc, np.linspace(0, t, n + 1))
        for v0, v1 in zip(grid[:-1], grid[1:], strict=True):
            rho = ha * v1 * (1 + kc * v1) + ac * hk * v1 ** 2 + ha * hk * v1 ** 2 + 1e-7
            mu = a1 - 2 * a0 * k0 * v0 + 2 * a1 * k1 * delta
            if mu * h >= .9:
                return math.inf, math.inf
            top = max(top, (e + rho * h) / (1 - max(mu, 0) * h))
            e = e / (1 - mu * h) + rho * h / (1 - max(mu, 0) * h)
        return e, top

    fine = np.linspace(0, ts[-1], 400)

    def tube(box, spread=True):
        """First-order error at the data (exact quadrature of e' = m e + rho)."""
        (a0, a1), (k0, k1) = box
        ac, kc, ha, hk = (a0 + a1) / 2, (k0 + k1) / 2, (a1 - a0) / 2, (k1 - k0) / 2
        v, h = volume(ac, kc, fine), fine[1]
        grow = np.cumsum((a1 - 2 * a0 * k0 * v if spread else ac - 2 * ac * kc * v) * h)
        rho = ha * v * (1 + kc * v) + a1 * hk * v ** 2
        with np.errstate(over='ignore', invalid='ignore'):
            e = np.exp(grow) * np.cumsum(rho * h * np.exp(-grow))
        return np.interp(ts, fine, np.nan_to_num(e, nan=1e300, posinf=1e300))

    def weight(box, last):
        return float(np.max((tube(box, False) / b)[ts <= last]))

    def propose(box, precise):
        fl = [[float(v) for v in ab] for ab in box]
        (a0, a1), (k0, k1) = fl
        low, high = volume(a0, k1, ts), volume(a1, k0, ts)      # monotone in a and kappa
        out = np.flatnonzero((low > y + b) | (high < y - b))
        if not len(out):
            return None
        ac, kc = (a0 + a1) / 2, (k0 + k1) / 2
        gap = np.abs(volume(ac, kc, ts) - y) - b
        predicted = tube(fl)
        likely = [i for i in out if predicted[i] < .9 * gap[i]]
        for i in likely[:2]:                    # earliest first: shorter certificates
            finest = 2.5 * a1               # a h <= 0.4, so that quartic pieces suffice
            for per_day in (finest, 2 * finest, 4 * finest):
                n = max(1, math.ceil(ts[i] * per_day))
                delta = 0.0             # grow the radius from the first-order estimate
                for _ in range(8):
                    e, top = error(fl, ts[i], n, delta)
                    if not math.isfinite(top):
                        break
                    if e < .95 * gap[i] and top < .98 * delta:
                        return candidate(ac, kc, pr.measurements[i][0], n, delta, precise)
                    delta = 1.05 * top
        return None

    def candidate(a, kappa, t, n, delta, precise):
        degree, unit = (7, 10 ** 9) if precise else (4, 10 ** 5)
        breaks, pieces = [Fraction(t) * j / n for j in range(n + 1)], []
        s = (1 - np.cos(np.linspace(0, np.pi, 12))) / 2
        for j in range(n):
            v = volume(a, kappa, float(breaks[j]) + s * float(t) / n)
            fit = np.polynomial.polynomial.polyfit(s, v, degree)
            pieces.append((Poly([Fraction(round(c * unit), unit) for c in fit]),))
        if breaks[-1] < pr.horizon:
            pieces.append((Poly.const(pieces[-1][0](1)),))
            breaks.append(pr.horizon)
        return ODECandidate(breaks, pieces, Fraction(math.ceil(delta * 10 ** 6), 10 ** 6))

    start = time.time()
    tree = {'status': 'unresolved'}
    queue, cands, leaves, kept, wrong = [(tree, tuple(pr.box))], [], 1, [], 0
    while queue:
        node, box = queue.pop(0)
        inside = seen and seen[0] <= box[1][0] and box[1][1] <= seen[1]
        for precise in (() if inside else (False, True)):
            cand = propose(box, precise)
            if cand is None:
                break
            if check_box_ode(pr, box, cand, 2).verdict.value == 'VALID':
                node.update(status='outside', candidate=len(cands))
                cands.append(cand)
                break
            wrong += 1
        if node.get('status') == 'outside':
            continue
        (a0, a1), (k0, k1) = box
        # Stop at a thin box only next to the twins' range; elsewhere keep splitting a.
        width = seen[1] - seen[0] if seen else 0
        thin = seen and k1 - k0 < width / 200
        near = seen and k1 >= seen[0] - 3 * width / 100 and k0 <= seen[1] + 3 * width / 100
        if inside or leaves >= budget or (thin and near):
            kept.append(box[1])
            continue
        # Split the side that contributes more to the first-order tube error over the data.
        fl = [[float(v) for v in ab] for ab in box]
        ac, kc = sum(fl[0]) / 2, sum(fl[1]) / 2
        clear = np.abs(volume(ac, kc, ts) - y) > 1.5 * b
        last = ts[np.argmax(clear)] if clear.any() else ts[-1]      # first clear miss
        by_a, by_k = weight([fl[0], [kc, kc]], last), weight([[ac, ac], fl[1]], last)
        axis = 0 if thin or by_a >= by_k else 1
        at = sum(box[axis]) / 2
        kids = [{'status': 'unresolved'}, {'status': 'unresolved'}]
        node.clear()
        node.update(split=axis, at=str(at), children=kids)
        for kid, side in zip(kids, ((box[axis][0], at), (at, box[axis][1])), strict=True):
            queue.append((kid, tuple(side if j == axis else box[j] for j in (0, 1))))
        leaves += 1
    upper = max(v for _, v in kept) - min(v for v, _ in kept) if kept else Fraction(0)
    cert = make_certificate_bounds_ode(pr, cands, tree, upper)
    search = time.time() - start
    raw = json.dumps(cert, separators=(',', ':')).encode()
    out = OUT / f'animal_{k}'
    out.mkdir(parents=True, exist_ok=True)
    (out / 'paving.json.gz').write_bytes(gzip.compress(raw, 9, mtime=0))
    start = time.time()
    rep = check_certificate(json.loads(raw))
    main_s = time.time() - start
    start = time.time()
    for cells in (2, 4, 16):
        second = ref_check(json.loads(raw), cells)['verdict']
        if second != 'INCONCLUSIVE':
            break
    hull = rep.details.get('hull')
    print(json.dumps({'animal': k, 'n': len(rows), 'leaves': leaves, 'unresolved': len(kept),
                      'main': rep.verdict.value, 'main_seconds': round(main_s, 1),
                      'second': second, 'second_seconds': round(time.time() - start, 1),
                      'empty': rep.details.get('empty'),
                      'hull': [float(Fraction(v)) for v in hull] if hull else None,
                      'twins': [float(v) for v in seen] if seen else None,
                      'search': round(search, 1), 'wrong': wrong, 'gzip_kib':
                      round((out / 'paving.json.gz').stat().st_size / 1024)}, default=float),
          flush=True)


if __name__ == '__main__':
    mode, wanted = sys.argv[1], {int(x) for x in sys.argv[2:]}
    for k, rows in gompertz.animals().items():
        if not wanted or k in wanted:
            {'pairs': pairs, 'pave': pave}[mode](k, rows)

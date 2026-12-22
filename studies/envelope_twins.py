"""Rebuild the tubes of a certified or failed pair with stored error envelopes.

Keeps the parameters and replaces every tube: for long horizons the envelope follows the
comparison system of the error, whose growth can be far below that of a logarithmic norm.

Run: PYTHONPATH=.:studies python studies/envelope_twins.py in.json out.json [per_unit degree]
Prints the verdicts of both exact checkers.
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from order_search import SUB, Model, fitted, mesh

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, make_certificate_ode, parse_certificate_ode
from twindex.poly import Poly


def witness(model, theta, per_unit, degree, noise=1e-10, slack=.05):
    """Candidate with a float solution of e' = A e + noise over the whole horizon, inflated.

    Segments are at most 1/per_unit long and are halved until the defect is below the noise.
    """
    th, n = [float(v) for v in theta], model.n
    none = [0.0] * len(th)
    sol = model.jets(th, none, 0, max_step=1 / (4 * per_unit))
    noise *= max(1, np.abs(sol(np.linspace(0, float(model.times[-1]), 200))).max())
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 4))) / 2
    tests = np.linspace(0, 1, 2 * degree + 5)
    pinv = np.linalg.pinv(np.vander(nodes, degree + 1, increasing=True))
    bar_nodes = np.linspace(0, 1, SUB + 1)
    pinv_bars = np.linalg.pinv(np.vander(bar_nodes, 4, increasing=True))
    breaks, stops = [Fraction(0)], mesh(model.times, per_unit)[1:]
    pieces, bars, e = [], [], np.full(n, noise)

    def rates(y):
        return [model.rate(i, list(y[:, None]), th, none, 0)[0] for i in range(n)]
    while stops:
        a, h = float(breaks[-1]), float(stops[0] - breaks[-1])
        # Picard steps on a polynomial fit of the right-hand side give a small defect.
        y = sol(a + h * nodes).reshape(n, -1)
        first = y[:, 0] if not pieces else np.array([float(p(1)) for p in pieces[-1]])
        for _ in range(4):
            slopes = rates(y)
            coeffs = [np.r_[first[s], h * (pinv @ slopes[s]) / np.arange(1, degree + 2)]
                      for s in range(n)]
            y = np.array([np.polyval(c[::-1], nodes) for c in coeffs])
        curve = np.array([np.polyval(c[::-1], tests) for c in coeffs])
        speed = [np.polyval(c[:0:-1] * np.arange(degree + 1, 0, -1), tests) / h for c in coeffs]
        defect = max(np.abs(v - r).max() for v, r in zip(speed, rates(curve), strict=True))
        if defect > noise / 3 and h > 2 ** -16:
            stops.insert(0, breaks[-1] + (stops[0] - breaks[-1]) / 2)
            continue
        breaks.append(stops.pop(0))
        pieces.append(tuple(Poly([Fraction(round(float(v) * 2 ** 60), 2 ** 60) for v in c])
                            for c in coeffs))
        values = [e]
        for x in bar_nodes[:-1]:
            mid = sol(a + h * np.array([x, x + 1 / SUB])).reshape(n, 2)
            low, high = [*(mid.min(1) - 2 * e), *th], [*(mid.max(1) + 2 * e), *th]
            jac, force = np.zeros((n, n)), np.full(n, noise)
            for i in range(n):
                sign = size = 1
                if model.den[i]:
                    lo, hi = model.bounds(model.den[i], low, high)
                    sign, size = (1 if lo > 0 else -1), min(abs(lo), abs(hi))
                    rate = model.rate(i, list(mid[:, None]), th, [0.0] * len(th), 0)[0]
                    force[i] = noise * max(1, max(abs(lo), abs(hi)) / size)
                for j in range(n):
                    lo, hi = model.bounds(model.jac[i][j], low, high)
                    if model.den[i]:
                        ends = [r * d for r in rate
                                for d in model.bounds(model.den_jac[i][j], low, high)]
                        lo, hi = sorted((sign * (lo - max(ends)), sign * (hi - min(ends))))
                    jac[i, j] = (hi if i == j else max(-lo, hi)) / size
            for _ in range(8):
                rate = jac @ e + force * (1 + np.abs(jac).sum())
                e = e + h / SUB / 8 * (rate + slack * np.abs(rate))
            if not e.max() < 1e6:
                raise OverflowError(f'the envelope exceeds 1e6 at t = {a + h * x:.3g}')
            values.append(e)
        row = []
        for s in range(n):
            bar = fitted(np.array(values)[:, s], pinv_bars, 24)
            if bars:
                entry = bars[-1][s](1) + abs(pieces[-1][s](0) - pieces[-2][s](1))
                lift = max(Fraction(0), entry - bar(0))
                bar = bar + Fraction(math.ceil(lift * 2 ** 80), 2 ** 80)
            row.append(bar)
        bars.append(tuple(row))
        e = np.array([float(p(1)) for p in row])
    return ODECandidate(breaks, pieces, envelope=bars)


def main():
    from twindex_ref import check_certificate as ref_check
    source, out = Path(sys.argv[1]), Path(sys.argv[2])
    per_unit, degree = [int(v) for v in sys.argv[3:5]] or (8, 9)
    raw = json.loads(source.read_text())
    _, problem, witnesses, gap = parse_certificate_ode(raw)
    model = Model(problem)
    pair = [(theta, witness(model, theta, per_unit, degree)) for theta, _ in witnesses]
    cert = make_certificate_ode(problem, pair, gap,
                                target_expr=raw.get('claim', {}).get('target_expr'))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(cert, separators=(',', ':')) + '\n')
    for name, check in (('main', lambda c: check_certificate(c).verdict.value),
                        ('second', lambda c: ref_check(c, 4)['verdict'])):
        start = time.time()
        print(name, check(json.loads(out.read_text())), round(time.time() - start, 1), 's')
    print(len(pair[0][1].pieces), 'segments', out.stat().st_size // 1024, 'KiB; largest error',
          [max(float(p(1)) for ps in c.envelope for p in ps) for _, c in pair])


if __name__ == '__main__':
    main()

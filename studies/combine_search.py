"""Pavings whose leaves are excluded by a weighted combination of the data (prototype)."""

import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import order_search as o
from scipy.optimize import linprog

SINGLE = "SINGLE" in os.environ
TOL = float(os.environ.get("TOL", 1e-3))


def weights(v, y, b, eps, use):
    """Signed weights w with w.(v0-y) - |w|.(b+eps) - sum_a |w.v_a| > 0, scaled so |w|.b = 1.

    Returns (margin, w). v[a, i]: coefficient a of datum i over the box, v[0] includes shift."""
    idx = np.flatnonzero(use)
    if SINGLE:  # the best single datum, for comparison
        m = (np.abs(v[0, idx] - y[idx]) - np.abs(v[1:, idx]).sum(0) - eps[idx]) / b[idx] - 1
        w = np.zeros(len(b))
        i = idx[np.argmax(m)]
        w[i] = np.sign(v[0, i] - y[i]) / b[i]
        return m.max(), w
    n, A = len(idx), v[1:, idx] / b[idx]
    A = A[np.abs(A).max(1) > 1e-13]
    r = (v[0, idx] - y[idx]) / b[idx]
    e = 1 + eps[idx] / b[idx]
    m = len(A)
    c = np.r_[-(r - e), r + e, np.ones(m)]
    G = np.block([[A, -A, -np.eye(m)], [-A, A, -np.eye(m)]])
    res = linprog(
        c,
        G,
        np.zeros(2 * m),
        np.r_[np.ones(2 * n), np.zeros(m)][None],
        [1.0],
        bounds=(0, None),
        method="highs",
    )
    if res.status != 0:
        return -np.inf, None
    w = np.zeros(len(b))
    w[idx] = (res.x[:n] - res.x[n : 2 * n]) / b[idx]
    return -res.fun, w


def envelope_all(model, sol, centre, half, order, per_unit, fit, slack, done):
    """As order_search.envelope, but calls done(datum indices, errors) at each datum time."""
    n = model.n
    SUB = o.SUB
    b = np.array([float(x) for x in o.mesh(model.times, per_unit)])
    t = np.r_[(b[:-1, None] + np.diff(b)[:, None] * np.arange(SUB) / SUB).ravel(), b[-1]]
    y = sol(t).reshape(n, -1, len(t))
    states = list(y)
    cut = np.array([d.sum(0) for d in model.defects(states, centre, half, order)])
    errors = o.fit_error(model, sol, centre, half, order, b, *fit)
    cut += np.repeat(errors, SUB, 1)[:, np.minimum(np.arange(len(t)), len(t) - 2)]
    cut[:, SUB:-1:SUB] = np.maximum(cut[:, SUB:-1:SUB], cut[:, SUB - 1 : -2 : SUB])
    noise = 2.0 ** (4 - fit[1]) * (np.abs(y).sum(1).max(1) + 1e-9)
    speed = [
        model.rate(i, states, centre, half, order) if d else None for i, d in enumerate(model.den)
    ]
    mid, far = y[:, 0], np.abs(y[:, 1:]).sum(1)
    ends = [(c - r, c + r) for c, r in zip(centre, half, strict=True)]
    due = {}
    for i in range(len(model.at)):
        due.setdefault(int(np.argmin(np.abs(t - model.at[i]))), []).append(i)

    def field(k, e):
        low = [*(mid[:, k] - far[:, k] - e), *(a for a, _ in ends)]
        high = [*(mid[:, k] + far[:, k] + e), *(a for _, a in ends)]
        out = cut[:, k].copy()
        for i in range(n):
            sign = 1
            if model.den[i]:
                least, most = model.bounds(model.den[i], low, high)
                if least <= 0 <= most:
                    return np.full(n, np.inf)
                sign = 1 if least > 0 else -1
                size = min(abs(least), abs(most))
                move = np.abs(speed[i][1:, k]).sum()
                rate = speed[i][0, k] - move, speed[i][0, k] + move
            for j in range(n):
                lo, hi = model.bounds(model.jac[i][j], low, high)
                if model.den[i]:
                    pr = [a * q for a in rate for q in model.bounds(model.den_jac[i][j], low, high)]
                    lo, hi = sorted((sign * (lo - max(pr)), sign * (hi - min(pr))))
                out[i] += (hi if i == j else max(-lo, hi)) * e[j]
            if model.den[i]:
                out[i] /= size
        return out

    scale = np.abs(mid).max(1) + 1e-9
    values = [2 * noise]
    for k, dt in enumerate(np.diff(t)):
        e = values[-1]
        f = field(k, e)
        if not np.isfinite(f).all():
            return None
        rate = np.maximum(f, field(k + 1, np.maximum(e + dt * f, noise)))
        e = np.maximum(e + dt * (rate + slack * np.abs(rate)), noise)
        if not (e <= scale).all():
            return None
        values.append(e)
        if k + 1 in due and (w := done(due[k + 1], e)) is not None:
            segments = k // SUB + 1
            grid = np.array(values)
            return (
                segments,
                np.array([grid[s * SUB : (s + 1) * SUB + 1] for s in range(segments)]),
                w,
            )
    return None


def decide(model, box, order, meshes, certify=False):
    centre = [float(lo + hi) / 2 for lo, hi in box]
    half = [float(hi - lo) / 2 for lo, hi in box]
    sol = model.jets(centre, half, order)
    v = np.einsum("is,smi->mi", model.obs, sol(model.at).reshape(model.n, -1, len(model.at)))
    v[0] += model.shift
    zero = np.zeros(len(model.y))
    monos = o.powers(model.npar, order)
    top_m, top_w = weights(v, model.y, model.b, zero, np.ones(len(zero), bool))
    if top_w is None:
        return False, int(np.argmax(half)), None
    if top_m > TOL:
        first = next(
            t
            for t in sorted(set(model.at))
            if weights(v, model.y, model.b, zero, model.at <= t)[0] > TOL
        )
        for per_unit in meshes:
            eps = zero.copy()
            seen = np.zeros(len(zero), bool)

            def done(which, e, eps=eps, seen=seen):
                for i in which:
                    eps[i] = 1.03 * np.abs(model.obs[i]) @ e + 0.5 * TOL * model.b[i]
                    seen[i] = True
                if model.at[which[0]] < first:
                    return None
                m, w = weights(v, model.y, model.b, eps, seen)
                return w if m > TOL else None

            got = envelope_all(model, sol, centre, half, order, per_unit, (8, 40), 0.08, done)
            if got:
                if not certify:
                    return True, None, got
                from dataclasses import replace
                from fractions import Fraction

                from twindex_ref.ode import check_box, load_candidate, load_problem

                segments, bars, w = got
                cand = o.candidate(
                    model,
                    sol,
                    centre,
                    [(hi - lo) / 2 for lo, hi in box],
                    order,
                    per_unit,
                    segments,
                    bars,
                    8,
                    40,
                )
                if not SINGLE:
                    ws = tuple((i, Fraction(str(float(a)))) for i, a in enumerate(w) if a)
                    cand = replace(cand, weights=ws)
                if o.check_box_ode(model.problem, box, cand, 3).verdict.value == "VALID":
                    raw = o._candidate_dict(cand)
                    pr = load_problem(
                        o.make_certificate_bounds_ode(model.problem, [], {}, 0)["problem"]
                    )
                    parsed = load_candidate(raw, pr)
                    if any(
                        check_box(pr, box, parsed, cells)["verdict"] == "VALID" for cells in (1, 8)
                    ):
                        return True, None, raw
        t = np.linspace(0, first or 0.01, 60)
        cut = sum(
            d.max(1)
            for d in model.defects(
                list(sol(t).reshape(model.n, -1, 60)), centre, half, order, order + 1
            )
        )
        top = o.powers(model.npar, order + 1)
        share = [
            sum(cut[m] for m, a in enumerate(top) if sum(a) == order + 1 and a[j])
            for j in range(model.npar)
        ]
    else:  # the family itself is not excluded: what hurts is |w.v_a|, mostly beyond order one
        c = np.abs(v @ top_w)
        q = np.abs(v / model.b).max(1)
        share = [
            sum((c[m] + (0.1 if sum(a) > 1 else 0.01) * q[m]) for m, a in enumerate(monos) if a[j])
            for j in range(model.npar)
        ]
    return False, int(np.argmax(share)), None


def job(a):
    source, order, box, meshes = a
    return decide(o.load(*source), box, order, meshes)[:2]


def count(make, args, order, workers, meshes=(8, 32), limit=110, cap=60000):
    problem = make(*args)
    level = [problem.box]
    done = 0
    t0 = time.time()
    hist = []
    with ProcessPoolExecutor(workers) as pool:
        while level and time.time() - t0 < limit and done + len(level) < cap:
            res = list(
                pool.map(
                    job,
                    [((make, args), order, b, meshes) for b in level],
                    chunksize=1 + len(level) // (8 * workers),
                )
            )
            nxt = []
            d = 0
            for box, (ok, ax) in zip(level, res, strict=True):
                if ok:
                    d += 1
                    continue
                lo, hi = box[ax]
                mid = (lo + hi) / 2
                nxt += [
                    tuple(s if j == ax else ab for j, ab in enumerate(box))
                    for s in ((lo, mid), (mid, hi))
                ]
            hist.append((len(level), d))
            done += d
            level = nxt
    return done, len(level), round(time.time() - t0, 1), hist


if __name__ == "__main__":
    import flu_models as f

    for spec in sys.argv[2:]:
        name, b, q = spec.split(":")
        r = count(f.problem, (name, b), int(q), int(sys.argv[1]))
        print(name, b, "Q", q, "boxes", r[0], "open", r[1], "s", r[2], r[3][-4:], flush=True)

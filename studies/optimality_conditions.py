"""Do the conditions of the bounded-count theorems (THEORY 18 and 20) hold for our models?

Floating point, no proof. At the best fit of each influenza model, and at the ends of the ranges
of the influenza models and of theophylline at a given bound, this computes the active data and
faces, the multipliers, the dimension of the critical subspace W, and the smallest eigenvalue on W
of the Hessian of the Lagrangian in coordinates scaled by the box. Results go to
studies/results/optimality_conditions.json.
"""
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import flu_models as fm  # noqa: E402
from count_bounds import problem as count_problem  # noqa: E402
from range_counts import problem as range_problem  # noqa: E402

from twindex.ode import ODEModel, ODEProblem  # noqa: E402
from twindex.search_limit import FloatModel, _misfit, numerical_best_fit, powers  # noqa: E402
from twindex.search_range import _edge  # noqa: E402

OUT = Path(__file__).parent / "results" / "optimality_conditions.json"


def derivatives(model, x, data, sides, size):
    """Values, gradients and Hessians of the given sides in coordinates scaled by the box."""
    n, v = len(x), _misfit(model, x, per_unit=16, degree=14, order=2)
    grad, hess = np.zeros((len(data), n)), np.zeros((len(data), n, n))
    for row, (i, s) in enumerate(zip(data, sides, strict=True)):
        for a, c in zip(powers(n, 2), s * v[i], strict=True):
            at = [k for k, p in enumerate(a) for _ in range(p)]
            if len(at) == 1:
                grad[row, at[0]] = c * size[at[0]]
            elif len(at) == 2:
                j, k = at
                hess[row, j, k] += c * size[j] * size[k]
                hess[row, k, j] += c * size[j] * size[k]
    return sides * v[data, 0], grad, hess


def sharpen(problem, x):
    """Newton's method for a best fit: equal active sides and a stationary Lagrangian."""
    model, size = FloatModel(problem), np.array([float(b - a) for a, b in problem.box])
    v = _misfit(model, x, per_unit=16, degree=14)[:, 0]
    data = np.flatnonzero(np.abs(v) > np.abs(v).max() * (1 - 1e-6))
    sides, m = np.sign(v[data]), len(data)
    free = [k for k, (a, b) in enumerate(problem.box)
            if min(x[k] - float(a), float(b) - x[k]) > 1e-7 * size[k]]
    x, lam = np.array(x), None
    for _ in range(8):
        f, g, h = derivatives(model, x, data, sides, size)
        g, h = g[:, free], h[np.ix_(range(m), free, free)]
        if lam is None:
            lam = np.linalg.lstsq(np.vstack([g.T, np.ones(m)]), np.r_[np.zeros(len(free)), 1.],
                                  rcond=None)[0]
        n = len(free)
        whole = np.einsum("i,ijk->jk", lam, h)
        level = f.mean()
        rows = np.block([[whole, g.T, np.zeros((n, 1))], [g, np.zeros((m, m)), -np.ones((m, 1))],
                         [np.zeros((1, n)), np.ones((1, m)), np.zeros((1, 1))]])
        step = np.linalg.lstsq(rows, -np.r_[g.T @ lam, f - level, lam.sum() - 1], rcond=None)[0]
        x[free] += step[:n] * size[free]
        lam = lam + step[n:n + m]
    return tuple(float(t) for t in x)


def conditions(problem, x, goal=None, sign=1):
    """Multipliers and reduced Hessian at x; goal is the coordinate of a range, or None."""
    model, n = FloatModel(problem), len(x)
    v = _misfit(model, x, per_unit=16, degree=14, order=2)
    size = np.array([float(b - a) for a, b in problem.box])
    level = np.abs(v[:, 0]).max()
    act = [i for i in range(len(v)) if abs(v[i, 0]) > level * (1 - 1e-6)]
    _, grad, hess = derivatives(model, x, act, np.sign(v[act, 0]), size)
    grad = list(grad)
    faces = []
    for k, (a, b) in enumerate(problem.box):
        if k != goal and a < b:
            for side, end in ((-1, a), (1, b)):
                if abs(x[k] - float(end)) < 1e-7 * size[k]:
                    faces.append((k, side))
    normal = [side * np.eye(n)[k] for k, side in faces]
    # sum lambda grad f + sum nu n = mu sign e_goal, sum lambda = 1; maximise the least multiplier
    rows = np.array(grad + normal).T
    target = np.zeros((n, 1)) if goal is None else -sign * np.eye(n)[:, [goal]]
    m = rows.shape[1]
    eq = np.block([[rows, target], [np.r_[np.ones(len(act)), np.zeros(m - len(act) + 1)]]])
    mu = [(0, 0)] if goal is None else [(None, None)]
    least = linprog(np.r_[np.zeros(m + 1), -1.], np.c_[-np.eye(m, m + 1), np.ones(m)], np.zeros(m),
                    np.c_[eq, np.zeros(n + 1)], np.r_[np.zeros(n), 1.],
                    bounds=[(None, None)] * m + mu + [(None, 1)], method="highs",
                    options={"primal_feasibility_tolerance": 1e-7})
    if least.status:
        return dict(theta=list(x), level=level, data=act, faces=faces, solved=False)
    lam, nu = least.x[:len(act)], least.x[len(act):m]
    # a direction into the box in which every active side falls: the steepest guaranteed slope
    slope = linprog(np.r_[np.zeros(n), -1.], np.c_[np.array(grad + normal), np.ones(m)],
                    np.zeros(m), bounds=[(-1, 1)] * n + [(None, None)], method="highs")
    _, sing, vt = np.linalg.svd(np.array(grad + normal))
    rank = int((sing > 1e-5 * sing[0]).sum())
    kernel = vt[rank:].T
    whole = sum(w * h for w, h in zip(lam, hess, strict=True))
    low = (float(np.linalg.eigvalsh(kernel.T @ whole @ kernel)[0]) if kernel.shape[1] else None)
    # constant weights have a proven bound if the Hessian is positive definite where the target and
    # the active faces are fixed (Z), a weaker condition than on the whole space
    kept = [k for k in range(n) if k != goal and k not in [k for k, _ in faces]]
    on_z = float(np.linalg.eigvalsh(whole[np.ix_(kept, kept)])[0]) if kept else None
    # condition (iii) of the lower bound on axis-parallel boxes, for a line W
    oblique = (float(min(np.abs(g) @ np.abs(kernel[:, 0]) for g in grad)) if kernel.shape[1] == 1
               else None)
    # corner condition: a sign vector into the region to be covered such that every active side
    # falls along some coordinate; then one datum per axis-parallel box needs c log(1/delta) boxes
    fixed = {k: -side for k, side in faces} | ({} if goal is None else {goal: sign})
    corners = [s for s in itertools.product((-1, 1), repeat=n)
               if all(s[k] == v for k, v in fixed.items())]
    corner = max(min(float(np.maximum(0, -g * s).sum()) for g in grad) for s in corners)
    return dict(theta=[float(t) for t in x], level=float(level),
                days=[round(float(model.at[i]), 2) for i in act],
                faces=[[problem.model.params[k], side] for k, side in faces],
                multipliers=[float(w) for w in lam], face_multipliers=[float(w) for w in nu],
                mu=None if goal is None else float(least.x[m]),
                common_descent=float(slope.x[n]), dimension_W=int(kernel.shape[1]),
                obliqueness_of_W=oblique, corner=corner,
                least_eigenvalue_on_W=low, least_eigenvalue_on_Z=on_z,
                least_eigenvalue=float(np.linalg.eigvalsh(whole)[0]),
                holds=bool(min([*lam, *nu]) > 1e-6 and (low is None or low > 1e-6)
                           and (goal is None or least.x[m] > 1e-9)), solved=True)


def main():
    np.seterr(all="ignore")
    rows = []
    for name in ("sir", "sir_i0", "sat", "sibr", "sibr4s"):
        p = fm.problem(name, 1)
        value, x = numerical_best_fit(p, samples=80, starts=6)
        rows.append(dict(model=name, kind="best fit", **conditions(p, sharpen(p, x))))
    for name, b in (("sir", 40), ("sir_i0", 40), ("sibr", 30)):
        for target in ((0, 1) if name == "sir" else (0,)):
            q = fm.problem(name, b, target)
            p = ODEProblem(q.model, q.measurements, F(b) / 763, q.box, target)
            _, best = numerical_best_fit(p, samples=60, starts=4)
            for side in (0, 1):
                at, x = _edge(p, side, best, 0)
                rows.append(dict(model=name, kind=f"{'max' if side else 'min'} "
                                 f"{p.model.params[target]} at {b}",
                                 **conditions(p, x, target, 1 if side else -1)))
    for target, name in enumerate(("beta", "gamma")):
        p = count_problem(F(3, 10), target)
        _, best = numerical_best_fit(p, samples=60, starts=4)
        for side in (0, 1):
            at, x = _edge(p, side, best, 0)
            rows.append(dict(model="sir", kind=f"{'max' if side else 'min'} {name} at 10 + 30%",
                             **conditions(p, x, target, 1 if side else -1)))
    p = count_problem(F(1, 5))
    _, x = numerical_best_fit(p, samples=80, starts=6)
    rows.append(dict(model="sir", kind="best factor for 10 + 20%",
                     **conditions(p, sharpen(p, x))))
    raw = json.loads((OUT.parent / "real_data_runs/theophylline/certificate.json").read_text())
    raw, m = raw["problem"], raw["problem"]["model"]
    p = ODEProblem(ODEModel(m["states"], m["params"], m["rhs"], m["initial"], m["observables"]),
                   [(F(t), k, F(y)) for t, k, y in raw["measurements"]], F(2, 5),
                   tuple(tuple(F(v) for v in ab) for ab in raw["box"]), 0)
    _, best = numerical_best_fit(p, samples=60, starts=4)
    for side in (0, 1):
        at, x = _edge(p, side, best, 0)
        rows.append(dict(model="theophylline", kind=f"{'max' if side else 'min'} ka at 0.4",
                         **conditions(p, x, 0, 1 if side else -1)))
    p = range_problem("bod", F(16, 5), 1)
    _, best = numerical_best_fit(p, samples=60, starts=4)
    for side in (0, 1):
        at, x = _edge(p, side, best, 1)
        rows.append(dict(model="bod", kind=f"{'max' if side else 'min'} theta2 at 3.2",
                         **conditions(p, x, 1, 1 if side else -1)))
    OUT.write_text(json.dumps(rows, indent=1) + "\n")
    for r in rows:
        print({k: (np.round(v, 5).tolist() if k in ("theta", "multipliers", "face_multipliers")
                   else v) for k, v in r.items()})


if __name__ == "__main__":
    main()

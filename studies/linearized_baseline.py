"""Baseline: linearised (Jacobian) identifiability versus certified bounds.

For every phase-diagram cell, linearise the forward map at the generating
parameter theta_bar and solve two linear programs for the range of theta_0 over
{Delta : |u(theta_bar) + J Delta - y|_inf <= eps, theta_bar + Delta in prior}.
The width of that range, D_lin, is what a standard local (Fisher/Jacobian)
analysis predicts. It is NOT certified; the point is to compare it with the
certified lower bound L and upper bound U of the same cell.

Writes studies/results/phase/linearized_baseline.csv. Needs numpy and scipy.
"""

import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval
from scipy.optimize import linprog

from twindex.certificate import load_certificate
from twindex.solver import solve_bvp

ROOT = Path(__file__).resolve().parents[1]
PHASE = ROOT / "studies" / "results" / "phase"


def forward(theta, problem, xs):
    return chebval(2 * xs - 1, solve_bvp(theta, n=32, model=problem.model))


def linearized_width(problem, theta_bar, rel_step=1e-4):
    xs = np.array([float(x) for x in problem.sensors])
    y = np.array([float(v) for v in problem.data])
    eps = float(problem.epsilon)
    u0 = forward(theta_bar, problem, xs)
    n = len(theta_bar)
    jac = np.empty((len(xs), n))
    for j in range(n):
        h = rel_step * max(1.0, abs(theta_bar[j]))
        tp, tm = list(theta_bar), list(theta_bar)
        tp[j] += h
        tm[j] -= h
        jac[:, j] = (forward(tp, problem, xs) - forward(tm, problem, xs)) / (2 * h)
    # |u0 + J D - y| <= eps  as two-sided linear inequalities
    a_ub = np.vstack([jac, -jac])
    b_ub = np.concatenate([eps - (u0 - y), eps + (u0 - y)])
    bounds = [(float(lo) - t, float(hi) - t) for (lo, hi), t in zip(problem.box, theta_bar,
                                                                    strict=True)]
    k = problem.target
    c = np.zeros(n)
    c[k] = 1.0
    lo = linprog(c, A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")
    hi = linprog(-c, A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not (lo.success and hi.success):
        return float("nan")
    return float(-hi.fun - lo.fun)


def main():
    rows = list(csv.DictReader(open(PHASE / "summary.csv", encoding="utf-8")))
    out = []
    for r in rows:
        problem = load_certificate(PHASE / r["pair"]).problem
        theta_bar = [500.0] * problem.num_params
        d_lin = linearized_width(problem, theta_bar)
        lower = Fraction(r["lower"]) if r["lower"] else None
        upper = Fraction(r["upper"]) if r["upper"] else None
        out.append({
            "degree": r["degree"], "sensors": r["sensors"], "epsilon": r["epsilon"],
            "certified_lower": f"{float(lower):.6g}" if lower is not None else "",
            "certified_upper": f"{float(upper):.6g}" if upper is not None else "",
            "linearized_width": f"{d_lin:.6g}",
            "lower_over_linearized": f"{float(lower) / d_lin:.4g}" if lower and d_lin > 0 else "",
        })
    path = PHASE / "linearized_baseline.csv"
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {path} ({len(out)} cells)")
    worst = sorted(out, key=lambda o: -float(o["lower_over_linearized"] or 0))[:8]
    for o in worst:
        print(o)


if __name__ == "__main__":
    main()

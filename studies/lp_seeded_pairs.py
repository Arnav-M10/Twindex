"""Stronger certified lower bounds: seed twin search with the linearised LP optimum.

For each phase-diagram cell, solve the linearised programme of
linearized_baseline.py with a safety margin (0.9 eps), take the maximising and
minimising theta, round them to rationals, and certify each EXACTLY with
check_witness. When both certify, their theta_0 gap is a certified lower bound.
Nothing here is trusted: every reported bound comes from an exact VALID check.

Writes studies/results/phase/lp_seeded.csv and lp_seeded/*.json pair certificates.
"""

import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from twindex.candidate import to_candidate
from twindex.certificate import dump_certificate, load_certificate, make_pair_certificate
from twindex.checker import Verdict, check_certificate, check_witness
from twindex.poly import Poly
from twindex.solver import solve_bvp

ROOT = Path(__file__).resolve().parents[1]
PHASE = ROOT / "studies" / "results" / "phase"
OUT = PHASE / "lp_seeded"


def jacobian(problem, theta, xs):
    from numpy.polynomial.chebyshev import chebval

    def fwd(t):
        return chebval(2 * xs - 1, solve_bvp(t, n=32, model=problem.model))

    u0 = fwd(theta)
    jac = np.empty((len(xs), len(theta)))
    for j in range(len(theta)):
        h = 1e-4 * max(1.0, abs(theta[j]))
        tp, tm = list(theta), list(theta)
        tp[j] += h
        tm[j] -= h
        jac[:, j] = (fwd(tp) - fwd(tm)) / (2 * h)
    return u0, jac


def lp_extremes(problem, theta_bar, margin):
    xs = np.array([float(x) for x in problem.sensors])
    y = np.array([float(v) for v in problem.data])
    eps = float(problem.epsilon) * margin
    u0, jac = jacobian(problem, theta_bar, xs)
    a_ub = np.vstack([jac, -jac])
    b_ub = np.concatenate([eps - (u0 - y), eps + (u0 - y)])
    bounds = [(float(lo) - t, float(hi) - t)
              for (lo, hi), t in zip(problem.box, theta_bar, strict=True)]
    c = np.zeros(len(theta_bar))
    c[problem.target] = 1.0
    out = []
    for sign in (-1.0, 1.0):
        res = linprog(sign * c, A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            return None
        out.append(np.array(theta_bar) + res.x)
    return out


def certify(problem, theta):
    rounded = [Fraction(f"{v:.6f}") for v in theta]
    rounded = [min(max(r, lo), hi) for r, (lo, hi) in zip(rounded, problem.box, strict=True)]
    try:
        p = Poly(to_candidate(solve_bvp([float(r) for r in rounded], n=48, model=problem.model),
                              boundary=problem.model.boundary))
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return None
    ok = check_witness(problem, rounded, p).verdict is Verdict.VALID
    return (rounded, p) if ok else None


def main():
    OUT.mkdir(exist_ok=True)
    rows = list(csv.DictReader(open(PHASE / "summary.csv", encoding="utf-8")))
    results = []
    for r in rows:
        problem = load_certificate(PHASE / r["pair"]).problem
        theta_bar = [500.0] * problem.num_params
        best = Fraction(r["lower"])
        new = None
        for margin in (0.9, 0.7, 0.5):
            ext = lp_extremes(problem, theta_bar, margin)
            if ext is None:
                continue
            a, b = certify(problem, ext[0]), certify(problem, ext[1])
            if a and b:
                k = problem.target
                gap = abs(a[0][k] - b[0][k])
                cert = make_pair_certificate(problem, a, b, gap,
                                             {"generator": "studies/lp_seeded_pairs.py",
                                              "notes": f"LP-seeded, margin {margin}"})
                assert check_certificate(cert).verdict is Verdict.VALID
                new = (gap, margin, cert)
                break
        row = {"degree": r["degree"], "sensors": r["sensors"], "epsilon": r["epsilon"],
               "previous_lower": f"{float(best):.6g}", "lp_seeded_lower": "", "margin": ""}
        if new and new[0] > best:
            name = f"d{r['degree']}_m{r['sensors']}_eps{Fraction(r['epsilon']).denominator}.json"
            dump_certificate(new[2], OUT / name)
            row.update(lp_seeded_lower=f"{float(new[0]):.6g}", margin=new[1], certificate=name)
        results.append(row)
        print(row)
    fields = ["degree", "sensors", "epsilon", "previous_lower", "lp_seeded_lower", "margin",
              "certificate"]
    with open(PHASE / "lp_seeded.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(results)


if __name__ == "__main__":
    main()

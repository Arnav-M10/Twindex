"""Ablation: plain vs affine vs monotone two-corner boxes on identical boxes.

Boxes are centred at theta_bar = 500*1 with half-widths h. For each method we
record the exact verdict for the claim 'inside', the time to PROPOSE candidates
(numerical solves and exact conversion; untrusted) and to CHECK them (exact
checker), and the certified enclosure width of u at the sensors (the largest,
over sensors, width of the interval that provably contains u_theta(x_i) for every
theta in the box). Writes studies/results/ablation/box_ablation.csv.
"""

import csv
import time
from fractions import Fraction
from pathlib import Path

from twindex.affine import affine_residual_bound, sensor_range
from twindex.candidate import to_candidate
from twindex.certificate import load_certificate
from twindex.checker import box_residual_bound, check_box
from twindex.model import barrier
from twindex.poly import Poly, sup_abs_bound
from twindex.solver import solve_bvp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "studies" / "results" / "ablation"
PROBLEMS = {
    "M5_eps1e-3": ROOT / "examples" / "theta500_pair.json",
    "M17_eps1e-5": ROOT / "studies" / "results" / "phase" / "d3_m17_eps100000_pair.json",
}
HALF_WIDTHS = [Fraction(1, 2), 1, 2, 5, 10, 25, 50, 100]


def cand(theta, model):
    return Poly(to_candidate(solve_bvp([float(t) for t in theta], n=48, model=model),
                             boundary=model.boundary))


def enclosure_width(problem, method, c, h, p=None, sens=(), corners=None, depth=6):
    widths = []
    model = problem.model
    if method == "plain":
        rho = box_residual_bound(c, h, p, depth, model=model)
        widths = [2 * rho * barrier(x) for x in problem.sensors]
    elif method == "affine":
        rho = affine_residual_bound(model, c, h, p, sens, depth)
        for x in problem.sensors:
            lo, hi = sensor_range(p, sens, h, x)
            widths.append(hi - lo + 2 * rho * barrier(x))
    else:
        lo_c = [ci - hi_ for ci, hi_ in zip(c, h, strict=True)]
        hi_c = [ci + hi_ for ci, hi_ in zip(c, h, strict=True)]
        p_lo, p_hi = corners
        r_lo = sup_abs_bound(model.residual(p_lo, lo_c), depth)
        r_hi = sup_abs_bound(model.residual(p_hi, hi_c), depth)
        for x in problem.sensors:
            widths.append((p_lo(x) + r_lo * barrier(x)) - (p_hi(x) - r_hi * barrier(x)))
    return max(widths)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, path in PROBLEMS.items():
        problem = load_certificate(path).problem
        model = problem.model
        for hw in HALF_WIDTHS:
            h = [Fraction(hw)] * problem.num_params
            c = [Fraction(500)] * problem.num_params
            for method in ("plain", "affine", "monotone"):
                t0 = time.perf_counter()
                kwargs = {}
                p = None
                if method in ("plain", "affine"):
                    p = cand(c, model)
                if method == "affine":
                    d = Fraction(1, 10)
                    sens = []
                    for j in range(problem.num_params):
                        tp, tm = list(c), list(c)
                        tp[j] += d
                        tm[j] -= d
                        sens.append((cand(tp, model) - cand(tm, model)).scale(1 / (2 * d)))
                    kwargs["sensitivities"] = sens
                if method == "monotone":
                    lo_c = [ci - hj for ci, hj in zip(c, h, strict=True)]
                    hi_c = [ci + hj for ci, hj in zip(c, h, strict=True)]
                    kwargs["corners"] = (cand(lo_c, model), cand(hi_c, model))
                t1 = time.perf_counter()
                rep = check_box(problem, c, h, p, "inside", 6, **kwargs)
                t2 = time.perf_counter()
                width = enclosure_width(problem, method, c, h, p,
                                        kwargs.get("sensitivities", ()), kwargs.get("corners"))
                rows.append({
                    "problem": name, "half_width": str(hw), "method": method,
                    "verdict": rep.verdict.value,
                    "propose_seconds": f"{t1 - t0:.3f}", "check_seconds": f"{t2 - t1:.3f}",
                    "enclosure_width": f"{float(width):.4e}",
                    "epsilon": str(problem.epsilon),
                })
                print(rows[-1])
    with open(OUT / "box_ablation.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()

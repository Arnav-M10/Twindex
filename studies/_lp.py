"""Shared, well-scaled linear programme for the linearised baseline (untrusted).

Range of theta_k over {Delta : |u0 + J Delta - y|_inf <= eps, theta_bar + Delta in prior}.
Rows are divided by eps so that the constraint data are O(1) at every noise level
(the referee found default tolerances distorting eps = 1e-6 cells otherwise), the
HiGHS tolerances are set explicitly, and every solution is checked: the returned
diagnostics give the largest violation in the ORIGINAL units, relative to eps.
"""

import numpy as np
from scipy.optimize import linprog

TOL = 1e-10


def lp_range(jac, u0, y, eps, bounds, k):
    """Return (lo, hi, max_rel_violation) for theta_k - theta_bar_k, or None if infeasible."""
    a = np.vstack([jac, -jac]) / eps
    b = np.concatenate([eps - (u0 - y), eps + (u0 - y)]) / eps
    c = np.zeros(jac.shape[1])
    c[k] = 1.0
    opts = {"primal_feasibility_tolerance": TOL, "dual_feasibility_tolerance": TOL}
    sols = []
    for sign in (1.0, -1.0):
        res = linprog(sign * c, A_ub=a, b_ub=b, bounds=bounds, method="highs", options=opts)
        if not res.success:
            return None
        sols.append(res.x)
    viol = 0.0
    for x in sols:
        r = np.abs(u0 + jac @ x - y) - eps  # original units
        viol = max(viol, float(np.max(r)) / eps)
    return sols[0][k], sols[1][k], viol, sols

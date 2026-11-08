"""Numerical evidence of ambiguity for user-supplied forward maps (UNTRUSTED).

These reports are not certificates and never carry checker verdicts. A small
observed range, full-rank Jacobian, or unsuccessful search proves no uniqueness.
"""

from dataclasses import asdict, dataclass

import numpy as np


@dataclass
class AuditReport:
    """JSON-ready numerical evidence; endpoints have fresh forward evaluations.

    ``parameters[k].observed_gap`` is a gap between sampled feasible points,
    never a global upper bound. Local LP ranges describe a linear approximation.
    """

    problem: dict
    local: dict
    parameters: list[dict]
    search: dict
    evidence: str = "numerical_only"
    certified: bool = False
    limitations: tuple[str, ...] = (
        "Not a proof: forward error and floating-point error are not bounded.",
        "Search can miss disconnected feasible components and global extrema.",
        "Small observed gaps and full local rank do not prove identifiability.",
        "No feasible sample does not prove that the compatible set is empty.",
    )

    def to_dict(self):
        """Return a JSON-serializable report, distinct from certificate JSON."""
        return {"format": "twindex-numerical-audit", "version": 1, **asdict(self)}


def _array(value, name, shape=None):
    raw = np.asarray(value)
    if np.iscomplexobj(raw):
        raise ValueError(f"{name} must be real")
    array = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(array)) or (shape is not None and array.shape != shape):
        raise ValueError(f"{name} must be finite with shape {shape}")
    return array


def audit_model(forward, data, prior, epsilon, *, estimate=None, jacobian=None,
                starts=4, seed=0, max_iter=200, diff_step=1e-5):
    """Audit any deterministic ``forward(theta) -> measurements`` callable.

    Requires ``twindex[general]``. ``data`` is a nonempty vector, ``prior`` an
    (N, 2) finite box (fixed coordinates allowed), and ``epsilon`` a positive
    scalar or per-measurement vector. Only bounded componentwise noise is used.
    A supplied ``jacobian(theta)`` has shape (M, N), in physical parameter units.

    Parameters are scaled to their prior widths and residuals to epsilon. The
    reference point is the best bounded least-squares fit from ``starts`` starts
    (including ``estimate`` or the midpoint). Local SVD and LP diagnostics are
    followed by multistart nonlinear constrained endpoint searches. All accepted
    endpoints are re-evaluated without relaxing the noise or prior constraints.
    Solver success alone never establishes feasibility. Forward failures or
    malformed outputs raise; stochastic and stateful maps are unsupported.
    """
    from scipy.optimize import least_squares, linprog, minimize

    if not callable(forward) or (jacobian is not None and not callable(jacobian)):
        raise ValueError("forward and optional jacobian must be callable")
    y = _array(data, "data")
    if y.ndim != 1 or not y.size:
        raise ValueError("data must be a nonempty vector")
    box = _array(prior, "prior")
    if box.ndim != 2 or box.shape[1] != 2 or not len(box):
        raise ValueError("prior must have shape (N, 2), N >= 1")
    lo, hi = box.T
    with np.errstate(over="ignore"):
        width = hi - lo
    if np.any(width < 0) or not np.all(np.isfinite(width)):
        raise ValueError("prior widths must be finite and nonnegative")
    eps = _array(epsilon, "epsilon")
    if eps.ndim == 0:
        eps = np.full(y.shape, float(eps))
    if eps.shape != y.shape or np.any(eps <= 0):
        raise ValueError("epsilon must be positive and scalar or match data")
    for value, name in ((starts, "starts"), (max_iter, "max_iter")):
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    if not np.isfinite(diff_step) or not 0 < diff_step < 0.5:
        raise ValueError("diff_step must be finite and in (0, 0.5)")
    active = np.flatnonzero(width > 0)
    n = len(lo)
    nfree = len(active)
    theta0 = lo + width / 2 if estimate is None else _array(estimate, "estimate", (n,))
    if np.any(theta0 < lo) or np.any(theta0 > hi):
        raise ValueError("estimate must lie in prior")
    calls = 0
    runs = []
    samples = []

    def unpack(z):
        theta = lo.copy()
        theta[active] += width[active] * z
        return theta

    def evaluate(theta):
        nonlocal calls
        calls += 1
        # User solvers may reuse an output buffer on the next evaluation.
        pred = _array(forward(theta.copy()), "forward output", y.shape).copy()
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            residual = (pred - y) / eps
        if not np.all(np.isfinite(residual)):
            raise ValueError("scaled forward residual must be finite")
        return pred, residual

    def residual(z):
        return evaluate(unpack(z))[1]

    def accept(z):
        # No clipping or reuse of optimizer residuals: audit exactly this point.
        z = _array(z, "optimizer point", (nfree,))
        theta = unpack(z)
        if np.any(z < 0) or np.any(z > 1) or np.any(theta < lo) or np.any(theta > hi):
            return
        pred, r = evaluate(theta)
        misfit = float(np.max(np.abs(r)))
        if misfit <= 1:
            samples.append({"theta": theta.tolist(), "prediction": pred.tolist(),
                            "max_scaled_misfit": misfit})

    rng = np.random.default_rng(seed)
    z0 = (theta0[active] - lo[active]) / width[active]
    initial = [z0] + [rng.random(nfree) for _ in range(starts - 1)]
    fitted = []
    for z in initial:
        accept(z)
        if nfree:
            fit = least_squares(residual, z, bounds=(0, 1), max_nfev=max_iter,
                                ftol=1e-10, xtol=1e-10, gtol=1e-10)
            z = fit.x
            runs.append({"stage": "fit", "success": bool(fit.success),
                         "message": str(fit.message)})
            accept(z)
        fitted.append(z)
    reference = min(fitted, key=lambda z: np.linalg.norm(residual(z)))
    theta_ref = unpack(reference)
    pred_ref, r_ref = evaluate(theta_ref)

    if jacobian is not None:
        j = _array(jacobian(theta_ref.copy()), "jacobian", (len(y), n))
        j = j[:, active] * width[active] / eps[:, None]
    else:
        j = np.zeros((len(y), nfree))
        for k in range(nfree):
            left, right = reference.copy(), reference.copy()
            left[k] = max(0, left[k] - diff_step)
            right[k] = min(1, right[k] + diff_step)
            if right[k] == left[k]:
                raise ValueError("finite difference step is unrepresentable")
            j[:, k] = (residual(right) - residual(left)) / (right[k] - left[k])
    if not np.all(np.isfinite(j)):
        raise ValueError("scaled jacobian must be finite")
    # Preserve all right-null directions when N > M without allocating an MxM
    # left factor for observation-heavy models (e.g. sampled solution fields).
    _, singular, vh = np.linalg.svd(j, full_matrices=nfree > len(y))
    if not np.all(np.isfinite(singular)):
        raise ValueError("singular values overflowed; rescale your model")
    threshold = float(max(j.shape) * np.finfo(float).eps * singular[0]) if singular.size else 0
    rank = int(np.count_nonzero(singular > threshold))
    null = np.zeros((nfree - rank, n))
    null[:, active] = vh[rank:]
    local = {"reference": theta_ref.tolist(), "prediction": pred_ref.tolist(),
             "max_scaled_misfit": float(np.max(np.abs(r_ref))),
             "active_parameters": active.tolist(), "scaled_jacobian": j.tolist(),
             "singular_values": singular.tolist(), "rank": rank,
             "rank_threshold": threshold, "null_directions_scaled": null.tolist(),
             "linearised_ranges": []}

    # LP in d = z - reference, with dimensionless residual inequalities.
    a = np.vstack((j, -j))
    b = np.concatenate((1 - r_ref, 1 + r_ref))
    bounds = list(zip(-reference, 1 - reference, strict=True))
    lp_seeds = []
    for k in range(n):
        if width[k] == 0:
            local["linearised_ranges"].append({"parameter": k, "status": "fixed_by_prior",
                                                "range": [float(lo[k]), float(hi[k])]})
            continue
        index = int(np.flatnonzero(active == k)[0])
        c = np.zeros(nfree)
        c[index] = 1
        endpoints = []
        violations = []
        statuses = []
        for sign in (1, -1):
            result = linprog(sign * c, A_ub=a, b_ub=b, bounds=bounds, method="highs",
                             options={"primal_feasibility_tolerance": 1e-10,
                                      "dual_feasibility_tolerance": 1e-10})
            statuses.append(str(result.message))
            if result.success:
                d = result.x
                violation = max(0., float(np.max(a @ d - b)),
                                float(np.max(-reference - d)),
                                float(np.max(d - (1 - reference))))
                if violation <= 1e-8:
                    endpoints.append(float(unpack(reference + d)[k]))
                    violations.append(violation)
                    lp_seeds.append(np.clip(reference + d, 0, 1))
        local["linearised_ranges"].append({
            "parameter": k, "status": "solved" if len(endpoints) == 2 else "unavailable",
            "range": endpoints if len(endpoints) == 2 else None, "messages": statuses,
            "max_scaled_violation": max(violations) if violations else None,
        })

    # Both LP seeds and multistart fits are tried even when no feasible seed was
    # found. Local linear feasibility is never assumed to imply actual feasibility.
    seeds = fitted + lp_seeds
    for z in lp_seeds:
        accept(z)

    def constraints(z):
        r = residual(z)
        return np.concatenate((1 - r, 1 + r))

    for index, k in enumerate(active):
        for sign in (1, -1):
            objective_jac = np.zeros(nfree)
            objective_jac[index] = sign
            for z in seeds:
                result = minimize(lambda v, s=sign, i=index: s * v[i], z,
                                  jac=lambda v, c=objective_jac: c,
                                  method="SLSQP", bounds=[(0, 1)] * nfree,
                                  constraints={"type": "ineq", "fun": constraints},
                                  options={"maxiter": max_iter, "ftol": 1e-10})
                runs.append({"stage": "extreme", "parameter": int(k), "sign": sign,
                             "success": bool(result.success), "message": str(result.message)})
                accept(result.x)
    parameters = []
    for k in range(n):
        if samples:
            low = min(samples, key=lambda v: v["theta"][k])
            high = max(samples, key=lambda v: v["theta"][k])
            gap = high["theta"][k] - low["theta"][k]
            item = {"parameter": k, "status": "separated_samples_found" if gap > 0
                    else "no_separated_samples_found", "low": low, "high": high,
                    "observed_gap": gap,
                    "prior_fraction": gap / width[k] if width[k] else None}
        else:
            item = {"parameter": k, "status": "no_feasible_sample_found", "low": None,
                    "high": None, "observed_gap": None, "prior_fraction": None}
        parameters.append(item)
    return AuditReport(
        problem={"data": y.tolist(), "epsilon": eps.tolist(), "prior": box.tolist(),
                 "noise_model": "componentwise_bounded"},
        local=local, parameters=parameters,
        search={"starts": starts, "seed": seed, "max_iter": max_iter, "diff_step": diff_step,
                "forward_calls": calls, "feasible_samples": len(samples), "runs": runs},
    )

"""Numerical evidence of ambiguity for user-supplied forward maps (UNTRUSTED).

These reports are not certificates and never carry checker verdicts. A small
observed range, full-rank Jacobian, or unsuccessful search proves no uniqueness.
"""

from dataclasses import asdict, dataclass

import numpy as np

from .results import CertifiedResult, Inconclusive, NumericalEvidence, typed_certificate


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

    def typed(self) -> NumericalEvidence:
        return NumericalEvidence(self.to_dict())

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
                starts=4, seed=0, max_iter=200, diff_step=1e-5, rank_rtol=None,
                targets=None, failed=None):
    """Audit any deterministic ``forward(theta) -> measurements`` callable.

    Requires ``twindex[general]``. ``data`` is a nonempty vector, ``prior`` an
    (N, 2) finite box (fixed coordinates allowed), and ``epsilon`` a positive
    scalar or per-measurement vector. Only bounded componentwise noise is used.
    A supplied ``jacobian(theta)`` has shape (M, N), in physical parameter units.
    Default relative rank tolerance is max(1e-7, diff_step) for finite differences,
    or max(M, Nfree)*machine_epsilon for supplied derivatives. ``rank_rtol``
    overrides it; all rank diagnostics remain numerical evidence.
    ``targets`` (parameter indices) limits the nonlinear endpoint searches, the
    expensive part, to those parameters; by default every parameter is searched.
    ``failed`` (a tuple of exception types) makes a forward evaluation raising
    one of them count as a very large misfit during the search (for example an
    ODE that blows up for some parameters) instead of aborting the audit; such
    points are never accepted, and the count is reported. The reference fit
    must still evaluate.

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
    if rank_rtol is not None and (not np.isfinite(rank_rtol) or not 0 < rank_rtol < 1):
        raise ValueError("rank_rtol must be finite and in (0, 1)")
    if targets is not None:
        targets = list(targets)
        if not targets or any(isinstance(k, bool) or not isinstance(k, (int, np.integer))
                              or not 0 <= k < len(box) for k in targets):
            raise ValueError("targets must be a nonempty list of parameter indices")
    active = np.flatnonzero(width > 0)
    n = len(lo)
    nfree = len(active)
    theta0 = lo + width / 2 if estimate is None else _array(estimate, "estimate", (n,))
    if np.any(theta0 < lo) or np.any(theta0 > hi):
        raise ValueError("estimate must lie in prior")
    calls = 0
    failures = 0
    runs = []
    samples = []

    def unpack(z):
        theta = lo.copy()
        theta[active] += width[active] * z
        return theta

    def evaluate(theta, tolerate=True):
        nonlocal calls, failures
        calls += 1
        # User solvers may reuse an output buffer on the next evaluation.
        try:
            out = forward(theta.copy())
        except Exception as error:
            if not (tolerate and failed and isinstance(error, tuple(failed))):
                raise
            failures += 1
            return np.full(y.shape, np.nan), np.full(y.shape, 1e6)
        pred = _array(out, "forward output", y.shape).copy()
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
        if misfit <= 1 and np.all(np.isfinite(pred)):
            samples.append({"theta": theta.tolist(), "prediction": pred.tolist(),
                            "max_scaled_misfit": misfit})

    rng = np.random.default_rng(seed)
    z0 = (theta0[active] - lo[active]) / width[active]
    # Positive ranges spanning two or more decades (rate constants, initial
    # amounts) are sampled log-uniformly: a uniform draw on [1e-2, 1e2] almost
    # never lands below 1. Only the starting points change; the search itself
    # still works in prior-width units.
    a, b = lo[active], hi[active]
    wide = (a > 0) & (b >= 100 * np.where(a > 0, a, 1))

    def draw(u):
        z = u.copy()
        z[wide] = (a[wide] * (b[wide] / a[wide]) ** u[wide] - a[wide]) / (b[wide] - a[wide])
        return np.clip(z, 0, 1)

    initial = [z0] + [draw(rng.random(nfree)) for _ in range(starts - 1)]
    if estimate is None and np.any(wide):
        initial.insert(1, draw(np.full(nfree, 0.5)))   # the geometric midpoint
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
    if nfree:
        # Least squares can leave the worst measurement outside its bound even
        # when a fit inside every bound exists (a thin feasible set). The minimax
        # fit, min s subject to |r_i| <= s, is the most interior point: the
        # reference, LP and endpoint searches then start from inside the set.
        best = min(fitted, key=lambda z: np.linalg.norm(residual(z)))
        s0 = float(np.max(np.abs(residual(best))))
        grad = np.zeros(nfree + 1)
        grad[-1] = 1
        result = minimize(lambda v: v[-1], np.append(best, s0), jac=lambda v: grad,
                          method="SLSQP", bounds=[(0, 1)] * nfree + [(0, None)],
                          constraints={"type": "ineq", "fun": lambda v: np.concatenate(
                              (v[-1] - residual(v[:-1]), v[-1] + residual(v[:-1])))},
                          options={"maxiter": max_iter, "ftol": 1e-12})
        runs.append({"stage": "minimax", "success": bool(result.success),
                     "message": str(result.message)})
        x = np.asarray(result.x, dtype=float)
        if x.shape == (nfree + 1,) and np.all(np.isfinite(x)):   # else: ignore it
            z = np.clip(x[:-1], 0, 1)
            accept(z)
            fitted.append(z)
    reference = min(fitted, key=lambda z: (float(np.max(np.abs(residual(z)))),
                                           float(np.linalg.norm(residual(z)))))
    theta_ref = unpack(reference)
    pred_ref, r_ref = evaluate(theta_ref, tolerate=False)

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
    rtol = (float(rank_rtol) if rank_rtol is not None else
            max(j.shape) * np.finfo(float).eps if jacobian is not None else
            max(1e-7, diff_step))
    ratios = singular / singular[0] if singular.size and singular[0] else np.zeros_like(singular)
    threshold = float(rtol * singular[0]) if singular.size else 0
    rank = int(np.count_nonzero(singular > threshold))
    null = np.zeros((nfree - rank, n))
    null[:, active] = vh[rank:]
    local = {"reference": theta_ref.tolist(), "prediction": pred_ref.tolist(),
             "max_scaled_misfit": float(np.max(np.abs(r_ref))),
             "active_parameters": active.tolist(), "scaled_jacobian": j.tolist(),
             "singular_values": singular.tolist(), "rank": rank,
             "rank_threshold": threshold, "rank_rtol": rtol,
             "derivative_source": "supplied" if jacobian is not None else "finite_difference",
             "singular_value_ratios": ratios.tolist(),
             "null_direction_meaning": "numerically rank-deficient directions (ratio <= rank_rtol)",
             "null_directions_scaled": null.tolist(),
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
                    # Every parameter's LP endpoint seeds the searches, also
                    # with targets: pushing another parameter to its limit is
                    # often what reaches the target's extreme.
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

    ref_misfit = float(np.max(np.abs(r_ref)))

    def pull_back(z):
        # An optimizer converging onto an active bound lands within its
        # tolerance of it, often just outside. Step back towards the strictly
        # feasible reference by geometrically growing amounts and keep the first
        # point that fits. Only small steps: the feasible set may be curved, so
        # the straight segment to the reference can leave it in the middle.
        # The point is then audited by accept() like any other.
        z = np.clip(_array(z, "optimizer point", (nfree,)), 0, 1)
        if ref_misfit >= 1 or float(np.max(np.abs(residual(z)))) <= 1:
            return z
        step = 1e-12
        while step <= 1e-2:
            trial = z + step * (reference - z)
            if float(np.max(np.abs(residual(trial)))) <= 1:
                return trial
            step *= 4
        return z

    for index, k in enumerate(active):
        if targets is not None and k not in targets:
            continue
        for sign in (1, -1):
            objective_jac = np.zeros(nfree)
            objective_jac[index] = sign

            def search(z, stage, s=sign, i=index, c=objective_jac, param=int(k)):
                result = minimize(lambda w: s * w[i], z, jac=lambda w: c,
                                  method="SLSQP", bounds=[(0, 1)] * nfree,
                                  constraints={"type": "ineq", "fun": constraints},
                                  options={"maxiter": max_iter, "ftol": 1e-10})
                runs.append({"stage": stage, "parameter": param, "sign": s,
                             "success": bool(result.success), "message": str(result.message)})
                accept(pull_back(result.x))

            for z in seeds:
                search(z, "extreme")
            # Continuation: on a thin curved feasible set a search stalls part
            # way along it. Restart from the best feasible point so far (inside
            # the set after pull_back) while that keeps moving the endpoint.
            for _ in range(3):
                if not samples:
                    break
                best = max(samples, key=lambda v, s=sign: s * v["theta"][k])
                before = sign * best["theta"][k]
                search((np.array(best["theta"])[active] - lo[active]) / width[active],
                       "continuation")
                after = max(sign * v["theta"][k] for v in samples)
                if after - before <= 1e-9 * width[k]:
                    break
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
                "targets": None if targets is None else [int(k) for k in targets],
                "forward_calls": calls, "failed_evaluations": failures,
                "feasible_samples": len(samples), "runs": runs},
    )


@dataclass
class CertifiedAuditResult:
    """Separate numerical snapshot and exact replay attempts, including failures."""

    numerical: dict
    certified: list[dict]

    def typed(self, *, depth: int = 6) -> tuple[CertifiedResult | Inconclusive, ...]:
        """One independently replayed outcome per audited coordinate.

        The numerical snapshot stays separate at .numerical; no endpoint or
        failed generation is silently promoted to a certificate.
        """
        outcomes = []
        for section in self.certified:
            attempts = section.get('attempts', [])
            candidates = [a['certificate'] for a in attempts if 'certificate' in a]
            if candidates:
                outcomes.append(typed_certificate(candidates[-1], depth=depth))
            else:
                reasons = tuple(a['generation_error'] for a in attempts if 'generation_error' in a)
                outcomes.append(Inconclusive('INCONCLUSIVE_INSUFFICIENT_BOUND', reasons or
                                             ('No candidate certificate generated.',)))
        return tuple(outcomes)

    def to_dict(self):
        return {"format": "twindex-certified-audit", "version": 1,
                **asdict(self)}


def certify_audit(report, problem, theta_map=None, *, target_map=None, n=32,
                  depth=6, shrink_factors=("1", "9/10", "1/2"), digits=12):
    """Replay numerical endpoints against an explicitly supplied exact 1-D Problem.

    The caller asserts correspondence of the callable and exact problem. This
    function cannot establish that assertion. By default coordinates correspond
    in order. A custom theta_map requires target_map[k], the exact target index
    to certify for audit coordinate k. A map need not preserve separation: each
    claim uses the actual mapped rational gap. No upper bound is attempted.
    """
    from dataclasses import replace
    from fractions import Fraction

    from .candidate import to_candidate
    from .certificate import make_pair_certificate
    from .checker import Verdict, check_certificate
    from .model import Problem
    from .poly import Poly
    from .rational import parse_rational
    from .solver import solve_bvp

    if not isinstance(report, AuditReport) or not isinstance(problem, Problem):
        raise ValueError("requires an AuditReport and an explicit exact 1-D Problem")
    if isinstance(digits, bool) or not isinstance(digits, int) or not 1 <= digits <= 30:
        raise ValueError("digits must be an integer in 1..30")
    count = len(report.parameters)
    if theta_map is None:
        if count != problem.model.num_params:
            raise ValueError("coordinate counts differ; provide theta_map and target_map")
        def theta_map(theta):
            return theta
        if target_map is None:
            target_map = list(range(count))
    if not callable(theta_map) or target_map is None or len(target_map) != count:
        raise ValueError("custom theta_map requires one exact target_map index per parameter")
    problems = [replace(problem, target=k) for k in target_map]
    factors = tuple(parse_rational(f) for f in shrink_factors)
    if not factors or any(not 0 < f <= 1 for f in factors):
        raise ValueError("shrink_factors must be exact rationals in (0, 1]")

    def rationalise(theta):
        values = _array(theta_map(np.array(theta, dtype=float).copy()), "theta_map output",
                        (problem.model.num_params,))
        return tuple(Fraction(format(float(v), f".{digits}f")) for v in values)

    reference = rationalise(report.local["reference"])
    sections = []
    for item, exact_problem in zip(report.parameters, problems, strict=True):
        section = {"audit_parameter": item["parameter"], "exact_target": exact_problem.target,
                   "attempts": [], "status": "no_endpoints"}
        sections.append(section)
        if item["low"] is None or item["high"] is None:
            continue
        endpoints = [rationalise(item[key]["theta"]) for key in ("low", "high")]
        section["status"] = "not_certified"
        for factor in factors:
            thetas = [tuple(r + factor * (v - r)
                            for r, v in zip(reference, endpoint, strict=True))
                      for endpoint in endpoints]
            attempt = {"shrink_factor": str(factor),
                       "theta": [[str(v) for v in theta] for theta in thetas]}
            section["attempts"].append(attempt)
            try:
                witnesses = []
                for theta in thetas:
                    p = Poly(to_candidate(solve_bvp(theta, n=n, model=problem.model),
                                          boundary=problem.model.boundary))
                    witnesses.append((theta, p))
                k = exact_problem.target
                gap = abs(witnesses[1][0][k] - witnesses[0][0][k])
                cert = make_pair_certificate(exact_problem, *witnesses, gap)
                replay = check_certificate(cert, depth=depth)
                attempt.update(certificate=cert, replay=replay.to_dict())
                if replay.verdict is Verdict.VALID:
                    section["status"] = "certified_pair"
                    break
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as error:
                attempt["generation_error"] = str(error)
    return CertifiedAuditResult(report.to_dict(), sections)

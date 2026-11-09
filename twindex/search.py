"""Untrusted, deterministic local witness search; every output is checked exactly.

This is a heuristic lower-bound search, with no claim of global optimality.
Adaptive SIVIA retains every undecided box in a certified outer enclosure.
"""
from fractions import Fraction

import numpy as np
from numpy.polynomial.chebyshev import chebval

from . import __version__
from .branching import POLICIES, choose_axis
from .candidate import to_candidate
from .certificate import make_pair_certificate
from .checker import Verdict, check_certificate, check_witness
from .model import V1_MODEL, Problem
from .poly import Poly
from .rational import parse_rational
from .solver import solve_bvp


def _rounded(values, digits):
    return tuple(Fraction(f"{float(v):.{digits}f}") for v in values)


def make_problem(theta_bar, sensors, eps, box, *, target=0, model=V1_MODEL, n=48, digits=12):
    """Round synthetic data to decimals and certify the generating parameter.

    Raises RuntimeError if rounding or the candidate prevents exact certification.
    """
    theta = tuple(parse_rational(v) for v in theta_bar)
    xs = tuple(parse_rational(x) for x in sensors)
    coeffs = solve_bvp(theta, n=n, model=model)
    data = _rounded(chebval(2 * np.array(xs, dtype=float) - 1, coeffs), digits)
    problem = Problem.build(xs, data, eps, box, target, model)
    report = check_witness(problem, theta, Poly(to_candidate(coeffs, boundary=model.boundary)))
    if report.verdict is not Verdict.VALID:
        raise RuntimeError(f"synthetic-data seed did not certify: {report.reasons}")
    return problem


def find_pair(problem, *, seed=None, n=48, rounds=3, digits=6, depth=6):
    """Locally enlarge the target gap, rationalise, then certify both witnesses.

    Start from a feasible seed (default: prior midpoint). Use target-coordinate
    steps and least-squares sensor compensation in the other coordinates.
    Bisection accepts only numerical sensor deviations below 0.9 epsilon.
    Final exact checks also require rho/8 <= epsilon/10. Failure raises;
    numerical feasibility alone never produces an output certificate.
    """
    if rounds < 1 or digits < 0:
        raise ValueError("rounds must be positive and digits nonnegative")
    lo, hi = np.array(problem.box, dtype=float).T
    start = (lo + hi) / 2 if seed is None else np.array(seed, dtype=float)
    if start.shape != (problem.model.num_params,) or not np.all(np.isfinite(start)):
        raise ValueError("seed must contain model.num_params finite parameters")
    xs = np.array(problem.sensors, dtype=float)
    y = np.array(problem.data, dtype=float)
    limit = 0.9 * float(problem.epsilon)
    k = problem.target
    others = [j for j in range(problem.model.num_params) if j != k]

    def values(t):
        return chebval(2 * xs - 1, solve_bvp(t, n=n, model=problem.model))

    def feasible(t):
        return (np.all(t >= lo) and np.all(t <= hi)
                and np.max(np.abs(values(t) - y)) <= limit)

    if not feasible(start):
        raise RuntimeError("seed is outside the prior or lacks the numerical safety margin")
    endpoints = []
    for sign in (-1, 1):
        t = start.copy()
        for _ in range(rounds):
            base = values(t)
            jac = np.empty((len(xs), problem.model.num_params))
            for j in range(problem.model.num_params):
                h = max(1e-3, abs(t[j]) * 1e-4)
                probe = t.copy()
                probe[j] += h
                jac[:, j] = (values(probe) - base) / h
            compensated = np.zeros(problem.model.num_params)
            compensated[k] = sign
            compensated[others] = np.linalg.lstsq(
                jac[:, others], -sign * jac[:, k], rcond=None
            )[0]
            direct = np.zeros(problem.model.num_params)
            direct[k] = sign
            for direction in (compensated, direct):
                caps = [(hi[j] - t[j]) / v if v > 0 else (lo[j] - t[j]) / v
                        for j, v in enumerate(direction) if v != 0]
                left, right = 0.0, max(0.0, min(caps))
                for _ in range(28):
                    step = (left + right) / 2
                    if feasible(t + step * direction):
                        left = step
                    else:
                        right = step
                t += left * direction
        theta = _rounded(t, digits)
        p = Poly(to_candidate(
            solve_bvp(theta, n=n, model=problem.model), boundary=problem.model.boundary
        ))
        report = check_witness(problem, theta, p, depth)
        if (report.verdict is not Verdict.VALID
                or Fraction(report.details['rho']) / 8 > problem.epsilon / 10):
            raise RuntimeError(f"search endpoint did not certify with residual budget: {report}")
        endpoints.append((theta, p))
    gap = abs(endpoints[0][0][k] - endpoints[1][0][k])
    if gap == 0:
        raise RuntimeError("search found no positive target gap")
    cert = make_pair_certificate(
        problem, *endpoints, gap,
        provenance={"generator": f"twindex.search {__version__}",
                    "notes": "Local heuristic; no global optimality claim."},
    )
    if check_certificate(cert, depth).verdict is not Verdict.VALID:
        raise RuntimeError("final pair certificate failed exact replay")
    return cert


def sivia(problem, max_leaves=64, min_width="1/100", *, n=32, depth=6,
          candidate_factory=None, affine=None, mode="auto", priority="width",
          branching_policy="widest"):
    """Build a bounded adaptive paving, then replay every claim exactly.

    Bisect the widest coordinate (target first on ties), processing boxes with
    the widest target projection first. Numerical failures and budget-limited
    boxes remain unresolved, so even an unfinished search has an honest upper
    bound. ``candidate_factory(center)`` may supply an alternative exact Poly.
    ``mode`` selects auto (monotone when its hypotheses certify, else affine),
    monotone, affine, or plain. The legacy ``affine`` flag explicitly selects
    affine/plain and cannot be combined with a non-auto mode.
    Affine mode tries undecided plain boxes with centred
    finite-difference sensitivities of exact candidates. Probes stay in the
    prior; fixed coordinates use zero sensitivities. Failed probes or oversized
    expansions fall back to the plain result. No convergence or tightness is
    promised by this heuristic. ``priority="boundary"`` processes boxes nearest
    the prior target endpoints first, to focus on tightening the outer diameter.
    """
    import heapq
    from itertools import count

    from .affine import sensor_range
    from .certificate import MAX_PAVING_DEPTH, MAX_PAVING_NODES, make_paving_certificate
    from .checker import check_box, monotone_hypotheses

    if branching_policy not in POLICIES:
        raise ValueError(f"branching_policy must be one of {POLICIES}")

    def split_forward(theta):
        coeffs = solve_bvp(theta, n=n, model=problem.model)
        return chebval(2*np.asarray(problem.sensors, dtype=float)-1, coeffs)

    if priority not in ("width", "boundary"):
        raise ValueError("priority must be width or boundary")

    if mode not in ("auto", "monotone", "affine", "plain"):
        raise ValueError("mode must be auto, monotone, affine or plain")
    if affine is not None:
        if not isinstance(affine, bool) or mode != "auto":
            raise ValueError("affine must be a bool and cannot be combined with mode")
        mode = "affine" if affine else "plain"
    if mode in ("auto", "monotone"):
        verdict, reason = monotone_hypotheses(problem, depth)
        if mode == "monotone" and verdict is not Verdict.VALID:
            raise ValueError(reason)
        mode = "monotone" if verdict is Verdict.VALID else "affine"
    width_limit = parse_rational(min_width)
    if (isinstance(max_leaves, bool) or not isinstance(max_leaves, int)
            or not 1 <= max_leaves <= (MAX_PAVING_NODES + 1) // 2):
        raise ValueError("max_leaves must be a positive integer within the schema node limit")
    if width_limit <= 0 or depth < 0:
        raise ValueError("min_width must be positive and depth nonnegative")
    if candidate_factory is None:
        def candidate_factory(center):
            return Poly(to_candidate(
                solve_bvp(center, n=n, model=problem.model), boundary=problem.model.boundary
            ))

    corner_cache = {}

    def corner_candidate(theta):
        if theta not in corner_cache:
            candidate = candidate_factory(theta)
            if not isinstance(candidate, Poly):
                raise ValueError("candidate_factory must return a Poly")
            corner_cache[theta] = candidate
        return corner_cache[theta]

    tree = {}
    queue = []
    serial = count()
    candidates = []
    indices = {}
    finished = []
    leaf_count = 1
    k = problem.target

    def enqueue(box, node, level):
        width = box[k][1] - box[k][0]
        distance = min(box[k][0] - problem.box[k][0], problem.box[k][1] - box[k][1])
        rank = (distance if priority == "boundary" else Fraction(0), -width)
        heapq.heappush(queue, (rank, next(serial), box, node, level))

    def classify(center, half, p, sens=(), corners=None):
        if sens:
            ranges = [sensor_range(p, sens, half, x) for x in problem.sensors]
            # If even zero residual cannot close either sufficient test, no
            # expansion can help. This shortcut only retains unresolved boxes.
            could_be_outside = any(lo - y > problem.epsilon or y - hi > problem.epsilon
                                   for (lo, hi), y in zip(ranges, problem.data, strict=True))
            could_be_inside = all(max(abs(lo - y), abs(hi - y)) <= problem.epsilon
                                  for (lo, hi), y in zip(ranges, problem.data, strict=True))
            if not could_be_outside and not could_be_inside:
                return "unresolved"
        report = check_box(problem, center, half, p, "inside", depth,
                           sensitivities=sens, corners=corners)
        if report.verdict is Verdict.VALID:
            return "inside"
        # INCONCLUSIVE for inside also means outside is undecided. Only
        # retry INVALID reports: these may prove disjointness or reject
        # malformed input. Never interpret INVALID alone as exclusion.
        if (report.verdict is Verdict.INVALID
                and check_box(problem, center, half, p, "outside", depth,
                              sensitivities=sens, corners=corners).verdict is Verdict.VALID):
            return "outside"
        return "unresolved"

    enqueue(problem.box, tree, 0)
    while queue:
        _, _, box, node, level = heapq.heappop(queue)
        center = tuple((lo + hi) / 2 for lo, hi in box)
        half = tuple((hi - lo) / 2 for lo, hi in box)
        status = "unresolved"
        sensitivities = ()
        corners = None

        failures = (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError)
        try:
            if mode == "monotone":
                corners = (corner_candidate(tuple(lo for lo, _ in box)),
                           corner_candidate(tuple(hi for _, hi in box)))
                p = None
                # Numerical screen can only retain a box as unresolved. Every
                # inside/outside label still requires a VALID exact report.
                xs = np.array(problem.sensors, dtype=float)
                y = np.array(problem.data, dtype=float)
                lower = np.polynomial.polynomial.polyval(
                    xs, [float(v) for v in corners[1].coeffs] or [0.0])
                upper = np.polynomial.polynomial.polyval(
                    xs, [float(v) for v in corners[0].coeffs] or [0.0])
                eps = float(problem.epsilon)
                margin = eps / 10
                likely_outside = np.any(lower > y + eps - margin) or np.any(
                    upper < y - eps + margin)
                likely_inside = np.all(lower >= y - eps - margin) and np.all(
                    upper <= y + eps + margin)
                if likely_outside or likely_inside:
                    wanted = "outside" if likely_outside else "inside"
                    report = check_box(problem, center, half, None, wanted, depth,
                                       corners=corners)
                    if report.verdict is Verdict.VALID:
                        status = wanted
                    elif report.verdict is Verdict.INVALID:
                        status = classify(center, half, None, corners=corners)
            else:
                p = candidate_factory(center)
                if not isinstance(p, Poly):
                    raise ValueError("candidate_factory must return a Poly")
                status = classify(center, half, p)
            if status == "unresolved" and mode == "affine":
                sens = []
                for j, h in enumerate(half):
                    if h == 0:
                        sens.append(Poly())
                        continue
                    step = min(Fraction(1, 10), h)
                    plus, minus = list(center), list(center)
                    plus[j] += step
                    minus[j] -= step
                    sp, sm = candidate_factory(tuple(plus)), candidate_factory(tuple(minus))
                    if not isinstance(sp, Poly) or not isinstance(sm, Poly):
                        raise ValueError("candidate_factory must return a Poly")
                    sens.append((sp - sm).scale(1 / (2 * step)))
                status = classify(center, half, p, sens)
                if status != "unresolved":
                    sensitivities = tuple(sens)
        except failures:
            # Failed numerics or an oversized expansion never exclude a box.
            pass
        if status != "unresolved":
            def register(poly):
                key = poly.coeffs
                if key not in indices:
                    indices[key] = len(candidates)
                    candidates.append(poly)
                return indices[key]

            if corners is not None:
                node.update(status=status, corners=[register(poly) for poly in corners])
            else:
                node.update(status=status, p=register(p))
            if sensitivities:
                node["s"] = [register(s) for s in sensitivities]
        else:
            widths = [hi - lo for lo, hi in box]
            axis = choose_axis(box, problem.box, k, branching_policy,
                               forward=split_forward, noise=[problem.epsilon]*len(problem.sensors),
                               target_ties=True)
            if (axis is not None and leaf_count < max_leaves and widths[axis] > width_limit
                    and level < MAX_PAVING_DEPTH):
                midpoint = center[axis]
                children = [{}, {}]
                node.update(split=axis, at=midpoint, children=children)
                for side, child in enumerate(children):
                    child_box = list(box)
                    lo, hi = box[axis]
                    child_box[axis] = (lo, midpoint) if side == 0 else (midpoint, hi)
                    enqueue(tuple(child_box), child, level + 1)
                leaf_count += 1
                continue
            node.update(status="unresolved")
        finished.append((box, status))

    def diameter(boxes):
        return max(b[k][1] for b in boxes) - min(b[k][0] for b in boxes)

    inside = [box for box, status in finished if status == "inside"]
    outer = [box for box, status in finished if status != "outside"]
    cert = make_paving_certificate(
        problem, candidates, tree, diameter(outer) if outer else Fraction(0),
        diameter(inside) if inside else None,
        provenance={"generator": f"twindex.search.sivia {__version__}",
                    "notes": f"Mode {mode}; priority {priority}; policy {branching_policy}; "
                             "unresolved leaves retained."},
    )
    report = check_certificate(cert, depth)
    if report.verdict is not Verdict.VALID:
        raise RuntimeError(f"final paving failed exact replay: {report.reasons}")
    return cert

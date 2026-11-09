"""Untrusted axis-aligned ODE set inversion; every exclusion is replayed exactly."""
from collections import deque
from fractions import Fraction

from .checker import Verdict, check_certificate
from .ode import ODECandidate
from .ode_bounds import check_box_ode, make_certificate_bounds_ode
from .rational import format_rational, parse_rational


def sivia_ode(problem, *, max_leaves=64, min_width='1/100', depth=6,
              candidate_factory=None, fit_options=None):
    """Return a freshly checked full-prior upper-bound certificate and Report.

    candidate_factory(problem, box) may return a theta-independent ODECandidate.
    The default integrates at the midpoint, trying several uniform tube radii.
    Integration/tube failure retains the leaf or subdivides; it never excludes it.
    Runtime is exponential in parameter dimension. No nonemptiness or L is implied.
    """
    if type(max_leaves) is not int or not 1 <= max_leaves <= 100000:
        raise ValueError('max_leaves must be an integer in 1..100000')
    min_width = parse_rational(min_width)
    if min_width <= 0 or type(depth) is not int or not 0 <= depth <= 30:
        raise ValueError('min_width must be positive and depth an integer in 0..30')
    options = dict(fit_options or {})
    tree = {'status': 'unresolved'}
    queue = deque([(tree, problem.box, 0)])
    candidates, outer, leaves = [], [], 1
    while queue:
        node, box, level = queue.popleft()
        cand = None
        try:
            if candidate_factory is not None:
                proposal = candidate_factory(problem, box)
                trials = [proposal]
            else:
                from .solver_ode import candidate_ode
                theta = [(a+b)/2 for a, b in box]
                proposal = candidate_ode(problem.model, theta, max(problem.horizon, Fraction(1)),
                                         **options)
                trials = [ODECandidate(proposal.breaks, proposal.pieces, radius, proposal.scales)
                          for radius in (Fraction(1, 1000), Fraction(1, 10),
                                         Fraction(1), Fraction(10))]
            for trial in trials:
                if check_box_ode(problem, box, trial, depth).verdict is Verdict.VALID:
                    cand = trial
                    break
        except (ValueError, RuntimeError, ArithmeticError):
            pass
        if cand is not None and len(candidates) >= 10000:
            outer.append(box[problem.target])
            continue
        if cand is not None:
            node.update(status='outside', candidate=len(candidates))
            candidates.append(cand)
            continue
        axis = max(range(len(box)), key=lambda j: box[j][1]-box[j][0])
        lo, hi = box[axis]
        if leaves >= max_leaves or hi-lo <= min_width or level >= 200:
            outer.append(box[problem.target])
            continue
        at = (lo+hi)/2
        left, right = list(box), list(box)
        left[axis], right[axis] = (lo, at), (at, hi)
        children = [{'status': 'unresolved'}, {'status': 'unresolved'}]
        node.clear()
        node.update(split=axis, at=format_rational(at), children=children)
        queue.extend([(children[0], tuple(left), level+1), (children[1], tuple(right), level+1)])
        leaves += 1
    upper = max(b for _, b in outer)-min(a for a, _ in outer) if outer else Fraction(0)
    cert = make_certificate_bounds_ode(problem, candidates, tree, upper)
    report = check_certificate(cert, depth)
    if report.verdict is not Verdict.VALID:
        raise RuntimeError('generated upper-bound certificate failed exact replay')
    return cert, report

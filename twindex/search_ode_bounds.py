"""Untrusted axis-aligned ODE set inversion; every exclusion is replayed exactly."""
import json
from collections import Counter, deque
from fractions import Fraction
from time import perf_counter

from .branching import POLICIES, choose_axis
from .checker import Verdict, check_certificate
from .ode import ODECandidate
from .ode_bounds import check_box_ode, make_certificate_bounds_ode
from .rational import format_rational, parse_rational
from .telemetry import SearchTelemetry, rational, volume


def sivia_ode(problem, *, max_leaves=64, min_width='1/100', depth=6,
              candidate_factory=None, fit_options=None, telemetry=None,
              branching_policy="widest"):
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
    if branching_policy not in POLICIES:
        raise ValueError(f'branching_policy must be one of {POLICIES}')
    forward = None
    if branching_policy == 'sensitivity-guided':
        from .solver_ode import ode_forward
        forward = ode_forward(problem)
    stats = SearchTelemetry('sivia_ode')
    stats.data['branching_policy'] = branching_policy
    options = dict(fit_options or {})
    processed = outside = 0
    excluded_volume = Fraction(0)
    stops = Counter()
    retained = []
    active = {id(problem.box): problem.box[problem.target]}

    def snapshot():
        projections = list(active.values()) + retained
        hull = ([min(a for a, _ in projections), max(b for _, b in projections)]
                if projections else None)
        stats.data['history'].append({
            'elapsed_seconds': perf_counter()-stats.start, 'processed_boxes': processed,
            'outside_boxes': outside, 'lower': None,
            'hull': [rational(x) for x in hull] if hull else None,
            'upper': rational(hull[1]-hull[0] if hull else Fraction(0)),
            'excluded_volume': rational(excluded_volume)})

    snapshot()
    tree = {'status': 'unresolved'}
    queue = deque([(tree, problem.box, 0)])
    candidates, outer, leaves = [], [], 1
    while queue:
        node, box, level = queue.popleft()
        active.pop(id(box), None)
        processed += 1
        cand = None
        try:
            with stats.stage('candidate_generation'):
                if candidate_factory is not None:
                    proposal = candidate_factory(problem, box)
                    trials = [proposal]
                else:
                    from .solver_ode import candidate_ode
                    theta = [(a+b)/2 for a, b in box]
                    proposal = candidate_ode(
                        problem.model, theta, max(problem.horizon, Fraction(1)), **options)
                    trials = [ODECandidate(
                        proposal.breaks, proposal.pieces, radius, proposal.scales)
                              for radius in (Fraction(1, 1000), Fraction(1, 10),
                                             Fraction(1), Fraction(10))]
            for trial in trials:
                with stats.stage('box_verification'):
                    trial_report = check_box_ode(problem, box, trial, depth)
                if trial_report.verdict is Verdict.VALID:
                    cand = trial
                    break
                for reason in trial_report.reasons:
                    stats.reject(reason)
        except (ValueError, RuntimeError, ArithmeticError) as error:
            stats.reject(f'{type(error).__name__}: {error}')
        if cand is not None and len(candidates) >= 10000:
            outer.append(box[problem.target])
            retained.append(box[problem.target])
            stops['candidate_limit'] += 1
            continue
        if cand is not None:
            node.update(status='outside', candidate=len(candidates))
            candidates.append(cand)
            outside += 1
            excluded_volume += volume(box)
            if processed & (processed-1) == 0:
                snapshot()
            continue
        with stats.stage('split_selection'):
            axis = choose_axis(box, problem.box, problem.target, branching_policy,
                               forward=forward, noise=[problem.bound(i)
                                                      for i in range(len(problem.measurements))])
        if axis is None:
            outer.append(box[problem.target])
            retained.append(box[problem.target])
            stops['fixed_box'] += 1
            continue
        lo, hi = box[axis]
        if leaves >= max_leaves or hi-lo <= min_width or level >= 200:
            outer.append(box[problem.target])
            retained.append(box[problem.target])
            stops['max_leaves' if leaves >= max_leaves else
                  'min_width' if hi-lo <= min_width else 'depth_limit'] += 1
            continue
        at = (lo+hi)/2
        left, right = list(box), list(box)
        left[axis], right[axis] = (lo, at), (at, hi)
        children = [{'status': 'unresolved'}, {'status': 'unresolved'}]
        node.clear()
        node.update(split=axis, at=format_rational(at), children=children)
        left, right = tuple(left), tuple(right)
        active[id(left)], active[id(right)] = left[problem.target], right[problem.target]
        queue.extend([(children[0], left, level+1), (children[1], right, level+1)])
        leaves += 1
        if processed & (processed-1) == 0:
            snapshot()
    upper = max(b for _, b in outer)-min(a for a, _ in outer) if outer else Fraction(0)
    cert = make_certificate_bounds_ode(problem, candidates, tree, upper)
    with stats.stage('final_replay'):
        report = check_certificate(cert, depth)
    snapshot()
    stats.finish(telemetry, processed_boxes=processed, leaf_boxes=leaves,
                 outside_boxes=outside, unresolved_boxes=len(outer),
                 prior_volume=rational(volume(problem.box)),
                 excluded_volume=rational(excluded_volume),
                 unresolved_volume=rational(volume(problem.box)-excluded_volume),
                 upper=rational(upper), hull=report.details.get('hull'),
                 certificate_bytes=len(json.dumps(cert).encode()),
                 termination_reason='all_excluded' if not outer else
                 'max_leaves' if stops['max_leaves'] else
                 'candidate_limit' if stops['candidate_limit'] else 'resolution_limit',
                 stop_counts=dict(stops), replay_verdict=report.verdict.value)
    if report.verdict is not Verdict.VALID:
        raise RuntimeError('generated upper-bound certificate failed exact replay')
    return cert, report

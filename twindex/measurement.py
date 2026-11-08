"""ODE twin discrimination suggestions; no diameter or optimal-design claims.

Ranking is heuristic. The optional separation statement uses fresh exact witness
replays and rational observable enclosures; it excludes at least one fixed twin
for any future datum, never the rest of the compatible parameter set.
"""
from fractions import Fraction

from .checker import Verdict
from .ode import check_pair_ode
from .rational import parse_rational


def observable_value(model, candidate, name, t):
    return model.observable(name)(dict(zip(model.states, candidate(t), strict=True)))


def observable_error(model, candidate, name, t, report):
    """Exact bound at t from a VALID witness replay, including weighted observables."""
    if report['verdict'] != 'VALID':
        raise ValueError('observable enclosure requires a VALID witness replay')
    k = next((k for k, (a, b) in enumerate(zip(candidate.breaks[:-1],
                                              candidate.breaks[1:], strict=True))
              if a <= t <= b), None)
    if k is None:
        raise ValueError('time lies outside the candidate horizon')
    row = report['details']['segments'][k]
    entry, rho, mu = (parse_rational(row[key]) for key in ('entry_error', 'rho', 'mu'))
    s = t - candidate.breaks[k]
    bound = entry / (1 - mu * s) + rho * s / (1 - max(mu, Fraction(0)) * s)
    weight = sum((abs(c) * candidate.scales[e.index(1)]
                  for e, c in model.observable(name).terms.items() if any(e)), Fraction(0))
    return weight * bound


def rank_measurement_times(problem, pair, candidate_times, *, observables=None, depth=6):
    """Rank (time, observable) by polynomial separation / epsilon, highest first.

    ``pair`` is two ``(theta, ODECandidate)`` witnesses; fresh replay must be VALID.
    Times must be exact rationals within both candidate horizons. By default rank
    every model observable. Returned scores/differences/error bounds are Fractions.
    ``separates_twins`` proves only: every future datum with this same absolute
    noise bound is incompatible with at least one of these two fixed parameters.
    It uses the strict inequality difference > 2*epsilon + error1 + error2.
    """
    if not isinstance(pair, (tuple, list)) or len(pair) != 2:
        raise ValueError('pair must contain two witnesses')
    replay = check_pair_ode(problem, *pair, 0, depth)
    if replay.verdict is not Verdict.VALID:
        raise ValueError('measurement ranking requires a freshly VALID pair')
    names = [n for n, _ in problem.model.observables] if observables is None else list(observables)
    for name in names:
        problem.model.observable(name)
    rows = []
    for t in candidate_times:
        t = parse_rational(t)
        if t < 0 or any(t > c.breaks[-1] for _, c in pair):
            raise ValueError('time lies outside the common candidate horizon')
        for name in names:
            values = [observable_value(problem.model, c, name, t) for _, c in pair]
            errors = [observable_error(problem.model, c, name, t, r)
                      for (_, c), r in zip(pair, replay.details['witnesses'], strict=True)]
            diff = abs(values[0] - values[1])
            rows.append({'time': t, 'observable': name, 'score': diff / problem.epsilon,
                         'difference': diff, 'error_bounds': tuple(errors),
                         'separates_twins': diff > 2 * problem.epsilon + sum(errors)})
    return sorted(rows, key=lambda r: r['score'], reverse=True)

"""End-to-end tests for the untrusted polynomial ODE workflow."""
from fractions import Fraction as Q

import pytest

from twindex.checker import Verdict
from twindex.ode import ODEModel, ODEProblem, check_pair_ode
from twindex.solver_ode import candidate_ode, find_pair_ode, fit_witness_ode, ode_forward


def linear_problem(horizon=1):
    model = ODEModel(['u'], ['a', 'b'], ['a+b'], [0])
    return ODEProblem(model, ((Q(horizon), 'u', Q(horizon)),), Q(1, 100),
                      ((Q(0), Q(1)), (Q(0), Q(1))))


def test_audit_proposals_produce_exact_positive_pair():
    prob = linear_problem()
    w1, w2, rep, audit = find_pair_ode(
        prob, estimate=[.5, .5], starts=1, max_iter=20,
        fit_options={'segments': 1, 'degree': 3, 'max_segments': 2, 'max_degree': 5})
    assert audit.certified is False
    assert rep.verdict is Verdict.VALID
    assert abs(w1[0][0] - w2[0][0]) > Q(9, 10)
    assert check_pair_ode(prob, w1, w2, Q(9, 10)).verdict is Verdict.VALID


def test_refine_segments_when_positive_log_norm_requires_it():
    model = ODEModel(['u'], ['a'], ['a*u'], [1])
    # exp(2), with wide enough data error to isolate the tube condition.
    prob = ODEProblem(model, ((Q(2), 'u', Q('7.3890561')),), Q(1, 10), ((1, 1),))
    cand, rep = fit_witness_ode(prob, [1], segments=1, degree=8,
                               max_segments=16, max_degree=16, scales='auto')
    assert rep.verdict is Verdict.VALID
    assert len(cand.pieces) > 2  # mu*h >= 1 for the first two attempted meshes


def test_zero_time_measurement_and_exact_failure():
    prob = linear_problem(0)
    _, rep = fit_witness_ode(prob, [0, 1], segments=1, degree=3,
                             max_segments=1, max_degree=3)
    assert rep.verdict is Verdict.VALID
    prob = linear_problem()
    _, rep = fit_witness_ode(prob, [0, 0], segments=1, degree=3,
                             max_segments=1, max_degree=3)
    assert rep.verdict is Verdict.INVALID


def test_exhausted_tube_is_inconclusive():
    model = ODEModel(['u'], ['a'], ['a*u'], [1])
    prob = ODEProblem(model, ((Q(1), 'u', Q('2.71828')),), Q(1, 10), ((1, 1),))
    _, rep = fit_witness_ode(prob, [1], segments=1, degree=1,
                             max_segments=1, max_degree=1, bits=8, deltas=[Q(1, 10**30)])
    assert rep.verdict is Verdict.INCONCLUSIVE


def test_explicit_weights_and_observable_adapter():
    model = ODEModel(['x', 'y'], ['k'], ['k', '2*k'], [0, 0], {'z': '3*x-y+2'})
    prob = ODEProblem(model, ((Q(1), 'z', Q(3)),), Q(1, 100), ((1, 1),))
    c, r = fit_witness_ode(prob, [1], segments=2, degree=3,
                           max_segments=2, max_degree=3, scales=[1, 2])
    assert c.scales == (Q(1), Q(2))
    assert r.verdict is Verdict.VALID
    assert ode_forward(prob)([1])[0] == pytest.approx(3)


@pytest.mark.parametrize('kwargs', [dict(segments=0), dict(degree=0), dict(bits=True)])
def test_candidate_controls_rejected_before_integration(kwargs):
    with pytest.raises(ValueError):
        candidate_ode(linear_problem().model, [0, 1], 1, **kwargs)

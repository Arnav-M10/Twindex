"""End-to-end tests for the untrusted polynomial ODE workflow."""
from fractions import Fraction as Q

import pytest

from twindex.checker import Verdict
from twindex.ode import ODEModel, ODEProblem, check_pair_ode, check_witness_ode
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


def boundary_layer_problem(lam):
    """x' = -lam (x - y), y' = -y: a layer of width 1/lam at t = 0, then x ~ y ~ exp(-t)."""
    model = ODEModel(['x', 'y'], ['lam'], ['-lam*(x - y)', '-y'], [0, 1], {'x': 'x'})
    # Exact solution: x = lam/(lam-1) (exp(-t) - exp(-lam t)); exp(-lam t) < 1e-100 here.
    data = ((Q(1, 4), 'x', Q('0.7788787')), (Q(1, 2), 'x', Q('0.6065914')))
    return ODEProblem(model, data, Q(1, 1000), ((Q(lam, 2), Q(2 * lam)),))


def test_graded_mesh_certifies_a_stiff_boundary_layer():
    """Uniform meshes fail inside the layer; checker-guided bisection grades the mesh."""
    lam = 10000
    prob = boundary_layer_problem(lam)
    uniform = dict(segments=8, degree=14, max_segments=32, max_degree=26)
    _, rep = fit_witness_ode(prob, [lam], adaptive_segments=0, **uniform)
    assert rep.verdict is Verdict.INCONCLUSIVE
    cand, rep = fit_witness_ode(prob, [lam], adaptive_segments=256, **uniform)
    assert rep.verdict is Verdict.VALID
    assert check_witness_ode(prob, [lam], cand).verdict is Verdict.VALID   # full replay
    widths = [b - a for a, b in zip(cand.breaks[:-1], cand.breaks[1:], strict=True)]
    # Graded: finest at the layer (t = 0), coarsening away from it. Degree-26
    # pieces resolve exp(-lam t) on segments a few multiples of 1/lam wide.
    assert widths[0] == min(widths) <= Q(1, 256)
    assert max(widths) >= 8 * min(widths)
    assert widths == sorted(widths)
    assert len(widths) <= 256


def test_graded_mesh_respects_its_budget():
    prob = boundary_layer_problem(10000)
    _, rep = fit_witness_ode(prob, [10000], segments=8, degree=14, max_segments=8,
                             max_degree=14, adaptive_segments=9)
    assert rep.verdict is Verdict.INCONCLUSIVE
    with pytest.raises(ValueError):
        fit_witness_ode(prob, [10000], adaptive_segments=5000)

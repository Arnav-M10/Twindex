"""Small exact replays of the untrusted oriented generator."""
from fractions import Fraction as F

import pytest

from studies.oriented_sivia import coordinates, run
from twindex.checker import Verdict, check_certificate
from twindex.linalg import exact_inverse, interval_image
from twindex.model import Model
from twindex.search import make_problem


@pytest.mark.parametrize('split_metric', ['sensor', 'parameter'])
def test_oriented_generator_replays_and_covers_prior(split_metric):
    problem = make_problem(['500'], ['1/2'], '1/10000', [['0', '1000']],
                           model=Model(degree=0))
    origin, matrix, root, singular = coordinates(problem)
    hull = interval_image((F(0),), exact_inverse(matrix),
                          tuple((a-o, b-o) for (a, b), o in
                                zip(problem.box, origin, strict=True)))
    assert hull == root and singular[0] > 0
    cert, engine = run(problem, 8, depth=2, transform=(origin, matrix, root),
                       split_metric=split_metric)
    report = check_certificate(cert, 2)
    assert report.verdict is Verdict.VALID, report.reasons
    assert sum(report.details['leaves'].values()) <= 8
    assert report.details['leaves']['outside'] > 0
    assert F(report.details['certified_upper']) < 1000
    assert engine.exact_checks > 0


def test_failed_numerics_leave_complete_unresolved_cover(monkeypatch):
    problem = make_problem(['500'], ['1/2'], '1/10000', [['0', '1000']],
                           model=Model(degree=0))

    def fail(*args, **kwargs):
        raise RuntimeError('numerical solver failed')

    monkeypatch.setattr('studies.oriented_sivia.solve_bvp', fail)
    cert, engine = run(problem, 3, transform=((F(500),), ((F(1),),), ((F(-500), F(500)),)))
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID
    assert report.details['certified_upper'] == '1000'
    assert report.details['leaves'] == {'inside': 0, 'outside': 0, 'unresolved': 3}
    assert engine.failures > 0


def test_whitening_at_zero_prior_and_with_unobserved_directions():
    # Forward differences at theta=0; one sensor leaves an unobserved direction.
    problem = make_problem(['0', '0'], ['1/2'], '1/10000', [['0', '0']]*2,
                           model=Model(degree=1))
    origin, matrix, root, _ = coordinates(problem)
    assert origin == (F(0), F(0))
    assert root == ((F(0), F(0)), (F(0), F(0)))
    cert, _ = run(problem, 1, transform=(origin, matrix, root))
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID, report.reasons
    assert report.details['certified_upper'] == '0'


def test_inside_family_preserves_nonzero_boundary_and_lower_bound():
    model = Model(degree=0, boundary=(F(1, 100), F(1, 50)))
    problem = make_problem(['2'], ['1/2'], '1', [['0', '4']], model=model)
    cert, engine = run(problem, 1)
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID, report.reasons
    assert report.details['leaves']['inside'] == 1
    assert report.details['certified_lower'] == '4'
    # The first polynomial is the base candidate; derivatives have zero BCs.
    assert engine.candidates[0](0) == model.boundary[0]
    assert engine.candidates[0](1) == model.boundary[1]
    assert all(p(0) == p(1) == 0 for p in engine.candidates[1:])

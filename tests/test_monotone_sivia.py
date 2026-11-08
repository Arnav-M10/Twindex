"""Monotone generation preserves the trust boundary and full-prior coverage."""
from fractions import Fraction

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.model import Model, Problem
from twindex.poly import Poly
from twindex.search import make_problem, sivia


def leaves(node):
    if 'children' in node:
        for child in node['children']:
            yield from leaves(child)
    else:
        yield node


@pytest.mark.parametrize("priority", ["width", "boundary"])
def test_monotone_full_prior_scalar_upper_bound_and_corner_cache(priority):
    from twindex.candidate import to_candidate
    from twindex.solver import solve_bvp

    problem = make_problem([500], ['1/4', '1/2', '3/4'], '1/1000000',
                           [[0, 1000]], model=Model(degree=0), n=24)
    calls = []

    def candidate(theta):
        calls.append(theta)
        return Poly(to_candidate(solve_bvp(theta, n=16, model=problem.model)))

    cert = sivia(problem, max_leaves=64, n=16, depth=4, mode='monotone',
                 candidate_factory=candidate, priority=priority)
    assert len(calls) == len(set(calls))  # each exact shared corner is solved once
    assert Fraction(cert['claim']['upper']) < 1
    assert all('corners' in leaf for leaf in leaves(cert['paving'])
               if leaf['status'] != 'unresolved')
    assert check_certificate(cert, 4).verdict is Verdict.VALID


def test_auto_fallback_and_explicit_hypothesis_failure():
    model = Model(degree=0, source=Poly([-1]))
    problem = Problem.build(['1/2'], ['-1/8'], '1/1000', [[0, 1]], model=model)
    cert = sivia(problem, max_leaves=1, n=16, mode='auto')
    assert 'Mode affine' in cert['provenance']['notes']
    assert check_certificate(cert).verdict is Verdict.VALID
    with pytest.raises(ValueError, match='source'):
        sivia(problem, mode='monotone')


@pytest.mark.parametrize('candidate', [lambda theta: Poly([1]), lambda theta: None])
def test_invalid_corner_candidates_never_exclude(candidate):
    problem = Problem.build(['1/2'], [1], '1/1000', [[0, 1000]], model=Model(degree=0))
    cert = sivia(problem, max_leaves=3, mode='monotone', candidate_factory=candidate)
    assert cert['claim'] == {'upper': '1000'}
    assert all(leaf == {'status': 'unresolved'} for leaf in leaves(cert['paving']))
    assert check_certificate(cert).verdict is Verdict.VALID


def test_failed_corner_solver_keeps_coverage():
    problem = Problem.build(['1/2'], [1], '1/1000', [[0, 1000]], model=Model(degree=0))

    def fail(theta):
        raise RuntimeError('solver failed')

    cert = sivia(problem, max_leaves=3, mode='monotone', candidate_factory=fail)
    assert cert['claim'] == {'upper': '1000'}
    assert check_certificate(cert).verdict is Verdict.VALID


@pytest.mark.parametrize('kwargs', [{'mode': 'unknown'}, {'affine': 1}, {'priority': 'unknown'},
                                    {'mode': 'plain', 'affine': False}])
def test_mode_validation(kwargs):
    problem = Problem.build(['1/2'], [0], '1/1000', [[0, 1]], model=Model(degree=0))
    with pytest.raises(ValueError):
        sivia(problem, **kwargs)


def test_wrong_numerical_screen_cannot_exclude_compatible_box(monkeypatch):
    import numpy as np

    problem = Problem.build(['1/2'], ['1/8'], '1/1000', [[0, 0]], model=Model(degree=0))
    exact = Poly([0, '1/2', '-1/2'])
    # The numerical screen falsely predicts u=1 and recommends exclusion.
    monkeypatch.setattr(np.polynomial.polynomial, 'polyval',
                        lambda xs, coefficients: np.ones_like(xs))
    cert = sivia(problem, mode='monotone', candidate_factory=lambda theta: exact)
    assert cert['paving']['status'] == 'inside'
    assert check_certificate(cert).verdict is Verdict.VALID

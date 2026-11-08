"""Manufactured PDEs and measured-data audit through the exact trust boundary."""
from fractions import Fraction

import numpy as np
import pytest
from numpy.polynomial.chebyshev import chebval

from twindex.audit import audit, read_data
from twindex.candidate import to_candidate
from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate
from twindex.cli import main
from twindex.model import Model, Problem
from twindex.poly import Poly
from twindex.search import find_pair, make_problem, sivia
from twindex.solver import residual, solve_bvp


@pytest.mark.parametrize('degree,terms', [(0, ()), (1, ((1, 2),)),
                                          (5, ((1, 1), (3, 2), (5, 1)))])
def test_manufactured_model(degree, terms):
    p = Poly([0, -1, 1])  # negative solution exercises odd nonlinearities
    base = Model(degree=degree, nonlinearity=terms)
    theta = tuple(range(1, degree + 2))
    model = Model(degree, -p.deriv(2) + base.q(theta) * base.f_of(p), terms)
    coeffs = solve_bvp(theta, n=24, model=model)
    xs = np.linspace(0, 1, 51)
    assert np.max(np.abs(chebval(2 * xs - 1, coeffs) - (xs**2 - xs))) < 1e-12
    assert np.max(np.abs(residual(coeffs, theta, xs, model))) < 1e-10
    candidate = Poly(to_candidate(coeffs))
    assert candidate(Fraction(0)) == candidate(Fraction(1)) == 0


@pytest.mark.parametrize('degree', [0, 1, 5])
def test_search_and_paving_dimensions(degree):
    model = Model(degree, nonlinearity=((1, 1),))
    problem = make_problem([2] * (degree + 1), ['1/4', '1/2', '3/4'],
                           '1/100', [[0, 4]] * (degree + 1), target=degree,
                           model=model, n=16)
    pair = find_pair(problem, n=16, rounds=1)
    assert check_certificate(pair).verdict is Verdict.VALID
    assert pair['problem']['target'] == degree
    paving = sivia(problem, max_leaves=3, n=16, depth=2)
    assert check_certificate(paving, 2).verdict is Verdict.VALID


def test_csv_is_exact_and_rejects_incomplete_rows(tmp_path):
    path = tmp_path / 'data.csv'
    path.write_text('x,y\n0.1234567890123456789,0.01\n', encoding='utf-8')
    xs, ys = read_data(path)
    assert xs == (Fraction('0.1234567890123456789'),)
    assert ys == (Fraction(1, 100),)
    for text in ('x,y\n0.5\n', 'x,y\n0.5,0.1,extra\n', 'x,z\n0.5,0.1\n', 'x,y\n'):
        path.write_text(text, encoding='utf-8')
        with pytest.raises(ValueError):
            read_data(path)


def test_audit_cli_fits_replays_and_handles_failed_estimate(tmp_path, capsys):
    # f(u)=u, d=0, exact solution p=x(1-x), q=2, g=2+2x-2x^2.
    path = tmp_path / 'data.csv'
    path.write_text('x,y\n1/4,3/16\n1/2,1/4\n3/4,3/16\n', encoding='utf-8')
    output = tmp_path / 'evidence'
    assert main(['audit', '--data', str(path), '--epsilon', '1/1000', '--prior', '0,10',
                 '--degree', '0', '--source', '2,2,-2', '--power', '1:1',
                 '--estimate', '9', '--output', str(output), '--n', '16', '--rounds', '1']) == 0
    assert 'uniform absolute-error guarantee' in capsys.readouterr().out
    for name in ('seed', 'pair'):
        cert = load_certificate(output / f'{name}.json')
        assert cert.problem.model.degree == 0
        assert check_certificate(cert).verdict is Verdict.VALID
    seed = load_certificate(output / 'seed.json')
    assert abs(seed.witnesses[0].theta[0] - 2) < Fraction(1, 10)


def test_impossible_data_and_fixed_prior_do_not_claim_recovery(tmp_path):
    problem = Problem.build(['1/2'], [10], '1/1000', [[0, 10]], model=Model(0))
    code, summary = audit(problem, tmp_path / 'none', n=16)
    assert code == 2 and 'No compatible seed certified' in summary
    assert not (tmp_path / 'none').exists()
    problem = make_problem([2], ['1/2'], '1/100', [[2, 2]], model=Model(0), n=16)
    code, summary = audit(problem, tmp_path / 'fixed', n=16)
    assert code == 2 and 'No positive pair gap certified' in summary


def test_zero_source_and_zero_nonlinearity():
    model = Model(0, Poly(), ())
    coeffs = solve_bvp([7], n=8, model=model)
    assert np.max(np.abs(coeffs)) < 1e-12
    assert np.max(np.abs(residual(coeffs, [7], np.linspace(0, 1, 10), model))) < 1e-11


def test_audit_documented_shell_example(tmp_path, monkeypatch):
    import re
    import shlex
    from pathlib import Path

    text = (Path(__file__).resolve().parents[1] / 'docs/audit.md').read_text(encoding='utf-8')
    csv_text = re.search(r'```csv\n(.*?)```', text, re.S).group(1)
    (tmp_path / 'measurements.csv').write_text(csv_text, encoding='utf-8')
    monkeypatch.chdir(tmp_path)
    for block in re.findall(r'```sh\n(.*?)```', text, re.S):
        for line in block.replace('\\\n', '').strip().splitlines():
            command = shlex.split(line)
            assert command[0] == 'twindex'
            assert main(command[1:]) == 0


@pytest.mark.parametrize('terms', [(), ((3, 1),)])
def test_nonzero_boundary_generation_search_paving_and_audit(terms, tmp_path):
    # Manufactured u=1+x, q=theta, theta=1, g=f(1+x). For f=0 the
    # entire prior is compatible; the cubic case also exercises affine SIVIA.
    exact = Poly([1, 1])
    base = Model(0, nonlinearity=terms, boundary=(1, 2))
    model = Model(0, base.f_of(exact), terms, boundary=(1, 2))
    problem = make_problem([1], ['1/4', '1/2', '3/4'], '1/30',
                           [['9/10', '11/10']], model=model, n=16)
    assert problem.data == tuple(exact(x) for x in problem.sensors)
    coeffs = solve_bvp([1], n=16, model=model)
    xs = np.linspace(0, 1, 51)
    np.testing.assert_allclose(chebval(2 * xs - 1, coeffs), 1 + xs, atol=1e-13)
    assert np.max(np.abs(residual(coeffs, [1], xs, model))) < 1e-10

    pair = find_pair(problem, n=16, rounds=1)
    assert Fraction(pair['claim']['gap']) > 0
    assert check_certificate(pair).verdict is Verdict.VALID
    for witness in pair['witnesses']:
        p = Poly(witness['p'])
        assert (p(0), p(1)) == model.boundary

    paving = sivia(problem, max_leaves=1, n=16, mode="affine")
    assert check_certificate(paving).verdict is Verdict.VALID
    assert paving['paving']['status'] == 'inside'  # unresolved would hide the bug
    assert paving['claim'] == {'lower': '1/5', 'upper': '1/5'}
    if terms:
        assert sivia(problem, max_leaves=1, n=16, affine=False)['paving'] == {
            'status': 'unresolved'}
        assert paving['paving']['s']  # ensure the requested affine probes ran
        for index in paving['paving']['s']:
            sensitivity = Poly(paving['candidates'][index])
            assert sensitivity(0) == sensitivity(1) == 0

    monotone = sivia(problem, max_leaves=1, n=16, mode='monotone')
    assert monotone['paving']['status'] == 'inside'
    assert monotone['paving']['corners']
    assert check_certificate(monotone).verdict is Verdict.VALID

    for estimate in (None, [1]):
        output = tmp_path / ('fit' if estimate is None else 'estimate')
        code, summary = audit(problem, output, estimate=estimate, n=16, rounds=1)
        assert code == 0 and 'certified' in summary
        for name in ('seed', 'pair'):
            cert = load_certificate(output / f'{name}.json')
            assert cert.problem.model == model
            assert check_certificate(cert).verdict is Verdict.VALID
            for witness in cert.witnesses:
                assert (witness.p(0), witness.p(1)) == model.boundary

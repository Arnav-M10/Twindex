"""Adversarial gates for uniform ODE exclusion and explicit full-prior coverage."""
import copy
import json
import subprocess
import sys
from fractions import Fraction as F

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.cli import main
from twindex.ode import ODECandidate, ODEModel, ODEProblem, make_certificate_ode
from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex.search_ode_bounds import sivia_ode


def problem(rhs='a', initial='0', y='2', noise=None):
    return ODEProblem(ODEModel(['x'], ['a'], [rhs], [initial]),
                      ((F(1), 'x', F(y)),), F(1, 4), ((F(0), F(4)),), noise=noise)


def linear_candidate(pr, box):
    a = sum(box[0])/2
    return ODECandidate((F(0), F(1)), ((Poly([0, a]),),), F(10))


def test_exact_linear_upper_refines_and_replays_without_site_packages():
    p = problem()
    widths = []
    for budget in (8, 32, 64):
        cert, report = sivia_ode(p, max_leaves=budget, min_width='1/1000',
                                 candidate_factory=linear_candidate)
        assert report.verdict is Verdict.VALID
        widths.append(F(report.details['upper']))
        assert not report.details['empty']
        lo, hi = map(F, report.details['hull'])
        assert lo <= F(7, 4) <= F(9, 4) <= hi
    assert F(1, 2) <= widths[-1] < widths[0]
    # -S removes numpy/scipy and every installed site package from the checker.
    replay = subprocess.run([sys.executable, '-S', '-c',
                             'import json,sys; from twindex.checker import check_certificate; '
                             'print(check_certificate(json.load(sys.stdin)).verdict.value)'],
                            input=json.dumps(cert), text=True, capture_output=True, check=True)
    assert replay.stdout.strip() == 'VALID'


def test_strict_boundary_and_uniform_parameter_uncertainty():
    p = problem()
    assert check_box_ode(p, [(0, 1)], linear_candidate(p, [(F(0), F(1))])).verdict is Verdict.VALID
    # Endpoint a=7/4 is compatible; midpoint-only checking would wrongly exclude.
    touching = [(F(0), F(7, 4))]
    assert check_box_ode(p, touching, linear_candidate(p, touching)).verdict is Verdict.INCONCLUSIVE
    # The full prior contains compatible parameters, even though theta=0 does not.
    assert check_box_ode(p, p.box, linear_candidate(p, p.box)).verdict is Verdict.INCONCLUSIVE


def test_parameter_initial_noise_scales_and_affine_observable():
    m = ODEModel(['x'], ['a'], ['0'], ['a'], {'obs': '2*x+1'})
    p = ODEProblem(m, ((F(1), 'obs', F(5)),), F(100), ((F(0), F(4)),), noise=(F(1, 4),))
    c = ODECandidate((F(0), F(1)), ((Poly([0]),),), F(10), (F(2),))
    assert check_box_ode(p, [(0, 1)], c).verdict is Verdict.VALID
    # Uniform initial error must include a=2; exact fit there prevents exclusion.
    assert check_box_ode(p, [(0, 2)], c).verdict is Verdict.INCONCLUSIVE


def test_piece_jumps_and_left_break_measurement():
    p = ODEProblem(ODEModel(['x'], ['a'], ['0'], ['0']),
                   ((F(1, 2), 'x', F(0)),), F(1, 4), ((F(0), F(1)),))
    c = ODECandidate((F(0), F(1, 2), F(1)),
                     ((Poly([0]),), (Poly([4]),)), F(10))
    # At the break, candidate uses the first piece. Later jump cannot exclude data.
    assert check_box_ode(p, p.box, c).verdict is Verdict.INCONCLUSIVE
    broken = ODECandidate(c.breaks, c.pieces, F(1))
    assert check_box_ode(p, p.box, broken).verdict is Verdict.INCONCLUSIVE


def test_nonlinear_and_blowup_are_not_excluded_by_failed_tubes():
    p = problem(rhs='x*x', initial='a', y='0')
    c = ODECandidate((F(0), F(1)), ((Poly([0]),),), F(1))
    assert check_box_ode(p, [(0, 1)], c).verdict is Verdict.INCONCLUSIVE
    # Nonlinear, time-dependent field with a uniform, simple exclusion.
    p = problem(rhs='a*x*x+t', initial='0', y='10')
    c = ODECandidate((F(0), F(1)), ((Poly([0, 0, F(1, 2)]),),), F(1, 10))
    assert check_box_ode(p, [(0, F(1, 100))], c).verdict is Verdict.VALID


def test_empty_vs_unresolved_and_no_candidates():
    p = problem(y='10')
    cert, r = sivia_ode(p, max_leaves=8, candidate_factory=linear_candidate)
    assert r.details['empty'] and r.details['hull'] is None and r.details['upper'] == '0'
    cert, r = sivia_ode(problem(), max_leaves=1, candidate_factory=lambda p, b: None)
    assert r.details['hull'] == ['0', '4'] and not r.details['empty']
    assert cert['candidates'] == [] and r.verdict is Verdict.VALID


def certificate():
    p = problem()
    return make_certificate_bounds_ode(p, [linear_candidate(p, [(F(0), F(1))])],
                                      {'split': 0, 'at': '1', 'children': [
                                          {'status': 'outside', 'candidate': 0},
                                          {'status': 'unresolved'}]}, '3')


@pytest.mark.parametrize('mutation', [
    lambda c: c['claim'].update(upper='2'),
    lambda c: c['claim'].update(lower='0'),
    lambda c: c['paving'].update(at='0'),
    lambda c: c['paving'].update(at=1),
    lambda c: c['paving'].update(split=True),
    lambda c: c['paving'].update(children=[{'status': 'unresolved'}]),
    lambda c: c['paving']['children'][0].update(candidate=True),
    lambda c: c['paving']['children'][0].update(candidate=-1),
    lambda c: c['paving']['children'][1].update(candidate=0),
    lambda c: c['problem']['box'][0].append('4'),
    lambda c: c['candidates'][0].update(theta=['0']),
    lambda c: c.update(version=True),
    lambda c: c.update(provenance='untrusted'),
    lambda c: c.update(extra='typo'),
])
def test_tampering_is_invalid(mutation):
    c = certificate()
    assert check_certificate(c).verdict is Verdict.VALID
    mutation(c)
    assert check_certificate(c).verdict is Verdict.INVALID


def test_false_outside_leaf_is_inconclusive_not_valid():
    c = certificate()
    c['paving']['children'][1] = {'status': 'outside', 'candidate': 0}
    assert check_certificate(c).verdict is Verdict.INCONCLUSIVE


def test_box_schema_and_invalid_input():
    c = certificate()
    c.update(kind='box_ode', box=[['0', '1']], candidate=c['candidates'][0],
             claim={'status': 'outside'})
    del c['paving'], c['candidates']
    assert check_certificate(c).verdict is Verdict.VALID
    for bs in ([['0', '5']], [[0, '1']], [['1', '0']], [['0', '1', '2']]):
        bad = copy.deepcopy(c)
        bad['box'] = bs
        assert check_certificate(bad).verdict is Verdict.INVALID
    c['claim']['status'] = 'inside'
    assert check_certificate(c).verdict is Verdict.INVALID


def test_default_numerical_generator_cli_and_report(tmp_path, capsys):
    p = problem()
    cert, replay = sivia_ode(p, max_leaves=8, fit_options={'segments': 1, 'degree': 2})
    assert replay.verdict is Verdict.VALID and replay.details['outside_leaves'] > 0
    seed = make_certificate_ode(p, [(['2'], linear_candidate(p, p.box))])
    path = tmp_path / 'seed.json'
    path.write_text(json.dumps(seed))
    out = tmp_path / 'upper.json'
    assert main(['ode-sivia', str(path), '--output', str(out), '--max-leaves', '4']) == 0
    assert main(['check', str(out)]) == 0
    from twindex.report import write_report
    r = write_report(cert, tmp_path / 'report')
    text = (tmp_path / 'report' / 'report.md').read_text()
    assert r.verdict is Verdict.VALID and '**Certified U =' in text
    assert 'No U claimed' not in text and 'does not establish nonemptiness' in text


@pytest.mark.parametrize('kwargs', [{'max_leaves': True}, {'min_width': '0'}, {'depth': -1}])
def test_generator_rejects_invalid_options(kwargs):
    with pytest.raises(ValueError):
        sivia_ode(problem(), **kwargs)


def test_expansion_budget_fails_before_cartesian_allocation():
    states = ['x'+str(i) for i in range(6)]
    rhs = '*'.join(s+'**10' for s in states)
    model = ODEModel(states, ['a'], [rhs]*6, ['0']*6)
    p = ODEProblem(model, ((F(1), 'x0', F(100)),), F(1), ((F(0), F(1)),))
    c = ODECandidate((F(0), F(1)), (tuple(Poly() for _ in states),), F(1))
    r = check_box_ode(p, p.box, c)
    assert r.verdict is Verdict.INCONCLUSIVE and '20000' in r.reasons[0]


def test_saved_localizations_have_identical_pair_problem_and_valid_bounds():
    from pathlib import Path
    for name, lower, upper in [('linear', F(1, 2), F(67, 128)),
                                ('decay', F(1, 5), F(7, 16))]:
        root = Path('examples/study/ode')
        pair = json.loads((root / f'{name}_localization_pair.json').read_text())
        paving = json.loads((root / f'{name}_localization_upper.json').read_text())
        assert pair['problem'] == paving['problem']
        assert F(pair['claim']['gap']) == lower
        assert check_certificate(pair).verdict is Verdict.VALID
        r = check_certificate(paving)
        assert r.verdict is Verdict.VALID and F(r.details['upper']) == upper


def test_multiple_signed_parameters_target_and_weighted_cross_jacobian():
    model = ODEModel(['u', 'v'], ['a', 'b'], ['a*v', 'b'], ['0', 'a'],
                     {'signal': 'u+2*v+1'})
    p = ODEProblem(model, ((F(1), 'signal', F(100)),), F(1, 10),
                   ((F(-1), F(1)), (F(-1), F(1))), target=1)
    c = ODECandidate((F(0), F(1)), ((Poly(), Poly()),), F(10), (F(2), F(1)))
    assert check_box_ode(p, p.box, c).verdict is Verdict.VALID
    cert, r = sivia_ode(p, max_leaves=1, candidate_factory=lambda p, b: c)
    assert r.verdict is Verdict.VALID and r.details['empty']
    assert check_certificate(cert).verdict is Verdict.VALID


def test_malformed_bounds_report_never_claims_a_verified_upper(tmp_path):
    from twindex.report import write_report
    bad = {'kind': 'paving_ode'}
    r = write_report(bad, tmp_path)
    assert r.verdict is Verdict.INVALID
    text = (tmp_path/'report.md').read_text()
    assert 'Certified U =' not in text

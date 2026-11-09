"""Uniform lifting must enclose every parameter, including auxiliary initialization."""
import copy
from fractions import Fraction as F

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex.search_ode_bounds import sivia_ode


def case(rhs, initial='0', box=('1', '2'), y='10', time='1'):
    m = ODEModel(['x'], ['a'], [rhs], [initial])
    p = ODEProblem(m, ((F(time), 'x', F(y)),), F(1, 10),
                   (tuple(map(F, box)),))
    return p


def constant(p, values, radius=10):
    return ODECandidate((F(0), F(1)),
                        (tuple(Poly([F(v)]) for v in values),), F(radius))


def test_derived_reciprocal_uniform_residual_contains_compatible_endpoint():
    p = case('1/a', box=('1', '2'), y='1')
    c = ODECandidate((F(0), F(1)), ((Poly([0, F(2, 3)]),),), F(2))
    assert check_box_ode(p, p.box, c).verdict is Verdict.INCONCLUSIVE
    p = case('1/a', box=('1', '2'), y='10')
    assert check_box_ode(p, p.box, c).verdict is Verdict.VALID


@pytest.mark.parametrize('rhs,initial,values,y', [
    ('exp(a)', '0', ['0', '1'], '7'),
    ('sin(a)', '0', ['0', '0', '1'], '1'),
    ('cos(a)', '0', ['0', '0', '1'], '0'),
    ('1/x', 'a', ['1', '1'], '2'),
])
def test_auxiliary_initial_uncertainty_never_excludes_a_compatible_parameter(
        rhs, initial, values, y):
    p = case(rhs, initial, y=y)
    assert check_box_ode(p, p.box, constant(p, values)).verdict is Verdict.INCONCLUSIVE


@pytest.mark.parametrize('rhs,initial,box', [
    ('1/a', '0', ('-1', '1')),
    ('1/a', '0', ('0', '0')),
    ('1/x', 'a', ('-1', '1')),
    ('exp(a)', '0', ('64', '65')),
])
def test_singular_or_undecided_initial_box_is_retained(rhs, initial, box):
    p = case(rhs, initial, box, y='1000')
    c = constant(p, ['0']*len(p.model.states))
    assert check_box_ode(p, p.box, c).verdict is Verdict.INCONCLUSIVE


def test_nested_atom_and_parameter_denominator_chain():
    p = case('exp(1/a)', box=('1', '2'), y='100', time='0')
    c = ODECandidate(tuple(F(i,4) for i in range(5)),
                     ((Poly(), Poly([2])),)*4, F(10))
    # At time zero x is exactly zero. Enclose exp(1/a), including derived __p1.
    assert check_box_ode(p, p.box, c).verdict is Verdict.VALID


def test_auxiliary_initial_enclosure_is_charged_at_zero():
    p = case('exp(a)', y='0', time='0')
    c = constant(p, ['1', '1'])
    # A bogus auxiliary value must increase the observable error via the full norm.
    assert check_box_ode(p, p.box, c).verdict is Verdict.INCONCLUSIVE


def test_candidate_free_lifted_paving_and_singular_generator():
    p = case('1/(x+a)', box=('-1', '1'), y='0')
    cert, r = sivia_ode(p, max_leaves=1, candidate_factory=lambda p, b: None)
    assert cert['candidates'] == []
    assert r.verdict is Verdict.VALID and r.details['upper'] == '2'
    cert, r = sivia_ode(p, max_leaves=4, fit_options={'segments':1, 'degree':2})
    assert r.verdict is Verdict.VALID and not r.details['empty']


def test_lifted_paving_tampering_cannot_gain_a_false_upper():
    p = case('1/a', box=('1', '2'), y='10')
    c = constant(p, ['0'])
    cert = make_certificate_bounds_ode(p, [c], {'status':'outside', 'candidate':0}, '0')
    assert check_certificate(cert).verdict is Verdict.VALID
    bad = copy.deepcopy(cert)
    bad['problem']['measurements'][0][2] = '1'
    assert check_certificate(bad).verdict is Verdict.INCONCLUSIVE
    bad = copy.deepcopy(cert)
    bad['candidates'][0]['pieces'][0].append(['0'])
    assert check_certificate(bad).verdict is Verdict.INVALID


def test_uniform_initial_intervals_contain_point_enclosures():
    from twindex.elementary import initial_enclosure_box
    p = case('exp(a)+sin(x)+cos(x)+1/(a+1)', initial='a')
    m = p.model
    uniform = initial_enclosure_box(m.lifted, {'x':p.box[0]}, {'a':p.box[0]})
    for a in (F(1), F(5,4), F(3,2), F(7,4), F(2)):
        point = m.initial_enclosure([a])[1:]
        for name, (lo, hi) in zip(m.lifted.aux, point, strict=True):
            a0, b0 = uniform[name]
            assert a0 <= lo <= hi <= b0


def test_saved_mm_lower_upper_problem_identity_and_stdlib_replay():
    import json
    import subprocess
    import sys
    from pathlib import Path
    root = Path('examples/study/ode')
    pair = json.loads((root/'mm_localization_pair.json').read_text())
    upper = json.loads((root/'mm_localization_upper.json').read_text())
    assert pair['problem'] == upper['problem']
    assert pair['claim']['gap'] == '1/50'
    assert check_certificate(pair).verdict is Verdict.VALID
    r = check_certificate(upper)
    assert r.verdict is Verdict.VALID and r.details['upper'] == '3/128'
    lo, hi = map(F, r.details['hull'])
    assert lo <= F(99,100) <= F(101,100) <= hi
    assert F(r.details['upper']) < F(1,40)
    # Remove site-packages so the trust boundary is exercised independently.
    for obj in (pair, upper):
        replay = subprocess.run([sys.executable, '-S', '-c',
            'import json,sys; from twindex.checker import check_certificate; '
            'print(check_certificate(json.load(sys.stdin)).verdict.value)'],
            input=json.dumps(obj), text=True, capture_output=True, check=True)
        assert replay.stdout.strip() == 'VALID'


@pytest.mark.parametrize('rhs,values', [
    ('exp(a)', ['0', '2']), ('sin(a)', ['0', '0', '1']),
    ('cos(a)', ['0', '0', '1']), ('1/(1/a+1)', ['0']),
])
def test_elementary_boxes_close_positive_exclusions(rhs, values):
    p = case(rhs, y='100', time='1/10')
    c = ODECandidate((F(0), F(1,10)),
                     (tuple(Poly([F(v)]) for v in values),), F(10))
    assert check_box_ode(p, p.box, c).verdict is Verdict.VALID


def test_candidate_free_lifted_model_obeys_parser_size_limit():
    p = case('exp(a)')
    cert = make_certificate_bounds_ode(p, [], {'status':'unresolved'}, '1')
    cert['problem']['model']['states'] = ['x']*51
    assert check_certificate(cert).verdict is Verdict.INVALID

"""The trusted expression grammar is plain ASCII (red-team findings, December 2026).

Python's ``ast`` NFKC-normalises identifiers and drops ``#`` comments, so text a
person reads could differ from what is checked. Both checkers must refuse such
inputs, read only ASCII digits, and agree on literals.
"""
import json
from fractions import Fraction as F

import pytest

import twindex_ref
from twindex.checker import Verdict, check_certificate
from twindex.model import ProblemError
from twindex.mpoly import ExpressionError, evaluate_rational, parse_expression
from twindex.ode import ODECandidate, ODEModel, ODEProblem, make_certificate_ode
from twindex.poly import Poly
from twindex.rational import RationalError, parse_rational

ITALIC_K = '\U0001d458'          # MATHEMATICAL ITALIC SMALL K; NFKC-normalises to 'k'


def decay_certificate(rhs='-k*x', params=('k', 'q')):
    """x' = -k x with k = 0: the exact solution x = 1 fits; q is the target."""
    model = ODEModel(['x'], list(params), [rhs], ['1'], {'x': 'x'})
    prob = ODEProblem(model, [('1', 'x', '1'), ('2', 'x', '1')], '1/100',
                      [('0', '0'), ('0', '100')], target=1)
    cand = ODECandidate(('0', '2'), ((Poly([1]),),), '1/1000')
    return make_certificate_ode(prob, [(['0', '0'], cand), (['0', '100'], cand)], gap='100')


def replay_both(cert):
    cert = json.loads(json.dumps(cert))
    return check_certificate(cert).verdict, twindex_ref.check_certificate(cert)['verdict']


def test_honest_certificate_is_valid():
    assert replay_both(decay_certificate()) == (Verdict.VALID, 'VALID')


def test_lookalike_identifier_cannot_shadow_another_parameter():
    with pytest.raises(ProblemError):
        ODEModel(['x'], ['k', ITALIC_K], [f'-{ITALIC_K}*x'], ['1'], {'x': 'x'})
    cert = decay_certificate()
    cert['problem']['model']['params'] = ['k', ITALIC_K]
    cert['problem']['model']['rhs'] = [f'-{ITALIC_K}*x']
    main, ref = replay_both(cert)
    assert main != Verdict.VALID and ref != 'VALID'


@pytest.mark.parametrize('rhs', [
    '-k*x # + 1000*x',            # a comment would be dropped by ast
    '-k*x\n',                     # newline
    '-k*x\t',                     # tab
    f'-{ITALIC_K}*x',             # look-alike name
    '-k*x*١',                # Arabic-Indic digit one
    '-k*x + 0*1e20000000',        # literal beyond the exponent limit
    '-k*x + 0x10*0',              # hexadecimal literal
])
def test_expression_text_outside_the_grammar_is_refused(rhs):
    with pytest.raises((ExpressionError, ProblemError)):
        ODEModel(['x'], ['k', 'q'], [rhs], ['1'], {'x': 'x'})
    cert = decay_certificate()
    cert['problem']['model']['rhs'] = [rhs]
    main, ref = replay_both(cert)
    assert main != Verdict.VALID and ref != 'VALID'


def test_polynomial_and_target_parsers_share_the_grammar():
    with pytest.raises(ExpressionError):
        parse_expression('x # + y', ['x', 'y'])
    with pytest.raises(ExpressionError):
        evaluate_rational('b/g # *0', {'b': F(1), 'g': F(2)})
    assert evaluate_rational('b/g', {'b': F(1), 'g': F(2)}) == F(1, 2)


@pytest.mark.parametrize('text', ['٤.٦', '１', '1/٢'])
def test_rationals_use_ascii_digits_only(text):
    with pytest.raises(RationalError):
        parse_rational(text)

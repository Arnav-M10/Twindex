"""Box candidates that carry their own error envelope: soundness, sharpness, strict replay."""
import copy
import json
import random
from fractions import Fraction as F
from math import exp

import numpy as np
import pytest
from test_polynomial_candidate import BOX, family, problem

from twindex.checker import Verdict, check_certificate
from twindex.envelope import negative
from twindex.ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    check_witness_ode,
    make_certificate_ode,
)
from twindex.ode_bounds import (
    EnvelopeCandidate,
    check_box_ode,
    make_certificate_bounds_ode,
)
from twindex.poly import Poly
from twindex_ref import check_certificate as ref_check


def bars(order, factor=1.0, start=1e-4):
    """Upper solutions of e' = -k e + defect for x' = -k x on the box of the family."""
    # Largest defect: |theta - c|^(Q+1) terms of -k p; bounded crudely and inflated.
    size = 1.1 * .5 ** (order + 1) * 2.0
    out, e = [], start
    for _ in range(8):
        rise = size * .25 * factor
        out.append((Poly([F(e).limit_denominator(10 ** 9),
                          F(rise).limit_denominator(10 ** 9)]),))
        e = float(out[-1][0](1)) + 1e-6
    return tuple(out)


def certificate(cand, y, bound):
    return json.loads(json.dumps(make_certificate_bounds_ode(
        problem(y, bound), [cand], {'status': 'outside', 'candidate': 0}, 0)))


def both(cand, y, bound, cells=2):
    return (check_box_ode(problem(y, bound), BOX, cand).verdict.value,
            ref_check(certificate(cand, y, bound), cells)['verdict'])


@pytest.mark.parametrize('order', [1, 2, 3])
def test_a_valid_envelope_excludes_far_data_and_no_attained_value(order):
    base, terms = family(order)
    cand = EnvelopeCandidate(base, terms, bars(order))
    assert both(cand, 3.0, F(1, 100)) == ('VALID', 'VALID')
    rng = random.Random(order)
    for a, k in ((-.1, .5), (.1, .5), (-.1, 1.5), (.1, 1.5),
                 *((rng.uniform(-.1, .1), rng.uniform(.5, 1.5)) for _ in range(6))):
        assert 'VALID' not in both(cand, (1 + a) * exp(-2 * k), F(1, 10 ** 6))


def test_an_envelope_below_the_error_is_never_accepted():
    """Shrinking the envelope must stop the proof before it excludes an attained value."""
    base, terms = family(1)
    for factor in (0.0, .01, .05, .1, .3):
        for start in (0.0, 1e-4):
            cand = EnvelopeCandidate(base, terms, bars(1, factor, start))
            for a, k in ((.1, .5), (-.1, 1.5), (.1, 1.5), (0.0, .5)):
                assert 'VALID' not in both(cand, (1 + a) * exp(-2 * k), F(1, 10 ** 6))
    assert both(EnvelopeCandidate(base, terms, bars(1, 0.0, 1e-4)), 3.0, F(1, 100)) == (
        'INCONCLUSIVE', 'INCONCLUSIVE')


def test_entry_errors_and_jumps_are_charged():
    base, terms = family(2)
    good = bars(2)
    down = (*good[:4], (good[4][0] - Poly.const(F(1, 50)),), *good[5:])     # envelope jumps down
    assert both(EnvelopeCandidate(base, terms, down), 3.0, F(1, 100)) == (
        'INCONCLUSIVE', 'INCONCLUSIVE')
    pieces = [list(ps) for ps in base.pieces]                              # candidate jumps
    pieces[4][0] = pieces[4][0] + Poly.const(F(1, 50))
    moved = ODECandidate(base.breaks, pieces, F(1))
    assert both(EnvelopeCandidate(moved, terms, good), 3.0, F(1, 100)) == (
        'INCONCLUSIVE', 'INCONCLUSIVE')
    a, q = terms[-1]                                                       # a coefficient jumps
    bent = (*terms[:-1], (a, (*q[:4], (q[4][0] + Poly.const(F(1, 5)),), *q[5:])))
    assert both(EnvelopeCandidate(base, bent, good), 3.0, F(1, 100)) == (
        'INCONCLUSIVE', 'INCONCLUSIVE')
    pieces = [list(ps) for ps in base.pieces]                              # wrong initial value
    pieces[0][0] = pieces[0][0] + Poly.const(F(1, 50))
    moved = ODECandidate(base.breaks, pieces, F(1))
    assert both(EnvelopeCandidate(moved, terms, good), 3.0, F(1, 100)) == (
        'INCONCLUSIVE', 'INCONCLUSIVE')


def test_coupled_system_uses_every_off_diagonal_term():
    """x' = y, y' = x at (0, 0) with a wrong start: the error grows like e^t in both states."""
    m = ODEModel(['x', 'y'], ['a'], ['y', 'x'], ['a', '0'], {'x': 'x'})
    pr = ODEProblem(m, [(F(1), 'x', F(3))], F(1, 10), [(F(-1, 10), F(1, 10))], 0)
    zero = [(Poly(), Poly())]
    base = ODECandidate([F(0), F(1)], zero, F(1))

    def verdicts(e):
        cand = EnvelopeCandidate(base, (), ((Poly(e[0]), Poly(e[1])),))
        cert = json.loads(json.dumps(make_certificate_bounds_ode(
            pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
        return check_box_ode(pr, pr.box, cand).verdict.value, ref_check(cert, 4)['verdict']
    up = [F(1, 9), F(1, 5), F(3, 20)]
    assert verdicts((up, up)) == ('VALID', 'VALID')
    slow = [F(1, 9), F(1, 20)]                         # grows less than the other state feeds it
    assert verdicts((slow, up)) == ('INCONCLUSIVE', 'INCONCLUSIVE')
    assert verdicts((up, slow)) == ('INCONCLUSIVE', 'INCONCLUSIVE')
    small = [F(1, 11), F(1, 5), F(3, 20)]              # does not cover |a| <= 1/10 at t = 0
    assert verdicts((small, up)) == ('INCONCLUSIVE', 'INCONCLUSIVE')


def test_negativity_test_is_sound_and_strict():
    x = Poly.x()
    assert negative([Poly.const(-1)], [], 0)
    assert not negative([Poly()], [], 3)                                  # equality is refused
    assert not negative([Poly.const(-1)], [Poly.const(1)], 3)
    assert not negative([Poly.const(-1)], [x], 5)                         # zero at x = 1
    dip = (x - F(1, 2)) * (x - F(1, 2))
    assert not negative([dip - F(1, 5)], [], 6)
    assert negative([dip - F(13, 50)], [], 6)
    rng = random.Random(1)
    for _ in range(200):
        signed = [Poly([F(rng.randint(-9, 3), 4) for _ in range(4)]) for _ in range(2)]
        absolute = [Poly([F(rng.randint(-3, 3), 8) for _ in range(3)]) for _ in range(2)]
        if negative(signed, absolute, 3):
            for i in range(41):
                t = F(i, 40)
                assert sum(p(t) for p in signed) + sum(abs(p(t)) for p in absolute) < 0


def test_malformed_envelopes_are_invalid_in_both_checkers():
    base, terms = family(1)
    cert = certificate(EnvelopeCandidate(base, terms, bars(1)), 3.0, F(1, 100))
    assert check_certificate(cert).verdict is Verdict.VALID
    edits = [lambda c: c.update(envelope=None), lambda c: c.update(envelope=[]),
             lambda c: c['envelope'].pop(), lambda c: c['envelope'][0].append(['0']),
             lambda c: c['envelope'][0].__setitem__(0, [0.5]),
             lambda c: c.update(delta='1'), lambda c: c.update(scales=['1']),
             lambda c: c.update(sensitivities=[]), lambda c: c.update(expansion=None),
             lambda c: c.update(expansion=[]), lambda c: c.pop('pieces'),
             lambda c: c.update(extra=1)]
    for edit in edits:
        c = copy.deepcopy(cert)
        edit(c['candidates'][0])
        assert check_certificate(c).verdict is Verdict.INVALID, edit
        assert ref_check(c, 2)['verdict'] == 'INVALID', edit


def test_a_witness_cannot_carry_an_expansion():
    base, terms = family(1)
    cert = certificate(EnvelopeCandidate(base, terms, bars(1)), 3.0, F(1, 100))
    c = {'format': cert['format'], 'version': 2, 'kind': 'witness_ode', 'problem': cert['problem'],
         'witnesses': [{**cert['candidates'][0], 'theta': ['0', '1']}]}
    assert check_certificate(c).verdict is Verdict.INVALID
    assert ref_check(c, 2)['verdict'] == 'INVALID'


# x' = a/(1 + x), x(0) = 0: x = sqrt(1 + 2 a t) - 1, close to a t - a^2 t^2/2 for small t.
LEAF = ((F(9, 10), F(11, 10)),)
RATES = ('a/(1 + x)', '-a/(-1 - x)')                   # the same with D > 0 and D < 0


def rational(rate, y, bound, bar=(F(1, 10 ** 6), F(1, 5)), series=True, scale=1):
    pr = ODEProblem(ODEModel(['x'], ['a'], [rate], ['0'], {'x': 'x'}),
                    [(F(1, 4), 'x', F(y))], F(bound), LEAF, 0)
    base = ODECandidate([F(0), F(1, 4)], [(Poly([0, F(1, 4) * scale, -F(1, 32) * scale]),)], F(1))
    terms = (((1,), ((Poly([0, F(1, 4), -F(1, 16)]),),)), ((2,), ((Poly([0, 0, -F(1, 32)]),),)))
    cand = EnvelopeCandidate(base, terms if series else (), ((Poly(bar),),))
    cert = json.loads(json.dumps(make_certificate_bounds_ode(
        pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
    return (check_box_ode(pr, LEAF, cand).verdict.value, ref_check(cert, 2)['verdict'],
            check_certificate(cert).verdict.value)


@pytest.mark.parametrize('rate', RATES)
def test_rational_leaves_on_the_model_states(rate):
    assert set(rational(rate, 1, F(1, 10))) == {'VALID'}
    for a in (.9, .97, 1.0, 1.1):                      # attained values are never excluded
        assert 'VALID' not in rational(rate, (1 + a / 2) ** .5 - 1, F(1, 10 ** 6))
    # Upper solutions only: too flat, not covering a wrong family, or decreasing.
    assert set(rational(rate, 1, F(1, 10), (F(1, 10 ** 6), F(1, 100)))) == {'INCONCLUSIVE'}
    assert set(rational(rate, 1, F(1, 10), scale=3)) == {'INCONCLUSIVE'}
    assert set(rational(rate, 1, F(1, 10), (F(1, 10 ** 6), F(1, 50)), False)) == {
        'INCONCLUSIVE'}
    assert set(rational(rate, 1, F(1, 10), (F(1, 5), -F(1, 10)))) == {'INCONCLUSIVE'}


def test_a_denominator_that_may_vanish_on_the_tube_stops_the_proof():
    assert set(rational('a/(1 + x)', 9, F(1, 10), (F(2), F(8)))) == {'INCONCLUSIVE'}
    assert set(rational('a/(x - 1/8)', 9, F(1, 10), (F(1, 10 ** 6), F(8)))) == {'INCONCLUSIVE'}
    # The model is undefined at x = 1/8 although the factor is formally one.
    assert set(rational('a*(1/(x - 1/8))**0/(1 + x)', 9, F(1, 10),
                        (F(1, 10 ** 6), F(1, 5)))) == {'INCONCLUSIVE'}


def test_rational_state_counts_are_strict():
    """One tube per state of the model or of the lifted system; nothing in between."""
    m = ODEModel(['x', 'z'], ['a'], ['a/(1 + x)', '1/(2 + z)'], ['0', '0'], {'x': 'x'})
    pr = ODEProblem(m, [(F(1, 4), 'x', F(1))], F(1, 10), LEAF, 0)
    for width in (1, 3):
        assert width not in (len(m.user_states), len(m.states))
        zero = [(Poly(),) * width]
        cand = EnvelopeCandidate(ODECandidate([F(0), F(1, 4)], zero, F(1)), (),
                                 ((Poly.const(1),) * width,))
        cert = json.loads(json.dumps(make_certificate_bounds_ode(
            pr, [], {'status': 'outside', 'candidate': 0}, 0)))
        cert['candidates'] = [{'breaks': ['0', '1/4'], 'pieces': [[['0']] * width],
                               'envelope': [[['1']] * width]}]
        assert check_box_ode(pr, LEAF, cand).verdict is Verdict.INVALID
        assert check_certificate(cert).verdict is Verdict.INVALID
        assert ref_check(cert, 2)['verdict'] == 'INVALID'


# Rate, candidate on [0, 1/16], envelope at 0, a slope too small to be true, and one that works.
SHARP = [
    ('a*x/(1 + x)', (0,), F(1, 2), F(4, 5), 2),        # at x = -1/2 the error grows at rate 1
    ('-a*x/(-1 - x)', (0,), F(1, 2), F(4, 5), 2),
    ('a/(2 - x)', (0, F(1, 32), F(1, 4096)), F(1, 2), F(1, 20), 1),    # the rate grows with x
    ('-a/(x - 2)', (0, F(1, 32), F(1, 4096)), F(1, 2), F(1, 20), 1),
    ('a*x**2', (0,), F(1, 2), F(1, 5), 1),             # at x = 1/2 the error grows at rate 1/4
    ('a*x', (0,), F(1, 2), F(2, 5), 1),
]


@pytest.mark.parametrize('rate,p,start,slow,fast', SHARP)
def test_every_term_of_the_comparison_is_needed(rate, p, start, slow, fast):
    leaf = ((F(999, 1000), F(1001, 1000)),)
    h = F(1, 16)
    pr = ODEProblem(ODEModel(['x'], ['a'], [rate], ['0'], {'x': 'x'}), [(h, 'x', F(9))],
                    F(1, 10), leaf, 0)
    base = ODECandidate([F(0), h], [(Poly(p),)], F(1))
    for slope, verdict in ((slow, 'INCONCLUSIVE'), (F(fast), 'VALID')):
        cand = EnvelopeCandidate(base, (), ((Poly([start, slope * h]),),))
        cert = json.loads(json.dumps(make_certificate_bounds_ode(
            pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
        assert check_box_ode(pr, leaf, cand).verdict.value == verdict, slope
        assert ref_check(cert, 2)['verdict'] == verdict, slope


def test_a_vanishing_denominator_is_refused_even_where_the_error_decays():
    """x' = -5 a x/(2 + x) contracts, but |x| <= 3 contains the pole x = -2."""
    leaf = ((F(999, 1000), F(1001, 1000)),)
    pr = ODEProblem(ODEModel(['x'], ['a'], ['-5*a*x/(2 + x)'], ['0'], {'x': 'x'}),
                    [(F(1, 4), 'x', F(9))], F(1, 10), leaf, 0)
    for size, verdict in ((3, 'INCONCLUSIVE'), (1, 'VALID')):
        cand = EnvelopeCandidate(ODECandidate([F(0), F(1, 4)], [(Poly(),)], F(1)), (),
                                 ((Poly.const(size),),))
        cert = json.loads(json.dumps(make_certificate_bounds_ode(
            pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
        assert check_box_ode(pr, leaf, cand).verdict.value == verdict
        assert ref_check(cert, 2)['verdict'] == verdict


# Witnesses. Growth x' = a x at a = 1 with a cubic candidate; and x' = a/(1 + x) on its own state.
GROWTH = ('a*x', '1', (F(1), F(1, 4), F(1, 32), F(1, 384)), 1.2840254)
QUOTIENT = ('a/(1 + x)', '0', (F(0), F(1, 4), -F(1, 32), F(1, 128)), 1.5 ** .5 - 1)


def witness(case, y, bound, bar=(F(1, 10 ** 6), F(1, 10 ** 5), 0, 0, F(1, 200))):
    rate, start, p, _ = case
    pr = ODEProblem(ODEModel(['x'], ['a'], [rate], [start], {'x': 'x'}),
                    [(F(1, 4), 'x', F(y).limit_denominator(10 ** 9))], F(bound),
                    ((F(1, 2), F(2)),), 0)
    cand = ODECandidate([F(0), F(1, 4)], [(Poly(p),)], envelope=[(Poly(bar),)])
    cert = json.loads(json.dumps(make_certificate_ode(pr, [([F(1)], cand)])))
    assert 'delta' not in cert['witnesses'][0]
    return cert, (check_witness_ode(pr, [F(1)], cand).verdict.value,
                  check_certificate(cert).verdict.value, ref_check(cert, 2)['verdict'])


@pytest.mark.parametrize('case', [GROWTH, QUOTIENT])
def test_witnesses_with_envelopes(case):
    end = case[3]
    assert set(witness(case, end, F(1, 100))[1]) == {'VALID'}
    assert set(witness(case, end + .1, F(1, 100))[1]) == {'INVALID'}       # proved incompatible
    assert set(witness(case, end + .0101, F(1, 100))[1]) == {'INCONCLUSIVE'}    # undecided
    # An envelope below the error proves nothing, for true and for false claims.
    for bar in ((F(1, 10 ** 6), F(0)), (F(1, 10 ** 6), F(1, 10 ** 7)), (F(0), F(0))):
        for y in (end, end + .1):
            assert set(witness(case, y, F(1, 100), bar)[1]) == {'INCONCLUSIVE'}


def test_witness_entry_errors_and_jumps_are_charged():
    m = ODEModel(['x'], ['a'], ['0*x'], ['a'], {'x': 'x'})
    pr = ODEProblem(m, [(F(2), 'x', F(1))], F(1, 10), ((F(0), F(2)),), 0)

    def verdicts(first, second, bars):
        cand = ODECandidate([F(0), F(1), F(2)], [(Poly([first]),), (Poly([second]),)],
                            envelope=[(Poly(b),) for b in bars])
        cert = json.loads(json.dumps(make_certificate_ode(pr, [([F(1)], cand)])))
        return {check_certificate(cert).verdict.value, ref_check(cert, 2)['verdict']}
    e, up = F(1, 1000), F(1, 10 ** 6)
    good = [(e, up), (2 * e, up)]
    assert verdicts(1, 1, good) == {'VALID'}
    off = 1 + F(1, 50)
    assert verdicts(off, off, good) == {'INCONCLUSIVE'}                    # wrong initial value
    assert verdicts(1, 1 + F(1, 50), good) == {'INCONCLUSIVE'}             # jump of the candidate
    assert verdicts(1, 1, [(2 * e, up), (e, up)]) == {'INCONCLUSIVE'}      # jump of the envelope


@pytest.mark.parametrize('rate,p,start,slow,fast', SHARP)
def test_witness_envelopes_need_every_term_too(rate, p, start, slow, fast):
    h = F(1, 16)
    pr = ODEProblem(ODEModel(['x'], ['a'], [rate], ['0'], {'x': 'x'}), [(h, 'x', F(0))],
                    F(1), ((F(1), F(1)),), 0)
    for slope, verdict in ((slow, 'INCONCLUSIVE'), (F(fast), 'VALID')):
        cand = ODECandidate([F(0), h], [(Poly(p),)], envelope=[(Poly([start, slope * h]),)])
        cert = json.loads(json.dumps(make_certificate_ode(pr, [([F(1)], cand)])))
        assert check_certificate(cert).verdict.value == verdict, slope
        assert ref_check(cert, 2)['verdict'] == verdict, slope


def test_malformed_witness_envelopes_are_invalid_in_both_checkers():
    cert, _ = witness(GROWTH, GROWTH[3], F(1, 100))
    edits = [lambda w: w.update(envelope=None), lambda w: w.update(envelope=[]),
             lambda w: w.update(envelope=[[]]), lambda w: w['envelope'].append([['1']]),
             lambda w: w['envelope'][0].append(['1']), lambda w: w.update(envelope=[[[1]]]),
             lambda w: w.update(delta='1'), lambda w: w.update(scales=['1']),
             lambda w: w.pop('envelope'), lambda w: w.pop('pieces')]
    for edit in edits:
        c = copy.deepcopy(cert)
        edit(c['witnesses'][0])
        assert check_certificate(c).verdict is Verdict.INVALID
        assert ref_check(c, 2)['verdict'] == 'INVALID'


# x' = -k x exp(-t), x(0) = 1: the lifted system adds z = exp(-t), z' = -z.
def lifted(y, bound, rise=F(13, 100), aux=F(1, 10 ** 4)):
    pr = ODEProblem(ODEModel(['x'], ['k'], ['-k*x*exp(-t)'], ['1'], {'x': 'x'}),
                    [(1, 'x', F(y).limit_denominator(10 ** 9))], bound, ((F(9, 10), F(11, 10)),), 0)
    nodes = np.linspace(0, 1, 40)
    pieces = tuple(Poly([F(float(c)).limit_denominator(10 ** 12) for c in
                         np.polynomial.polynomial.polyfit(nodes, v, 9)])
                   for v in (np.exp(np.exp(-nodes) - 1), np.exp(-nodes)))
    cand = EnvelopeCandidate(ODECandidate((0, 1), (pieces,), 1), (),
                             ((Poly([F(1, 1000), rise]), Poly([aux])),))
    cert = json.loads(json.dumps(make_certificate_bounds_ode(
        pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
    return check_box_ode(pr, pr.box, cand).verdict.value, ref_check(cert, 8)['verdict']


def test_envelopes_on_a_lifted_model():
    assert lifted(.9, F(1, 100)) == ('VALID', 'VALID')
    for k in (.9, .95, 1., 1.07, 1.1):
        attained = exp(-k * (1 - exp(-1)))
        for rise in (F(13, 100), F(1, 100), F(0)):
            assert 'VALID' not in lifted(attained, F(1, 10 ** 6), rise)
    assert 'VALID' not in lifted(.9, F(1, 100), F(5, 100))     # parameter spread not covered
    assert 'VALID' not in lifted(.9, F(1, 100), aux=F(0))      # auxiliary state has a defect

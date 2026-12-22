"""Box candidates polynomial in the parameters: soundness, sharpness and strict replay."""
import copy
import json
import random
from fractions import Fraction as F
from math import comb, exp

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import (
    AffineCandidate,
    PolynomialCandidate,
    check_box_ode,
    make_certificate_bounds_ode,
)
from twindex.poly import Poly
from twindex_ref import check_certificate as ref_check

# x' = -k x, x(0) = 1 + a: the solution (1 + a) exp(-k t) has explicit derivatives in k.
BOX = [(F(-1, 10), F(1, 10)), (F(1, 2), F(3, 2))]
STEPS, H = 8, F(1, 4)


def problem(y, bound, box=BOX):
    m = ODEModel(['x'], ['a', 'k'], ['-k*x'], ['1 + a'], {'x': 'x'})
    return ODEProblem(m, [(F(2), 'x', F(y).limit_denominator(10 ** 9))], F(bound), box, 0)


def coefficient(i, j, start, order=12):
    """Taylor polynomial in tau of the (a^i (k-1)^j) coefficient on the segment at start."""
    from math import factorial
    if i > 1:
        return Poly()
    # (-t)^j/j! exp(-t) at t = start + H tau
    out = []
    for n in range(order):
        c = sum((-1) ** (j + n - m) * comb(j, m) * float(start) ** (j - m) / factorial(n - m)
                for m in range(min(j, n) + 1)) * exp(-float(start)) / factorial(j)
        out.append(F(round(c * float(H) ** n * 2 ** 40), 2 ** 40))
    return Poly(out)


def family(order):
    base = ODECandidate([H * s for s in range(STEPS + 1)],
                        [(coefficient(0, 0, H * s),) for s in range(STEPS)], F(1, 2))
    terms = tuple(((i, q - i), tuple((coefficient(i, q - i, H * s),) for s in range(STEPS)))
                  for q in range(1, order + 1) for i in (0, 1) if i <= q)
    return base, terms


def certificate(cand, y, bound):
    return json.loads(json.dumps(make_certificate_bounds_ode(
        problem(y, bound), [cand], {'status': 'outside', 'candidate': 0}, 0)))


def both(cand, y, bound, cells=8):
    main = check_box_ode(problem(y, bound), BOX, cand).verdict
    return main, ref_check(certificate(cand, y, bound), cells)['verdict']


def test_each_order_excludes_what_the_previous_one_cannot():
    top = 1.1 * exp(-1.0)                             # largest value of x(2) on the box
    margins = {}
    for order in (1, 2, 3, 4):
        cand = PolynomialCandidate(*family(order))
        for gap in (.0002 * 1.3 ** n for n in range(30)):
            if both(cand, top + gap + 1e-3, F(1, 1000)) == (Verdict.VALID, 'VALID'):
                margins[order] = gap
                break
    assert sorted(margins) == [1, 2, 3, 4]
    assert margins[1] > margins[2] > margins[3] >= margins[4]


def test_order_one_is_the_affine_candidate():
    base, terms = family(1)
    slopes = {a: q for a, q in terms}
    affine = AffineCandidate(base, (slopes[1, 0], slopes[0, 1]))
    for y in (.45, .6, .7, .9, 1.2):
        a = check_box_ode(problem(y, F(1, 100)), BOX, affine)
        b = check_box_ode(problem(y, F(1, 100)), BOX, PolynomialCandidate(base, terms))
        assert (a.verdict, a.details) == (b.verdict, b.details)


@pytest.mark.parametrize('order', [2, 3])
def test_no_attained_value_is_ever_excluded(order):
    base, terms = family(order)
    rng = random.Random(order)
    damaged = [terms]
    for scale in (F(0), F(-1), F(3)):                 # wrong coefficients stay sound
        n = rng.randrange(len(terms))
        damaged.append(tuple((a, tuple((p[0].scale(scale),) for p in q) if i == n else q)
                             for i, (a, q) in enumerate(terms)))
    a, q = terms[-1]                                  # a jump in one coefficient
    damaged.append((*terms[:-1], (a, (*q[:4], (q[4][0] + Poly.const(F(1, 5)),), *q[5:]))))
    for bad in damaged:
        cand = PolynomialCandidate(base, bad)
        for a, k in ((-.1, .5), (.1, .5), (-.1, 1.5), (.1, 1.5),
                     (rng.uniform(-.1, .1), rng.uniform(.5, 1.5))):
            assert 'VALID' not in [getattr(v, 'value', v) for v in
                                   both(cand, (1 + a) * exp(-2 * k), F(1, 10 ** 6))]


def test_malformed_expansions_are_invalid_in_both_checkers():
    cert = certificate(PolynomialCandidate(*family(2)), 1.5, F(1, 1000))
    assert check_certificate(cert).verdict is Verdict.VALID
    assert ref_check(cert, 8)['verdict'] == 'VALID'

    def repeat(e):
        e.append(copy.deepcopy(e[0]))
    edits = [repeat, lambda e: e.clear(), lambda e: e[0].pop('powers'),
             lambda e: e[0].update(extra=1), lambda e: e[0].update(powers=[0, 0]),
             lambda e: e[0].update(powers=[1]), lambda e: e[0].update(powers=[1, 0, 0]),
             lambda e: e[0].update(powers=[-1, 2]), lambda e: e[0].update(powers=[True, 0]),
             lambda e: e[0].update(powers=['1', 0]), lambda e: e[0].update(powers=[1.0, 0]),
             lambda e: e[0].update(powers=[5, 4]), lambda e: e[0].update(powers=None),
             lambda e: e[0]['pieces'].pop(), lambda e: e[0].update(pieces=None),
             lambda e: e[0]['pieces'][0].append(['0']),
             lambda e: e[0]['pieces'][0].__setitem__(0, [0.5]), lambda e: e.__setitem__(0, 3)]
    for edit in edits:
        c = copy.deepcopy(cert)
        edit(c['candidates'][0]['expansion'])
        assert check_certificate(c).verdict is Verdict.INVALID, edit
        assert ref_check(c, 8)['verdict'] == 'INVALID', edit
    for value in (None, {}, 'x'):
        c = copy.deepcopy(cert)
        c['candidates'][0]['expansion'] = value
        assert check_certificate(c).verdict is Verdict.INVALID
        assert ref_check(c, 8)['verdict'] == 'INVALID'
    c = copy.deepcopy(cert)                           # the two fields exclude each other
    pieces = c['candidates'][0]['expansion'][0]['pieces']
    c['candidates'][0]['sensitivities'] = [pieces, pieces]
    assert check_certificate(c).verdict is Verdict.INVALID
    assert ref_check(c, 8)['verdict'] == 'INVALID'


def test_constructor_rejects_bad_powers():
    base, terms = family(1)
    q = terms[0][1]
    for bad in ((), (((0, 0), q),), (((1, 0), q), ((1, 0), q)), (((9, 0), q),), (((1, 0), q[:3]),)):
        with pytest.raises(ValueError):
            PolynomialCandidate(base, bad)


def test_lifted_models_accept_expansions():
    """exp(-k) is an irrational parameter constant and exp(-t) needs an auxiliary state."""
    m = ODEModel(['x'], ['k'], ['-k*x + exp(-t)'], ['1'], {'x': 'x'})
    pr = ODEProblem(m, [(F(1), 'x', F(3))], F(1, 10), [(F(1, 2), F(3, 2))], 0)
    n = len(m.states)
    flat = [tuple(Poly.const(F(1)) for _ in range(n)) for _ in range(8)]
    zero = tuple(tuple(Poly() for _ in range(n)) for _ in range(8))
    cand = PolynomialCandidate(ODECandidate([F(i, 8) for i in range(9)], flat, F(5)),
                               (((1,), zero), ((2,), zero)))
    plain = check_box_ode(pr, pr.box, cand.base)
    assert check_box_ode(pr, pr.box, cand).verdict is plain.verdict
    cert = json.loads(json.dumps(make_certificate_bounds_ode(
        pr, [cand], {'status': 'outside', 'candidate': 0}, 0)))
    assert ref_check(cert, 8)['verdict'] in ('VALID', 'INCONCLUSIVE')

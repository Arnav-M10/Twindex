"""Box candidates affine in the parameters: soundness, sharpness and strict replay."""
import copy
import json
import random
from fractions import Fraction as F

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import AffineCandidate, check_box_ode, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex_ref import check_certificate as ref_check


def taylor_logistic(a, k, x0, order):
    """Exact Taylor coefficients at 0 of x' = a x (1 - k x)."""
    c = [x0]
    for n in range(order):
        sq = sum((c[i] * c[n - i] for i in range(n + 1)), F(0))
        c.append(a * (c[n] - k * sq) / (n + 1))
    return c


def round_poly(c, bits=30):
    return Poly([F(round(v * 2 ** bits), 2 ** bits) for v in c])


def logistic_family(a, k, steps, h, order=8, d=F(1, 10 ** 5)):
    """Centre trajectory and difference-quotient sensitivities, segment by segment."""
    starts = {'c': F(1), 'a': F(1), 'k': F(1)}
    par = {'c': (a, k), 'a': (a + d, k), 'k': (a, k + d)}
    base, sa, sk = [], [], []
    for _ in range(steps):
        co = {}
        for key, (pa, pk) in par.items():
            c = [v * h ** n for n, v in enumerate(taylor_logistic(pa, pk, starts[key], order))]
            co[key] = c
            starts[key] = F(round(sum(c) * 2 ** 50), 2 ** 50)
        base.append((round_poly(co['c']),))
        sa.append((round_poly([(x - y) / d for x, y in zip(co['a'], co['c'], strict=True)]),))
        sk.append((round_poly([(x - y) / d for x, y in zip(co['k'], co['c'], strict=True)]),))
    return base, (tuple(sa), tuple(sk))


def problem(y, bound, box):
    m = ODEModel(['x'], ['a', 'k'], ['a*x*(1 - k*x)'], ['1'], {'x': 'x'})
    return ODEProblem(m, [(F(2), 'x', y)], bound, box, 0)


BOX = [(F(9, 10), F(11, 10)), (F(1, 10), F(3, 20))]


def pieces():
    base, slopes = logistic_family(F(1), F(1, 8), 8, F(1, 4))
    breaks = [F(j, 4) for j in range(9)]
    return ODECandidate(breaks, base, F(1, 2)), slopes


def certificate(cand, y=F(9), bound=F(1, 10)):
    tree = {'status': 'outside', 'candidate': 0}
    return make_certificate_bounds_ode(problem(y, bound, BOX), [cand], tree, 0)


def exact(a, k, t=2.0):
    from math import exp
    return 1 / (k + (1 - k) * exp(-a * t))


def test_family_excludes_what_a_fixed_candidate_cannot():
    base, slopes = pieces()
    top = F(exact(1.1, .1)).limit_denominator(1000)
    y = top + F(1, 2)                      # the true range ends 0.5 below y; b = 0.1
    pr = problem(y, F(1, 10), BOX)
    assert check_box_ode(pr, BOX, base).verdict is Verdict.INCONCLUSIVE
    assert check_box_ode(pr, BOX, AffineCandidate(base, slopes)).verdict is Verdict.VALID


def test_no_attained_value_is_ever_excluded():
    base, slopes = pieces()
    cand, rng = AffineCandidate(base, slopes), random.Random(3)
    for _ in range(25):
        a = rng.uniform(.9, 1.1)
        k = rng.uniform(.1, .15)
        y = F(exact(a, k)).limit_denominator(10 ** 9)
        pr = problem(y, F(1, 10 ** 6), BOX)
        assert check_box_ode(pr, BOX, cand).verdict is not Verdict.VALID
        cert = certificate(cand, y, F(1, 10 ** 6))
        assert ref_check(json.loads(json.dumps(cert)), 4)['verdict'] != 'VALID'


@pytest.mark.parametrize('scale', [F(0), F(-1), F(3), F(1, 2)])
def test_wrong_sensitivities_never_exclude_an_attained_value(scale):
    base, slopes = pieces()
    bad = tuple(tuple(tuple(p.scale(scale) for p in ps) for ps in q) for q in slopes)
    cand = AffineCandidate(base, bad)
    for a, k in ((.9, .15), (1.1, .1), (1.0, .125), (.9, .1), (1.1, .15)):
        y = F(exact(a, k)).limit_denominator(10 ** 9)
        assert check_box_ode(problem(y, F(1, 10 ** 6), BOX), BOX, cand
                             ).verdict is not Verdict.VALID
        assert ref_check(certificate(cand, y, F(1, 10 ** 6)), 4)['verdict'] != 'VALID'


def test_jumps_and_initial_errors_of_the_sensitivities_are_charged():
    base, slopes = pieces()
    top = F(exact(1.1, .1)).limit_denominator(1000)
    pr = problem(top + F(1, 2), F(1, 10), BOX)
    for seg in (0, 4):                     # shift one segment's sensitivity by a constant
        q = [list(ps) for ps in slopes[0]]
        q[seg] = [q[seg][0] + Poly.const(F(20))]
        bad = AffineCandidate(base, (tuple(map(tuple, q)), slopes[1]))
        assert check_box_ode(pr, BOX, bad).verdict is Verdict.INCONCLUSIVE
        cert = certificate(bad, top + F(1, 2))
        assert ref_check(cert, 4)['verdict'] == 'INCONCLUSIVE'


def test_both_checkers_replay_the_certificate_and_reject_malformed_ones():
    base, slopes = pieces()
    top = F(exact(1.1, .1)).limit_denominator(1000)
    cert = json.loads(json.dumps(certificate(AffineCandidate(base, slopes), top + F(1, 2))))
    assert check_certificate(cert).verdict is Verdict.VALID
    assert ref_check(cert, 4)['verdict'] == 'VALID'

    def broken(edit):
        c = copy.deepcopy(cert)
        edit(c['candidates'][0]['sensitivities'])
        return c
    edits = [lambda q: q.pop(), lambda q: q.append(q[0]), lambda q: q[0].pop(),
             lambda q: q[0][0].append(['0']), lambda q: q[1][2].__setitem__(0, ['x']),
             lambda q: q[0][0].__setitem__(0, [0.5])]
    for edit in edits:
        c = broken(edit)
        assert check_certificate(c).verdict is Verdict.INVALID
        assert ref_check(c, 4)['verdict'] == 'INVALID'


def test_null_sensitivities_are_malformed_in_both_checkers():
    base, slopes = pieces()
    cert = json.loads(json.dumps(certificate(AffineCandidate(base, slopes))))
    cert['candidates'][0]['sensitivities'] = None
    assert check_certificate(cert).verdict is Verdict.INVALID
    assert ref_check(cert, 4)['verdict'] == 'INVALID'


def test_a_witness_cannot_carry_sensitivities():
    base, slopes = pieces()
    cert = certificate(AffineCandidate(base, slopes))
    c = {'format': cert['format'], 'version': 2, 'kind': 'witness_ode',
         'problem': cert['problem'],
         'witnesses': [{**cert['candidates'][0], 'theta': ['1', '1/8']}]}
    assert check_certificate(c).verdict is Verdict.INVALID
    assert ref_check(c, 4)['verdict'] == 'INVALID'

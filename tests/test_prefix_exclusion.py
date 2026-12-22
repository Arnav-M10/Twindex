"""Leaf exclusion uses each datum as soon as the tube is proved up to its time."""
import json
from fractions import Fraction as Q

import pytest

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import check_box_ode, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex_ref import check_certificate as ref_check


def both(problem, cand):
    cert = make_certificate_bounds_ode(problem, [cand], {'status': 'outside', 'candidate': 0}, 0)
    cert = json.loads(json.dumps(cert))
    return check_certificate(cert).verdict.value, ref_check(cert, 16)['verdict']


def decay(measurements, eps='1/10', rhs='-k*x'):
    model = ODEModel(['x'], ['k'], [rhs], ['1'], {'x': 'x'})
    return ODEProblem(model, measurements, eps, [('1', '1')], 0)


GOOD = Poly([1, -1, Q(1, 2), Q(-1, 6), Q(1, 24), Q(-1, 120)])     # exp(-t) on [0, 1]
JUNK = Poly([50])                                               # solves nothing


def test_initial_datum_needs_no_tube():
    pr = decay([('0', 'x', '2'), ('1', 'x', '0')])
    cand = ODECandidate((Q(0), Q(1)), ((Poly([1, 40]),),), Q(1, 100))   # tube cannot close
    assert both(pr, cand) == ('VALID', 'VALID')


def test_datum_on_the_proved_prefix_excludes_despite_a_bad_tail():
    pr = decay([('1', 'x', '2'), ('2', 'x', '0')])
    cand = ODECandidate((Q(0), Q(1), Q(2)), ((GOOD,), (JUNK,)), Q(1, 10))
    assert both(pr, cand) == ('VALID', 'VALID')


@pytest.mark.parametrize('t', ['3/2', '2'])
def test_datum_beyond_the_proved_prefix_never_excludes(t):
    # The junk tail misses the datum by far, but its tube is not proved.
    pr = decay([('1', 'x', '3/8'), (t, 'x', '1/5')])
    cand = ODECandidate((Q(0), Q(1), Q(2)), ((GOOD,), (JUNK,)), Q(1, 10))
    assert both(pr, cand) == ('INCONCLUSIVE', 'INCONCLUSIVE')


def test_compatible_initial_datum_does_not_exclude():
    pr = decay([('0', 'x', '11/10'), ('1', 'x', '3/8')])       # misses by exactly eps
    cand = ODECandidate((Q(0), Q(1)), ((GOOD,),), Q(1, 10))
    assert check_box_ode(pr, pr.box, cand).verdict.value == 'INCONCLUSIVE'
    assert both(pr, cand) == ('INCONCLUSIVE', 'INCONCLUSIVE')


def test_blow_up_after_the_excluding_datum():
    # x' = x^2 blows up at t = 1; the datum at 1/2 (x = 2) excludes before that.
    pr = decay([('1/2', 'x', '5'), ('2', 'x', '0')], rhs='k*x**2')
    n = 16
    breaks = [Q(j, 2 * n) for j in range(n + 1)] + [Q(2)]
    pieces = []
    for a, b in zip(breaks[:-2], breaks[1:-1], strict=True):
        x0, h = 1 / (1 - a), b - a
        pieces.append((Poly([x0 * (x0 * h) ** i for i in range(8)]),))
    cand = ODECandidate(breaks, (*pieces, (Poly([2]),)), Q(1, 10))
    assert both(pr, cand) == ('VALID', 'VALID')

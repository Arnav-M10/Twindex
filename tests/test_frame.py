"""Frame witnesses (THEORY Theorem 16): soundness against a float solution, both checkers,
negative controls and the certificate format."""
import copy
import json
from fractions import Fraction as F
from math import cos, sin

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from twindex.checker import Verdict, check_certificate
from twindex.frame import abs_integral, frame_bound
from twindex.measurement import observable_error
from twindex.model import ProblemError
from twindex.ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    check_witness_ode,
    make_certificate_ode,
    parse_certificate_ode,
)
from twindex.poly import Poly
from twindex.solver_frame import fit_frame_witness, frame_candidate
from twindex_ref import check_certificate as ref_check

THETA = (F('0.675'), F('0.0297'), F('0.6047'), F('0.01764'))
START = (37.73, 8.01)
YEARS = 6


def truth(t_eval, theta=THETA):
    a, b, c, d = (float(v) for v in theta)
    return solve_ivp(lambda t, u: [u[0] * (a - b * u[1]), u[1] * (d * u[0] - c)],
                     (0, YEARS), START, t_eval=t_eval, rtol=1e-12, atol=1e-12).y


def lotka(shift=0.0, bound='1/2'):
    model = ODEModel(['H', 'L'], ['a', 'b', 'c', 'd'],
                     ['H*(a - b*L)', 'L*(d*H - c)'], ['3773/100', '801/100'])
    y = truth(range(YEARS + 1))
    data = [(F(t), s, F(round(float(y[i][t]) + shift, 3)).limit_denominator(1000))
            for t in range(YEARS + 1) for i, s in enumerate('HL')]
    box = tuple((v / 2, 2 * v) for v in THETA)
    return ODEProblem(model, tuple(data), F(bound), box, 0)


@pytest.fixture(scope='module')
def lv():
    problem = lotka()
    cand = frame_candidate(problem, THETA, per_unit=8, degree=8, digits=12,
                           radius=[F(1, 10 ** 5)] * 2)
    return problem, cand


def verdicts(problem, cand, theta=THETA):
    cert = json.loads(json.dumps(make_certificate_ode(problem, [(theta, cand)])))
    return check_certificate(cert).verdict.value, ref_check(cert)['verdict']


def test_abs_integral_is_exact_for_one_sign_and_an_upper_bound_otherwise():
    assert abs_integral(Poly([1, 2, 3]), 0) == 3
    assert abs_integral(Poly([-1, 0, -3]), 0) == 2
    p = Poly([F(-1, 2), 1])                       # the integral of |x - 1/2| is 1/4
    assert abs_integral(p, 0) == F(1, 2)
    assert abs_integral(p, 1) == F(1, 4)
    q = Poly([F(1, 10), -1, 1])                   # sign changes inside both halves
    exact = float(np.abs(np.polyval([1, -1, .1], np.linspace(0, 1, 200001))).mean())
    for depth in range(5):
        assert float(abs_integral(q, depth)) >= exact - 1e-6
    assert float(abs_integral(q, 6)) < exact + 1e-2
    assert abs_integral(Poly(), 3) == 0


def test_both_checkers_accept_and_the_radius_contains_the_true_solution(lv):
    problem, cand = lv
    assert verdicts(problem, cand) == ('VALID', 'VALID')
    report = check_witness_ode(problem, THETA, cand)
    assert F(report.details['frame_share']) < F(1, 100)
    for row in report.details['measurements']:
        assert F(row['error_bound']) == F(1, 10 ** 5)
    ts = np.linspace(0, YEARS, 97)
    y = truth(ts)
    for t, hare, lynx in zip(ts, *y, strict=True):
        p = cand(F(float(t)).limit_denominator(16))
        assert abs(float(p[0]) - hare) < 1e-5 and abs(float(p[1]) - lynx) < 1e-5
    assert observable_error(problem.model, cand, 'H', F(3), report.to_dict()) == F(1, 10 ** 5)


def test_a_small_radius_is_proved_too(lv):
    problem, cand = lv
    tight = ODECandidate(cand.breaks, cand.pieces, frame=cand.frame, radius=[F(1, 10 ** 6)] * 2)
    assert verdicts(problem, tight) == ('VALID', 'VALID')
    # Not below what the stored digits allow: the proof needs a larger error than the true one.
    tiny = ODECandidate(cand.breaks, cand.pieces, frame=cand.frame, radius=[F(1, 10 ** 13)] * 2)
    assert verdicts(problem, tiny) == ('INCONCLUSIVE', 'INCONCLUSIVE')


def test_data_that_the_solution_misses_are_reported(lv):
    _, cand = lv
    assert verdicts(lotka(shift=3.0), cand) == ('INVALID', 'INVALID')
    assert verdicts(lotka(bound='1/2000000'), cand)[0] in ('INCONCLUSIVE', 'INVALID')


def mutate(cand, what):
    pieces = [list(seg) for seg in cand.pieces]
    frame = [[list(row) for row in seg] for seg in cand.frame]
    k = len(pieces) // 2
    bump = Poly([0, 1, -1]).scale(F(1, 100))          # vanishes at both ends of the segment
    if what == 'state':
        pieces[k][0] = pieces[k][0] + bump
    elif what == 'state jump':
        for seg in pieces[k:]:
            seg[1] = seg[1] + F(1, 1000)
    elif what == 'frame':
        frame[k][0][1] = frame[k][0][1] + bump.scale(1000)
    elif what == 'frame jump':
        for seg in frame[k:]:
            seg[1][1] = seg[1][1] + 5
    elif what == 'singular':
        frame[k] = [[Poly.const(1), Poly.const(1)], [Poly.const(1), Poly.const(1)]]
    elif what == 'wrong sign':
        frame = [[[q.scale(-1) if j == c else q for c, q in enumerate(row)]
                  for j, row in enumerate(seg)] for seg in frame]
    return ODECandidate(cand.breaks, pieces, frame=frame, radius=cand.radius)


@pytest.mark.parametrize('what', ['state', 'state jump', 'frame', 'frame jump', 'singular'])
def test_no_mutation_is_accepted(lv, what):
    problem, cand = lv
    got = verdicts(problem, mutate(cand, what))
    assert 'VALID' not in got, got


def test_small_jumps_are_charged_not_ignored(lv):
    problem, cand = lv
    pieces = [list(seg) for seg in cand.pieces]
    for seg in pieces[20:]:
        seg[0] = seg[0] + F(1, 10 ** 9)                # the candidate jumps once, at segment 20
    moved = ODECandidate(cand.breaks, pieces, frame=cand.frame, radius=cand.radius)
    assert verdicts(problem, moved) == ('VALID', 'VALID')
    f, u0 = problem.model.specialise(THETA)
    start = [(v, v) for v in u0]
    plain = frame_bound(f, problem.model.states, cand.breaks, cand.pieces, cand.frame,
                        cand.radius, cand.decay, start, 3)
    jumped = frame_bound(f, problem.model.states, moved.breaks, moved.pieces, moved.frame,
                         moved.radius, moved.decay, start, 3)
    assert plain[0] is None and jumped[0] is None and jumped[1] > plain[1]


def test_malformed_frames_are_invalid(lv):
    problem, cand = lv
    cert = json.loads(json.dumps(make_certificate_ode(problem, [(THETA, cand)])))
    assert parse_certificate_ode(cert)[2][0][1].frame == cand.frame

    def broken(change):
        bad = copy.deepcopy(cert)
        change(bad['witnesses'][0])
        return check_certificate(bad).verdict.value, ref_check(bad)['verdict']
    assert broken(lambda w: w.pop('radius')) == ('INVALID', 'INVALID')
    assert broken(lambda w: w.update(radius=['0', '1'])) == ('INVALID', 'INVALID')
    assert broken(lambda w: w.update(radius=['1'])) == ('INVALID', 'INVALID')
    assert broken(lambda w: w.update(decay=['-1', '0'])) == ('INVALID', 'INVALID')
    assert broken(lambda w: w.update(delta='1')) == ('INVALID', 'INVALID')
    assert broken(lambda w: w.update(envelope=w['pieces'])) == ('INVALID', 'INVALID')
    assert broken(lambda w: w['frame'].pop()) == ('INVALID', 'INVALID')
    assert broken(lambda w: w['frame'][0].pop()) == ('INVALID', 'INVALID')
    assert broken(lambda w: w['frame'][0][0].pop()) == ('INVALID', 'INVALID')
    assert broken(lambda w: w['frame'][0][0].__setitem__(0, ['x'])) == ('INVALID', 'INVALID')
    with pytest.raises(ProblemError):
        ODECandidate(cand.breaks, cand.pieces, frame=cand.frame)
    with pytest.raises(ProblemError):
        ODECandidate(cand.breaks, cand.pieces, radius=[1, 1])


def test_pairs_may_use_frames(lv):
    problem, cand = lv
    other = tuple(v * F(1001, 1000) if i == 0 else v for i, v in enumerate(THETA))
    twin, report = fit_frame_witness(lotka(bound='3'), other, ladder=((8, 12),),
                                     radius=[F(1, 10 ** 5)] * 2)
    assert report.verdict is Verdict.VALID
    cert = json.loads(json.dumps(make_certificate_ode(
        lotka(bound='3'), [(THETA, cand), (other, twin)], gap=other[0] - THETA[0])))
    assert (check_certificate(cert).verdict.value, ref_check(cert)['verdict']) == ('VALID', 'VALID')
    cert['claim']['gap'] = '1'
    assert check_certificate(cert).verdict.value == 'INVALID'
    assert ref_check(cert)['verdict'] == 'INVALID'


def cycle(horizon=12):
    """Stuart-Landau oscillator on its attracting circle: the solution is (cos t, sin t)."""
    model = ODEModel(['x', 'y'], ['w'],
                     ['-w*y + (1 - x**2 - y**2)*x', 'w*x + (1 - x**2 - y**2)*y'], [1, 0])
    data = [(F(t), s, F(round(v(t), 6)).limit_denominator(10 ** 6))
            for t in range(1, horizon + 1) for s, v in (('x', cos), ('y', sin))]
    return ODEProblem(model, tuple(data), F(1, 10 ** 4), ((F(1, 2), F(2)),), 0)


def test_an_attracting_cycle_needs_the_decay_rates():
    problem = cycle()
    # W = [[x, y], [-y, x]] solves W' = -W A + J W with J = diag(-2, 0) along the cycle.
    cand = frame_candidate(problem, (1,), per_unit=8, degree=10, digits=14, decay=[2, 0],
                           radius=[F(1, 10 ** 6)] * 2)
    w = cand.frame[40]
    x, y = (float(v) for v in cand(cand.breaks[40]))
    assert abs(float(w[0][0](0)) - x) < 1e-9 and abs(float(w[1][0](0)) + y) < 1e-9
    assert verdicts(problem, cand, (1,)) == ('VALID', 'VALID')
    cert = make_certificate_ode(problem, [((1,), cand)])
    assert cert['witnesses'][0]['decay'] == ['2', '0']
    # Without them the frame grows like exp(2t): correct, but with far larger numbers.
    plain = frame_candidate(problem, (1,), per_unit=8, degree=10, digits=14,
                            radius=[F(1, 10 ** 6)] * 2)
    assert max(abs(q(1)) for row in plain.frame[-1] for q in row) > 10 ** 9
    assert max(abs(q(1)) for row in cand.frame[-1] for q in row) < 2
    # Wrong rates are not accepted with the frame that belongs to the right ones.
    wrong = ODECandidate(cand.breaks, cand.pieces, frame=cand.frame, radius=cand.radius,
                         decay=[0, 2])
    assert 'VALID' not in verdicts(problem, wrong, (1,))


def test_the_generator_needs_polynomial_right_hand_sides():
    model = ODEModel(['x'], ['k'], ['-k*x/(1 + x)'], [1])
    problem = ODEProblem(model, ((F(1), 'x', F(1, 2)),), F(1), ((F(1), F(2)),), 0)
    with pytest.raises(ProblemError):
        frame_candidate(problem, [1])

"""Affine candidate families on parameter boxes (THEORY Theorem 3')."""

from fractions import Fraction as F

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.affine import affine_residual_bound, residual_expansion, sensor_range
from twindex.certificate import (
    CertificateError,
    make_box_certificate,
    make_paving_certificate,
    parse_certificate,
)
from twindex.checker import Verdict, box_residual_bound, check_box, check_certificate
from twindex.model import V1_MODEL, Model, Problem
from twindex.poly import Poly

X = Poly.x()
BUMP = X - X**2
W = BUMP.scale(F(1, 2))
SENS = [
    BUMP.scale(F(1, 1000)),
    (BUMP * X).scale(F(-1, 900)),
    Poly(),
    (BUMP * X * X).scale(F(1, 700)),
]
small = st.fractions(min_value=-1, max_value=1, max_denominator=20)


def evaluate(expansion, delta):
    total = Poly()
    for alpha, coeff in expansion.items():
        w = F(1)
        for d, a in zip(delta, alpha, strict=True):
            w *= d**a
        total = total + coeff.scale(w)
    return total


@settings(max_examples=40, deadline=None)
@given(st.lists(small, min_size=4, max_size=4))
def test_expansion_is_exact(delta):
    c = [F(2), F(3), F(1), F(5)]
    exp = residual_expansion(V1_MODEL, c, W, SENS)
    family_member = W + sum((s.scale(d) for s, d in zip(SENS, delta, strict=True)), Poly())
    theta = [ci + di for ci, di in zip(c, delta, strict=True)]
    assert evaluate(exp, delta) == V1_MODEL.residual(family_member, theta)


@settings(max_examples=30, deadline=None)
@given(st.lists(small, min_size=4, max_size=4))
def test_bound_dominates_every_member(delta):
    model = Model(degree=3, nonlinearity=((1, F(1, 2)), (3, 1)))
    c, h = [F(2)] * 4, [F(1)] * 4
    rho = affine_residual_bound(model, c, h, W, SENS, depth=4)
    member = W + sum((s.scale(d) for s, d in zip(SENS, delta, strict=True)), Poly())
    theta = [ci + di for ci, di in zip(c, delta, strict=True)]
    r = model.residual(member, theta)
    # soundness: rho bounds |r| everywhere, so in particular on a fine grid
    assert max(abs(r(F(k, 64))) for k in range(65)) <= rho


def test_zero_sensitivities_reduce_to_plain_box_bound():
    c, h = [F(2)] * 4, [F(1, 2), F(1), F(0), F(3, 2)]
    zero = [Poly()] * 4
    assert affine_residual_bound(V1_MODEL, c, h, W, zero, depth=6) == \
        box_residual_bound(c, h, W, 6)


def test_sensor_range_is_exact():
    h = [F(1), F(2), F(3), F(4)]
    lo, hi = sensor_range(W, SENS, h, F(1, 3))
    vals = []
    for signs in range(16):
        d = [h[j] * (1 if signs >> j & 1 else -1) for j in range(4)]
        member = W + sum((s.scale(dj) for s, dj in zip(SENS, d, strict=True)), Poly())
        vals.append(member(F(1, 3)))
    assert lo == min(vals) and hi == max(vals)


def _manufactured_problem(eps=F(1, 100)):
    # p = W solves -u'' + q u^3 = g exactly at theta = c; box around c
    c = [F(3, 2)] * 4
    g = -W.deriv(2) + V1_MODEL.q(c) * W**3
    model = Model(source=g)
    sensors = [F(1, 4), F(1, 2), F(3, 4)]
    prob = Problem.build(sensors, [W(s) for s in sensors], eps, [[1, 2]] * 4, 0, model)
    return prob, c


def test_affine_box_valid_and_contradictions():
    prob, c = _manufactured_problem()
    h = [F(1, 2)] * 4
    sens = [Poly()] * 4
    assert check_box(prob, c, h, W, "inside", 6, sens).verdict is Verdict.VALID
    assert check_box(prob, c, h, W, "outside", 6, sens).verdict is Verdict.INVALID


def test_affine_box_rejects_bad_sensitivities():
    prob, c = _manufactured_problem()
    h = [F(1, 2)] * 4
    assert check_box(prob, c, h, W, "inside", 6, [Poly()] * 3).verdict is Verdict.INVALID
    bad = [Poly([1])] + [Poly()] * 3  # s(0) != 0
    assert check_box(prob, c, h, W, "inside", 6, bad).verdict is Verdict.INVALID


def test_affine_certificates_roundtrip():
    prob, c = _manufactured_problem()
    h = [F(1, 2)] * 4
    sens = [BUMP.scale(F(1, 10**6))] * 4
    cert = make_box_certificate(prob, c, h, W, "inside", sensitivities=sens)
    assert len(cert["box"]["sensitivities"]) == 4
    assert check_certificate(cert).verdict is Verdict.VALID
    cert["box"]["sensitivities"] = cert["box"]["sensitivities"][:2]
    with pytest.raises(CertificateError):
        parse_certificate(cert)
    leaf = {"status": "inside", "p": 0, "s": [1, 1, 1, 1]}
    pav = make_paving_certificate(prob, [W, BUMP.scale(F(1, 10**6))], leaf, F(1), F(1))
    assert check_certificate(pav).verdict is Verdict.VALID
    pav["paving"]["s"] = [1, 1, 1]
    assert check_certificate(pav).verdict is Verdict.INVALID
    pav["paving"]["s"] = [1, 1, 1, 9]
    with pytest.raises(CertificateError, match="invalid index"):
        parse_certificate(pav)
    unresolved = make_paving_certificate(prob, [W], {"status": "unresolved"}, F(1))
    unresolved["paving"]["s"] = [0, 0, 0, 0]
    with pytest.raises(CertificateError, match="takes no candidate"):
        parse_certificate(unresolved)

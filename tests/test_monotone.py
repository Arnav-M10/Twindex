"""Monotone two-corner boxes (THEORY Theorem 6) and exact nonnegativity."""

import random
from fractions import Fraction as F

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.candidate import to_candidate
from twindex.certificate import (
    CertificateError,
    load_certificate,
    make_box_certificate,
    make_paving_certificate,
    parse_certificate,
)
from twindex.checker import (
    Verdict,
    check_box,
    check_certificate,
    check_witness,
    monotone_hypotheses,
)
from twindex.model import Model, Problem
from twindex.poly import Poly, nonneg_status
from twindex.solver import solve_bvp

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]
X = Poly.x()
rationals = st.fractions(min_value=-5, max_value=5, max_denominator=30)


def cand(theta, model=None):
    kw = {} if model is None else {"model": model}
    return Poly(to_candidate(solve_bvp([float(t) for t in theta], n=48, **kw)))


@pytest.fixture(scope="module")
def prob():
    return load_certificate(ROOT / "examples" / "theta500_pair.json").problem


# ----------------------------------------------------------------- nonneg_status


def test_nonneg_status_known_cases():
    third = Poly([F(1, 3)])
    assert nonneg_status(Poly([1])) is True
    assert nonneg_status(Poly([-1])) is False
    assert nonneg_status(X * (1 - X)) is True
    assert nonneg_status(X - third) is False
    assert nonneg_status((X - Poly([F(1, 2)])) ** 2) is True  # dyadic double root
    assert nonneg_status((X - third) ** 2, depth=10) is None  # non-dyadic double root


@settings(max_examples=120)
@given(st.lists(rationals, min_size=1, max_size=6), st.integers(min_value=0, max_value=8))
def test_nonneg_status_is_sound(coeffs, depth):
    p = Poly(coeffs)
    status = nonneg_status(p, depth)
    grid = [p(F(k, 64)) for k in range(65)]
    if status is True:
        assert min(grid) >= 0
    if status is False:
        assert min(grid) < 0 or any(p(F(k, 2**depth)) < 0 for k in range(2**depth + 1))


# --------------------------------------------------------------------- theorem 6


def test_monotonicity_numerically(prob):
    """Sanity check of Theorem 6 with the (untrusted) solver: u decreases in every theta_j."""
    from numpy.polynomial.chebyshev import chebval
    xs = [0.1, 0.3, 0.5, 0.7, 0.9]
    base = chebval([2 * x - 1 for x in xs], solve_bvp([500] * 4, n=48))
    for j in range(4):
        theta = [500.0] * 4
        theta[j] = 700.0
        bigger = chebval([2 * x - 1 for x in xs], solve_bvp(theta, n=48))
        assert all(b <= a + 1e-12 for a, b in zip(base, bigger, strict=True))


def test_monotone_box_inside_and_outside(prob):
    c, h = [F(500)] * 4, [F(5)] * 4
    lo, hi = [F(495)] * 4, [F(505)] * 4
    corners = (cand(lo), cand(hi))
    assert check_box(prob, c, h, None, "inside", corners=corners).verdict is Verdict.VALID
    assert check_box(prob, c, h, None, "outside", corners=corners).verdict is Verdict.INVALID
    far = (cand([0] * 4), cand([100] * 4))
    rep = check_box(prob, [F(50)] * 4, [F(50)] * 4, None, "outside", corners=far)
    assert rep.verdict is Verdict.VALID
    assert check_box(prob, [F(50)] * 4, [F(50)] * 4, None, "inside",
                     corners=far).verdict is Verdict.INVALID


def test_inside_boxes_never_contradicted_by_interior_witnesses(prob):
    """Consistency: no theta in a VALID-inside monotone box may be proved incompatible."""
    c, h = [F(500)] * 4, [F(20)] * 4
    corners = (cand([F(480)] * 4), cand([F(520)] * 4))
    assert check_box(prob, c, h, None, "inside", corners=corners).verdict is Verdict.VALID
    rng = random.Random(3)
    for _ in range(4):
        theta = [F(480 + rng.randint(0, 40)) for _ in range(4)]
        assert check_witness(prob, theta, cand(theta)).verdict is not Verdict.INVALID


def test_monotone_hypotheses():
    sensors, eps, box = [F(1, 2)], F(1, 100), [[0, 1]] * 4
    ok = Problem.build(sensors, [0], eps, box)
    assert monotone_hypotheses(ok)[0] is Verdict.VALID
    neg_g = Problem.build(sensors, [0], eps, box, model=Model(source=Poly([-1])))
    assert monotone_hypotheses(neg_g)[0] is Verdict.INVALID
    neg_bc = Problem.build(sensors, [0], eps, box, model=Model(boundary=(-1, 0)))
    assert monotone_hypotheses(neg_bc)[0] is Verdict.INVALID
    third = Poly([F(1, 3)])
    unsure = Problem.build(sensors, [0], eps, box, model=Model(source=(X - third) ** 2))
    assert monotone_hypotheses(unsure, depth=6)[0] is Verdict.INCONCLUSIVE
    # the hypothesis failure propagates to the box verdict
    w = (X - X**2).scale(F(1, 2))
    rep = check_box(neg_g, [F(1, 2)] * 4, [F(1, 2)] * 4, None, "inside", corners=(w, w))
    assert rep.verdict is Verdict.INVALID


def test_monotone_box_input_rules(prob):
    w = (X - X**2).scale(F(1, 2))
    c, h = [F(500)] * 4, [F(1)] * 4
    assert check_box(prob, c, h, w, "inside", corners=(w, w)).verdict is Verdict.INVALID
    assert check_box(prob, c, h, None, "inside", sensitivities=[Poly()] * 4,
                     corners=(w, w)).verdict is Verdict.INVALID
    bad = w + Poly([1])
    assert check_box(prob, c, h, None, "inside", corners=(bad, w)).verdict is Verdict.INVALID
    assert check_box(prob, c, [F(600)] * 4, None, "inside",
                     corners=(w, w)).verdict is Verdict.INVALID  # exceeds prior


def test_monotone_certificates_roundtrip(prob):
    c, h = [F(500)] * 4, [F(5)] * 4
    corners = (cand([F(495)] * 4), cand([F(505)] * 4))
    cert = make_box_certificate(prob, c, h, None, "inside", corners=corners)
    assert "p" not in cert["box"] and len(cert["box"]["corners"]) == 2
    assert check_certificate(cert).verdict is Verdict.VALID
    both = dict(cert, box=dict(cert["box"], p=cert["box"]["corners"][0]))
    with pytest.raises(CertificateError, match="exactly one"):
        parse_certificate(both)
    # a paving whose two halves are monotone leaves sharing the middle corner
    local = Problem.build(prob.sensors, prob.data, prob.epsilon, [[495, 505]] * 4)
    mid = [F(500), F(495), F(495), F(495)]
    cands = [cand([F(495)] * 4), cand([F(500), F(505), F(505), F(505)]),
             cand(mid), cand([F(505)] * 4)]
    tree = {"split": 0, "at": 500, "children": [
        {"status": "inside", "corners": [0, 1]},
        {"status": "inside", "corners": [2, 3]},
    ]}
    pav = make_paving_certificate(local, cands, tree, F(10), F(10))
    rep = check_certificate(pav)
    assert rep.verdict is Verdict.VALID, rep.reasons
    pav["paving"]["children"][0]["corners"] = [0, 9]
    with pytest.raises(CertificateError):
        parse_certificate(pav)

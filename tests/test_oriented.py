"""Oriented pavings (THEORY Theorem 8): theta = origin + A phi, leaves are phi-boxes."""

import itertools
from fractions import Fraction as F

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.certificate import CertificateError, make_paving_certificate, parse_certificate
from twindex.checker import Verdict, check_certificate
from twindex.linalg import SingularMatrixError, exact_inverse, interval_image
from twindex.model import Model, Problem
from twindex.poly import Poly

X = Poly.x()
W = (X - X**2).scale(F(1, 2))  # exact solution at theta = 0 for g = 1, f = u^3
ROT = [[1, 1], [1, -1]]  # theta = (2, 2) + ROT phi ; inverse = ROT / 2
small = st.fractions(min_value=-3, max_value=3, max_denominator=7)


def problem2(hi=4):
    sensors = [F(1, 4), F(1, 2), F(3, 4)]
    model = Model(degree=1)
    return Problem.build(sensors, [W(s) for s in sensors], F(1, 1000), [[0, hi]] * 2, 0, model)


def oriented(problem, tree, upper, lower=None, root=((-2, 2), (-2, 2)), cands=(W,)):
    return make_paving_certificate(problem, list(cands), tree, F(upper),
                                   None if lower is None else F(lower),
                                   transform=((2, 2), ROT, root))


# ---------------------------------------------------------------- linear algebra


@settings(max_examples=60)
@given(st.lists(small, min_size=9, max_size=9))
def test_exact_inverse(entries):
    m = [entries[0:3], entries[3:6], entries[6:9]]
    try:
        inv = exact_inverse(m)
    except SingularMatrixError:
        return
    for i in range(3):
        for j in range(3):
            assert sum(m[i][k] * inv[k][j] for k in range(3)) == (1 if i == j else 0)


def test_singular_matrix():
    with pytest.raises(SingularMatrixError):
        exact_inverse([[1, 2], [2, 4]])


@settings(max_examples=60)
@given(st.lists(small, min_size=4, max_size=4), st.lists(small, min_size=4, max_size=4))
def test_interval_image_is_exact_hull(m, b):
    box = [tuple(sorted(b[0:2])), tuple(sorted(b[2:4]))]
    matrix = [m[0:2], m[2:4]]
    hull = interval_image((F(1), F(-1)), matrix, box)
    pts = [[F(1) + sum(matrix[i][k] * v[k] for k in range(2)),
            F(-1) + sum(matrix[i][k] * v[k] for k in range(2))][i]
           for v in itertools.product(*box) for i in range(2)]
    xs = [pts[i] for i in range(0, len(pts), 2)]
    ys = [pts[i] for i in range(1, len(pts), 2)]
    assert hull[0] == (min(xs), max(xs)) and hull[1] == (min(ys), max(ys))


# ---------------------------------------------------------------- pavings


def test_rotated_paving_with_inside_and_free_outside_leaves():
    prob = problem2()
    # phi-box [-1,1]^2 maps to theta hull [0,4]^2, inside the prior: an inside leaf
    tree = {"split": 0, "at": -1, "children": [
        {"status": "unresolved"},
        {"split": 0, "at": 1, "children": [
            {"split": 1, "at": -1, "children": [
                {"status": "unresolved"},
                {"split": 1, "at": 1, "children": [
                    {"status": "inside", "p": 0},
                    {"status": "unresolved"}]}]},
            # phi_1 >= 1: split phi_2 at 3/2; the corner phi in [1,2]x[3/2,2] has theta_1 >= 9/2 > 4
            {"split": 1, "at": F(3, 2), "children": [
                {"status": "unresolved"},
                {"status": "outside"}]}]}]}
    rep = check_certificate(oriented(prob, tree, 4, 4))
    assert rep.verdict is Verdict.VALID, rep.reasons
    assert rep.details["certified_lower"] == "4" and rep.details["oriented"] is True


def test_coverage_is_required():
    prob = problem2()
    cert = oriented(prob, {"status": "unresolved"}, 4, root=((-1, 1), (-2, 2)))
    rep = check_certificate(cert)
    assert rep.verdict is Verdict.INVALID and "cover" in rep.reasons[0]


def test_candidate_free_leaf_must_miss_the_prior():
    prob = problem2()
    tree = {"split": 0, "at": 0, "children": [{"status": "outside"}, {"status": "unresolved"}]}
    rep = check_certificate(oriented(prob, tree, 4))
    assert rep.verdict is Verdict.INVALID and "does not miss" in rep.reasons[0]


def test_inside_leaf_must_lie_in_prior():
    prob = problem2()
    rep = check_certificate(oriented(prob, {"status": "inside", "p": 0}, 8, 0))
    assert rep.verdict is Verdict.INVALID


def test_mislabelled_outside_leaf_is_invalid():
    prob = problem2()
    tree = {"split": 0, "at": -1, "children": [
        {"status": "unresolved"},
        {"split": 0, "at": 1, "children": [
            {"split": 1, "at": -1, "children": [
                {"status": "unresolved"},
                {"split": 1, "at": 1, "children": [
                    {"status": "outside", "p": 0},  # actually entirely compatible
                    {"status": "unresolved"}]}]},
            {"status": "unresolved"}]}]}
    assert check_certificate(oriented(prob, tree, 4)).verdict is Verdict.INVALID


def test_upper_claim_checked_and_corners_rejected():
    prob = problem2()
    assert check_certificate(oriented(prob, {"status": "unresolved"}, 3)).verdict is \
        Verdict.INVALID
    tree = {"split": 0, "at": 0, "children": [
        {"status": "inside", "corners": [0, 0]}, {"status": "unresolved"}]}
    assert check_certificate(oriented(prob, tree, 4)).verdict is Verdict.INVALID


def test_transform_validation():
    prob = problem2()
    cert = oriented(prob, {"status": "unresolved"}, 4)
    cert["transform"]["matrix"] = [["1", "2"], ["2", "4"]]
    with pytest.raises(CertificateError, match="singular"):
        parse_certificate(cert)
    cert = oriented(prob, {"status": "unresolved"}, 4)
    cert["transform"]["origin"] = ["2", "2", "2"]
    with pytest.raises(CertificateError):
        parse_certificate(cert)
    cert = oriented(prob, {"status": "unresolved"}, 4)
    cert["transform"]["extra"] = 1
    with pytest.raises(CertificateError):
        parse_certificate(cert)


def test_free_outside_leaf_rejected_in_axis_paving():
    prob = problem2()
    tree = {"split": 0, "at": 2, "children": [{"status": "outside"}, {"status": "unresolved"}]}
    cert = make_paving_certificate(prob, [W], tree, F(4))
    rep = check_certificate(cert)
    assert rep.verdict is Verdict.INVALID and "oriented" in rep.reasons[0]


def test_negative_center_outside_prior_is_sound():
    # The root includes theta < 0, but only theta in [0,1] belongs to the
    # problem. A residual bound over the larger root still proves exclusion.
    model = Model(degree=0)
    prob = Problem.build([F(1, 2)], [1], F(1, 1000), [[0, 1]], 0, model)
    cert = make_paving_certificate(
        prob, [W], {'status': 'outside', 'p': 0}, F(0),
        transform=((-1,), ((1,),), ((-2, 2),)))
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID, report.reasons
    assert report.details['compatible_set_empty']


def test_touching_prior_boundary_cannot_be_discarded():
    prob = problem2()
    # theta_0 ranges [4, 8]: touching theta_0=4 still requires a candidate.
    cert = make_paving_certificate(
        prob, [], {'split': 0, 'at': 4, 'children': [
            {'status': 'unresolved'}, {'status': 'outside'}]}, F(4),
        transform=((0, 0), ((1, 0), (0, 1)), ((0, 8), (0, 4))))
    report = check_certificate(cert)
    assert report.verdict is Verdict.INVALID
    assert 'does not miss' in report.reasons[0]


def test_directional_residual_expansion_matches_direct_residual():
    from twindex.affine import residual_expansion

    model = Model(degree=1, nonlinearity=((1, F(2)), (3, F(1))))
    center = (F(-3), F(2))  # even negative expansion centres are algebraically valid
    matrix = ((F(2), F(-1)), (F(3), F(4)))
    sens = (W.scale(F(1, 100)), (X*W).scale(F(-1, 90)))
    directions = tuple(sum((model.basis[j].scale(matrix[j][k]) for j in range(2)),
                           Poly()) for k in range(2))
    expansion = residual_expansion(model, center, W, sens, directions)
    for delta in ((F(-2, 3), F(1, 7)), (F(3), F(-2))):
        theta = tuple(c + sum(matrix[j][k]*delta[k] for k in range(2))
                      for j, c in enumerate(center))
        candidate = W + sum((s.scale(v) for s, v in zip(sens, delta, strict=True)), Poly())
        expanded = sum((p.scale(delta[0]**a[0]*delta[1]**a[1])
                        for a, p in expansion.items()), Poly())
        assert expanded == model.residual(candidate, theta)


@pytest.mark.parametrize('value', [0.1, True, float('inf'), float('nan')])
def test_linear_algebra_rejects_inexact_inputs(value):
    with pytest.raises(ValueError):
        exact_inverse([[value]])
    for origin, matrix, box in [([value], [[1]], [(0, 1)]),
                                ([0], [[value]], [(0, 1)]),
                                ([0], [[1]], [(0, value)])]:
        with pytest.raises(ValueError):
            interval_image(origin, matrix, box)


def test_interval_image_rejects_reversed_intervals():
    with pytest.raises(ValueError):
        interval_image([0], [[1]], [(2, 1)])

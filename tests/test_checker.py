import json
from fractions import Fraction as F

import pytest

from twindex.certificate import (
    CertificateError,
    load_certificate,
    make_box_certificate,
    make_pair_certificate,
    make_witness_certificate,
    parse_certificate,
)
from twindex.checker import Verdict, check_box, check_certificate, check_pair, check_witness
from twindex.model import BERNSTEIN_Q, Problem, ProblemError, barrier, q_poly, residual
from twindex.poly import Poly, sup_abs_bound

X = Poly.x()
W = (X - X**2).scale(F(1, 2))  # exact solution at theta = 0
SENSORS = [F(i, 6) for i in range(1, 6)]
EPS = F(1, 1000)


def regression_problem(box_hi=4, shift=F(0)):
    return Problem.build(
        sensors=SENSORS,
        data=[W(x) + shift for x in SENSORS],
        epsilon=EPS,
        box=[[0, box_hi]] * 4,
    )


# ------------------------------------------------------------------ model


def test_bernstein_partition_of_unity():
    total = sum(BERNSTEIN_Q, Poly())
    assert total == Poly([1])
    assert q_poly([1, 1, 1, 1]) == Poly([1])
    assert q_poly([7, 7, 7, 7]) == Poly([7])


def test_exact_solution_at_zero():
    assert residual(W, [0, 0, 0, 0]) == Poly()
    assert barrier(F(1, 2)) == F(1, 8)


def test_problem_validation():
    with pytest.raises(ProblemError):
        Problem.build([0], [0], EPS, [[0, 1]] * 4)  # sensor on the boundary
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0], 0, [[0, 1]] * 4)  # epsilon = 0
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0], EPS, [[-1, 1]] + [[0, 1]] * 3)  # q may go negative
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0], EPS, [[2, 1]] + [[0, 1]] * 3)  # lo > hi
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2), F(1, 2)], [0, 0], EPS, [[0, 1]] * 4)  # duplicate sensor
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0, 0], EPS, [[0, 1]] * 4)  # length mismatch
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0], EPS, [[0, 1]] * 4, target=4)


# ------------------------------------------------------- witness and pair


def test_regression_pair_is_valid():
    """The analytic case: theta in [0,4]^4, p = x(1-x)/2, rho <= 1/128, error <= 1/1024."""
    prob = regression_problem()
    zero, four = [0, 0, 0, 0], [4, 4, 4, 4]
    r0 = check_witness(prob, zero, W)
    r4 = check_witness(prob, four, W)
    assert r0.verdict is Verdict.VALID and r0.details["rho"] == "0"
    assert r4.verdict is Verdict.VALID
    assert F(1, 128) <= F(r4.details["rho"]) < F(8, 1000)
    pair = check_pair(prob, (zero, W), (four, W), 4)
    assert pair.verdict is Verdict.VALID
    assert pair.details["diameter_lower_bound"] == "4"
    assert pair.details["recovery_error_lower_bound"] == "2"


def test_overclaimed_gap_is_invalid():
    prob = regression_problem()
    rep = check_pair(prob, ([0] * 4, W), ([4] * 4, W), F(4) + F(1, 10**9))
    assert rep.verdict is Verdict.INVALID
    assert "exceeds the exact gap" in rep.reasons[0]


def test_negative_gap_is_invalid():
    rep = check_pair(regression_problem(), ([0] * 4, W), ([4] * 4, W), -1)
    assert rep.verdict is Verdict.INVALID


def test_bad_boundary_values_are_invalid():
    prob = regression_problem()
    assert check_witness(prob, [0] * 4, W + Poly([F(1, 10**12)])).verdict is Verdict.INVALID
    assert check_witness(prob, [0] * 4, W + X.scale(F(1, 10**12))).verdict is Verdict.INVALID


def test_theta_outside_box_is_invalid():
    prob = regression_problem(box_hi=4)
    assert check_witness(prob, [5, 0, 0, 0], W).verdict is Verdict.INVALID


def test_proved_incompatible_is_invalid():
    prob = regression_problem(shift=F(1, 100))  # data shifted by 10 * eps
    rep = check_witness(prob, [0] * 4, W)
    assert rep.verdict is Verdict.INVALID
    assert all("proved incompatible" in r for r in rep.reasons)


def test_crude_candidate_is_inconclusive():
    # theta = 1000: p = w has residual 1000 w^3 (about 1.95), far too large to decide
    prob = regression_problem(box_hi=1000)
    rep = check_witness(prob, [1000] * 4, W)
    assert rep.verdict is Verdict.INCONCLUSIVE


def test_pair_with_one_inconclusive_witness():
    prob = regression_problem(box_hi=1000)
    rep = check_pair(prob, ([0] * 4, W), ([1000] * 4, W), 0)
    assert rep.verdict is Verdict.INCONCLUSIVE


# ------------------------------------------------------------------ boxes


def test_box_inside_valid():
    prob = regression_problem(box_hi=4)
    half = [F(1, 2)] * 4
    rep = check_box(prob, half, half, W, "inside")
    assert rep.verdict is Verdict.VALID
    # the box bound dominates the residual at every corner and the center
    rho = F(rep.details["rho"])
    for corner in ([0] * 4, [1] * 4, [0, 1, 0, 1], half):
        assert sup_abs_bound(residual(W, corner), 6) <= rho


def test_box_outside_valid_and_contradictions():
    shifted = regression_problem(box_hi=4, shift=F(1, 100))
    half = [F(1, 2)] * 4
    assert check_box(shifted, half, half, W, "outside").verdict is Verdict.VALID
    assert check_box(shifted, half, half, W, "inside").verdict is Verdict.INVALID
    exact = regression_problem(box_hi=4)
    assert check_box(exact, half, half, W, "outside").verdict is Verdict.INVALID


def test_box_must_fit_prior():
    prob = regression_problem(box_hi=4)
    rep = check_box(prob, [4] * 4, [1] * 4, W, "inside")
    assert rep.verdict is Verdict.INVALID


def test_box_inconclusive():
    prob = regression_problem(box_hi=1000)
    rep = check_box(prob, [500] * 4, [500] * 4, W, "inside")
    assert rep.verdict is Verdict.INCONCLUSIVE


# ------------------------------------------------------------ certificates


def test_certificate_roundtrip(tmp_path):
    prob = regression_problem()
    cert = make_pair_certificate(prob, ([0] * 4, W), ([4] * 4, W), F(4), {"generator": "test"})
    path = tmp_path / "pair.json"
    path.write_text(json.dumps(cert), encoding="utf-8")
    parsed = load_certificate(path)
    assert parsed.kind == "pair"
    assert check_certificate(parsed).verdict is Verdict.VALID
    assert check_certificate(cert).verdict is Verdict.VALID
    wit = make_witness_certificate(prob, [4] * 4, W)
    assert check_certificate(wit).verdict is Verdict.VALID
    half = [F(1, 2)] * 4
    box = make_box_certificate(prob, half, half, W, "inside")
    assert check_certificate(box).verdict is Verdict.VALID


def _pair_dict():
    prob = regression_problem()
    return make_pair_certificate(prob, ([0] * 4, W), ([4] * 4, W), F(4))


@pytest.mark.parametrize(
    "mutate",
    [
        lambda d: d.update(format="other"),
        lambda d: d.update(version=3),
        lambda d: d.update(version=True),
        lambda d: d.update(kind="paving"),
        lambda d: d.update(extra=1),
        lambda d: d["problem"].update(epsilon=0.001),
        lambda d: d["problem"].update(epsilon="0"),
        lambda d: d["problem"].update(target=True),
        lambda d: d["problem"].update(typo=1),
        lambda d: d["witnesses"].pop(),
        lambda d: d["witnesses"][0].update(theta=["0", "0", "0"]),
        lambda d: d["witnesses"][0].update(p=[]),
        lambda d: d["witnesses"][0].update(p=[0.5]),
        lambda d: d["claim"].update(gap="-1"),
        lambda d: d["claim"].update(more="x"),
        lambda d: d.pop("claim"),
    ],
)
def test_malformed_certificates_are_invalid(mutate):
    d = _pair_dict()
    mutate(d)
    with pytest.raises(CertificateError):
        parse_certificate(d)
    assert check_certificate(d).verdict is Verdict.INVALID


def test_json_floats_rejected(tmp_path):
    d = _pair_dict()
    text = json.dumps(d).replace('"epsilon": "1/1000"', '"epsilon": 0.001')
    path = tmp_path / "f.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(CertificateError):
        load_certificate(path)


def test_witness_kind_rejects_claim():
    d = make_witness_certificate(regression_problem(), [0] * 4, W)
    d["claim"] = {"gap": "1"}
    assert check_certificate(d).verdict is Verdict.INVALID


# ------------------------------------------- regressions from Codex's review


def test_direct_problem_rejects_floats():
    """Regression (Codex review): a float datum must never reach checker arithmetic."""
    p = Poly([0, F(1, 2), -F(1, 2)])
    x = F(1, 3)
    with pytest.raises(ProblemError):
        Problem((x,), (0.1,), F(1, 1000), ((F(0), F(4)),) * 4)
    with pytest.raises(ProblemError):
        Problem((x,), (F(0),), 0.001, ((F(0), F(4)),) * 4)
    with pytest.raises(ProblemError):
        Problem((0.5,), (F(0),), F(1, 1000), ((F(0), F(4)),) * 4)
    with pytest.raises(ProblemError):
        Problem((x,), (F(0),), F(1, 1000), ((F(0), 4.0),) * 4)
    with pytest.raises(ProblemError):
        Problem((x,), (True,), F(1, 1000), ((F(0), F(4)),) * 4)
    ok = Problem((x,), (p(x),), F(1, 1000), ((0, 4),) * 4)  # ints are exact: accepted
    assert ok.box[0] == (F(0), F(4)) and isinstance(ok.box[0][1], F)


def test_checker_rejects_non_exact_inputs():
    prob = regression_problem()
    assert check_witness(prob, [0.0, 0, 0, 0], W).verdict is Verdict.INVALID
    assert check_witness(prob, [0] * 4, [0, 1]).verdict is Verdict.INVALID
    assert check_witness("problem", [0] * 4, W).verdict is Verdict.INVALID
    assert check_pair(prob, ([0] * 4, W), ([4] * 4, W), 0.5).verdict is Verdict.INVALID
    assert check_box(prob, [0.5] * 4, [F(1, 2)] * 4, W, "inside").verdict is Verdict.INVALID


def test_poly_is_immutable():
    p = Poly([1, 2])
    with pytest.raises(AttributeError):
        p._coeffs = (F(5),)
    with pytest.raises(AttributeError):
        del p._coeffs
    assert p == Poly([1, 2])


def test_typed_certificates_validate_themselves():
    from twindex.certificate import BoxClaim, Certificate, Witness

    prob = regression_problem()
    with pytest.raises(CertificateError):
        Certificate("pair", prob)  # missing witnesses
    with pytest.raises(CertificateError):
        Certificate("pair", prob, (Witness((0, 0, 0, 0), W),) * 2)  # missing gap
    with pytest.raises(CertificateError):
        Witness((0.0, 0, 0, 0), W)
    with pytest.raises(CertificateError):  # length is checked against the problem's model
        Certificate("witness", prob, (Witness((0, 0, 0), W),))
    with pytest.raises(CertificateError):
        Witness((0, 0, 0, 0), [0, 1])
    with pytest.raises(CertificateError):
        BoxClaim((1, 1, 1, 1), (-1, 0, 0, 0), W, "inside")
    with pytest.raises(CertificateError):
        Certificate("box", prob)
    with pytest.raises(CertificateError):
        Certificate("nonsense", prob)
    good = Certificate("pair", prob, (Witness((0,) * 4, W), Witness((4,) * 4, W)), F(4))
    assert check_certificate(good).verdict is Verdict.VALID


def test_pair_reasons_name_only_the_failing_witness():
    prob = regression_problem()
    bad = W + Poly([1])
    rep = check_pair(prob, ([0] * 4, bad), ([4] * 4, W), 0)
    assert rep.verdict is Verdict.INVALID
    assert len(rep.reasons) == 1 and rep.reasons[0].startswith("witness 1: p(0)")


def test_oversized_rational_in_certificate_is_invalid_not_a_crash():
    """Regression (Codex review): a 4301-digit epsilon raised a raw ValueError."""
    d = _pair_dict()
    d["problem"]["epsilon"] = "1" * 4301
    with pytest.raises(CertificateError):
        parse_certificate(d)
    assert check_certificate(d).verdict is Verdict.INVALID


def test_huge_exact_values_do_not_crash_reports():
    d = _pair_dict()
    d["problem"]["epsilon"] = "1e1000"  # absurdly loose but legal: everything is compatible
    rep = check_certificate(d)
    assert rep.verdict is Verdict.VALID
    assert len(rep.details["witnesses"][0]["details"]["sensors"][0]["slack"]) > 1000

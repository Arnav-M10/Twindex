"""2-D certified checks with manufactured solutions."""

from fractions import Fraction as F

from twindex.checker import Verdict
from twindex.elliptic2d import Model2, Problem2, barrier2, check_pair2, check_witness2
from twindex.poly2 import Poly2

X, Y = Poly2.x(), Poly2.y()
BUMP = (X - X**2) * (Y - Y**2)          # vanishes on the boundary of the unit square
SENSORS = [(F(1, 4), F(1, 4)), (F(1, 2), F(1, 2)), (F(3, 4), F(1, 3))]


def manufactured(theta, p=BUMP, eps=F(1, 1000), box=((0, 10),) * 4):
    base = Model2()
    g = -p.laplacian() + base.q(theta) * base.f_of(p)
    model = Model2(source=g)
    return Problem2(tuple(SENSORS), tuple(p(x, y) for x, y in SENSORS), eps, box, 0, model)


def test_barriers_are_valid():
    for w in ((X - X**2).scale(F(1, 2)), (Y - Y**2).scale(F(1, 2)),
              ((X - X**2) + (Y - Y**2)).scale(F(1, 4))):
        assert -w.laplacian() == Poly2.const(1)
    assert barrier2(F(1, 2), F(1, 2)) == F(1, 8)


def test_exact_manufactured_solution():
    prob = manufactured([1, 2, 3, 4])
    rep = check_witness2(prob, [1, 2, 3, 4], BUMP)
    assert rep.verdict is Verdict.VALID and rep.details["rho"] == "0"


def test_nearby_theta_certified_and_far_theta_rejected():
    prob = manufactured([1, 2, 3, 4])
    near = check_witness2(prob, [F(11, 10), 2, 3, 4], BUMP)
    assert near.verdict is Verdict.VALID           # tiny residual q-change * BUMP^3
    # at eps = 1e-3 even theta = 10 is compatible (the bump is small, so q barely matters):
    # the checker proves that ambiguity. With eps = 1e-6 it can no longer be certified.
    assert check_witness2(prob, [10, 10, 10, 10], BUMP).verdict is Verdict.VALID
    tight = manufactured([1, 2, 3, 4], eps=F(1, 10**6))
    assert check_witness2(tight, [10, 10, 10, 10], BUMP).verdict is not Verdict.VALID


def test_boundary_and_inputs():
    prob = manufactured([1, 2, 3, 4])
    assert check_witness2(prob, [1, 2, 3, 4], BUMP + Poly2.const(F(1, 10**9))).verdict \
        is Verdict.INVALID
    assert check_witness2(prob, [1, 2, 3, 40], BUMP).verdict is Verdict.INVALID   # outside box
    assert check_witness2(prob, [1.0, 2, 3, 4], BUMP).verdict is Verdict.INVALID   # float


def test_pair_certifies_twins_in_2d():
    prob = manufactured([1, 2, 3, 4], eps=F(1, 100))
    rep = check_pair2(prob, ([1, 2, 3, 4], BUMP), ([F(3, 2), 2, 3, 4], BUMP), F(1, 2))
    assert rep.verdict is Verdict.VALID
    bad = check_pair2(prob, ([1, 2, 3, 4], BUMP), ([F(3, 2), 2, 3, 4], BUMP), 1)
    assert bad.verdict is Verdict.INVALID


def test_certificate_rejects_extra_sensor_coordinates_and_float_version():
    from copy import deepcopy

    from twindex.elliptic2d import check_certificate2, make_certificate2

    cert = make_certificate2(manufactured([1, 2, 3, 4]), [([1, 2, 3, 4], BUMP)])
    assert check_certificate2(cert).verdict is Verdict.VALID
    bad = deepcopy(cert)
    bad["problem"]["sensors"][0].append("99")
    assert check_certificate2(bad).verdict is Verdict.INVALID
    bad = deepcopy(cert)
    bad["version"] = 2.0
    assert check_certificate2(bad).verdict is Verdict.INVALID

    bad = deepcopy(cert)
    bad["problem"]["sensors"] = [["1/2", "1/2"]]
    bad["problem"]["data"] = "0"
    assert check_certificate2(bad).verdict is Verdict.INVALID
    bad["problem"]["data"] = ["0"]
    bad["problem"]["box"][0].append("1")
    assert check_certificate2(bad).verdict is Verdict.INVALID

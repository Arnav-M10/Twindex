"""Generalised models (DESIGN.md v2): any coefficient degree, polynomial source, odd powers."""

from fractions import Fraction as F

import pytest

from twindex.certificate import (
    CertificateError,
    make_box_certificate,
    make_pair_certificate,
    make_paving_certificate,
    make_witness_certificate,
    parse_certificate,
)
from twindex.checker import Verdict, check_certificate, check_witness
from twindex.model import V1_MODEL, Model, Problem, ProblemError, bernstein_basis
from twindex.poly import Poly

X = Poly.x()
BUMP = X - X**2  # x(1 - x)


def manufactured(model_kwargs, theta, p, sensors=(F(1, 4), F(1, 2), F(3, 4)), eps=F(1, 1000)):
    """Choose g so that p solves the equation exactly at theta: g = -p'' + q f(p)."""
    base = Model(**model_kwargs)
    g = -p.deriv(2) + base.q(theta) * base.f_of(p)
    model = Model(**{**model_kwargs, "source": g})
    box = [[0, 10]] * model.num_params
    return Problem.build(list(sensors), [p(s) for s in sensors], eps, box, 0, model), model


def test_bernstein_basis_any_degree():
    for d in range(0, 8):
        basis = bernstein_basis(d)
        assert len(basis) == d + 1
        assert sum(basis, Poly()) == Poly([1])


def test_v1_model_is_default_and_equal():
    assert Model() == V1_MODEL and V1_MODEL.is_v1
    assert V1_MODEL.num_params == 4
    assert Model(degree=2).num_params == 3 and not Model(degree=2).is_v1


@pytest.mark.parametrize(
    "kwargs",
    [
        {"degree": -1},
        {"degree": 21},
        {"degree": True},
        {"nonlinearity": ((2, 1),)},          # even power: f not monotone
        {"nonlinearity": ((3, -1),)},         # negative coefficient
        {"nonlinearity": ((3, 1), (3, 2))},   # duplicate power
        {"nonlinearity": ((17, 1),)},         # above MAX_POWER
        {"nonlinearity": ((3, 0.5),)},        # float coefficient
        {"source": [1]},                      # not a Poly
    ],
)
def test_model_rejects_bad_hypotheses(kwargs):
    with pytest.raises(ProblemError):
        Model(**kwargs)


def test_zero_coefficients_dropped_and_sorted():
    m = Model(nonlinearity=((5, 0), (3, 2), (1, F(1, 2))))
    assert m.nonlinearity == ((1, F(1, 2)), (3, F(2)))


def test_linear_poisson_any_theta():
    # f = 0: -u'' = 1, u = x(1-x)/2 exactly, for every theta
    model = Model(degree=1, nonlinearity=())
    p = BUMP.scale(F(1, 2))
    prob = Problem.build([F(1, 3)], [p(F(1, 3))], F(1, 10**6), [[0, 5], [0, 5]], 0, model)
    rep = check_witness(prob, [5, 0], p)
    assert rep.verdict is Verdict.VALID and rep.details["rho"] == "0"


@pytest.mark.parametrize(
    "kwargs, theta",
    [
        ({"degree": 1, "nonlinearity": ((1, 1), (3, 1))}, [2, 7]),
        ({"degree": 0, "nonlinearity": ((5, 3),)}, [4]),
        ({"degree": 5, "nonlinearity": ((1, F(1, 3)),)}, [1, 2, 3, 4, 5, 6]),
    ],
)
def test_manufactured_solutions_certify_exactly(kwargs, theta):
    p = BUMP * (Poly([1, 2]))  # x(1-x)(1+2x)
    prob, model = manufactured(kwargs, theta, p)
    rep = check_witness(prob, theta, p)
    assert rep.verdict is Verdict.VALID and rep.details["rho"] == "0"
    # a wrong theta leaves a nonzero residual
    other = [t + 3 for t in theta]
    assert F(check_witness(prob, other, p).details["rho"]) > 0


def test_v2_roundtrip_all_kinds():
    kwargs, theta = {"degree": 1, "nonlinearity": ((1, 1), (3, 1))}, [2, 7]
    p = BUMP * Poly([1, 2])
    prob, model = manufactured(kwargs, theta, p)
    certs = [
        make_witness_certificate(prob, theta, p),
        make_pair_certificate(prob, (theta, p), (theta, p), F(0)),
        make_box_certificate(prob, theta, [0, 0], p, "inside"),
        make_paving_certificate(prob, [p], {"status": "unresolved"}, F(10)),
    ]
    for cert in certs:
        assert cert["version"] == 2 and cert["problem"]["model"]["coefficient_degree"] == 1
        parsed = parse_certificate(cert)
        assert parsed.problem.model == model
        assert check_certificate(cert).verdict is Verdict.VALID


def test_version_model_key_rules():
    prob, _ = manufactured({"degree": 1, "nonlinearity": ((3, 1),)}, [1, 1], BUMP)
    cert = make_witness_certificate(prob, [1, 1], BUMP)
    v1 = dict(cert, version=1)
    with pytest.raises(CertificateError, match="unknown key"):
        parse_certificate(v1)  # v1 has no model block
    missing = dict(cert, problem={k: v for k, v in cert["problem"].items() if k != "model"})
    with pytest.raises(CertificateError, match="missing"):
        parse_certificate(missing)
    bad = dict(cert)
    bad["problem"] = dict(cert["problem"], model=dict(cert["problem"]["model"],
                          nonlinearity=[{"power": 2, "coefficient": "1"}]))
    with pytest.raises(CertificateError, match="odd"):
        parse_certificate(bad)


def test_lengths_follow_the_model():
    prob, _ = manufactured({"degree": 1, "nonlinearity": ((3, 1),)}, [1, 1], BUMP)
    assert check_witness(prob, [1, 1, 1, 1], BUMP).verdict is Verdict.INVALID
    cert = make_witness_certificate(prob, [1, 1], BUMP)
    cert["witnesses"][0]["theta"] = ["1", "1", "1"]
    assert check_certificate(cert).verdict is Verdict.INVALID
    with pytest.raises(ProblemError):
        Problem.build([F(1, 2)], [0], F(1, 10), [[0, 1]] * 4, 0, Model(degree=1))
    tree = {"split": 3, "at": "1", "children": [{"status": "unresolved"}] * 2}
    pav = make_paving_certificate(prob, [BUMP], tree, F(10))
    assert check_certificate(pav).verdict is Verdict.INVALID  # axis 3 > degree 1


def test_box_extension_with_general_nonlinearity():
    # theta in [1,2] x [1,2] around a manufactured solution at the centre
    kwargs, centre = {"degree": 1, "nonlinearity": ((1, 1), (3, 1))}, [F(3, 2), F(3, 2)]
    p = BUMP.scale(F(1, 10))
    prob, _ = manufactured(kwargs, centre, p, eps=F(1, 100))
    rep = check_certificate(make_box_certificate(prob, centre, [F(1, 2)] * 2, p, "inside"))
    assert rep.verdict is Verdict.VALID


def test_inhomogeneous_boundary_values():
    alpha, beta = F(1, 3), F(-2, 5)
    lift = Poly([alpha, beta - alpha])  # alpha (1 - x) + beta x
    p = lift + BUMP * Poly([1, 1])
    theta = [2, 1]
    base = Model(degree=1, nonlinearity=((1, 1), (3, 2)), boundary=(alpha, beta))
    g = -p.deriv(2) + base.q(theta) * base.f_of(p)
    model = Model(degree=1, nonlinearity=((1, 1), (3, 2)), boundary=(alpha, beta), source=g)
    sensors = [F(1, 5), F(3, 5)]
    prob = Problem.build(sensors, [p(s) for s in sensors], F(1, 1000), [[0, 5]] * 2, 0, model)
    rep = check_witness(prob, theta, p)
    assert rep.verdict is Verdict.VALID and rep.details["rho"] == "0"
    # a candidate with homogeneous boundary values is now a hypothesis violation
    assert check_witness(prob, theta, BUMP).verdict is Verdict.INVALID
    cert = make_witness_certificate(prob, theta, p)
    assert cert["problem"]["model"]["boundary"] == ["1/3", "-2/5"]
    assert parse_certificate(cert).problem.model.boundary == (alpha, beta)
    assert check_certificate(cert).verdict is Verdict.VALID
    # boundary is optional in v2 and defaults to (0, 0)
    del cert["problem"]["model"]["boundary"]
    assert parse_certificate(cert).problem.model.boundary == (F(0), F(0))
    with pytest.raises(ProblemError):
        Model(boundary=(0.5, 0))

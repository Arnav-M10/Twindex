"""Envelope candidates whose family of solutions lives on a box larger than the leaf."""
import json
from dataclasses import replace
from fractions import Fraction as F

import pytest

pytest.importorskip("scipy")

from twindex.checker import check_certificate  # noqa: E402
from twindex.ode import ODEModel, ODEProblem  # noqa: E402
from twindex.ode_bounds import _candidate_dict, check_box_ode  # noqa: E402
from twindex.search_limit import FloatModel, _exclude, refute  # noqa: E402
from twindex_ref import check_certificate as ref_check  # noqa: E402

# y = exp(-k t) with y(1) >= 1/2 - 1/10 and y(1) <= 1/2 + 1/10: k <= ln(5/2) = 0.91629...
MODEL = ODEModel(["y"], ["k"], ["-k*y"], ["1"], {"y": "y"})
EDGE = F(91630, 100000)


def problem(low=EDGE, high=F(3, 2)):
    return ODEProblem(MODEL, [(1, "y", "1/2"), (2, "y", "1/4")], F(1, 10), [(low, high)])


def certificate(p, leaf, candidate):
    from twindex.ode_bounds import make_certificate_bounds_ode
    base = make_certificate_bounds_ode(p, [], {"status": "unresolved"}, 0)
    return json.loads(json.dumps({
        **{k: base[k] for k in ("format", "version", "problem")}, "kind": "box_ode",
        "candidate": _candidate_dict(candidate), "box": [[str(v) for v in ab] for ab in leaf],
        "claim": {"status": "outside"}}))


@pytest.fixture(scope="module")
def found():
    p, leaf = problem(), ((EDGE, EDGE + F(1, 8)),)
    candidate, _ = _exclude(FloatModel(p), leaf,
                            domain=((EDGE - F(1, 8), EDGE + F(1, 8)),))
    assert candidate is not None and candidate.domain is not None
    return p, leaf, candidate


def test_both_checkers_accept_a_family_that_leaves_the_prior_box(found):
    p, leaf, candidate = found
    assert candidate.domain[0][0] < p.box[0][0]
    cert = certificate(p, leaf, candidate)
    assert check_certificate(cert).verdict.value == "VALID"
    assert ref_check(cert, 8)["verdict"] == "VALID"


def test_the_part_of_the_domain_with_solutions_is_never_excluded(found):
    """The same candidate must fail on any leaf that contains a parameter that fits."""
    _, _, candidate = found
    p = problem(low=F(1, 2))
    for low in (EDGE - F(1, 8), EDGE - F(1, 1000), F(91629, 100000)):
        leaf = ((low, EDGE + F(1, 8)),)
        assert check_box_ode(p, leaf, candidate, 3).verdict.value != "VALID"
        assert ref_check(certificate(p, leaf, candidate), 8)["verdict"] != "VALID"


@pytest.mark.parametrize("domain", [
    [["9163/10000", "10/10"]],                      # does not contain the leaf
    [["92/100", "2"]], [["2", "0"]], [["0"]], [], [["0", "2"], ["0", "2"]], [["nan", "2"]],
    None, "x"])
def test_bad_domains_are_refused(found, domain):
    p, leaf, candidate = found
    cert = certificate(p, leaf, candidate)
    cert["candidate"]["domain"] = domain
    assert check_certificate(cert).verdict.value != "VALID"
    assert ref_check(cert, 8)["verdict"] != "VALID"


def test_a_moved_domain_or_a_missing_one_is_refused(found):
    """The family is centred on the domain, so another domain means another family."""
    p, leaf, candidate = found
    cert = certificate(p, leaf, candidate)
    del cert["candidate"]["domain"]
    moved = replace(candidate, domain=((F(1, 2), F(3, 2)),))
    for bad in (cert, certificate(p, leaf, moved)):
        assert check_certificate(bad).verdict.value != "VALID"
        assert ref_check(bad, 8)["verdict"] != "VALID"


def test_a_domain_needs_a_graded_envelope(found):
    p, leaf, candidate = found
    cert = certificate(p, leaf, candidate)
    for key in ("remainder", "slopes", "relax"):
        del cert["candidate"][key]
    assert check_certificate(cert).verdict.value != "VALID"
    assert ref_check(cert, 8)["verdict"] != "VALID"


def test_reversed_domains_are_refused_also_when_unused(found):
    p, _, candidate = found
    from twindex.ode_bounds import make_certificate_bounds_ode
    base = make_certificate_bounds_ode(p, [], {"status": "unresolved"}, 1)
    unused = {**_candidate_dict(candidate), "domain": [["2", "0"]]}
    cert = json.loads(json.dumps({**base, "candidates": [unused]}))
    assert check_certificate(cert).verdict.value == ref_check(cert, 8)["verdict"] == "INVALID"


def test_zero_width_ranges_do_not_stop_the_search():
    model = ODEModel(["y"], ["k", "a"], ["-k*y + a"], ["1"], {"y": "y"})
    p = ODEProblem(model, [(1, "y", "1/2"), (2, "y", "1/4")], F(1, 10),
                   [(F(9163, 10000), F(3, 2)), (0, 0)])
    out = refute(p, near=(0.9163, 0.))
    assert out.certificate and ref_check(out.certificate, 8)["verdict"] == "VALID"


def test_a_measurement_at_time_zero_can_exclude_the_box():
    model = ODEModel(["y"], ["k"], ["-k*y"], ["1"], {"y": "y"})
    data = [(0, "y", F(499, 500)), (F(1, 2), "y", F(237, 500)), (1, "y", F(131, 500))]
    out = refute(ODEProblem(model, data, F(1, 1000), [(F(1214, 1000), F(5, 4))]))
    assert out.certificate and ref_check(out.certificate, 8)["verdict"] == "VALID"

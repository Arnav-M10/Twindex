"""Untrusted 2-D solver plus exact candidates, decided by the trusted 2-D checker."""

from fractions import Fraction as F

from twindex.checker import Verdict
from twindex.elliptic2d import Model2, Problem2, check_pair2, check_witness2
from twindex.poly2 import Poly2
from twindex.solver2 import candidate2

SENSORS = ((F(1, 4), F(1, 4)), (F(3, 4), F(1, 4)), (F(1, 2), F(1, 2)),
           (F(1, 4), F(3, 4)), (F(3, 4), F(3, 4)))


def _problem(theta, eps):
    m = Model2()
    p = candidate2(theta, m, n=16)
    data = tuple(p(x, y) for x, y in SENSORS)
    return Problem2(SENSORS, data, eps, ((0, 1000),) * 4, 0, m), p


def test_candidate_vanishes_on_boundary_and_certifies():
    prob, p = _problem([200, 200, 200, 200], F(1, 10**5))
    for t in (F(0), F(1), F(1, 3)):
        assert p(0, t) == 0 and p(1, t) == 0 and p(t, 0) == 0 and p(t, 1) == 0
    rep = check_witness2(prob, [200] * 4, p)
    assert rep.verdict is Verdict.VALID and F(rep.details["rho"]) < F(1, 10**6)


def test_certified_2d_twins():
    prob, p = _problem([200, 200, 200, 200], F(1, 100))
    other = [260, 200, 200, 200]
    q = candidate2(other, Model2(), n=16)
    rep = check_pair2(prob, ([200] * 4, p), (other, q), 60)
    assert rep.verdict is Verdict.VALID, rep.reasons


def test_incompatible_source_is_inconclusive_not_wrong():
    m = Model2(source=Poly2.const(1))  # g(corner) = 1: corner incompatibility
    p = candidate2([200] * 4, m, n=12)
    prob = Problem2(SENSORS, tuple(p(a, b) for a, b in SENSORS), F(1, 10**5),
                    ((0, 1000),) * 4, 0, m)
    assert check_witness2(prob, [200] * 4, p).verdict is Verdict.INCONCLUSIVE


def test_2d_certificates_roundtrip_and_cli(tmp_path):
    import json

    from twindex.checker import check_certificate
    from twindex.cli import main
    from twindex.elliptic2d import make_certificate2, parse_certificate2

    prob, p = _problem([200, 200, 200, 200], F(1, 100))
    other = [260, 200, 200, 200]
    q = candidate2(other, Model2(), n=16)
    cert = make_certificate2(prob, [([200] * 4, p), (other, q)], F(60))
    kind, prob2, ws, gap = parse_certificate2(cert)
    assert kind == "pair2" and prob2 == prob and gap == 60
    assert check_certificate(cert).verdict is Verdict.VALID
    path = tmp_path / "pair2.json"
    path.write_text(json.dumps(cert), encoding="utf-8")
    assert main(["check", str(path)]) == 0
    cert["claim"]["gap"] = "61"
    path.write_text(json.dumps(cert), encoding="utf-8")
    assert main(["check", str(path)]) == 1
    cert["problem"]["epsilon"] = 0.01
    assert check_certificate(cert).verdict is Verdict.INVALID
    wit = make_certificate2(prob, [([200] * 4, p)])
    assert check_certificate(wit).verdict is Verdict.VALID


def test_docs_example_and_checked_in_certificate():
    import re
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    code = re.search(r"```python\n(.*?)```", (root / "docs/two-dimensions.md").read_text(
        encoding="utf-8"), re.S).group(1)
    ns: dict = {}
    exec(compile(code, "two-dimensions.md", "exec"), ns)
    assert ns["report"].verdict is Verdict.VALID
    from twindex.certificate import read_certificate_json
    from twindex.checker import check_certificate
    cert = read_certificate_json(root / "examples/study/2d/twins_2d_pair.json")
    assert check_certificate(cert).verdict is Verdict.VALID

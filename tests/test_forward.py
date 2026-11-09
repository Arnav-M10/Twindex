"""The shared witness/pair verifier agrees with every native checker it wraps.

PR9 of the hardening plan: one set of compatibility rules (twindex.forward) for
all pointwise backends. Agreement is checked on coordinate-target 1-D and ODE
witness/pair certificates shipped in the repository, including the adversarial
corpus. The shared IR currently supports coordinate targets only; native ODE
derived-target claims have separate replay tests.
"""

import json
from fractions import Fraction as F
from pathlib import Path

import pytest

from twindex.certificate import CertificateError, parse_certificate
from twindex.checker import Verdict, check_certificate
from twindex.forward import ODEBackend, PDE1DBackend, decide_pair, decide_witness
from twindex.ir import Enclosure, Observation, SharedProblem
from twindex.ode import CertificateODEError, parse_certificate_ode

ROOT = Path(__file__).resolve().parents[1]


def _all_certificates():
    for p in sorted(ROOT.glob("examples/**/*.json")):
        raw = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(raw, dict) and raw.get("kind") in ("witness", "pair", "witness_ode",
                                                         "pair_ode"):
            yield p.name, raw
    for item in json.loads((ROOT / "tests/adversarial/corpus.json").read_text("utf-8")):
        c = item["certificate"]
        if isinstance(c, dict) and c.get("kind") in ("witness", "pair", "witness_ode",
                                                     "pair_ode"):
            yield item["id"], c


CASES = list(_all_certificates())


def _shared_verdict(raw):
    if raw["kind"] in ("witness", "pair"):
        cert = parse_certificate(raw)
        backend = PDE1DBackend(cert.problem)
        ws = [(w.theta, w.p) for w in cert.witnesses]
    else:
        kind, problem, ws, gap = parse_certificate_ode(raw)
        backend = ODEBackend(problem)
        cert = type("C", (), {"gap": gap})
    if len(ws) == 1:
        return decide_witness(backend, *ws[0]).verdict
    expr = (raw.get("claim") or {}).get("target_expr")
    if expr is not None:
        return decide_pair(backend, ws[0], ws[1], cert.gap, expr,
                           backend.problem.model.params).verdict
    return decide_pair(backend, ws[0], ws[1], cert.gap).verdict


@pytest.mark.parametrize("name,raw", CASES, ids=[c[0] for c in CASES])
def test_shared_verifier_matches_native_checker(name, raw):
    if "target_expr" in raw.get("claim", {}):
        pytest.skip("shared IR supports coordinate targets; derived targets replay separately")
    native = check_certificate(raw).verdict
    try:
        shared = _shared_verdict(raw)
    except (CertificateError, CertificateODEError, ValueError):
        assert native is Verdict.INVALID          # malformed for both
        return
    assert shared is native, (name, native, shared)


def test_corpus_covers_both_backends_and_every_verdict():
    seen = {(raw["kind"].endswith("_ode"), check_certificate(raw).verdict) for _, raw in CASES}
    for ode in (False, True):
        for v in (Verdict.VALID, Verdict.INVALID, Verdict.INCONCLUSIVE):
            assert (ode, v) in seen, (ode, v)


class Lying:
    """A backend that encloses the wrong observations must never pass."""
    theorem_id = "test"

    def __init__(self, encs):
        self.encs = encs

    def shared(self):
        return SharedProblem((Observation("a", F(0), F(1, 10)),), ((F(0), F(1)),), 0)

    def enclose(self, theta, proof):
        return self.encs


@pytest.mark.parametrize("encs", [
    (),                                                   # nothing enclosed
    (Enclosure("b", F(0), F(0)),),                        # wrong observation
    (Enclosure("a", F(0), F(0)), Enclosure("a", F(0), F(0))),   # duplicate
])
def test_backend_must_enclose_exactly_the_observations(encs):
    assert decide_witness(Lying(encs), [F(1, 2)], None).verdict is Verdict.INVALID


def test_shared_rule_strictness():
    ok = Lying((Enclosure("a", F(1, 20), F(1, 20)),))      # |c-y| + r = 1/10 = bound
    assert decide_witness(ok, [F(1, 2)], None).verdict is Verdict.VALID
    edge = Lying((Enclosure("a", F(3, 20), F(1, 20)),))    # |c-y| - r = 1/10 = bound
    assert decide_witness(edge, [F(1, 2)], None).verdict is Verdict.INCONCLUSIVE
    out = Lying((Enclosure("a", F(3, 20) + F(1, 10**9), F(1, 20)),))
    assert decide_witness(out, [F(1, 2)], None).verdict is Verdict.INVALID
    assert decide_witness(ok, [F(2)], None).verdict is Verdict.INVALID     # outside prior
    assert decide_pair(ok, ([F(0)], None), ([F(1)], None), 2).verdict is Verdict.INVALID
    assert decide_pair(ok, ([F(0)], None), ([F(1)], None), 1).verdict is Verdict.VALID


@pytest.mark.parametrize("target", [True, F(1, 2), 1.0, -1, 2, "0"])
def test_shared_problem_target_must_be_an_int_index(target):
    with pytest.raises(ValueError):
        SharedProblem((Observation("a", F(0), F(1)),), ((F(0), F(1)), (F(0), F(1))), target)

"""Adversarial schema, API and fresh replay tests for heat certificates."""

import copy
import json
from fractions import Fraction as F
from pathlib import Path

import pytest

from twindex.certificate import CertificateError, read_certificate_json
from twindex.checker import Verdict, check_certificate
from twindex.model import ProblemError
from twindex.parabolic import (
    CertificateHeatError,
    HeatModel,
    HeatProblem,
    check_pair_heat,
    check_witness_heat,
    make_certificate_heat,
    parse_certificate_heat,
)
from twindex.poly import Poly
from twindex.poly2 import Poly2

ROOT = Path(__file__).resolve().parents[1]


def exact_certificate(pair=False):
    # A zero solution is exact for every nonnegative reaction coefficient.
    model = HeatModel(degree=0, initial=Poly())
    problem = HeatProblem(((F(1, 2), F(1)),), (F(0),), F(1, 100), ((0, 10),), model=model)
    ws = [([F(0)], Poly2())]
    if pair:
        ws.append(([F(10)], Poly2()))
    return make_certificate_heat(problem, ws, gap=F(10) if pair else None)


@pytest.mark.parametrize('pair', [False, True])
def test_exact_empty_grid_roundtrip(pair):
    cert = exact_certificate(pair)
    assert check_certificate(json.loads(json.dumps(cert))).verdict is Verdict.VALID
    _, problem, ws, gap = parse_certificate_heat(cert)
    assert ws[0][1] == Poly2() and problem.model.initial == Poly()
    assert gap == (F(10) if pair else None)
    assert check_witness_heat(problem, [], Poly2()).verdict is Verdict.INVALID
    assert check_witness_heat(problem, [-1], Poly2()).verdict is Verdict.INVALID
    assert check_witness_heat(problem, [11], Poly2()).verdict is Verdict.INVALID
    assert check_witness_heat(problem, [True], Poly2()).verdict is Verdict.INVALID


@pytest.mark.parametrize(('path', 'value'), [
    (('version',), 2.0), (('version',), True),
    (('problem', 'target'), True), (('problem', 'target'), 1),
    (('problem', 'model', 'coefficient_degree'), 0.0),
    (('problem', 'model', 'coefficient_degree'), True),
    (('problem', 'model', 'initial'), []),
    (('problem', 'model', 'initial'), ['1']),
    (('problem', 'model', 'initial'), [0.0]),
    (('problem', 'model', 'source'), [[0.0]]),
    (('problem', 'model', 'nonlinearity'), [{'power': True, 'coefficient': '1'}]),
    (('problem', 'model', 'nonlinearity'), [{'power': 2, 'coefficient': '1'}]),
    (('problem', 'model', 'nonlinearity'), [{'power': 3, 'coefficient': '-1'}]),
    (('problem', 'sensors'), [['1/2', '1', '0']]),
    (('problem', 'sensors'), [['1/2', '0']]),
    (('problem', 'sensors'), [['0', '1']]),
    (('problem', 'sensors'), [['1/2', '2']]),
    (('problem', 'sensors'), [['1/2', '1'], ['1/2', '1']]),
    (('problem', 'box'), [['0', '10', '20']]),
    (('problem', 'box'), [['-1', '10']]),
    (('problem', 'box'), [['10', '0']]),
    (('problem', 'epsilon'), '0'), (('problem', 'data'), []),
    (('witnesses', 0, 'theta'), []), (('witnesses', 0, 'theta'), [False]),
    (('witnesses', 0, 'p'), []), (('witnesses', 0, 'p'), [[float('nan')]]),
    (('witnesses',), []), (('provenance',), []),
    (('claim', 'gap'), '-1'), (('claim', 'gap'), 10.0),
    (('unexpected',), 'typo'), (('problem', 'unexpected'), 'typo'),
    (('problem', 'model', 'unexpected'), 'typo'),
    (('witnesses', 0, 'unexpected'), 'typo'), (('claim', 'unexpected'), 'typo'),
])
def test_schema_rejects_malformed(path, value):
    cert = copy.deepcopy(exact_certificate(pair=True))
    node = cert
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    with pytest.raises(CertificateHeatError):
        parse_certificate_heat(cert)
    assert check_certificate(cert).verdict is Verdict.INVALID


def test_arity_claim_and_builder_validation():
    cert = exact_certificate()
    cert['claim'] = {'gap': '0'}
    assert check_certificate(cert).verdict is Verdict.INVALID
    pair = exact_certificate(pair=True)
    del pair['claim']
    assert check_certificate(pair).verdict is Verdict.INVALID
    _, problem, ws, _ = parse_certificate_heat(exact_certificate())
    with pytest.raises(CertificateHeatError):
        make_certificate_heat(problem, ws, gap=F(0))
    for problem_arg, w1, w2 in [(None, ws[0], ws[0]), (problem, (), ws[0]),
                                 (problem, (None, Poly2()), ws[0])]:
        assert check_pair_heat(problem_arg, w1, w2, F(0)).verdict is Verdict.INVALID
    assert check_pair_heat(problem, ws[0], ws[0], F(1)).verdict is Verdict.INVALID


def test_failed_sufficient_bound_is_inconclusive_and_disproof_invalid():
    _, problem, _, _ = parse_certificate_heat(exact_certificate())
    x, t = Poly2.x(), Poly2.y()
    # Zero exact solution; candidate peaks at a later time away from the sensor.
    p = (x - x**2) * t * (Poly2.const(1) - t)
    assert check_witness_heat(problem, [0], p).verdict is Verdict.INCONCLUSIVE
    cert = exact_certificate()
    cert['problem']['data'] = ['1']
    assert check_certificate(cert).verdict is Verdict.INVALID
    # Lateral x=1 mismatch, while x=0 and initial data still match.
    assert check_witness_heat(problem, [0], x * t).verdict is Verdict.INVALID


@pytest.mark.parametrize('sensor', [((0, 1),), ((F(1, 2), 0),), ((F(1, 2), F(3, 2)),)])
def test_direct_problem_sensor_domain(sensor):
    with pytest.raises(ProblemError):
        HeatProblem(sensor, (0,), F(1, 10), ((0, 10),) * 4)


def test_doc_example_and_checked_in_replay():
    import re

    doc = (ROOT / 'docs/time-dependent.md').read_text(encoding='utf-8')
    code = re.search(r'```python\n(.*?)```', doc, re.S)[1]
    ns = {}
    exec(compile(code, 'docs/time-dependent.md', 'exec'), ns)
    assert ns['report'].verdict is Verdict.VALID
    path = ROOT / 'examples/study/heat/twins_heat_pair.json'
    saved = read_certificate_json(path)
    # The solver is floating point (BLAS-dependent), so a fresh run need not be
    # byte-identical to the saved artifact; both must replay VALID on their own.
    fresh = ns['certificate']
    for key in ('model', 'sensors', 'epsilon', 'box'):
        assert saved['problem'][key] == fresh['problem'][key]
    assert saved['claim'] == fresh['claim']
    assert check_certificate(ns['certificate']).verdict is Verdict.VALID
    assert check_certificate(saved).verdict is Verdict.VALID


def test_json_decoder_rejects_floats(tmp_path):
    path = tmp_path / 'heat.json'
    for literal in ('2.0', 'NaN', 'Infinity'):
        encoded = json.dumps(exact_certificate())
        path.write_text(encoded.replace('"version": 2', f'"version": {literal}'))
        with pytest.raises(CertificateError):
            read_certificate_json(path)

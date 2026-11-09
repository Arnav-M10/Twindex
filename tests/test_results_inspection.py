"""Evidence labels and fresh replay prevent stale or numerical proof upgrades."""
import copy
import json
import subprocess
import sys
from dataclasses import FrozenInstanceError
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import pytest

from twindex import CertifiedResult, Inconclusive, NumericalEvidence
from twindex.checker import REASON_CODES, Report, Verdict, check_certificate
from twindex.cli import main
from twindex.general import AuditReport, CertifiedAuditResult
from twindex.identify import ODEIdentification
from twindex.inspection import THEOREMS, inspect_certificate
from twindex.results import canonical_certificate

CORPUS = json.loads(Path('tests/adversarial/corpus.json').read_text())
SEEDS = {c['id']: c['certificate'] for c in CORPUS}


@pytest.mark.parametrize('case', [c for c in CORPUS if c['expected'] == 'VALID'],
                         ids=lambda c: c['id'])
def test_certified_result_requires_replay_and_snapshots_input(case):
    cert = copy.deepcopy(case['certificate'])
    result = CertifiedResult(cert)
    assert result.verdict is Verdict.VALID and result.kind == cert['kind']
    assert result.sha256 == sha256(canonical_certificate(cert)).hexdigest()
    expected = copy.deepcopy(cert)
    cert.clear()
    result.certificate.clear()
    assert result.certificate == expected
    assert check_certificate(result.certificate).verdict is Verdict.VALID
    assert result.to_dict()['verdict'] == 'VALID'
    with pytest.raises(FrozenInstanceError):
        result.lower = F(123)


@pytest.mark.parametrize('case', [c for c in CORPUS if c['expected'] != 'VALID'],
                         ids=lambda c: c['id'])
def test_unproved_certificates_cannot_construct_certified_result(case):
    with pytest.raises(ValueError, match='did not replay VALID'):
        CertifiedResult(case['certificate'])


@pytest.mark.parametrize('name,lower,upper', [
    ('witness_boundary', None, None), ('pair_boundary', F(1), None),
    ('box_boundary', None, None), ('paving_boundary', F(1), F(1)),
    ('ode_split_retained', None, F(1)), ('paving_ode_above', None, F(0)),
])
def test_bounds_are_kind_specific(name, lower, upper):
    result = CertifiedResult(SEEDS[name])
    assert (result.lower, result.upper) == (lower, upper)


def identification(cert, verdict):
    return ODEIdentification('irrelevant_cached_status', F(100), Report(verdict),
                             copy.deepcopy(cert), {}, None, ())


def test_accessors_replay_instead_of_trusting_cached_status_or_gap():
    result = identification(SEEDS['pair_boundary'], Verdict.INVALID).typed()
    assert isinstance(result, CertifiedResult) and result.lower == 1
    stale = identification(SEEDS['pair_false_gap'], Verdict.VALID).typed()
    assert isinstance(stale, Inconclusive)
    assert stale.code == 'INVALID_FALSE_CLAIM' and stale.verdict is Verdict.INVALID
    missing = identification(None, Verdict.VALID).typed()
    assert isinstance(missing, Inconclusive) and missing.verdict is Verdict.INCONCLUSIVE


def test_numerical_evidence_cannot_be_expressed_as_certified_result():
    audit = AuditReport({}, {}, [], {})
    evidence = audit.typed()
    assert isinstance(evidence, NumericalEvidence)
    assert evidence.to_dict()['evidence'] == 'numerical_only'
    with pytest.raises(TypeError):
        NumericalEvidence({}, evidence='certified')
    with pytest.raises(TypeError):
        CertifiedResult(evidence)
    with pytest.raises(ValueError):
        CertifiedResult(audit.to_dict())
    with pytest.raises(ValueError):
        Inconclusive('VALID_PROVED', (), Verdict.VALID)


def test_certify_audit_accessor_keeps_per_coordinate_failures():
    result = CertifiedAuditResult({}, [
        {'attempts': [{'certificate': SEEDS['pair_boundary'], 'replay': {'verdict': 'INVALID'}}]},
        {'attempts': [{'certificate': SEEDS['pair_false_gap'], 'replay': {'verdict': 'VALID'}}]},
        {'attempts': [{'generation_error': 'solver failed'}]},
        {'attempts': []},
    ])
    a, b, c, d = result.typed()
    assert isinstance(a, CertifiedResult) and a.lower == 1
    assert isinstance(b, Inconclusive) and b.code == 'INVALID_FALSE_CLAIM'
    assert c.reasons == ('solver failed',) and isinstance(d, Inconclusive)


def test_reason_codes_defaults_and_child_propagation_do_not_change_verdicts():
    for verdict in Verdict:
        report = Report(verdict, ('arbitrary human wording',))
        assert report.code in REASON_CODES
        assert report.to_dict()['verdict'] == verdict.value
        assert report.to_dict()['reasons'] == ['arbitrary human wording']
    child = Report(Verdict.INCONCLUSIVE, ('renamed reason',),
                   code='INCONCLUSIVE_RESOURCE_LIMIT')
    parent = Report(Verdict.INCONCLUSIVE, ('composite',), {'leaf_reports': [child.to_dict()]})
    assert parent.code == child.code
    valid = Report(Verdict.VALID, details={'witnesses': [child.to_dict()]})
    assert valid.code == 'VALID_PROVED'
    unsupported = check_certificate({**SEEDS['witness_boundary'], 'kind': 'wave'})
    assert unsupported.verdict is Verdict.INVALID and unsupported.code == 'UNSUPPORTED_MODEL'


@pytest.mark.parametrize('name', ['witness_ode_boundary', 'pair_ode_boundary'])
def test_undecidable_initial_codes_propagate(name):
    cert = copy.deepcopy(SEEDS[name])
    cert['problem']['model']['rhs'] = ['a*exp(65)']
    for witness in cert['witnesses']:
        witness['pieces'] = [[['0'], ['1']]]
        witness['scales'] = ['1', '1']
    replay = check_certificate(cert)
    assert replay.verdict is Verdict.INCONCLUSIVE
    assert replay.code == 'INCONCLUSIVE_UNDECIDABLE_INITIAL'


def test_resource_limit_has_distinct_code():
    from twindex.ode import ODECandidate, ODEModel, ODEProblem
    from twindex.ode_bounds import check_box_ode
    from twindex.poly import Poly
    states = [f'x{i}' for i in range(6)]
    rhs = '*'.join(s+'**10' for s in states)
    model = ODEModel(states, ['a'], [rhs]*6, ['0']*6)
    problem = ODEProblem(model, ((F(1), 'x0', F(100)),), F(1), ((F(0), F(1)),))
    candidate = ODECandidate((F(0), F(1)), (tuple(Poly() for _ in states),), F(1))
    replay = check_box_ode(problem, problem.box, candidate)
    assert replay.verdict is Verdict.INCONCLUSIVE
    assert replay.code == 'INCONCLUSIVE_RESOURCE_LIMIT'


@pytest.mark.parametrize('case', CORPUS, ids=lambda c: c['id'])
def test_inspection_covers_every_kind_and_failure(case):
    cert = case['certificate']
    result = inspect_certificate(cert)
    assert result['theorem_ids'] == THEOREMS[cert['kind']]
    assert result['replay']['verdict'] == case['expected']
    assert result['replay']['code'] == case['expected_code']
    assert result['assumptions']['prior'] == cert['problem']['box']
    assert result['claimed_quantities'] == cert.get('claim', {})


@pytest.mark.parametrize('name,exit_code', [('pair_boundary', 0), ('pair_false_gap', 1),
                                          ('box_ode_boundary', 2)])
def test_inspect_cli_json_and_text(tmp_path, capsys, name, exit_code):
    path = tmp_path / 'cert.json'
    cert = SEEDS[name]
    path.write_text(json.dumps(cert, indent=4))
    assert main(['inspect', str(path), '--json']) == exit_code
    result = json.loads(capsys.readouterr().out)
    assert result['sha256'] == sha256(canonical_certificate(cert)).hexdigest()
    assert main(['inspect', str(path)]) == exit_code
    text = capsys.readouterr().out
    for label in ('Kind:', 'Theorem dependencies:', 'Assumptions:', 'Claimed quantities:',
                  'Fresh replay:', result['replay']['code'], result['sha256']):
        assert label in text


def test_inspect_per_row_noise_and_invalid_file(tmp_path, capsys):
    cert = copy.deepcopy(SEEDS['pair_ode_boundary'])
    cert['problem']['noise'] = ['1/2']
    result = inspect_certificate(cert)
    assert result['assumptions']['noise']['source'] == 'problem.noise'
    assert result['assumptions']['noise']['bounds'] == ['1/2']
    assert result['assumptions']['observables'] == {'x': 'x'}
    path = tmp_path / 'broken.json'
    for contents in ('{', '{"kind":"pair","kind":"witness"}'):
        path.write_text(contents)
        assert main(['inspect', str(path), '--json']) == 1
        failure = json.loads(capsys.readouterr().out)
        assert failure['replay']['code'] == 'INVALID_MALFORMED'
        assert failure['sha256'] is None
    assert main(['inspect', str(tmp_path / 'missing'), '--json']) == 1
    capsys.readouterr()
    with pytest.raises(SystemExit):
        main(['inspect', str(path), '--depth', '-1'])


def test_hash_identity_and_version_one_assumptions():
    cert = copy.deepcopy(SEEDS['pair_boundary'])
    reordered = dict(reversed(list(cert.items())))
    assert CertifiedResult(cert).sha256 == CertifiedResult(reordered).sha256
    before = CertifiedResult(cert).sha256
    cert['provenance'] = {'notes': 'content changes identity, never the proof'}
    assert CertifiedResult(cert).sha256 != before
    cert = json.loads(Path('examples/regression_pair.json').read_text())
    cert['version'] = 1
    cert['problem'].pop('model', None)
    result = inspect_certificate(cert)
    assert result['assumptions']['model']['coefficient_degree'] == 3
    assert result['replay']['verdict'] == 'VALID'


def test_inspection_and_certified_results_need_no_numerical_dependencies(tmp_path):
    certs = [SEEDS[name] for name in ('pair_boundary', 'pair2_boundary', 'pair_heat_boundary',
                                     'pair_ode_boundary', 'ode_split_retained')]
    path = tmp_path / 'certs.json'
    path.write_text(json.dumps(certs))
    code = '''
import json, sys
class BlockNumerical:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in {'numpy', 'scipy', 'matplotlib'}:
            raise AssertionError('unexpected numerical import: '+fullname)
sys.meta_path.insert(0, BlockNumerical())
from twindex import CertifiedResult
from twindex.inspection import inspect_certificate
for cert in json.load(open(sys.argv[1])):
    assert inspect_certificate(cert)['replay']['verdict'] == 'VALID'
    assert CertifiedResult(cert).verdict.value == 'VALID'
'''
    subprocess.run([sys.executable, '-c', code, str(path)], check=True)

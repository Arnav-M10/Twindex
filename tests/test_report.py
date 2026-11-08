"""Report claims always follow fresh exact replay, across every pair backend."""
import hashlib
import json
from pathlib import Path

import pytest

from twindex.checker import Verdict
from twindex.cli import main
from twindex.report import write_report

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('path', [
    'examples/regression_pair.json', 'examples/study/2d/twins_2d_pair.json',
    'examples/study/heat/twins_heat_pair.json', 'examples/study/ode/sir_pair.json'])
def test_backend_reports(path, tmp_path):
    assert write_report(ROOT / path, tmp_path).verdict is Verdict.VALID
    text = (tmp_path / 'report.md').read_text()
    assert 'Certified L =' in text and 'No U claimed' in text
    assert (tmp_path / 'observations.png').read_bytes().startswith(b'\x89PNG')
    digest = hashlib.sha256((tmp_path / 'certificate.json').read_bytes()).hexdigest()
    assert digest in text


def test_replaying_corruption_cannot_preserve_certified_L(tmp_path):
    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    write_report(cert, tmp_path)
    cert['claim']['gap'] = '1'
    assert write_report(cert, tmp_path).verdict is Verdict.INVALID
    assert 'Certified L =' not in (tmp_path / 'report.md').read_text()
    cert['witnesses'][0]['delta'] = '1/1000000000000000000000000'
    cert['claim']['gap'] = '11/50'
    assert write_report(cert, tmp_path).verdict is Verdict.INCONCLUSIVE
    assert 'Certified L =' not in (tmp_path / 'report.md').read_text()
    cert['problem']['unknown'] = 1
    assert write_report(cert, tmp_path).verdict is Verdict.INVALID
    assert not (tmp_path / 'observations.png').exists()


def test_callable_source_and_numerical_forward_are_separate(tmp_path):
    cert = json.loads((ROOT / 'examples/regression_pair.json').read_text())
    rep = write_report(lambda: cert, tmp_path, forward=lambda theta: [999] * 5)
    assert rep.verdict is Verdict.VALID
    text = (tmp_path / 'report.md').read_text()
    assert 'numerical only' in text


def test_mismatched_numerical_evidence_rejected(tmp_path):
    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    from twindex.general import audit_model
    from twindex.ode import parse_certificate_ode
    from twindex.solver_ode import ode_forward
    _, prob, _, _ = parse_certificate_ode(cert)
    audit = audit_model(ode_forward(prob), [y for _, _, y in prob.measurements], prob.box,
                        prob.epsilon, starts=1, max_iter=2)
    assert write_report(cert, tmp_path, numerical_audit=audit).verdict is Verdict.VALID
    audit.problem['data'][0] += 1
    with pytest.raises(ValueError, match='does not match'):
        write_report(cert, tmp_path, numerical_audit=audit)


def test_cli_report_exit_codes(tmp_path):
    assert main(['report', str(ROOT / 'examples/regression_pair.json'),
                 '--output', str(tmp_path)]) == 0
    assert main(['report', str(ROOT / 'examples/study/ode/pk_incompatible.json'),
                 '--output', str(tmp_path)]) == 1

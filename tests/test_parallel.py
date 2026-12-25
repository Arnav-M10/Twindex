"""Checking with several processes: same verdicts, and nothing can be skipped unseen."""
import copy
import gzip
import json
from pathlib import Path

import pytest

import twindex
from twindex.checker import check_certificate
from twindex.cli import main
from twindex.parallel import check_parallel

FILE = Path(__file__).parents[1] / 'studies/results/real_data_runs/bod_eps32/paving_tight.json.gz'


@pytest.fixture(scope='module')
def paving():
    return json.loads(gzip.decompress(FILE.read_bytes()))


def outside(node):
    if 'split' in node:
        return [leaf for child in node['children'] for leaf in outside(child)]
    return [node] if node['status'] == 'outside' else []


def test_same_report_as_one_process(paving):
    one, many = check_certificate(paving), check_parallel(paving, workers=3)
    assert one.verdict.value == many.verdict.value == 'VALID'
    assert one.to_dict() == many.to_dict() == twindex.check(FILE).to_dict()
    assert many.details['outside_leaves'] == len(outside(paving['paving'])) > 100


def test_one_wrong_box_is_found(paving):
    bad = copy.deepcopy(paving)
    leaves = outside(bad['paving'])
    leaves[-1]['candidate'] = leaves[0]['candidate']
    assert check_certificate(bad).verdict.value != 'VALID'
    assert check_parallel(bad, workers=3).to_dict() == check_certificate(bad).to_dict()


@pytest.mark.parametrize('lose', [lambda f, jobs: [], lambda f, jobs: list(map(f, jobs))[1:],
                                  lambda f, jobs: list(map(f, jobs)) * 2])
def test_missing_or_extra_reports_are_refused(paving, lose):
    assert check_certificate(paving, 6, lose).verdict.value == 'INVALID'


def test_command_line(capsys):
    assert main(['check', str(FILE), '--workers', '2']) == 0
    assert 'VALID' in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main(['check', str(FILE), '--workers', '0'])
    with pytest.raises(ValueError):
        check_parallel({}, workers=-1)


def test_size_limit_can_be_raised_from_python(tmp_path, monkeypatch):

    from twindex import certificate
    from twindex.certificate import CertificateError
    path = tmp_path / "big.json"
    path.write_text('{"format": "none"}')
    monkeypatch.setattr(certificate, "MAX_CERTIFICATE_BYTES", 5)
    with pytest.raises(CertificateError, match="larger than"):
        twindex.check(path)
    assert twindex.check(path, max_megabytes=1).verdict.value != "VALID"
    assert certificate.MAX_CERTIFICATE_BYTES == 5

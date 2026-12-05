"""Gzip-compressed certificates: same verdicts, same size budget, corrupt files refused."""
import gzip
import shutil

import pytest

from twindex.certificate import CertificateError
from twindex.certificate_files import read_certificate_file as read_certificate_json
from twindex.cli import main

SIR = 'examples/study/ode/sir_pair.json'


def test_gzipped_certificate_replays_identically(tmp_path, capsys):
    target = tmp_path / 'sir.json.gz'
    with open(SIR, 'rb') as src, gzip.open(target, 'wb') as dst:
        shutil.copyfileobj(src, dst)
    assert read_certificate_json(target) == read_certificate_json(SIR)
    assert main(['check', str(target)]) == 0
    assert 'VALID' in capsys.readouterr().out


def test_gzip_cannot_expand_past_the_budget(tmp_path, monkeypatch):
    import twindex.certificate as certificate
    monkeypatch.setattr(certificate, 'MAX_CERTIFICATE_BYTES', 1000)
    target = tmp_path / 'bomb.json.gz'
    target.write_bytes(gzip.compress(b'[' + b'0,' * 100000 + b'0]'))
    assert target.stat().st_size < 1000
    with pytest.raises(CertificateError, match='larger than'):
        read_certificate_json(target)


def test_corrupt_gzip_is_a_certificate_error(tmp_path):
    target = tmp_path / 'bad.json.gz'
    target.write_bytes(b'\x1f\x8b' + b'not really gzip')
    with pytest.raises(CertificateError, match='corrupt gzip'):
        read_certificate_json(target)

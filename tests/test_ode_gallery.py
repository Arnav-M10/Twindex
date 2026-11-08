"""Checked-in artifacts replay in a fresh process without numerical packages."""
import json
import subprocess
import sys
from pathlib import Path

from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]
GALLERY = ROOT / 'examples' / 'study' / 'ode'


def test_gallery_replay_without_numpy_or_scipy():
    script = '''
import importlib.abc
import json
import sys
class RejectNumerics(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in ('numpy', 'scipy'):
            raise ImportError('numerical dependency forbidden in replay')
sys.meta_path.insert(0, RejectNumerics())
from twindex.checker import check_certificate
for path, expected in zip(sys.argv[1::2], sys.argv[2::2]):
    with open(path) as f:
        report = check_certificate(json.load(f))
    assert report.verdict.value == expected, report
'''
    subprocess.run([sys.executable, '-c', script,
                    str(GALLERY / 'sir_pair.json'), 'VALID',
                    str(GALLERY / 'pk_pair.json'), 'VALID',
                    str(GALLERY / 'pk_incompatible.json'), 'INVALID'],
                   cwd=ROOT, check=True, capture_output=True, text=True)


def test_pair_gap_corruption_is_rejected():
    cert = json.loads((GALLERY / 'sir_pair.json').read_text())
    cert['claim']['gap'] = '1'
    assert check_certificate(cert).verdict is Verdict.INVALID


def test_one_item_pair_witness_is_invalid():
    from twindex.ode import check_pair_ode, parse_certificate_ode

    cert = json.loads((GALLERY / 'sir_pair.json').read_text())
    _, problem, witnesses, gap = parse_certificate_ode(cert)
    for malformed in ((witnesses[0][0],), None, ()):
        assert check_pair_ode(problem, malformed, witnesses[1], gap).verdict is Verdict.INVALID
        assert check_pair_ode(problem, witnesses[0], malformed, gap).verdict is Verdict.INVALID


def test_total_degree_limit_matches_design_contract():
    import pytest

    from twindex.mpoly import ExpressionError, MPoly, parse_expression

    with pytest.raises(ValueError, match='total degree'):
        MPoly(('x', 'y'), {(40, 40): 1})
    with pytest.raises(ExpressionError, match='total degree'):
        parse_expression('x**40*y**40', ('x', 'y'))
    assert parse_expression('x**32*y**32', ('x', 'y')).degree() == 64

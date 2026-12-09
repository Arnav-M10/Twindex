"""Second adversarial round (December 2026): cases where the two checkers used
to disagree, or that could stall them. Each file is replayed by both checkers;
they may differ in strength (one INCONCLUSIVE) but never contradict each
other, and the expected main-checker verdict is pinned."""
import json
from pathlib import Path

import pytest

import twindex_ref
from twindex.certificate import CertificateError
from twindex.certificate_files import read_certificate_file
from twindex.checker import check_certificate

DATA = Path(__file__).parent / 'data' / 'redteam2'

EXPECTED = {
    'd04_invalid_utf8': 'INVALID',          # not UTF-8: rejected, no traceback
    'kw_lifted_uniform_exclusion': 'INVALID',
    'm01_dup_sensor_pair': 'INVALID',
    'm30_paving_leaf_s_empty': 'VALID',     # "s": [] means no sensitivities
    'm55_box_dup_sensor': 'INVALID',
    'm56_box_dupkey_status': 'INVALID',     # duplicate JSON key
    'm57_box_prov_float': 'INVALID',        # float anywhere, even in provenance
    'm58_box_prov_nan': 'INVALID',
    'm62_paving_simple_s_empty': 'VALID',
    'o01_param_lambda': 'INVALID',          # Python keywords are not names
    'o02_param_None': 'INVALID',
    'o03_param_True': 'INVALID',
    'o04_param_if': 'INVALID',
    'o05_state_lambda': 'INVALID',
    'o06_obs_None': 'INVALID',
    'o16_rhs_inv_pow0': 'INVALID',          # (1/y)**0 with y(0) = 0: undefined
    'o19_rhs_bigconst_l4': 'INVALID',       # ((((10**64)**64)**64)**64): refused fast
    'o20_rhs_bigconst_l5': 'INVALID',
    'o40_rhs_leading_space': 'VALID',       # a leading space is harmless
    'o41_target_expr_leading_space': 'VALID',
    'o42_obs_leading_space': 'VALID',
    'o43_initial_leading_space': 'VALID',
    'o44_rhs_pow00': 'VALID',
    'o45_rhs_pow0_mask_y1': 'INVALID',
}


def main_verdict(path):
    try:
        return check_certificate(read_certificate_file(path)).verdict.name
    except CertificateError:
        return 'INVALID'


def reference_verdict(path):
    try:
        cert = twindex_ref.load(path.read_bytes())
    except (ValueError, twindex_ref.Malformed):     # UnicodeDecodeError is a ValueError
        return 'INVALID'
    return twindex_ref.check_certificate(cert, 16)['verdict']


@pytest.mark.parametrize('name', sorted(EXPECTED))
def test_checkers_agree_on_round2_cases(name):
    path = DATA / f'{name}.json'
    main, ref = main_verdict(path), reference_verdict(path)
    assert main == EXPECTED[name]
    assert {main, ref} != {'VALID', 'INVALID'}, (main, ref)


def test_reference_loader_is_strict():
    with pytest.raises(twindex_ref.Malformed):
        twindex_ref.load(b'{"a": 1, "a": 2}')
    for text in (b'{"a": 0.5}', b'{"a": NaN}', b'{"a": Infinity}'):
        with pytest.raises(ValueError):
            twindex_ref.load(text)
    assert twindex_ref.load(b'{"a": "1/2"}') == {'a': '1/2'}
    json.dumps(EXPECTED)

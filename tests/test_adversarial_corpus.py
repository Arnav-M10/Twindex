"""Frozen proof attacks with mathematical or schema oracles, never search outputs."""

import copy
import json
from fractions import Fraction as F
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.checker import Verdict, check_certificate

CORPUS = json.loads((Path(__file__).parent / 'adversarial/corpus.json').read_text())
SEEDS = {case['id']: case['certificate'] for case in CORPUS}


@pytest.mark.parametrize('case', CORPUS, ids=lambda c: c['id'])
def test_frozen_adversarial_case(case):
    """Reason is the human-authored oracle; assert the precise three-way verdict."""
    assert case['reason']
    report = check_certificate(case['certificate'])
    assert report.verdict.value == case['expected'], (case['reason'], report.reasons)
    assert report.code == case['expected_code'], (case['reason'], report.to_dict())


def test_all_certificate_kinds_are_represented():
    assert {c['certificate']['kind'] for c in CORPUS} == {
        'witness', 'pair', 'box', 'paving', 'witness2', 'pair2',
        'witness_heat', 'pair_heat', 'witness_ode', 'pair_ode', 'box_ode', 'paving_ode',
    }
    assert 'transform' in SEEDS['oriented_boundary']
    assert 'exp(a)' in SEEDS['lifted_exact']['problem']['model']['rhs'][0]
    assert len({c['id'] for c in CORPUS}) == len(CORPUS)


@st.composite
def rational_noise_cases(draw):
    """Small exact noise and one signed rational unit, including equality."""
    denominator = draw(st.integers(min_value=2, max_value=10000))
    epsilon = F(draw(st.integers(min_value=2, max_value=100)), denominator)
    unit = F(1, denominator)
    offset = draw(st.sampled_from([-1, 0, 1]))
    sign = draw(st.sampled_from([-1, 1]))
    return epsilon, sign * (epsilon + offset * unit), offset


@settings(max_examples=60, deadline=None, derandomize=True)
@given(rational_noise_cases())
def test_exact_boundary_oracle_across_backends(case):
    """u=0: |y| <= epsilon is necessary and sufficient, with no tube error."""
    epsilon, datum, offset = case
    for name in ('witness', 'pair', 'witness2', 'pair2', 'witness_heat', 'pair_heat',
                 'witness_ode', 'pair_ode'):
        c = copy.deepcopy(SEEDS[name + '_boundary'])
        c['problem']['epsilon'] = str(epsilon)
        if name.endswith('_ode'):
            c['problem']['measurements'][0][2] = str(datum)
        else:
            c['problem']['data'][0] = str(datum)
        expected = Verdict.VALID if offset <= 0 else Verdict.INVALID
        assert check_certificate(c).verdict is expected, (name, case)


@settings(max_examples=40, deadline=None, derandomize=True)
@given(st.fractions(min_value=F(1, 1000), max_value=F(999, 1000), max_denominator=1000))
def test_every_interior_split_keeps_full_hull(split):
    """Two unresolved closed children cover [0,1], sharing only the split face."""
    for name in ('paving_boundary', 'oriented_boundary', 'ode_split_retained'):
        c = copy.deepcopy(SEEDS[name])
        c['paving'] = {'split': 0, 'at': str(split), 'children': [
            {'status': 'unresolved'}, {'status': 'unresolved'}]}
        c['claim'] = {'upper': '1'}
        assert check_certificate(c).verdict is Verdict.VALID
        c['claim']['upper'] = '999/1000'
        assert check_certificate(c).verdict is Verdict.INVALID


@settings(max_examples=30, deadline=None, derandomize=True)
@given(st.integers(min_value=1, max_value=100))
def test_exact_reencoding_duplication_and_noise_monotonicity(multiplier):
    """Exact rational spellings/duplicate observations preserve witness semantics."""
    c = copy.deepcopy(SEEDS['witness_ode_boundary'])
    c['problem']['epsilon'] = f'{multiplier}/{4 * multiplier}'
    measurement = c['problem']['measurements'][0]
    c['problem']['measurements'] = [measurement, list(measurement)]
    assert check_certificate(c).verdict is Verdict.VALID
    c['problem']['epsilon'] = str(F(1, 4) + F(multiplier, 100))
    assert check_certificate(c).verdict is Verdict.VALID


@settings(max_examples=30, deadline=None, derandomize=True)
@given(rational_noise_cases())
def test_exclusion_never_coexists_with_compatible_witness(case):
    """Same exact problem: an all-excluded prior cannot contain a valid witness."""
    epsilon, datum, offset = case
    witness = copy.deepcopy(SEEDS['witness_ode_boundary'])
    paving = copy.deepcopy(SEEDS['paving_ode_boundary'])
    for c in (witness, paving):
        c['problem']['epsilon'] = str(epsilon)
        c['problem']['measurements'][0][2] = str(datum)
    assert witness['problem'] == paving['problem']
    wr = check_certificate(witness)
    pr = check_certificate(paving)
    assert not (wr.verdict is Verdict.VALID and pr.verdict is Verdict.VALID)
    assert (pr.verdict is Verdict.VALID) == (offset > 0)


@pytest.mark.parametrize('name', ['pair_boundary', 'pair2_boundary', 'pair_heat_boundary',
                                 'pair_ode_boundary'])
def test_exact_gap_equality_and_one_rational_unit_above(name):
    """Pair distance equals 1; equality passes, overclaiming by 1/1000 fails."""
    c = copy.deepcopy(SEEDS[name])
    assert check_certificate(c).verdict is Verdict.VALID
    c['claim']['gap'] = '1001/1000'
    assert check_certificate(c).verdict is Verdict.INVALID

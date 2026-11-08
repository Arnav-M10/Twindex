"""Fresh-process evidence replay must reject mismatched study problems."""
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

from studies.oriented_sweep import phase_cases, replay
from twindex.certificate import (
    dump_certificate,
    load_certificate,
    make_pair_certificate,
    make_paving_certificate,
)
from twindex.model import Model, Problem
from twindex.poly import Poly


def test_final_phase_priorities_preserve_problems_and_skip_full_width():
    paths = list(phase_cases(final=True))
    assert [p.stem for p in paths[:3]] == [
        'd2_m5_eps1000000', 'd2_m3_eps1000000', 'd1_m3_eps100000',
    ]
    assert len(paths) == len(set(paths)) == 15
    root = Path(__file__).resolve().parents[1] / 'studies/results/phase'
    for path in paths:
        pair = load_certificate(path)
        stem = path.stem.removesuffix('_pair')
        original = load_certificate(root / f'{stem}_pair.json')
        assert pair.problem == original.problem
        assert pair.gap >= original.gap
        lo, hi = pair.problem.box[pair.problem.target]
        assert pair.gap < hi - lo


def test_fresh_replay_checks_pair_and_problem_identity(tmp_path):
    # q=0 has the exact solution x(1-x)/2; epsilon=1 makes the pair compatible.
    problem = Problem((Fraction(1, 2),), (Fraction(0),), Fraction(1),
                      ((Fraction(0), Fraction(0)),), model=Model(degree=0))
    p = Poly([0, '1/2', '-1/2'])
    pair = make_pair_certificate(problem, ((0,), p), ((0,), p), 0)
    paving = make_paving_certificate(problem, [], {'status': 'unresolved'}, 0)
    pair_path, paving_path = tmp_path / 'pair.json', tmp_path / 'paving.json'
    dump_certificate(pair, pair_path)
    dump_certificate(paving, paving_path)
    report = replay(paving_path, pair_path, 2)
    assert report['lower'] == report['upper'] == '0'
    assert report['leaves']['unresolved'] == 1
    pair['problem']['data'] = ['1/100']
    dump_certificate(pair, pair_path)
    with pytest.raises(subprocess.CalledProcessError):
        replay(paving_path, pair_path, 2)
    pair['problem']['data'] = ['0']
    pair['witnesses'][0]['theta'] = ['1']  # same problem, invalid witness
    dump_certificate(pair, pair_path)
    with pytest.raises(subprocess.CalledProcessError):
        replay(paving_path, pair_path, 2)


@pytest.mark.parametrize('leaves,outside,unresolved', [(32, 28, 4), (64, 56, 8)])
def test_saved_oriented_ci_sample_replays_in_fresh_process(leaves, outside, unresolved):
    directory = Path(__file__).resolve().parents[1] / 'examples/study/oriented'
    report = replay(directory / f'degree2_eps100000_pair_oriented_{leaves}.json',
                    directory / 'degree2_eps100000_pair.json', 4)
    assert report['oriented'] is True
    assert Fraction(report['lower']) > 26
    if leaves == 32:
        # At this budget orientation alone does not improve the prior bound.
        assert report['upper'] == '1000'
    else:
        assert 591 < Fraction(report['upper']) < 592
    assert report['leaves'] == {'inside': 0, 'outside': outside, 'unresolved': unresolved}

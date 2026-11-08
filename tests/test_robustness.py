"""Check study coverage and independently replay CI-sized robustness evidence."""
import csv
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]


def test_robustness_grid_and_ci_evidence():
    with (ROOT / 'studies/results/robustness/summary.csv').open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    names = {'alternating', 'reversed', 'random', 'centre', 'boundary', 'uniform9',
             'degree1', 'degree2'}
    assert {(r['case'], Fraction(r['epsilon'])) for r in rows} == {
        (name, Fraction(1, e)) for name in names for e in (10000, 100000)
    }
    replayed = set()
    pavings = 0
    for row in rows:
        assert 0 <= Fraction(row['lower']) <= Fraction(row['upper']) <= 1000
        assert sum(int(row[k]) for k in ('inside', 'outside', 'unresolved')) <= int(
            row['max_leaves'])
        sample = ROOT / 'examples/study/robustness' / row['pair']
        if not sample.exists():
            continue
        replayed.add(row['case'])
        pair = load_certificate(sample)
        assert pair.problem.box == ((Fraction(0), Fraction(1000)),) * (int(row['degree']) + 1)
        assert pair.problem.epsilon == Fraction(row['epsilon'])
        assert len(pair.problem.sensors) == int(row['sensors'])
        assert pair.gap == Fraction(row['lower'])
        assert check_certificate(pair, int(row['depth'])).verdict is Verdict.VALID
        paving_path = sample.with_name(row['paving'])
        if paving_path.exists():
            pavings += 1
            paving = load_certificate(paving_path)
            assert paving.problem == pair.problem
            report = check_certificate(paving, 4)
            assert report.verdict is Verdict.VALID
            assert Fraction(report.details['certified_upper']) == Fraction(row['upper'])
            assert Fraction(report.details['certified_lower']) == Fraction(222375, 4096)
    assert pavings == 1
    assert replayed == {'alternating', 'centre', 'degree1', 'degree2'}


def test_intermediate_degrees_ci_full_prior_bounds():
    with (ROOT / 'studies/results/robustness/budget128/summary.csv').open(
            encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 4
    for row in rows:
        if row['epsilon'] != '1/10000':
            continue
        directory = ROOT / 'examples/study/robustness/budget128'
        pair = load_certificate(directory / row['pair'])
        paving = load_certificate(directory / row['paving'])
        assert pair.problem == paving.problem
        assert pair.problem.model.degree == int(row['degree'])
        assert pair.problem.box == ((Fraction(0), Fraction(1000)),) * (int(row['degree']) + 1)
        assert check_certificate(pair, 4).verdict is Verdict.VALID
        report = check_certificate(paving, 4)
        assert report.verdict is Verdict.VALID
        assert pair.gap == Fraction(row['lower'])
        assert Fraction(report.details['certified_upper']) == Fraction(row['upper']) < 1000

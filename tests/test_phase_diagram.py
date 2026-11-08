"""Replay selected degree/noise phase-diagram cells from the full prior."""
import csv
import shutil
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]


def test_figure_uses_exact_checkpointed_claims_and_full_problem(tmp_path):
    from studies.phase_figure import certified_bounds

    folder = tmp_path / 'studies/results/phase'
    folder.mkdir(parents=True)
    stem = 'd0_m17_eps1000000'
    for kind in ('pair', 'paving'):
        shutil.copy(ROOT / f'examples/study/phase/{stem}_{kind}.json', folder)
    row = dict(pair=f'{stem}_pair.json', paving=f'{stem}_paving.json',
               lower='999.9', upper='0.00000001')  # deliberately misleading CSV bounds
    with (folder / 'summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    pair = load_certificate(folder / row['pair'])
    paving = load_certificate(folder / row['paving'])
    expected = [[max(pair.gap, paving.paving.lower or 0), paving.paving.upper]]
    assert certified_bounds(tmp_path, [row]) == expected

    # Even a truncated JSON from an interrupted run is ignored without a row.
    (folder / 'orphan.json').write_text('{')
    # Same degree/sensor count/noise, different data: never borrow its bounds.
    import json
    foreign = json.loads((folder / row['paving']).read_text())
    foreign['problem']['data'][0] = '0'
    foreign['claim']['upper'] = '0'
    (folder / 'foreign.json').write_text(json.dumps(foreign))
    with (folder / 'summary.csv').open('a', newline='') as stream:
        csv.DictWriter(stream, fieldnames=list(row)).writerow(
            dict(row, paving='foreign.json'))
    assert certified_bounds(tmp_path, [row]) == expected


def test_phase_diagram_grid_and_selected_certificates():
    with (ROOT / 'studies/results/phase/summary.csv').open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 80
    assert {(int(r['degree']), int(r['sensors']), Fraction(r['epsilon'])) for r in rows} == {
        (d, m, Fraction(1, e)) for d in range(4) for m in (3, 5, 9, 17)
        for e in (100, 1000, 10000, 100000, 1000000)
    }
    for row in rows:
        assert 0 < Fraction(row['lower']) <= Fraction(row['upper']) <= 1000
        assert 1 <= int(row['certified_starts']) <= int(row['attempts']) == 3
        if row['degree'] != '0':
            assert row['upper_source'] == 'prior'
            assert row['upper'] == '1000'
        if (row['degree'], row['sensors'], row['epsilon']) not in {
            ('0', '17', '1/100'), ('0', '17', '1/1000000'),
            ('3', '17', '1/100'), ('3', '17', '1/1000000'),
        }:
            continue
        for kind in ('pair', 'paving'):
            if not row[kind]:
                continue
            cert = load_certificate(ROOT / 'examples/study/phase' / row[kind])
            problem = cert.problem
            assert problem.model.degree == int(row['degree'])
            assert problem.box == ((Fraction(0), Fraction(1000)),) * problem.model.num_params
            assert problem.target == 0
            assert len(problem.sensors) == int(row['sensors'])
            assert problem.epsilon == Fraction(row['epsilon'])
            report = check_certificate(cert, int(row['depth']))
            assert report.verdict is Verdict.VALID
            if kind == 'pair':
                assert cert.gap == Fraction(row['lower'])
                for witness in report.details['witnesses']:
                    assert Fraction(witness['details']['rho']) / 8 <= problem.epsilon / 10
            else:
                assert Fraction(report.details['certified_upper']) == Fraction(row['upper'])
                assert report.details['leaves'] == {
                    key: int(row[key]) for key in ('inside', 'outside', 'unresolved')
                }
                assert Fraction(row['upper']) < 1000

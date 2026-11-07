"""Execute tutorial code and independently replay committed study evidence."""
import csv
import re
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]


def test_tutorial_python_blocks(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    text = (ROOT / "docs/tutorial.md").read_text(encoding="utf-8")
    blocks = re.findall(r"^```python\n(.*?)^```", text, re.M | re.S)
    assert len(blocks) == 3
    namespace = {"__name__": "__tutorial__"}
    for block in blocks:
        exec(compile(block, "docs/tutorial.md", "exec"), namespace)


def test_study_corners_cover_full_prior_and_match_table():
    with (ROOT / "studies/results/summary.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 16
    assert {(int(r["sensors"]), Fraction(r["epsilon"])) for r in rows} == {
        (m, Fraction(1, d)) for m in (3, 5, 9, 17) for d in (100, 1000, 10000, 100000)
    }
    for row in rows:
        assert 0 < Fraction(row["lower"]) <= Fraction(row["upper"]) <= 1000
        if row["sensors"] not in ("3", "17") or row["epsilon"] not in ("1/100", "1/100000"):
            continue
        for kind in ("pair", "paving"):
            cert = load_certificate(ROOT / "examples/study" / row[kind])
            assert cert.problem.box == ((Fraction(0), Fraction(1000)),) * 4
            assert len(cert.problem.sensors) == int(row["sensors"])
            assert cert.problem.epsilon == Fraction(row["epsilon"])
            report = check_certificate(cert, depth=int(row["depth"]))
            assert report.verdict is Verdict.VALID
            if kind == "pair":
                assert cert.gap == Fraction(row["lower"])
            else:
                assert report.details["leaves"] == {
                    key: int(row[key]) for key in ("inside", "outside", "unresolved")
                }
                assert sum(report.details["leaves"].values()) <= int(row["max_leaves"])
                assert Fraction(report.details["certified_upper"]) == Fraction(row["upper"])


def test_local_paving_is_explicitly_a_smaller_prior():
    cert = load_certificate(ROOT / "examples/study/m17_eps100000_local_paving.json")
    report = check_certificate(cert, depth=4)
    assert report.verdict is Verdict.VALID
    assert cert.problem.box == ((Fraction(49999, 100), Fraction(50001, 100)),) * 4
    assert cert.paving.lower == cert.paving.upper == Fraction(1, 50)
    assert report.details["leaves"] == {"inside": 1, "outside": 0, "unresolved": 0}


def test_interior_target_sweeps_replay_all_evidence():
    for target in (1, 2):
        directory = ROOT / f'studies/results/target{target}'
        with (directory / 'summary.csv').open(encoding='utf-8') as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 16
        assert {(int(r['sensors']), Fraction(r['epsilon'])) for r in rows} == {
            (m, Fraction(1, d)) for m in (3, 5, 9, 17) for d in (100, 1000, 10000, 100000)
        }
        for row in rows:
            assert int(row['target']) == target
            assert 0 < Fraction(row['lower']) <= Fraction(row['upper']) <= 1000
            for kind in ('pair', 'paving'):
                cert = load_certificate(directory / row[kind])
                assert cert.problem.target == target
                assert cert.problem.box == ((Fraction(0), Fraction(1000)),) * 4
                assert cert.problem.sensors == tuple(
                    Fraction(i, int(row['sensors']) + 1)
                    for i in range(1, int(row['sensors']) + 1))
                assert cert.problem.epsilon == Fraction(row['epsilon'])
                report = check_certificate(cert, int(row['depth']))
                assert report.verdict is Verdict.VALID
                if kind == 'pair':
                    assert cert.gap == Fraction(row['lower'])
                    for witness in report.details['witnesses']:
                        rho = Fraction(witness['details']['rho'])
                        assert rho / 8 <= cert.problem.epsilon / 10
                else:
                    assert Fraction(report.details['certified_upper']) == Fraction(row['upper'])
                    assert report.details['leaves'] == {
                        key: int(row[key]) for key in ('inside', 'outside', 'unresolved')
                    }
                    assert sum(report.details['leaves'].values()) <= int(row['max_leaves'])

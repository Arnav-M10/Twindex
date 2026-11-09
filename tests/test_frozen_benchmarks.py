"""Frozen input integrity and censored/error run bookkeeping."""
import hashlib
import json
from pathlib import Path

from benchmarks.run import CORPUS, run


def test_snapshot_hashes_cover_required_families():
    manifest = json.loads((CORPUS/'manifest.json').read_text())
    assert {c['name'] for c in manifest['cases']} >= {'linear', 'decay', 'mm', 'pk2', 'sir', 'pde'}
    for case in manifest['cases']:
        data = (CORPUS/case['file']).read_bytes()
        assert hashlib.sha256(data).hexdigest() == case['sha256']
        # These are full exact certificate snapshots, including the complete problem.
        assert 'problem' in json.loads(data)


def test_runner_retains_negative_verdicts_and_timeout(tmp_path):
    path = tmp_path/'results.json'
    results = run(path, mode='replay', timeout=10, cases=['invalid', 'inconclusive'])
    assert [r['status'] for r in results['results']] == ['INVALID', 'INCONCLUSIVE']
    assert results['environment']['python']
    assert all(r['certificate_bytes'] > 0 for r in results['results'])
    timed = run(path, timeout=0.000001, cases=['linear'])['results'][0]
    assert timed['status'] == 'TIMEOUT' and timed['upper'] is None
    assert json.loads(Path(path).read_text())['results'][0] == timed


def test_worker_failure_is_retained(tmp_path, monkeypatch):
    import subprocess

    import benchmarks.run as runner

    monkeypatch.setattr(runner.subprocess, 'run', lambda *a, **kw:
                        subprocess.CompletedProcess(a, 1, '', 'deliberate worker failure'))
    row = run(tmp_path/'error.json', cases=['linear'])['results'][0]
    assert row['status'] == 'ERROR' and row['error'] == 'deliberate worker failure'
    assert row['upper'] is None


def test_every_frozen_snapshot_replays_its_declared_verdict():
    from twindex.certificate import read_certificate_json
    from twindex.checker import check_certificate

    for case in json.loads((CORPUS/'manifest.json').read_text())['cases']:
        report = check_certificate(read_certificate_json(CORPUS/case['file']))
        assert report.verdict.value == case['expected_replay'], case['name']

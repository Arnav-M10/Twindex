"""Isolated frozen replay/search runs; failures and timeouts remain in the result table."""
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
CORPUS = ROOT/'benchmarks'/'frozen'


def worker(case, mode, leaves, policy):
    from twindex.certificate import parse_certificate
    from twindex.checker import check_certificate
    from twindex.ode import parse_certificate_ode
    from twindex.rational import format_rational
    from twindex.telemetry import peak_rss_bytes

    entry = next(c for c in json.loads((CORPUS/'manifest.json').read_text())['cases']
                 if c['name'] == case)
    data = (CORPUS/entry['file']).read_bytes()
    if hashlib.sha256(data).hexdigest() != entry['sha256']:
        raise ValueError('frozen snapshot hash mismatch')
    cert = json.loads(data)
    started = perf_counter()
    replay = check_certificate(cert)
    row = dict(case=case, mode=mode, policy=policy, status=replay.verdict.value,
               expected_replay=entry['expected_replay'],
               baseline_replay_seconds=perf_counter()-started,
               baseline_replay_verdict=replay.verdict.value,
               baseline_matches_expected=replay.verdict.value == entry['expected_replay'],
               snapshot_sha256=entry['sha256'], lower=None, upper=None,
               certificate_bytes=len(data), reasons=list(replay.reasons))
    if replay.verdict.value == 'VALID' and cert['kind'].startswith('pair'):
        row['lower'] = cert['claim']['gap']
    if mode == 'search' and entry['search']:
        started = perf_counter()
        if cert['kind'].endswith('_ode'):
            from twindex.search_ode_bounds import sivia_ode
            _, problem, _, _ = parse_certificate_ode(cert)
            telemetry = {}
            options = {} if policy == 'widest' else {'branching_policy': policy}
            result, report = sivia_ode(problem, max_leaves=leaves, telemetry=telemetry,
                                       **options)
            row['telemetry'] = telemetry
        else:
            from twindex.search import sivia
            problem = parse_certificate(cert).problem
            result = sivia(problem, max_leaves=leaves, branching_policy=policy)
            report = check_certificate(result)
        row.update(status=report.verdict.value,
                   upper=report.details.get('upper', report.details.get('certified_upper')),
                   generation_and_replay_seconds=perf_counter()-started,
                   certificate_bytes=len(json.dumps(result).encode()), reasons=list(report.reasons))
        if row['upper'] is not None and row['lower'] is not None:
            from fractions import Fraction
            row['gap_U_minus_L'] = format_rational(Fraction(row['upper'])-Fraction(row['lower']))
    row['peak_rss_bytes'] = peak_rss_bytes()
    row['rss_scope'] = 'worker_process_lifetime_high_water'
    return row


def run(output, *, mode='search', leaves=8, timeout=30, policies=('widest',), cases=None):
    manifest = json.loads((CORPUS/'manifest.json').read_text())
    selected = [c for c in manifest['cases'] if cases is None or c['name'] in cases]
    if not selected:
        raise ValueError('no selected cases')
    source_hash = hashlib.sha256()
    for path in sorted((ROOT/'twindex').glob('*.py')) + [Path(__file__).resolve()]:
        source_hash.update(str(path.relative_to(ROOT)).encode())
        source_hash.update(path.read_bytes())
    results = dict(schema_version=1, implementation_sha256=source_hash.hexdigest(),
                   corpus_source_commit=manifest['source_commit'],
                   environment=dict(python=sys.version, platform=platform.platform(),
                                    machine=platform.machine(), processor=platform.processor(),
                                    cpu_count=os.cpu_count()),
                   budget=dict(max_leaves=leaves, timeout_seconds=timeout), results=[])
    for entry in selected:
        for policy in policies:
            start = perf_counter()
            row = dict(case=entry['name'], mode=mode, policy=policy,
                       lower=None, upper=None, certificate_bytes=None, peak_rss_bytes=None)
            with tempfile.TemporaryDirectory() as temporary:
                destination = Path(temporary)/'row.json'
                command = [sys.executable, str(Path(__file__).resolve()), '--worker',
                           entry['name'], '--mode', mode, '--leaves', str(leaves),
                           '--policies', policy, '--output', str(destination)]
                try:
                    child = subprocess.run(command, cwd=ROOT, capture_output=True, text=True,
                                           timeout=timeout,
                                           env={**os.environ, 'PYTHONPATH': str(ROOT)})
                    if child.returncode != 0:
                        row.update(status='ERROR', error=child.stderr[-4000:])
                    else:
                        row.update(json.loads(destination.read_text()))
                except subprocess.TimeoutExpired:
                    row.update(status='TIMEOUT', error='worker killed at wall-clock limit')
            row['worker_wall_seconds'] = perf_counter()-start
            results['results'].append(row)
            Path(output).parent.mkdir(parents=True, exist_ok=True)
            Path(output).write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True)
    parser.add_argument('--mode', choices=['search', 'replay'], default='search')
    parser.add_argument('--leaves', type=int, default=8)
    parser.add_argument('--timeout', type=float, default=30)
    parser.add_argument('--policies', nargs='+', default=['widest'])
    parser.add_argument('--cases', nargs='+')
    parser.add_argument('--worker', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        Path(args.output).write_text(json.dumps(worker(args.worker, args.mode, args.leaves,
                                                       args.policies[0]), allow_nan=False)+'\n')
    else:
        if args.leaves < 1 or args.timeout <= 0:
            parser.error('leaves and timeout must be positive')
        run(args.output, mode=args.mode, leaves=args.leaves, timeout=args.timeout,
            policies=args.policies, cases=args.cases)

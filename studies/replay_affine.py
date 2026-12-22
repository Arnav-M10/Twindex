"""Replay the pavings with parameter-affine candidates in both checkers, one process each.

Run: PYTHONPATH=. python studies/replay_affine.py
Writes studies/results/affine_pavings.json.
"""
import gzip
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

RUNS = Path(__file__).resolve().parent / 'results/real_data_runs'
FILES = ['flu_sir/b20', 'flu_sir/b40', 'theophylline/paving_affine_b0.4']


def replay(job):
    name, which = job
    raw = json.loads(gzip.decompress((RUNS / f'{name}.json.gz').read_bytes()))
    row = {'file': name, 'checker': which, 'leaves': len(raw['candidates']),
           'kib': (RUNS / f'{name}.json.gz').stat().st_size // 1024}
    if which == 'main':
        from twindex.checker import check_certificate
        start = time.time()
        rep = check_certificate(raw)
        hull = rep.details.get('hull')
        return {**row, 'verdict': rep.verdict.value, 'empty': rep.details.get('empty'),
                'hull': [str(v) for v in hull] if hull else None,
                'seconds': round(time.time() - start, 1)}
    from twindex_ref import check_certificate
    for cells in (4, 8, 16, 32):
        start = time.time()
        verdict = check_certificate(raw, cells)['verdict']
        if verdict != 'INCONCLUSIVE':
            break
    return {**row, 'verdict': verdict, 'cells': cells, 'seconds': round(time.time() - start, 1)}


if __name__ == '__main__':
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(replay, [(f, w) for f in FILES for w in ('main', 'second')]))
    out = RUNS.parent / 'affine_pavings.json'
    out.write_text(json.dumps(rows, indent=1) + '\n')
    print(out.read_text())

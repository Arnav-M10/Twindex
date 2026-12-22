"""Time per box of the largest pavings: random boxes, each checked alone by both checkers.

Run: PYTHONPATH=.:studies python studies/cost_large.py workers boxes name=file[,file...] ...
Writes studies/results/cost_large.json; the totals are the mean time times the box count.
"""
import gzip
import json
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from paving_parts import walk

OUT = Path(__file__).resolve().parent / 'results' / 'cost_large.json'


def measure(cert):
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    start = time.perf_counter()
    main = check_certificate(cert).verdict.value
    first = time.perf_counter() - start
    for cells in (2, 8, 32):
        start = time.perf_counter()
        second = ref_check(cert, cells)['verdict']
        last = time.perf_counter() - start
        if second == main:
            break
    return main, first, second, last, cells


def main():
    rows = {}
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        for spec in sys.argv[3:]:
            name, files = spec.split('=')
            rng, jobs, count, kib = random.Random(1), [], 0, 0
            for file in files.split(','):
                raw = Path(file).read_bytes()
                kib += len(raw) / 1024
                cert = json.loads(gzip.decompress(raw))
                box = tuple(tuple(Fraction(v) for v in ab) for ab in cert['problem']['box'])
                for _, node, cell in walk(cert['paving'], box):
                    if node['status'] != 'outside':
                        continue
                    count += 1
                    # Reservoir sampling: every box of the whole paving is equally likely.
                    slot = len(jobs) if len(jobs) < int(sys.argv[2]) else rng.randrange(count)
                    if slot < int(sys.argv[2]):
                        job = {'format': 'twindex-certificate', 'version': 2, 'kind': 'box_ode',
                               'problem': cert['problem'],
                               'box': [[str(v) for v in ab] for ab in cell],
                               'candidate': cert['candidates'][node['candidate']],
                               'claim': {'status': 'outside'}}
                        jobs[slot:slot + 1] = [job]
                del cert
            runs = list(pool.map(measure, jobs))
            assert all(r[0] == r[2] == 'VALID' for r in runs)
            mean = [sum(r[i] for r in runs) / len(runs) for i in (1, 3)]
            rows[name] = {'boxes': count, 'mib': round(kib / 1024, 1), 'sampled': len(runs),
                          'main_seconds_per_box': round(mean[0], 2),
                          'second_seconds_per_box': round(mean[1], 2),
                          'main_hours': round(mean[0] * count / 3600, 2),
                          'second_hours': round(mean[1] * count / 3600, 2),
                          'max_cells': max(r[4] for r in runs)}
            print(name, rows[name], flush=True)
    OUT.write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()

"""Replay the weighted-versus-single-datum separation on the 1978 school data.

Stage-in-bed model, prior beta in [1, 6], gamma in [0.2, 3], delta in [0.1, 2], common
tolerance 23.8646579 pupils on all 13 days.

1. full-fine.json.gz: a paving with 9,033 leaves, each excluded by a weighted sum of days,
   proves that no parameter fits.
2. full-fine-chain.json.gz: 13,600 points, monotone in each coordinate, such that on the
   hull of every two consecutive points each day is fitted somewhere. A box containing two
   chain points contains such a hull, so no single day can exclude it: every cover of the
   prior by axis-parallel boxes that are each excluded by one day has at least 13,600 boxes.

The checks are model-specific programs, not part of the Twindex checkers. Each claim is
tested by two separately written programs (main_*.py and second_*.py), in exact integer
and rational arithmetic. PROOF.md sections 9 to 11 justify them.

Run: PYTHONPATH=. python studies/school_separation/replay.py [--quick]
(--quick checks the small exterior tree and the first 200 chain points only.)
"""
import gzip
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'results' / 'school_separation'
sys.path.insert(0, str(HERE))


def load(name):
    return json.loads(gzip.decompress((DATA / name).read_bytes()))


def run(job):
    """Return (label, program, summary or None when the certificate is rejected)."""
    label, program, obj = job
    import main_chain
    import main_tree
    import second_chain
    import second_tree
    check = {'main_tree': main_tree.check, 'second_tree': second_tree.verify,
             'main_chain': main_chain.verify, 'second_chain': second_chain.verify}[program]
    start = time.perf_counter()
    try:
        out = check(obj)
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError):
        out = None
    return label, program, out, time.perf_counter() - start


def jobs(quick):
    tree = load('local-exterior.json.gz' if quick else 'full-fine.json.gz')
    chain = load('full-fine-chain.json.gz')
    if quick:
        chain['points'] = chain['points'][:200]
    return [('tree', 'main_tree', tree), ('tree', 'second_tree', tree),
            ('chain', 'main_chain', chain), ('chain', 'second_chain', chain)]


def main():
    quick = '--quick' in sys.argv
    ok = True
    with ProcessPoolExecutor(4) as pool:
        for label, program, out, seconds in pool.map(run, jobs(quick)):
            ok &= out is not None
            print(f'{label:6s} {program:13s} {"VALID" if out else "REJECTED":9s} '
                  f'{seconds:6.0f} s  {out or ""}', flush=True)
    if not quick and ok:
        print('weighted paving: 9,033 leaves; every single-datum axis-parallel cover: '
              'at least 13,600 boxes')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(main())

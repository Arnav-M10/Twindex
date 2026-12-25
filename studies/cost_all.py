"""Time to check every certificate in the paper's cost table with both exact checkers.

One process per certificate, a few certificates at a time on an otherwise idle machine.
The second checker is tried on finer grids until it accepts; the time is that of the
accepting run.

Run: PYTHONPATH=.:studies python studies/cost_all.py workers [text ...]
Only certificates whose path contains one of the texts are timed; other rows are kept.
Writes studies/results/cost_all.json and prints the largest value for each group.
"""
import gzip
import json
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / 'results'
RUNS = RESULTS / 'real_data_runs'
FILES = (
    'bod/certificate.json', 'bod_eps32/certificate.json', 'bod_eps32/paving_tight.json.gz',
    *(f'{law}/animal_{k}/{name}' for law in ('gompertz', 'logistic') for k in range(1, 21)
      for name in ('pair/certificate.json', 'certificate.json', 'paving.json.gz')),
    'flu_sir/b25/pair/certificate.json', 'flu_sir/b40/pair/certificate.json',
    'flu_models/sir_b20_order2.json.gz', 'flu_models/sir_b40_order2.json.gz',
    'flu_models/sat_b20_order2.json.gz',
    'theophylline/certificate.json', 'theophylline_b04/pair/certificate.json',
    'theophylline/paving_b1_order2.json.gz', 'theophylline/paving_b0.4_order2.json.gz',
    'lynx_hare_1900_1910/certificate.json', 'lynx_hare_1900_1920/pair_envelope.json',
    'hiv_perelson/c/certificate_inward.json', 'hiv_perelson/delta/certificate_inward.json',
    'hiv_perelson/paving_tight.json.gz',
    'covid_california/certificate.json', 'covid_new_york/certificate.json',
    'carotenoid_bruno/certificate.json', 'sphingolipid_armistead_state/certificate.json',
    *(f'biomd3/{k}/pair_envelope.json' for k in ('Kc', 'VM1', 'VM3')),
    *(f'../ranges/sir_{name}{d}_{kind}.json.gz' for name in ('beta', 'gamma') for d in (3, 6)
      for kind in ('nothing-outside', 'both-fit')),
    *(f'../best_fit/sir_{d}_{kind}.json.gz' for d in (3, 5) for kind in ('paving', 'witness')),
)


def measure(name):
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    raw = (RUNS / name).read_bytes()
    text = gzip.decompress(raw) if name.endswith('.gz') else raw
    start = time.perf_counter()
    main = check_certificate(json.loads(text)).verdict.value
    row = {'file': name, 'kib': round(len(raw) / 1024, 1), 'main': main,
           'main_seconds': round(time.perf_counter() - start, 3)}
    for cells in (2, 8, 32) if any(k in name for k in ('paving', 'order', 'outside')) else (16, 64):
        start = time.perf_counter()
        row.update(second=ref_check(json.loads(text), cells)['verdict'], cells=cells,
                   second_seconds=round(time.perf_counter() - start, 3))
        if row['second'] == main:
            break
    cert = json.loads(text)
    witnesses = cert.get('witnesses') or []
    row.update(measurements=len(cert['problem']['measurements']),
               leaves=len(cert.get('candidates', [])),
               segments=[len(w['pieces']) for w in witnesses],
               degree=max((len(c) - 1 for w in witnesses for s in w['pieces'] for c in s),
                          default=None))
    return row


def main():
    only = sys.argv[2:]
    out = RESULTS / 'cost_all.json'
    names = [f for f in FILES if (RUNS / f).exists()
             and (not only or any(text in f for text in only))]
    old = json.loads(out.read_text())['rows'] if only and out.exists() else []
    rows = [r for r in old if r['file'] in FILES and r['file'] not in names]
    with ProcessPoolExecutor(int(sys.argv[1]), max_tasks_per_child=1) as pool:
        for row in pool.map(measure, names):
            print(row, flush=True)
            rows.append(row)
    rows.sort(key=lambda r: FILES.index(r['file']))
    out.write_text(json.dumps({'machine': platform.machine(), 'python': platform.python_version(),
                               'rows': rows}, indent=1) + '\n')
    for law in ('gompertz', 'logistic'):
        for kind in ('certificate', 'paving'):
            group = [r for r in rows if r['file'].startswith(law) and kind in r['file']]
            if group:
                print(law, kind, len(group),
                      {k: max(r[k] for r in group) for k in
                       ('kib', 'main_seconds', 'second_seconds', 'cells', 'leaves')})


if __name__ == '__main__':
    main()

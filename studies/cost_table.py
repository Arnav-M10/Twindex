"""Computational cost of every certificate in the paper's results table.

For each certificate: model size, candidate size, file size, and wall-clock
replay time under the main checker and the reference checker (16 subdivision
cells, then 64 if the reference is not VALID at 16), on the machine it runs on.

Run: PYTHONPATH=. python studies/cost_table.py
Writes studies/results/cost_table.json.
"""
import gzip
import json
import platform
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs'
CASES = [
    ('BOD, b = 4.6', 'bod/certificate.json'),
    ('BOD, b = 3.2', 'bod_eps32/certificate.json'),
    ('BOD, b = 3.2 (paving)', 'bod_eps32/paving.json.gz'),
    ('BOD, b = 3.2 (tight paving)', 'bod_eps32/paving_tight.json.gz'),
    ('HIV-1, 0.2 log10 (paving)', 'hiv_perelson/paving_tight.json.gz'),
    ('Theophylline', 'theophylline/certificate.json'),
    ('Lynx-hare 1900-1910', 'lynx_hare_1900_1910/certificate.json'),
    ('Lynx-hare 1900-1920', 'lynx_hare_1900_1920/certificate.json'),
    ('HIV-1, c', 'hiv_perelson/c/certificate_inward.json'),
    ('HIV-1, delta', 'hiv_perelson/delta/certificate_inward.json'),
    ('COVID-19 CA', 'covid_california/certificate.json'),
    ('COVID-19 NY', 'covid_new_york/certificate.json'),
    ('Carotenoids', 'carotenoid_bruno/certificate.json'),
    ('Sphingolipids', 'sphingolipid_armistead_2sigma/certificate.json'),
]


def read(path):
    raw = path.read_bytes()
    return raw, (gzip.decompress(raw) if path.suffix == '.gz' else raw)


def shape(obj):
    prob = obj['problem']
    model = prob['model']
    out = {'kind': obj['kind'], 'states': len(model['states']), 'params': len(model['params']),
           'measurements': len(prob['measurements'])}
    ws = obj.get('witnesses') or []
    if ws:
        out['segments'] = [len(w['pieces']) for w in ws]
        out['candidate_states'] = len(ws[0]['pieces'][0])
        out['max_degree'] = max(len(c) - 1 for w in ws for piece in w['pieces'] for c in piece)
    if obj['kind'] == 'paving_ode':
        out['leaves'] = len(obj['leaves']) if 'leaves' in obj else None
    return out


def timed(fn):
    t0 = time.perf_counter()
    result = fn()
    return result, time.perf_counter() - t0


def main():
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    from twindex_ref import load as ref_load

    rows = []
    for label, rel in CASES:
        path = RUNS / rel
        raw, text = read(path)
        obj = json.loads(text)
        main_report, t_main = timed(lambda text=text: check_certificate(json.loads(text)))
        cells = 16
        ref, t_ref = timed(lambda raw=raw, cells=cells: ref_check(ref_load(raw), cells))
        if ref['verdict'] != 'VALID':
            cells = 64
            ref, t_ref = timed(lambda raw=raw, cells=cells: ref_check(ref_load(raw), cells))
        ref_verdict = ref['verdict']
        row = {'case': label, 'file': rel, 'bytes': len(raw), 'json_bytes': len(text),
               **shape(obj), 'main_verdict': main_report.verdict.name,
               'main_seconds': round(t_main, 2), 'reference_verdict': ref_verdict,
               'reference_cells': cells, 'reference_seconds': round(t_ref, 2)}
        print(row, flush=True)
        rows.append(row)
    out = {'machine': f'{platform.machine()} {platform.processor()} {platform.mac_ver()[0]}',
           'python': platform.python_version(), 'rows': rows}
    (ROOT / 'studies/results/cost_table.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()

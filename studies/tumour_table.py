"""Replay all tumour-growth certificates with both checkers and write the paper's summary.

Run: PYTHONPATH=.:studies python studies/tumour_table.py gompertz|logistic [animal]
Writes studies/results/<model>.json (all animals) or prints one row.
"""
import gzip
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import gompertz
import numpy as np
from scipy.optimize import minimize


def misfit(model, rows, p, q):
    if model == 'gompertz':
        return gompertz.misfit(rows, p, q)
    q = min(q, .004)
    return max(abs(1 / (q + (1 - q) * np.exp(-p * float(t))) - float(v)) / float(b)
               for (t, v), b in zip(rows, gompertz.bounds(rows), strict=True))


def least_misfit(model, data):
    return float(min(minimize(lambda p: misfit(model, data, *np.exp(p)), np.log([a, c]),
                         method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-10,
                                                        'maxiter': 4000}).fun
                for a in (.4, .6, .8, 1.2)
                for c in ((.03, .06, .1, .18) if model == 'gompertz'
                          else (3e-4, 6e-4, 1e-3, 2e-3))))


def row(model, k):
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    data, folder = gompertz.animals()[k], gompertz.OUT.parent / model / f'animal_{k}'
    cert = json.loads((folder / 'pair/certificate.json').read_text())
    start = time.time()
    first = check_certificate(cert).verdict.value
    main_s = time.time() - start
    for cells in (4, 16, 64, 256):
        start = time.time()
        second = ref_check(cert, cells)['verdict']
        second_s = time.time() - start
        if second != 'INCONCLUSIVE':
            break
    pav = json.loads(gzip.decompress((folder / 'paving.json.gz').read_bytes()))
    start = time.time()
    rep = check_certificate(pav)
    pav_s = time.time() - start
    for pcells in (2, 4, 16):
        start = time.time()
        pav2 = ref_check(pav, pcells)['verdict']
        pav2_s = time.time() - start
        if pav2 != 'INCONCLUSIVE':
            break
    return {'animal': k, 'n': len(data), 'pair_kind': cert['kind'], 'pair_main': first,
            'pair_second': second, 'pair_cells': cells, 'pair_seconds': round(main_s, 3),
            'pair_second_seconds': round(second_s, 2), 'paving_second_seconds': round(pav2_s, 2),
            'twins': [w['theta'] for w in cert['witnesses']],
            'paving_main': rep.verdict.value, 'paving_second': pav2, 'paving_cells': pcells,
            'paving_seconds': round(pav_s, 2), 'empty': rep.details['empty'],
            'hull': rep.details['hull'], 'leaves': rep.details['outside_leaves']
            + rep.details['unresolved_leaves'], 'min_misfit': round(least_misfit(model, data), 5)}


def main():
    model = sys.argv[1]
    if len(sys.argv) > 2:
        print(json.dumps(row(model, int(sys.argv[2]))))
        return
    with ThreadPoolExecutor(5) as pool:
        rows = list(pool.map(lambda k: json.loads(subprocess.run(
            [sys.executable, __file__, model, str(k)], capture_output=True, text=True,
            check=True).stdout), gompertz.animals()))
    path = gompertz.ROOT / f'studies/results/{model}.json'
    path.write_text(json.dumps(rows, indent=1) + '\n')
    for r in rows:
        tw = [float(Fraction(w[1])) for w in r['twins']]
        h = [float(Fraction(v)) for v in r['hull']] if r['hull'] else None
        print(r['animal'], r['n'], r['pair_main'], r['pair_second'], r['pair_cells'], tw,
              r['pair_seconds'], '|', r['paving_main'], r['paving_second'], r['paving_cells'],
              h, r['leaves'], r['paving_seconds'], r['min_misfit'],
              round((h[1] - h[0]) / (max(tw) - min(tw)), 3) if h else '')


if __name__ == '__main__':
    main()

"""Check every excluded leaf of the BOD and tumour-growth pavings against closed-form solutions.

Independent of the tube theorem and of both checkers. BOD: y = th1 (1 - exp(-th2 t)) increases
in both parameters; Gompertz: ln V = a (1 - exp(-beta t)) / beta increases in a and decreases
in beta; logistic: V = 1 / (kappa + (1 - kappa) exp(-a t)) likewise in a and kappa <= 1.
So the extreme values over a box are attained at two corners, evaluated here with
60-digit decimals. A leaf passes if one datum of the ORIGINAL data (volumes, not logarithms)
lies outside its bound over the whole box, with a relative margin of 1e-30.

Run: PYTHONPATH=. python studies/paving_closed_form.py
Writes studies/results/paving_closed_form.json.
"""
import gzip
import json
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import gompertz

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs'
getcontext().prec = 60


def dec(q):
    q = Fraction(q)
    return Decimal(q.numerator) / Decimal(q.denominator)


def leaves(node, box):
    if 'split' in node:
        k, at = node['split'], Fraction(node['at'])
        for child, side in zip(node['children'], ((box[k][0], at), (at, box[k][1])), strict=True):
            yield from leaves(child, [side if j == k else ab for j, ab in enumerate(box)])
    else:
        yield node['status'], box


def bod(box, t):
    (a0, a1), (k0, k1) = box
    return a0 * (1 - (-k0 * t).exp()), a1 * (1 - (-k1 * t).exp())


def volume(box, t):
    (a0, a1), (b0, b1) = box
    return ((a0 / b1 * (1 - (-b1 * t).exp())).exp(), (a1 / b0 * (1 - (-b0 * t).exp())).exp())


def logistic(box, t):
    (a0, a1), (k0, k1) = box
    return (1 / (k1 + (1 - k1) * (-a0 * t).exp()), 1 / (k0 + (1 - k0) * (-a1 * t).exp()))


def audit(path, extremes, data):
    cert = json.loads(gzip.decompress(path.read_bytes()))
    box = [[Fraction(v) for v in ab] for ab in cert['problem']['box']]
    excluded = failed = 0
    tiny = Decimal('1e-30')
    for status, leaf in leaves(cert['paving'], box):
        if status != 'outside':
            continue
        excluded += 1
        d = [[dec(v) for v in ab] for ab in leaf]
        for t, y, b in data:
            lo, hi = extremes(d, dec(t))
            if lo * (1 - tiny) > dec(y + b) or hi * (1 + tiny) < dec(y - b):
                break
        else:
            failed += 1
    return {'excluded_leaves': excluded, 'not_confirmed': failed}


def main():
    pr = json.loads((RUNS / 'bod_eps32/certificate.json').read_text())['problem']
    data = [(Fraction(t), Fraction(y), Fraction(16, 5)) for t, _, y in pr['measurements']]
    out = {'bod': audit(RUNS / 'bod_eps32/paving_tight.json.gz', bod, data)}
    for k, rows in gompertz.animals().items():
        data = [(Fraction(t), Fraction(v), b) for (t, v), b in
                zip(rows, gompertz.bounds(rows), strict=True)]
        out[f'gompertz_{k}'] = audit(RUNS / f'gompertz/animal_{k}/paving.json.gz', volume, data)
        out[f'logistic_{k}'] = audit(RUNS / f'logistic/animal_{k}/paving.json.gz', logistic, data)
    (ROOT / 'studies/results/paving_closed_form.json').write_text(json.dumps(out, indent=1) + '\n')
    print(sum(v['excluded_leaves'] for v in out.values()), 'excluded leaves;',
          sum(v['not_confirmed'] for v in out.values()), 'not confirmed')


if __name__ == '__main__':
    main()

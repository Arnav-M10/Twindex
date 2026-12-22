"""HIV-1 twins under data intervals rounded inward, strictly inside +-0.35 log10.

The PEtab importer turns each log10 interval [log10 y - 0.35, log10 y + 0.35]
into a linear interval rounded outward by a relative 1e-9 (right for excluding
parameters, too generous for proving that a twin fits). This script rebuilds
every interval rounded inward, [y / P, y * P] with P a rational lower bound on
10**0.35, so it lies inside the log10 interval, and replays the shipped twins
on these narrower intervals with both checkers.

Run: PYTHONPATH=. python studies/hiv_inward.py
Writes studies/results/real_data_runs/hiv_perelson/{c,delta}/certificate_inward.json
and studies/results/hiv_inward.json.
"""
import json
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

from twindex.petab import _power

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / 'studies/results/real_data_runs/hiv_perelson'
BOUND = Fraction(35, 100)


def ten_to_035_lower():
    getcontext().prec = 80
    approx = Fraction(Decimal(10) ** (Decimal(35) / Decimal(100)))
    lower = approx - Fraction(1, 10**70)          # Decimal error is far below 1e-70
    # Verify rigorously: lower**100 <= 10**35 (since 10**0.35 = (10**35)**(1/100)).
    assert lower > 0 and lower ** 100 <= 10 ** 35
    return lower


def main():
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as ref_check
    from twindex_ref import load as ref_load

    P = ten_to_035_lower()
    a_lo, a_hi = _power(10, -BOUND, up=False), _power(10, BOUND, up=True)
    out = {}
    for target in ('c', 'delta'):
        cert = json.loads((RUN / target / 'certificate.json').read_text())
        pr = cert['problem']
        noise, widen = [], []
        for i, m in enumerate(pr['measurements']):
            y, b = Fraction(m[2]), Fraction(pr['noise'][i])
            raw = (y - b) / a_lo                      # the PEtab datum, recovered exactly
            assert raw * a_hi == y + b
            lo, hi = raw / P, raw * P                 # inside [raw*10^-0.35, raw*10^0.35]
            m[2] = str((lo + hi) / 2)
            noise.append(str((hi - lo) / 2))
            widen.append(float((y + b - hi) / raw))
        pr['noise'] = noise
        path = RUN / target / 'certificate_inward.json'
        path.write_text(json.dumps(cert, indent=1) + '\n')
        main_v = check_certificate(json.loads(path.read_text())).verdict.name
        ref_v = ref_check(ref_load(path.read_bytes()), 16)['verdict']
        out[target] = {'main': main_v, 'reference': ref_v,
                       'max_relative_shrink': max(widen)}
        print(target, out[target], flush=True)
    (ROOT / 'studies/results/hiv_inward.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
